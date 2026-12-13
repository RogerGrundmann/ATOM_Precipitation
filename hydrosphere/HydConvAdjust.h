/*
 * HYD_CONV_ADJ (2026-12-13, user: "start with the ocean convective adjustment"). Default 0 = off.
 *
 * WHY. The ocean had no convective adjustment at all (the atmosphere has ConvectiveAdjustment.h,
 * ATM_CONV_ADJ). Its only route from density into vertical motion is the radial buoyancy term,
 * which carries a spurious dt (~1e7 too weak; HYD_BUOY_CONSISTENT=1 runs away), so water that is
 * denser than the water beneath it cannot sink. The pinned surface already holds dense water where
 * deep water forms (Nordic seas, Weddell Sea at -1.9 C, 34.5-35 psu): nothing lets it go down.
 * Every ocean GCM mixes a statically unstable column instead (Cox 1984; Rahmstorf 1993).
 *
 * WHAT. Per water column, neighbouring levels i (upper) and i-1 (lower) are compared at the depth
 * of their shared interface with the model's own Gill equation of state (ThermoHyd::SaltWaterDens:
 * depth-dependent coefficients, T in C, S in psu), so compressibility does not count as stability.
 * If the upper is denser by more than 1e-6 kg/m3, the two are mixed in t and c, weighted by
 * dz(i) = (rad.z[i+1] - rad.z[i]) * L_hyd -- the weights of ocean_mean_T and HYD_DAMP_T_MASS -- so
 * heat and salt are conserved to round-off (HYD_T_ATTRIB charges this stage; mode 1 reads 0).
 * One pass per column with a stack of mixed segments (see run()); every interface of the result is stable.
 * Velocities are not mixed (tracers only, as in OGCMs).
 *
 *   1 = prognostic levels only (bottom water level .. im-2); conserving.
 *   2 = also the skin im-1: where the re-pinned surface water is denser than level im-2, the two are
 *       mixed with the skin weighted like im-2 and the skin left unchanged (it is re-pinned anyway).
 *       This is how surface-forced dense water enters the column; it is a source of heat and salt
 *       from the prescribed forcing, exactly like the pin itself, and does NOT conserve. Unlimited, it is
 *       ~1e4 too fast (ca_m2: whole ocean -0.33 K in 300 deep iterations = 750 s); HYD_CONV_ADJ_QMAX caps
 *       the entry at a surface heat flux of Q W/m2.
 *
 * Reads/writes t and c only, called after the SST pin and before storeIntermediateData3D.
 */
#pragma once

#include "cHydrosphereModel.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include "Utils.h"

namespace HydConvAdjust {
using AtomUtils::is_water;

// Gill (1982) approximation as in ThermoHyd::SaltWaterDens, at depth z_km.
inline double rho_gill(double t_C, double S, double z_km){
    const double C_p       = 999.83 + 5.053 * z_km - 0.048 * z_km * z_km;
    const double beta_p    = 0.808 - 0.0085 * z_km;
    const double alfa_t_p  = 0.0708 * (1.0 + 0.351 * z_km + 0.068 * (1.0 - 0.0683 * z_km) * t_C);
    const double gamma_t_p = 0.003  * (1.0 - 0.059 * z_km - 0.012 * (1.0 - 0.064 * z_km) * t_C);
    return C_p + beta_p * S - alfa_t_p * t_C - gamma_t_p * (35.0 - S) * t_C;
}

// Mixes statically unstable segments in place, one pass per column (Rahmstorf 1993 style): levels are pushed
// top-down onto a stack of mixed segments; whenever the segment above is denser than the one below at their
// interface depth, the two are merged (dz-weighted) and the merged segment is re-checked against the one above.
// Every interface of the result is stable. Prints a census when `report`. `max_passes` caps the merges per column
// (a guard; a column has at most im-2 merges).
inline void run(cHydrosphereModel& m, int mode, int max_passes, bool report, double q_max = 0.0){
    const int im = m.im, jm = m.jm, km = m.km;
    if(im > 65){ std::cout << "      OGCM: HYD_CONV_ADJ skipped: im = " << im << " exceeds the 64-level segment stack" << std::endl; return; }
    constexpr double eps = 1.0e-6;                                       // [kg/m3]
    auto depth = [&](int i){ return (m.rad.z[im-1] - m.rad.z[i]) * m.L_hyd; };
    auto dzw   = [&](int i){ return (m.rad.z[i+1] - m.rad.z[i]) * m.L_hyd; };
    auto tC    = [&](double t){ return t * m.t_0 - m.t_0; };
    // HYD_CONV_ADJ_QMAX (mode 2): the skin's entry into im-2 may change it by at most dT = Q dt_s / (rho cp dz) per
    // iteration, i.e. a surface heat flux of at most Q W/m2; salinity moves by the same fraction (same water). 0 = the
    // unlimited equal-weight mixing.
    const double dt_s = m.dt * m.L_hyd / m.u_0;                         // one iteration [s]
    constexpr double cp_sw = 3990.0;                                     // seawater heat capacity [J/(kg K)]
    const double dT_lim = q_max > 0.0 ? q_max * dt_s / (m.r_0_water * cp_sw * dzw(im-2)) : 0.0;   // [K]
    long n_col = 0, n_mix = 0, n_skin = 0, n_cap = 0, n_qlim = 0; int deepest = 0; double q_sum = 0.0;
    #pragma omp parallel for collapse(2) schedule(dynamic, 8) reduction(+:n_col,n_mix,n_skin,n_cap,n_qlim,q_sum) reduction(max:deepest)
    for(int j = 0; j < jm; j++)
        for(int k = 0; k < km; k++){
            if(!is_water(m.h, im-1, j, k)) continue;
            int f = -1;
            for(int i = 0; i < im-1; i++) if(is_water(m.h, i, j, k)){ f = i; break; }
            if(f < 0 || f >= im-2) continue;
            bool touched = false;
            if(mode == 2){                                               // skin over level im-2
                const int i = im-1;
                const double z = 0.5 * (depth(i) + depth(i-1)) / 1000.0;
                if(rho_gill(tC(m.t.x[i][j][k]), m.c.x[i][j][k] * m.c_35, z)
                   > rho_gill(tC(m.t.x[i-1][j][k]), m.c.x[i-1][j][k] * m.c_35, z) + eps){
                    double frac = 0.5;
                    const double dT_K = std::fabs(m.t.x[i][j][k] - m.t.x[i-1][j][k]) * m.t_0;
                    if(q_max > 0.0 && frac * dT_K > dT_lim){ frac = dT_lim / dT_K; n_qlim++; }
                    q_sum += frac * dT_K * m.r_0_water * cp_sw * dzw(im-2) / dt_s;   // |heat flux| [W/m2]
                    if(q_max > 0.0){
                        m.t.x[i-1][j][k] += frac * (m.t.x[i][j][k] - m.t.x[i-1][j][k]);
                        m.c.x[i-1][j][k] += frac * (m.c.x[i][j][k] - m.c.x[i-1][j][k]);
                    } else {                                             // unlimited: the 158fadc arithmetic exactly
                        m.t.x[i-1][j][k] = 0.5 * (m.t.x[i-1][j][k] + m.t.x[i][j][k]);
                        m.c.x[i-1][j][k] = 0.5 * (m.c.x[i-1][j][k] + m.c.x[i][j][k]);
                    }
                    n_skin++; touched = true;
                }
            }
            // stack of segments [top level, bottom level], mixed t, c, weight
            int top[64], bot[64]; double st[64], sc[64], sw[64]; int n = 0, merges = 0;
            for(int i = im-2; i >= f; i--){
                if(!is_water(m.h, i, j, k)) break;
                top[n] = bot[n] = i; st[n] = m.t.x[i][j][k]; sc[n] = m.c.x[i][j][k]; sw[n] = dzw(i); n++;
                while(n >= 2 && merges < max_passes){
                    const int iu = bot[n-2], il = top[n-1];              // interface between levels iu (above) and il
                    const double z = 0.5 * (depth(iu) + depth(il)) / 1000.0;
                    if(rho_gill(tC(st[n-2]), sc[n-2] * m.c_35, z) <= rho_gill(tC(st[n-1]), sc[n-1] * m.c_35, z) + eps) break;
                    const double w = sw[n-2] + sw[n-1];
                    st[n-2] = (sw[n-2] * st[n-2] + sw[n-1] * st[n-1]) / w;
                    sc[n-2] = (sw[n-2] * sc[n-2] + sw[n-1] * sc[n-1]) / w;
                    sw[n-2] = w; bot[n-2] = bot[n-1]; n--; merges++;
                }
            }
            if(merges >= max_passes) n_cap++;
            if(merges > 0){
                for(int q = 0; q < n; q++){
                    if(top[q] == bot[q]) continue;
                    for(int i = bot[q]; i <= top[q]; i++){ m.t.x[i][j][k] = st[q]; m.c.x[i][j][k] = sc[q]; }
                    deepest = std::max(deepest, top[q] - bot[q] + 1);
                }
                n_mix += merges; touched = true;
            }
            if(touched) n_col++;
        }
    if(report)
        std::cout << "      OGCM: HYD_CONV_ADJ=" << mode << "  columns adjusted " << n_col << ", segment merges " << n_mix
                  << (mode == 2 ? ", skin entries " + std::to_string(n_skin) + " (mean |flux| "
                                  + std::to_string(n_skin ? q_sum / n_skin : 0.0) + " W/m2"
                                  + (q_max > 0.0 ? ", " + std::to_string(n_qlim) + " limited to " + std::to_string(q_max) + " W/m2" : std::string())
                                  + ")" : std::string())
                  << ", thickest mixed segment " << deepest << " levels, columns at the merge cap " << n_cap << std::endl;
}

}  // namespace HydConvAdjust
