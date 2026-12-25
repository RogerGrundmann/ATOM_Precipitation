#pragma once

#include "Knobs.h"
#include "Array.h"
#include "Utils.h"
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>

// ======================================================================================
// HYD_BCL_COAST_MEAN (2026-12-23, user, THC-DECAY): the column mean of the baroclinic force beside land.
//
// apply_barotropic_mode_split re-pins each column's depth-mean velocity, but its coastal taper gives land-adjacent
// columns weight 0, so there nothing takes out the velocity that the depth mean of -grad(p_hydro) builds up. p_hydro
// starts from a flat surface; a real sea surface would tilt and cancel most of that mean. Offline (pcbz2..4,
// python/thcchk_tools/psplit.py): the column mean is 71-88 % of the force at the Congo / Amazon / Bengal jets.
// Strength s: subtract s * (1 - taper weight) * (thickness-weighted column mean) from bcl_the / bcl_phi. Where the split
// acts fully (weight 1) nothing changes. RISK: the deviation left near the surface is far larger than the full force
// there (83 m: 6 -> 144e-6 m/s2 rms), so watch the upper 500 m beside the coasts.
//
// The means live here in inline variables, not as model members (sizeof(cHydrosphereModel), see HydHorizViscosity.h).
// ======================================================================================
namespace HydBclMean {

// Weight of the barotropic split in column (j,k): 0 at a land-adjacent column, -> 1 at >= N_taper cells from land
// (Chebyshev distance, smoothstep). Moved verbatim out of apply_barotropic_mode_split so both users share one taper.
inline double coastWeight(const Array& h, int isurf, int j, int k, int jm, int km){
    const int Kp = km - 1;
    auto kper = [&](int kk){ kk %= Kp; if (kk < 0) kk += Kp; return kk; };
    const int N_taper = 3;
    int dmin = N_taper + 1;
    for (int dj=-N_taper; dj<=N_taper; ++dj)
        for (int dk=-N_taper; dk<=N_taper; ++dk){
            int jj=j+dj;
            bool land = (jj<0||jj>=jm) || !AtomUtils::is_water(h, isurf, jj, kper(k+dk));
            if (land){ int d=std::max(std::abs(dj),std::abs(dk)); if(d<dmin)dmin=d; }
        }
    double cw = std::min(1.0, std::max(0.0, (double)(dmin-1)/N_taper));
    cw = cw*cw*(3.0-2.0*cw);                 // smoothstep
    return cw;
}

inline double strength(){
    static const double s = [](){ return knob::real(knob::HYD_BCL_COAST_MEAN); }();
    return s;
}

inline std::vector<double> sub_the, sub_phi;   // what the RHS subtracts, per column, same units as bcl_the / bcl_phi
inline int s_km = 0;
inline std::size_t idx(int j, int k){ return static_cast<std::size_t>(j) * s_km + k; }

// HYD_BT_SPLIT_POCKET=<N cells> (2026-12-25, user; default 0 = off): levels the barotropic split leaves alone. The split adds the
// SAME velocity to every level of a column, also to a trench cell walled in by rock: at 63S 1-3E, 5131 m (3 cells, rock W, E, S) it
// drove w to 291 cm/s against the wall, while the polar filter kept draining the open levels above and the split kept refilling them.
// With N > 0, below 1000 m (above it the rule also caught shelf and strait cells: 5 cm/s at 83 m), w at a level whose water runs <= N cells between rock east-west, and v where it does so north-south, is neither
// counted in the column mean nor moved. The conveyor's target (HYD_THC_BT) uses the same means. Bit 1 = w closed, bit 2 = v closed.
inline int pocketN(){
    static const int n = knob::integer(knob::HYD_BT_SPLIT_POCKET);
    return n;
}
inline std::vector<unsigned char> pocket;
constexpr double pocket_min_depth = 1000.0;    // [m]
template<class M> inline void buildPocket(const M& m){                     // once, from serial code; the land mask is fixed in a run
    const Array& h = m.h; const int im = m.im, jm = m.jm, km = m.km;
    if(pocketN() <= 0 || !pocket.empty()) return;
    const int N = pocketN(), Kp = km - 1;
    std::vector<unsigned char> f(static_cast<std::size_t>(im) * jm * km, 0);
    auto kper = [&](int kk){ kk %= Kp; if (kk < 0) kk += Kp; return kk; };
    auto wet  = [&](int i, int j, int k){ return j >= 0 && j < jm && AtomUtils::is_water(h, i, j, kper(k)); };
    long nw = 0, nv = 0;
    #pragma omp parallel for collapse(2) schedule(static) reduction(+:nw,nv)
    for(int i = 0; i < im; i++)
        for(int j = 0; j < jm; j++)
            for(int k = 0; k < km; k++){
                if((m.rad.z[im-1] - m.rad.z[i]) * m.L_hyd < pocket_min_depth || !wet(i, j, k)) continue;
                int a = 1, b = 1;                                         // run lengths, counted up to N + 1
                for(int q = 1; a <= N && wet(i, j, k+q); q++) a++;
                for(int q = 1; a <= N && wet(i, j, k-q); q++) a++;
                for(int q = 1; b <= N && wet(i, j+q, k); q++) b++;
                for(int q = 1; b <= N && wet(i, j-q, k); q++) b++;
                unsigned char x = 0;
                if(a <= N){ x |= 1; ++nw; }
                if(b <= N){ x |= 2; ++nv; }
                f[(static_cast<std::size_t>(i) * jm + j) * km + k] = x;
            }
    pocket.swap(f);
    std::cout << "      OGCM: HYD_BT_SPLIT_POCKET " << N << ": below " << pocket_min_depth << " m the barotropic split leaves out " << nw << " cells for w (closed E-W), "
              << nv << " for v (closed N-S)" << std::endl;
}
inline bool closedW(int i, int j, int k, int jm, int km){ return pocket[(static_cast<std::size_t>(i) * jm + j) * km + k] & 1; }
inline bool closedV(int i, int j, int k, int jm, int km){ return pocket[(static_cast<std::size_t>(i) * jm + j) * km + k] & 2; }
// column means of v and w over the open levels only; false for a component without an open level
template<class M> inline void openMeans(const M& m, bool weighted, int j, int k, double& mv, double& mw, bool& hasv, bool& hasw){
    double sv = 0.0, sw = 0.0, zv = 0.0, zw = 0.0;
    for(int i = 0; i < m.im; i++){
        if(!AtomUtils::is_water(m.h, i, j, k)) continue;
        const double dz = weighted ? 0.5 * (m.rad.z[std::min(m.im-1, i+1)] - m.rad.z[std::max(0, i-1)]) : 1.0;
        if(!closedV(i, j, k, m.jm, m.km)){ sv += dz * m.v.x[i][j][k]; zv += dz; }
        if(!closedW(i, j, k, m.jm, m.km)){ sw += dz * m.w.x[i][j][k]; zw += dz; }
    }
    hasv = zv > 0.0; hasw = zw > 0.0;
    mv = hasv ? sv / zv : 0.0; mw = hasw ? sw / zw : 0.0;
}

}  // namespace HydBclMean
