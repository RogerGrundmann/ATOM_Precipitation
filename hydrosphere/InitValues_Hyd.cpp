#include "Knobs.h"
#include "cHydrosphereModel.h"
#include "ThermoHalineConveyorBelt.h"
#include "Utils.h"
#include "cAtmosphereModel.h"

using namespace std;
using namespace AtomUtils;

// ============================================================================
// Hydrosphere Initialization Module
// ============================================================================

#include <chrono>
#include <iostream>
#include <algorithm>
#include <cmath>
#include <vector>
#include <sys/stat.h>

// ============================================================================
// Physical Constants — Ekman Spiral
// ============================================================================
namespace EkmanConstants {
    constexpr double DRAG_COEFF      = 2.6e-3;                          // Drag coefficient [.]
    constexpr double EKMAN_ANGLE_DEG = 45.0;                            // Ekman surface turning angle [deg]
    constexpr double V0_COEFF        = 0.0127;                          // Surface velocity coefficient [.]
    constexpr double WIND_EPS        = 1.0e-5;                          // Min |w_wind| to avoid division by zero
    constexpr double SINTHE_EPS      = 1.0e-5;                          // Min |sinthe| to avoid division by zero
}

// ============================================================================
// Physical Constants — Salinity
// ============================================================================
namespace SalinityConstants {
    constexpr double C_P             = 999.83;                          // Pure-water density term [kg/m³]
    constexpr double BETA_P          = 0.808;                           // Haline density coefficient [.]
    constexpr double ALPHA_T         = 0.0708;                          // Thermal expansion coefficient [.]
    constexpr double ALPHA_T2        = 0.068;                           // Thermal expansion sub-coefficient [.]
    constexpr double GAMMA_T         = 0.003;                           // Haline contraction coefficient [.]
    constexpr double GAMMA_T2        = 0.012;                           // Haline contraction sub-coefficient [.]
    constexpr double SAL_MAX_PSU     = 45.0;                            // Maximum salinity clamp [psu]
    constexpr double DEPTH_TEMP_DIFF = 2.0;                             // Sea-surface to deep-ocean ΔT [°C]
}

using namespace EkmanConstants;
using namespace SalinityConstants;


// ============================================================================
// Ekman Spiral
// ============================================================================
void cHydrosphereModel::EkmanSpiral() {

    std::cout << "\n\n\n      OGCM: EkmanSpiral" << std::endl;

    // Ekman spiral: 45° turning at sea surface, rotating to 90° at base of shear layer.
    // Ocean surface speed ≈ 3 % of 10-m wind speed (V0_COEFF encodes the exact scaling).

    auto begin = std::chrono::high_resolution_clock::now();

    // ========================================================================
    // Precompute radius levels (non-dimensional, surface = 1)
    // ========================================================================
    std::vector<double> radius(im, 0.0);
    for (int i = 0; i < im; i++)
        radius[i] = rad.z[im - 1] - rad.z[i];                          // depth below surface [./.], correct for stretched and uniform grids

    const double Ekman_angle = EKMAN_ANGLE_DEG / pi180;   // [rad]
    const double CD          = DRAG_COEFF;

    // ========================================================================
    // Step 1: Surface wind field (dimensional, m/s)
    // ========================================================================
    #pragma omp parallel for collapse(2)
    for (int k = 0; k < km; k++) {
        for (int j = 0; j < jm; j++) {

            v_wind.y[j][k] = v.x[im-1][j][k] * u_0_wind;                // [m/s]
            w_wind.y[j][k] = w.x[im-1][j][k] * u_0_wind;

            if (is_land(h, im - 1, j, k)) {
                v_wind.y[j][k] = 0.0;
                w_wind.y[j][k] = 0.0;
            }
        }
    }

    // ========================================================================
    // Step 2: Surface Ekman current + vertical spiral (vector form).
    //
    // Ekman (1905): the wind-driven surface current is deflected Ekman_angle
    // (45 deg) cum sole - to the RIGHT of the wind in the northern hemisphere,
    // to the LEFT in the southern - then rotates further the same way and
    // decays exponentially with depth: magnitude V_0*exp(-a*z), direction
    // turning by a*z over the Ekman scale a = sqrt(f/2Az).
    //
    // This replaces an earlier per-latitude quadrant lookup that (a) left the
    // surface-current `angle` UNINITIALISED whenever the (w,v) wind sign pair
    // fell outside the three hard-coded cases per hemisphere - the missing case
    // being the easterly-trade quadrant, i.e. exactly the subtropics - and (b)
    // treated the two hemispheres inconsistently. The result was a spurious,
    // hemisphere-asymmetric surface current and no Southern-Hemisphere
    // subtropical gyre. The vector form below is symmetric by construction and
    // has no uninitialised path. Model frame: w = east(+), v = south(+), so the
    // northward wind/current component is -v.
    // ========================================================================
    const int j_eq = (jm - 1) / 2;

    #pragma omp parallel for
    for (int k = 1; k < km - 1; k++) {
        for (int j = 1; j < jm - 1; j++) {

            // Equator: Coriolis -> 0 makes the Ekman balance singular. Keep the
            // historical treatment: no meridional flow, zonal current copied
            // from the adjacent (already-computed) cell toward the equator.
            if (j == j_eq) {
                for (int i = 0; i < im; i++) {
                    v.x[i][j][k] = 0.0;
                    w.x[i][j][k] = w.x[i][j-1][k];
                }
                continue;
            }

            double sinthe = sin(the.z[j]);
            if (sinthe == 0.0) sinthe = SINTHE_EPS;

            const double We   = w_wind.y[j][k];                            // east  [m/s]
            const double Wn   = -v_wind.y[j][k];                           // north [m/s]
            const double U_10 = sqrt(We * We + Wn * Wn);                   // [m/s]

            // Physical Ekman scales (hemisphere-symmetric via |sin(theta)|).
            const double V_0    = V0_COEFF * U_10 / sqrt(fabs(sinthe));    // [m/s] Stewart eq. 9.16
            const double T_yz   = r_air * CD * U_10 * U_10;                // [kg/(m s^2)]
            const double f      = 2.0 * omega * fabs(sinthe);             // [1/s]
            const double Az     = pow(T_yz / (r_0_water * (V_0 > 0.0 ? V_0 : 1.0)), 2) / f; // [m^2/s]
            const double a      = sqrt(f / (2.0 * Az));                    // [1/m]
            const double DE     = sqrt(2.0 * M_PI * M_PI * Az / f) * U_10; // [m] Ekman depth
            const double DE_180 = M_PI / a;                               // [m] depth of reversed current

            // Hemisphere handedness: +1 north (deflect/rotate right = clockwise
            // = decreasing math-angle), -1 south.
            const double hsign = (j < j_eq) ? 1.0 : -1.0;

            // Surface current direction = wind direction deflected by Ekman_angle.
            const double phi0 = atan2(Wn, We) - hsign * Ekman_angle;

            const bool kill = (U_10 < WIND_EPS) || (DE < DE_180);

            for (int i = 0; i < im; i++) {
                if (kill || is_land(h, i, j, k)) {
                    u.x[i][j][k] = 0.0;
                    v.x[i][j][k] = 0.0;
                    w.x[i][j][k] = 0.0;
                    continue;
                }
                const double depth = radius[i] * L_hyd;                   // [m] >= 0 below surface
                const double mag   = V_0 * exp(-a * depth);               // [m/s]
                const double ang   = phi0 - hsign * a * depth;            // spiral turning with depth
                w.x[i][j][k] =  mag * cos(ang);                           // east
                v.x[i][j][k] = -mag * sin(ang);                           // south = -north
            }
        }  // j
    }  // k

    // ========================================================================
    // Step 3: Polar boundary conditions (extrapolation, j = 0 and j = jm-1)
    // ========================================================================
    #pragma omp parallel for collapse(2)
    for (int k = 0; k < km; k++) {
        for (int i = 0; i < im; i++) {
            v.x[i][0][k]     = c43 * v.x[i][1][k]     - c13 * v.x[i][2][k];
            w.x[i][0][k]     = c43 * w.x[i][1][k]     - c13 * w.x[i][2][k];
            v.x[i][jm-1][k]  = c43 * v.x[i][jm-2][k]  - c13 * v.x[i][jm-3][k];
            w.x[i][jm-1][k]  = c43 * w.x[i][jm-2][k]  - c13 * w.x[i][jm-3][k];
/*
            v.x[i][0][k] = v.x[i][3][k]
                - 3.0 * v.x[i][2][k] + 3.0 * v.x[i][1][k];              // extrapolation
            w.x[i][jm-1][k] = w.x[i][3][k]
                - 3.0 * w.x[i][2][k] + 3.0 * w.x[i][1][k];              // extrapolation

            v.x[i][jm-1][k] = v.x[i][jm-4][k]
                - 3.0 * v.x[i][jm-3][k] + 3.0 * v.x[i][jm-2][k];        // extrapolation
            w.x[i][jm-1][k] = w.x[i][jm-4][k]
                - 3.0 * w.x[i][jm-3][k] + 3.0 * w.x[i][jm-2][k];        // extrapolation
*/
        }
    }

    // ========================================================================
    // Step 4: Longitudinal boundary conditions — periodic wrap at Greenwich
    // ========================================================================
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < im; i++) {
        for (int j = 0; j < jm; j++) {
            v.x[i][j][0]    = c43 * v.x[i][j][1]    - c13 * v.x[i][j][2];
            w.x[i][j][0]    = c43 * w.x[i][j][1]    - c13 * w.x[i][j][2];
            v.x[i][j][km-1] = c43 * v.x[i][j][km-2] - c13 * v.x[i][j][km-3];
            w.x[i][j][km-1] = c43 * w.x[i][j][km-2] - c13 * w.x[i][j][km-3];

            // Average to enforce periodicity
            v.x[i][j][0] = v.x[i][j][km-1]
                = 0.5 * (v.x[i][j][0] + v.x[i][j][km-1]);
            w.x[i][j][0] = w.x[i][j][km-1]
                = 0.5 * (w.x[i][j][0] + w.x[i][j][km-1]);
        }
    }

    // ========================================================================
    // Step 5: Vertical u-velocity from continuity (Ekman pumping)
    // ========================================================================
    {
        const int    i_max   = im - 1;
        const double dr_phys = L_hyd / i_max;                           // [m] uniform depth step

        // Surface boundary condition: no flux through the ocean surface
        #pragma omp parallel for collapse(2)
        for (int j = 0; j < jm; j++)
            for (int k = 0; k < km; k++)
                u.x[0][j][k] = 0.0;

        // Integrate continuity equation downward, one level at a time.
        // i-loop is serial: u.x[i] depends on u.x[i-1].
        // j-loop is OpenMP-parallel: each column (j,k) is independent at fixed i.
        for (int i = 1; i < im; i++) {

            const double depth        = i * dr_phys;                    // [m] depth at level i
            const double r_surface_eq = r_Earth * 1.0e3 + depth;        // [m] radius at equator and at any latitude, level i

            #pragma omp parallel for schedule(dynamic)
            for (int j = 1; j < jm-1; j++) {

                const double costhe       = cos(the.z[90] - the.z[j]);  // sin(latitude)
                const double U_Earth      = r_surface_eq * costhe * 2.0 * M_PI; // [m]
                const double inv_step_the = 0.5 * (jm-1) / U_Earth;     // [1/m]
                const double inv_step_phi = 0.5 * (km-1) / U_Earth;     // [1/m]

                for (int k = 1; k < km; k++) {

                    // Land point: zero and skip
                    if (is_land(h, i, j, k)) {
                        u.x[i][j][k] = 0.0;
                        continue;
                    }

                    // ── dvdthe: surface divergence, same for all i ────────────
                    double dvdthe;
                    bool the_flag = false;
                    if (j > 2 && j < jm - 3) {
                        if (is_land(h, i_max, j, k)
                            && is_water(h, i_max, j+1, k)
                            && is_water(h, i_max, j+2, k)) {            // pointing south
                            dvdthe = (- 3.0 * v.x[i_max][j  ][k]
                                      + 4.0 * v.x[i_max][j+1][k]
                                      -       v.x[i_max][j+2][k]) * inv_step_the; // [1/s]
                            the_flag = true;
                        } else if (is_land(h, i_max, j, k)
                                   && is_water(h, i_max, j-1, k)
                                   && is_water(h, i_max, j-2, k)) {     // pointing north
                            dvdthe = -(- 3.0 * v.x[i_max][j  ][k]
                                       + 4.0 * v.x[i_max][j-1][k]
                                       -       v.x[i_max][j-2][k]) * inv_step_the; // [1/s]
                            the_flag = true;
                        }
                    }
                    if (!the_flag)
                        dvdthe = (v.x[i_max][j+1][k] - v.x[i_max][j-1][k]) * inv_step_the; // [1/s]

                    // ── dwdphi: surface divergence, same for all i ────────────
                    double dwdphi;
                    bool phi_flag = false;
                    if (k > 2 && k < km - 3) {
                        if (is_land(h, i_max, j, k)
                            && is_water(h, i_max, j, k+1)
                            && is_water(h, i_max, j, k+2)) {            // pointing east
                            dwdphi = (- 3.0 * w.x[i_max][j][k  ]
                                      + 4.0 * w.x[i_max][j][k+1]
                                      -       w.x[i_max][j][k+2]) * inv_step_phi; // [1/s]
                            phi_flag = true;
                        } else if (is_land(h, i_max, j, k)
                                   && is_water(h, i_max, j, k-1)
                                   && is_water(h, i_max, j, k-2)) {     // pointing west
                            dwdphi = -(- 3.0 * w.x[i_max][j][k  ]
                                       + 4.0 * w.x[i_max][j][k-1]
                                       -       w.x[i_max][j][k-2]) * inv_step_phi; // [1/s]
                            phi_flag = true;
                        }
                    } else if (k == km - 1) {                           // Greenwich east boundary
                        dwdphi = -(- 3.0 * w.x[i_max][j][km-1]
                                   + 4.0 * w.x[i_max][j][km-2]
                                   -       w.x[i_max][j][km-3]) * inv_step_phi;  // [1/s]
                        phi_flag = true;
                    }
                    if (!phi_flag)
                        dwdphi = (w.x[i_max][j][k+1] - w.x[i_max][j][k-1]) * inv_step_phi; // [1/s]

                    // ── integrate u downward ──────────────────────────────────
                    u.x[i][j][k] = u.x[i-1][j][k]
                        - dr_phys * (dvdthe + dwdphi);                  // [m/s] continuity equation

                }  // end k
            }  // end j (OMP)
        }  // end i

        // Equator: zero u
        const int j_eq = (jm-1) / 2;
        #pragma omp parallel for collapse(2)
        for (int i = 0; i < im; i++)
            for (int k = 0; k < km; k++)
                u.x[i][j_eq][k] = 0.0;
    }


    // ========================================================================
    // Step 6: Non-dimensionalise velocities; zero land points
    // ========================================================================
    #pragma omp parallel for collapse(3)
    for (int k = 0; k < km; k++) {
        for (int j = 0; j < jm; j++) {
            for (int i = 0; i < im; i++) {
                u.x[i][j][k] /= u_0;
                v.x[i][j][k] /= u_0;
                w.x[i][j][k] /= u_0;

                if (is_land(h, i, j, k)) {
                    u.x[i][j][k] = 0.0;
                    v.x[i][j][k] = 0.0;
                    w.x[i][j][k] = 0.0;
                }
            }
        }
    }

    auto end     = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" Time measured: %.3f seconds for EkmanSpiral\n", elapsed.count() * 1e-9);

    std::cout << "      OGCM: EkmanSpiral ended" << std::endl;
}


// ============================================================================
// Sverdrup / Stommel wind-driven gyre initial condition
// ============================================================================
//
// A more physically complete ocean IC than the local Ekman spiral. The observed
// surface currents are dominated by the wind-stress-CURL-driven geostrophic
// gyres (Sverdrup interior + western-boundary intensification), NOT by the thin
// ~2 %-of-wind ageostrophic Ekman drift. This routine seeds those gyres so the
// wind-stress body force (RHS_Hyd_Turb.cpp) spins the ocean up toward its own
// attractor from a state that already resembles the target circulation, instead
// of first unwinding an analytic spiral that disagrees with the discrete
// dynamics.
//
// Method (barotropic transport streamfunction Psi, per latitude row):
//   tau        = r_air * C_D * |U_wind| * U_wind            wind stress [N/m^2]
//   curl_z tau = (1/(R sin th)) [ d(tau_e sin th)/d th - d tau_s/d phi ]
//   V_north    = curl_z tau / (r_0_water * beta)            Sverdrup transport [m^2/s]
//   Psi(x)     = integral_{x_E}^{x} V_north dx'             from each basin's eastern wall
//   U_east     = -dPsi/dy = (1/R) dPsi/d th                 zonal transport [m^2/s]
//   (u,v,w)    = transports / H_ref                         barotropic velocities [m/s]
//
// The eastern-boundary integration keys off the land mask h alone, so it adapts
// to whatever basins a given Ma bathymetry provides (multiple basins, arbitrary
// coastlines). Circumpolar latitudes (no meridional walls, e.g. a Drake-open
// Southern Ocean) have no Sverdrup eastern boundary; they are left to the wind-
// stress body force to spin up and are zeroed here. The vertical velocity u is
// diagnostic and is set to zero by the caller, so it is not computed here.
namespace SverdrupConstants {
    constexpr double DRAG_COEFF    = 2.6e-3;    // bulk drag coefficient [.]
    constexpr double H_REF         = 4000.0;    // reference barotropic ocean depth [m]
    constexpr double V_MAX         = 1.5;       // cap on |velocity| component [m/s]
    constexpr double SINTHE_FLOOR  = 0.26;      // floor on sin(colat) (~poleward of 75 deg lat) — guards curl 1/sin th and beta->0
    constexpr double LAT_TAPER_HI  = 80.0;      // taper velocities to 0 poleward of this latitude [deg]
    constexpr double LAT_TAPER_LO  = 3.0;       // taper to 0 within this latitude of the equator [deg]
}

void cHydrosphereModel::SverdrupGyre() {

    // Explicit qualification (not `using namespace`): DRAG_COEFF also lives in
    // EkmanConstants, which is `using`-imported at file scope.
    using SverdrupConstants::H_REF;
    using SverdrupConstants::V_MAX;
    using SverdrupConstants::SINTHE_FLOOR;
    using SverdrupConstants::LAT_TAPER_HI;
    using SverdrupConstants::LAT_TAPER_LO;

    std::cout << "\n\n\n      OGCM: SverdrupGyre" << std::endl;

    auto begin = std::chrono::high_resolution_clock::now();

    const double R      = r_Earth * 1.0e3;                 // Earth radius [m]
    const double CD     = SverdrupConstants::DRAG_COEFF;
    const int    j_eq   = (jm - 1) / 2;

    // ========================================================================
    // Step 1: Surface wind field (dimensional, m/s) — identical to EkmanSpiral.
    // These 2D fields are also consumed by the sustained wind-stress body force
    // in RHS_Hyd_Turb.cpp, so they must be populated here.
    // ========================================================================
    #pragma omp parallel for collapse(2)
    for (int k = 0; k < km; k++) {
        for (int j = 0; j < jm; j++) {
            v_wind.y[j][k] = v.x[im-1][j][k] * u_0_wind;               // [m/s]
            w_wind.y[j][k] = w.x[im-1][j][k] * u_0_wind;
            if (is_land(h, im - 1, j, k)) {
                v_wind.y[j][k] = 0.0;
                w_wind.y[j][k] = 0.0;
            }
        }
    }

    // ========================================================================
    // Step 2: Wind stress on the surface (j,k) grid.
    //   model frame: w = east(+), v = south(+)
    //   tau_east  along +phi (east),  tau_south along +theta (increasing colat)
    // Zero over land.
    // ========================================================================
    std::vector<std::vector<double>> tau_e(jm, std::vector<double>(km, 0.0));
    std::vector<std::vector<double>> tau_s(jm, std::vector<double>(km, 0.0));

    #pragma omp parallel for collapse(2)
    for (int j = 0; j < jm; j++) {
        for (int k = 0; k < km; k++) {
            if (is_land(h, im - 1, j, k)) continue;
            const double We = w_wind.y[j][k];                          // east  [m/s]
            const double Ws = v_wind.y[j][k];                          // south [m/s]
            const double U  = sqrt(We * We + Ws * Ws);                 // [m/s]
            tau_e[j][k] = r_air * CD * U * We;                         // [N/m^2]
            tau_s[j][k] = r_air * CD * U * Ws;                         // [N/m^2]
        }
    }

    // ========================================================================
    // Step 3: Vertical component of the wind-stress curl and the Sverdrup
    // meridional (northward) transport V_north = curl_z(tau)/(rho*beta) [m^2/s].
    //   curl_z = (1/(R sin th)) [ d(tau_e sin th)/d th  -  d tau_s/d phi ]
    //   beta   = df/dy = 2 Omega sin(th)/R   (th = colatitude)
    // ========================================================================
    std::vector<std::vector<double>> Vn(jm, std::vector<double>(km, 0.0));

    #pragma omp parallel for
    for (int j = 1; j < jm - 1; j++) {

        double sinthe = sin(the.z[j]);
        double sinthe_g = (fabs(sinthe) < SINTHE_FLOOR)
                        ? (sinthe < 0.0 ? -SINTHE_FLOOR : SINTHE_FLOOR) : sinthe;

        const double sin_jp = sin(the.z[j+1]);
        const double sin_jm = sin(the.z[j-1]);
        const double beta   = 2.0 * omega * fabs(sinthe_g) / R;        // [1/(m s)]

        for (int k = 0; k < km; k++) {
            if (is_land(h, im - 1, j, k)) continue;

            const int kp = (k + 1) % km;
            const int km_ = (k - 1 + km) % km;

            const double dtau_e_dthe = (tau_e[j+1][k] * sin_jp
                                      - tau_e[j-1][k] * sin_jm) / (2.0 * dthe);
            const double dtau_s_dphi = (tau_s[j][kp] - tau_s[j][km_]) / (2.0 * dphi);

            const double curl_z = (dtau_e_dthe - dtau_s_dphi) / (R * sinthe_g); // [N/m^3]
            Vn[j][k] = curl_z / (r_0_water * beta);                    // [m^2/s] northward
        }
    }

    // ========================================================================
    // Step 4: Barotropic transport streamfunction Psi [m^3/s] by zonal
    // integration of dPsi/dx = V_north, westward from each basin's eastern wall
    // (Psi = 0 there). Marching starts at a land cell so basins are traversed
    // whole and the Greenwich seam is handled naturally. All-water (circumpolar)
    // rows have no eastern wall — left at Psi = 0.
    // ========================================================================
    std::vector<std::vector<double>> Psi(jm, std::vector<double>(km, 0.0));

    #pragma omp parallel for
    for (int j = 1; j < jm - 1; j++) {

        const double dx = R * std::max(fabs(sin(the.z[j])), SINTHE_FLOOR) * dphi; // [m] zonal step

        // locate a land cell to anchor the westward march
        int k_land = -1;
        for (int k = 0; k < km; k++)
            if (is_land(h, im - 1, j, k)) { k_land = k; break; }
        if (k_land < 0) continue;                                      // circumpolar row: no eastern wall

        bool prev_land = true;
        int  k_east    = -1;
        for (int s = 0; s < km; s++) {
            const int k = (k_land - s % km + km) % km;                 // march west from land
            if (is_land(h, im - 1, j, k)) {
                Psi[j][k] = 0.0;
                prev_land = true;
                continue;
            }
            if (prev_land) {
                Psi[j][k] = 0.0;                                       // eastern boundary of a basin
            } else {
                Psi[j][k] = Psi[j][k_east] - 0.5 * (Vn[j][k] + Vn[j][k_east]) * dx;
            }
            k_east    = k;
            prev_land = false;
        }
    }

    // ========================================================================
    // Step 5: Transports -> barotropic velocities, assigned over the whole water
    // column. w (east) = U_east/H_ref, v (south) = -V_north/H_ref.
    //   U_east = -dPsi/dy = (1/R) dPsi/d th  (central in colatitude)
    // Latitude taper zeros the equatorial (geostrophically singular) band and the
    // high latitudes. Velocity components are capped at V_MAX.
    // ========================================================================
    // start from zero so land and untouched cells are clean
    #pragma omp parallel for collapse(3)
    for (int i = 0; i < im; i++)
        for (int j = 0; j < jm; j++)
            for (int k = 0; k < km; k++) {
                v.x[i][j][k] = 0.0;
                w.x[i][j][k] = 0.0;
            }

    #pragma omp parallel for
    for (int j = 2; j < jm - 2; j++) {

        const double lat_deg = (the.z[j_eq] - the.z[j]) * pi180;      // + north, - south
        const double alat    = fabs(lat_deg);

        // smooth taper: 0 in |lat|<LO, ramp to 1, then ramp back to 0 beyond HI
        double w_lat = 1.0;
        if (alat < LAT_TAPER_LO)      w_lat = 0.0;
        else if (alat < LAT_TAPER_LO + 2.0)
            w_lat = (alat - LAT_TAPER_LO) / 2.0;
        if (alat > LAT_TAPER_HI)      w_lat = 0.0;
        else if (alat > LAT_TAPER_HI - 5.0)
            w_lat = std::min(w_lat, (LAT_TAPER_HI - alat) / 5.0);
        if (w_lat <= 0.0) continue;

        for (int k = 0; k < km; k++) {
            if (is_land(h, im - 1, j, k)) continue;

            // zonal transport from the meridional streamfunction gradient;
            // only where both meridional neighbours are ocean (interior).
            double U_east = 0.0;
            if (is_water(h, im - 1, j+1, k) && is_water(h, im - 1, j-1, k))
                U_east = (Psi[j+1][k] - Psi[j-1][k]) / (2.0 * dthe * R); // [m^2/s]

            double v_south =  -Vn[j][k] / H_REF * w_lat;               // [m/s]
            double w_east  =   U_east   / H_REF * w_lat;               // [m/s]

            v_south = std::max(-V_MAX, std::min(V_MAX, v_south));
            w_east  = std::max(-V_MAX, std::min(V_MAX, w_east));

            for (int i = 0; i < im; i++) {
                if (is_land(h, i, j, k)) continue;
                v.x[i][j][k] = v_south;                                // barotropic
                w.x[i][j][k] = w_east;
            }
        }
    }

    // ========================================================================
    // Step 6: Polar boundary conditions (extrapolation, j = 0 and j = jm-1)
    // ========================================================================
    #pragma omp parallel for collapse(2)
    for (int k = 0; k < km; k++) {
        for (int i = 0; i < im; i++) {
            v.x[i][0][k]    = c43 * v.x[i][1][k]    - c13 * v.x[i][2][k];
            w.x[i][0][k]    = c43 * w.x[i][1][k]    - c13 * w.x[i][2][k];
            v.x[i][jm-1][k] = c43 * v.x[i][jm-2][k] - c13 * v.x[i][jm-3][k];
            w.x[i][jm-1][k] = c43 * w.x[i][jm-2][k] - c13 * w.x[i][jm-3][k];
        }
    }

    // ========================================================================
    // Step 7: Longitudinal periodic wrap at Greenwich
    // ========================================================================
    #pragma omp parallel for collapse(2)
    for (int i = 0; i < im; i++) {
        for (int j = 0; j < jm; j++) {
            v.x[i][j][0] = v.x[i][j][km-1] = 0.5 * (v.x[i][j][0] + v.x[i][j][km-1]);
            w.x[i][j][0] = w.x[i][j][km-1] = 0.5 * (w.x[i][j][0] + w.x[i][j][km-1]);
        }
    }

    // ========================================================================
    // Step 8: Non-dimensionalise horizontal velocities; zero land and vertical.
    // ========================================================================
    double vmax_diag = 0.0, wmax_diag = 0.0, psi_min = 0.0, psi_max = 0.0;
    #pragma omp parallel for collapse(3)
    for (int k = 0; k < km; k++) {
        for (int j = 0; j < jm; j++) {
            for (int i = 0; i < im; i++) {
                u.x[i][j][k] = 0.0;                                    // diagnostic; caller re-zeros too
                v.x[i][j][k] /= u_0;
                w.x[i][j][k] /= u_0;
                if (is_land(h, i, j, k)) {
                    u.x[i][j][k] = 0.0;
                    v.x[i][j][k] = 0.0;
                    w.x[i][j][k] = 0.0;
                }
            }
        }
    }
    for (int j = 0; j < jm; j++)
        for (int k = 0; k < km; k++) {
            vmax_diag = std::max(vmax_diag, fabs(v.x[im-1][j][k]) * u_0);
            wmax_diag = std::max(wmax_diag, fabs(w.x[im-1][j][k]) * u_0);
            psi_min   = std::min(psi_min, Psi[j][k]);
            psi_max   = std::max(psi_max, Psi[j][k]);
        }

    auto end     = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf("      OGCM: SverdrupGyre  Psi[Sv] min/max = %.1f / %.1f   surface |v|,|w| max = %.3f / %.3f m/s\n",
           psi_min * 1e-6, psi_max * 1e-6, vmax_diag, wmax_diag);
    printf(" Time measured: %.3f seconds for SverdrupGyre\n", elapsed.count() * 1e-9);

    std::cout << "      OGCM: SverdrupGyre ended" << std::endl;
}
/*
            if((j == 45) &&(k == 180)) cout << endl << "Ekman-Layer north" << endl
                << "   j = " << j << "   k = " << k << endl
                << "   sinthe = " << sinthe << "   sqrt(sinthe) = " << sqrt(sinthe) << endl
                << "   v_wind = " << v_wind.y[j][k]
                << "   w_wind = " << w_wind.y[j][k] << endl
                << "   v = " << v.x[im-1][j][k] * u_0_wind
                << "   w = " << w.x[im-1][j][k] * u_0_wind << endl
                << "   Ekman_angle = " << Ekman_angle
                << "   Ekman_angle_deg = " << Ekman_angle * pi180 << endl
                << "   alfa = " << alfa
                << "   alfa_deg = " << alfa * pi180 << endl
                << "   U_10 = " << U_10
                << "   V_0 = " << V_0 << endl
                << "   T_yz = " << T_yz << endl
                << "   f = " << f
                << "   Az = " << Az
                << "   a = " << a << endl
                << "   DE = " << DE
                << "   DE_180 = " << DE_180
                << endl << endl;

            if((j == 135) &&(k == 180)) cout << endl << "Ekman-Layer south" << endl
                << "   j = " << j << "   k = " << k << endl
                << "   sinthe = " << sinthe << "   sqrt(sinthe) = " << sqrt(sinthe) << endl
                << "   v_wind = " << v_wind.y[j][k]
                << "   w_wind = " << w_wind.y[j][k] << endl
                << "   v = " << v.x[im-1][j][k] * u_0_wind
                << "   w = " << w.x[im-1][j][k] * u_0_wind << endl
                << "   Ekman_angle = " << Ekman_angle
                << "   Ekman_angle_deg = " << Ekman_angle * pi180 << endl
                << "   alfa = " << alfa
                << "   alfa_deg = " << alfa * pi180 << endl
                << "   U_10 = " << U_10
                << "   V_0 = " << V_0 << endl
                << "   T_yz = " << T_yz << endl
                << "   f = " << f
                << "   Az = " << Az
                << "   a = " << a << endl
                << "   DE = " << DE
                << "   DE_180 = " << DE_180
                << endl << endl;
*/
/*
                    if((j == 75) &&(k == 180)) cout << "north" << endl
                        << "   i = " << i << "   j = " << j << "   k = " << k  << endl
                        << "   rad = " << radius[i] << endl
                        << "   sinthe = " << sinthe << "   sqrt(sinthe) = " << sqrt(sinthe) << endl
                        << "   a = " << a << "   a_z = " << a_z << "   exp_a_z = " << exp_a_z
                        << "   sin_a_z = " << sin_a_z << "   cos_a_z = " << cos_a_z << endl
                        << "   alfa = " << alfa
                        << "   angle = " << angle << endl
                        << "   alfa_deg = " << alfa * pi180
                        << "   angle_deg = " << angle * pi180 << endl
                        << "   T_yz = " << T_yz
                        << "   f = " << f
                        << "   Az = " << Az
                        << "   a = " << a << endl
                        << "   U_10 = " << U_10
                        << "   V_0 = " << V_0 << endl
                        << "   v_wind = " << v_wind.y[j][k]
                        << "   w_wind = " << w_wind.y[j][k] << endl
                        << "   u = " << u.x[i][j][k]
                        << "   v = " << v.x[i][j][k]
                        << "   w = " << w.x[i][j][k] << endl << endl;
*/
/*
                    if((j == 105) &&(k == 180)) cout << "south" << endl
                        << "   i = " << i << "   j = " << j << "   k = " << k  << endl
                        << "   rad = " << radius[i] << endl
                        << "   sinthe = " << sinthe << "   sqrt(sinthe) = " << sqrt(sinthe) << endl
                        << "   a = " << a << "   a_z = " << a_z << "   exp_a_z = " << exp_a_z
                        << "   sin_a_z = " << sin_a_z << "   cos_a_z = " << cos_a_z << endl
                        << "   alfa = " << alfa
                        << "   angle = " << angle << endl
                        << "   alfa_deg = " << alfa * pi180
                        << "   angle_deg = " << angle * pi180 << endl
                        << "   T_yz = " << T_yz
                        << "   f = " << f
                        << "   Az = " << Az
                        << "   a = " << a << endl
                        << "   U_10 = " << U_10
                        << "   V_0 = " << V_0 << endl
                        << "   v_wind = " << v_wind.y[j][k]
                        << "   w_wind = " << w_wind.y[j][k] << endl
                        << "   v = " << v.x[i][j][k]
                        << "   w = " << w.x[i][j][k] << endl << endl;
*/

// ============================================================================
// Ocean Temperature Initialization
// ============================================================================
void cHydrosphereModel::initTemperature(int Ma) {

    std::cout << "\n\n\n      OGCM: initTemperature" << std::endl;

    auto begin = std::chrono::high_resolution_clock::now();

    // ========================================================================
    // Temperature Variables
    // ========================================================================
    double t_paleo_add      = 0.0;
    double t_pole_add       = 0.0;
    double t_global_mean_exp = 0.0;
    double t_average        = 0.0;

    // ========================================================================
    // Step 1: Fix NASA temperature artifact at 180°E (first time slice only)
    // ========================================================================
    if (is_first_time_slice()) {
        const int k_half = (km - 1) / 2;

        #pragma omp parallel for
        for (int j = 0; j < jm; j++) {
            t.x[im-1][j][k_half] =
                0.5 * (t.x[im-1][j][k_half + 1] + t.x[im-1][j][k_half - 1]);
            temperature_NASA.y[j][k_half] =
                0.5 * (temperature_NASA.y[j][k_half + 1] +
                       temperature_NASA.y[j][k_half - 1]);
        }
    }

    // ========================================================================
    // Step 2: Apply EarthByte reconstruction temperature (non-first slices)
    // ========================================================================
    if (Ma != 0 && use_earthbyte_reconstruction) {
        #pragma omp parallel for collapse(2)
        for (int k = 0; k < km; k++) {
            for (int j = 0; j < jm; j++) {
                t.x[im-1][j][k] = (t.x[im-1][j][k] + t_0) / t_0;        // non-dimensional
                temp_reconst.y[j][k] = t.x[im-1][j][k];
            }
        }
    }

    if (is_first_time_slice() && use_earthbyte_reconstruction && !use_NASA_temperature) {
        #pragma omp parallel for collapse(2)
        for (int k = 0; k < km; k++) {
            for (int j = 0; j < jm; j++) {
                t.x[im-1][j][k] = (temperature_NASA.y[j][k] + t_0) / t_0;
            }
        }
    }

    // ========================================================================
    // Step 3: Extract temperatures from paleo curves
    // ========================================================================
    t_average        = get_temperatures_from_curve(0, m_equat_temperature_curve);
    t_pole_modern    = get_temperatures_from_curve(0, m_pole_temperature_curve);
    t_global_mean_exp = get_temperatures_from_curve(*get_current_time(),
                            m_global_temperature_curve);

    if (is_first_time_slice()) {
        t_global_mean_exp = get_temperatures_from_curve(0, m_global_temperature_curve);
        t_global_mean     = GetMean_2D(jm, km, temperature_NASA);
    }

    // ========================================================================
    // Step 4: Temperature increments between adjacent time steps
    // ========================================================================
    if (!is_first_time_slice()) {
        t_paleo_add =                                                   // equatorial increment
            get_temperatures_from_curve(*get_current_time(),  m_equat_temperature_curve)
          - get_temperatures_from_curve(*get_previous_time(), m_equat_temperature_curve);

        t_pole_add =                                                    // polar increment
            get_temperatures_from_curve(*get_current_time(),  m_pole_temperature_curve)
          - get_temperatures_from_curve(*get_previous_time(), m_pole_temperature_curve);

        t_paleo_add /= t_0;                                             // non-dimensional
        t_pole_add  /= t_0;
    }

    t_paleo_total += t_paleo_add;
    t_pole_total  += t_pole_add;

    // ========================================================================
    // Step 5: Print diagnostics
    // ========================================================================
    std::cout.precision(3);
    std::cout << "\n       Time slice of Paleo-OGCM: ...................... Ma = " << Ma << " million years\n"
              << "\n       Equatorial temperature increase: ................ t equat increase   = "
                  << t_paleo_add * t_0 << " °C"
              << "\n       Polar temperature increase: ..................... t pole increase    = "
                  << t_pole_add * t_0 << " °C"
              << "\n       Equatorial temperature at paleo times: .......... t paleo            = "
                  << ((t_average + t_0) + t_paleo_total * t_0) - t_0 << " °C"
              << "\n       Polar temperature at paleo times: ............... t pole             = "
                  << ((t_pole_modern + t_0) + t_pole_total * t_0) - t_0 << " °C"
              << "\n       Mean temperature at paleo times: ................ t global mean      = "
                  << t_global_mean << " °C"
              << "\n       Expected mean temperature at paleo times: ....... t global mean exp  = "
                  << t_global_mean_exp << " °C"
              << "\n       Equatorial temperature at modern times: ......... t modern equat     = "
                  << t_average << " °C"
              << "\n       Polar temperature at modern times: .............. t modern pole      = "
                  << t_pole_modern << " °C\n\n";

    // ========================================================================
    // Step 6: Latitudinal surface temperature distribution
    // ========================================================================
    const double d_j_half = 0.5 * (jm - 1);

    const double t_equator = (get_temperatures_from_curve(*get_current_time(),
                                  m_equat_temperature_curve) + t_0) / t_0;
    const double t_pole    = (get_temperatures_from_curve(*get_current_time(),
                                  m_pole_temperature_curve)  + t_0) / t_0;
    const double t_eff     = t_pole - t_equator;

    #pragma omp parallel for collapse(2)
    for (int k = 0; k < km; k++) {
        for (int j = 0; j < jm; j++) {
            const double ratio = (double)j / d_j_half;

            if (!use_NASA_temperature && !use_earthbyte_reconstruction) {
                // Parabolic pole-to-pole distribution
                t.x[im-1][j][k] = t_eff * parabola(ratio) + t_pole;
            }

            if (use_NASA_temperature && use_earthbyte_reconstruction) {
                if (*get_current_time() == 0) {
                    t.x[im-1][j][k] = (temperature_NASA.y[j][k] + t_0) / t_0;
                } else {
                    t.x[im-1][j][k] = temp_reconst.y[j][k];
                }
                if (*get_current_time() >= Ma_switch) {
                    t.x[im-1][j][k] = t_eff * parabola(ratio) + t_pole;
                }
            }

            temp_landscape.y[j][k] = t.x[im-1][j][k] * t_0 - t_0;       // [°C]

            if (t.x[im-1][j][k] <= t_pole_salt)
                t.x[im-1][j][k] = t_pole_salt;
        }
    }

    // ========================================================================
    // Step 7: Vertical temperature profile
    // ========================================================================
    // Shallow mode (200 m):
    //   Single linear zone — surface to (surface − 2 °C) at the ocean floor.
    //
    // Deep mode (6000 m) — three-zone piecewise profile with C¹ continuity
    //   at every zone boundary (no kinks):
    //
    //   Zone 1 [  0 – 200 m]  Linear: T_surface → T_surface − 2 °C.
    //                          Slope at 200 m = −(DEPTH_TEMP_DIFF/t_0) / z_s.
    //
    //   Zone 2 [200 – 1000 m] Cubic Hermite: T_surface−2 °C → 4 °C.
    //                          Matches zone 1 slope at 200 m; arrives at 4 °C
    //                          with zero slope at 1000 m (smooth hand-off to zone 3).
    //
    //   Zone 3 [1000 m – floor] Cubic Hermite: 4 °C → 2 °C (Antarctic Bottom Water).
    //                          Zero slope at both ends; at high latitudes the deep
    //                          water is warmer than the surface, which is physically
    //                          correct for thermohaline overturning.

    const int    i_max   = im - 1;
    const double d_i_max = (double)i_max;

    // Zone boundary depths [m]
    const double z_s = 200.0;                                          // shallow / thermocline
    const double z_t = 1000.0;                                         // thermocline / deep water

    // Anchor temperatures [non-dimensional]
    const double t_4C = (4.0 + t_0) / t_0;                            // thermocline base
    const double t_2C = (2.0 + t_0) / t_0;                            // Antarctic Bottom Water

    #pragma omp parallel for collapse(2)
    for (int k = 0; k < km; k++) {
        for (int j = 0; j < jm; j++) {

            const double t_surf = t.x[im-1][j][k];

            if (ocean_depth_mode != "deep") {

                // ── Shallow: single linear zone ───────────────────────────
                const double t_floor = t_surf - DEPTH_TEMP_DIFF / t_0;
                for (int i = 0; i < im; i++) {
                    t.x[i][j][k] = (t_surf - t_floor) * (double)i / d_i_max + t_floor;
                }

            } else {

                // ── Deep: three-zone piecewise Hermite ────────────────────
                // Temperature and slope at the zone 1/2 boundary (200 m)
                const double t_s = t_surf - DEPTH_TEMP_DIFF / t_0;    // [non-dim]
                const double m_s = -(DEPTH_TEMP_DIFF / t_0) / z_s;    // [non-dim / m]

                for (int i = 0; i < im; i++) {
                    const double depth_m = (rad.z[im-1] - rad.z[i]) * L_hyd; // [m]
                    double t_val;

                    if (depth_m <= z_s) {
                        // Zone 1 — linear (0–200 m)
                        t_val = t_surf - (DEPTH_TEMP_DIFF / t_0) * depth_m / z_s;

                    } else if (depth_m <= z_t) {
                        // Zone 2 — cubic Hermite (200–1000 m)
                        // BC: T=t_s, dT/dz=m_s at z_s;  T=t_4C, dT/dz=0 at z_t
                        const double dz = z_t - z_s;
                        const double s  = (depth_m - z_s) / dz;
                        const double s2 = s * s, s3 = s2 * s;
                        t_val = ( 2.0*s3 - 3.0*s2 + 1.0) * t_s
                              + (     s3 - 2.0*s2 + s  ) * dz * m_s
                              + (-2.0*s3 + 3.0*s2      ) * t_4C;
                                                                        // h11 term omitted (m1 = 0)
                    } else {
                        // Zone 3 — cubic Hermite (1000 m → ocean floor)
                        // BC: T=t_4C, dT/dz=0 at z_t;  T=t_2C, dT/dz=0 at L_hyd
                        const double dz = L_hyd - z_t;
                        const double s  = (depth_m - z_t) / dz;
                        const double s2 = s * s, s3 = s2 * s;
                        t_val = ( 2.0*s3 - 3.0*s2 + 1.0) * t_4C
                              + (-2.0*s3 + 3.0*s2      ) * t_2C;
                                                                        // h10, h11 omitted (m0 = m1 = 0)
                    }
                    t.x[i][j][k] = t_val;
                }
            }
        }
    }

    auto end     = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" Time measured: %.3f seconds for initTemperature\n", elapsed.count() * 1e-9);

    std::cout << "      OGCM: initTemperature ended" << std::endl;
}
/*
*
*/
// ============================================================================
// Ocean Salinity Initialization
// ============================================================================
void cHydrosphereModel::initSalinity() {

    std::cout << "\n\n\n      OGCM: initSalinity" << std::endl;
    auto begin = std::chrono::high_resolution_clock::now();

    // ========================================================================
    // Step 1: Paleo salinity correction
    // ========================================================================
    // Empirical salinity–temperature relation (Ocean Circulation, Open University):
    //   S [psu] = (T_global_mean [°C] + 346) / 10
    // t_paleo_add [°C] is the change in global mean temperature between time steps;
    // it is read directly from the curve and is NOT non-dimensionalised here.

    // Paleo time slice. NOTE: initSalinity takes no Ma argument, so the bare
    // member `Ma` is NOT the running slice (RunTimeSlice sets m_current_time, not
    // the member) — it reads 0 at every slice, which silently disabled the paleo
    // offset and the Ma>0 SSS branch below. Use get_current_time() as
    // initTemperature does.
    const int Ma_slice = (int)*get_current_time();

    // Paleo salinity offset from the empirical ocean-mean relation
    //   S_mean [psu] = (T_global_mean [°C] + 346) / 10
    // = shift in that mean between the MODERN (0 Ma) global-mean temperature and
    // this slice's, i.e. c_paleo = (T_slice − T_modern) / 10. Reads the Scotese
    // global curve at 0 Ma and at the current slice — a real, non-zero shift.
    //   The previous formula subtracted t_global_mean = curve(current) from itself
    //   (c_average also used curve(current), mislabelled "modern") and was always
    //   0, so the paleo offset never took effect; it also called get_previous_time()
    //   which throws in a single-Ma run.
    const double t_modern_mean = get_temperatures_from_curve(0.0, m_global_temperature_curve); // [°C] 0 Ma
    const double t_slice_mean  = get_temperatures_from_curve(*get_current_time(),
                                     m_global_temperature_curve);                              // [°C] current slice
    const double t_paleo_add   = (Ma_slice == 0) ? 0.0 : t_slice_mean - t_modern_mean;         // [°C] paleo warming

    const double c_average  = (t_modern_mean + 346.0) / 10.0; // [psu] modern mean
    const double c_paleo    = t_paleo_add / 10.0;             // [psu] paleo offset = ΔT_mean / 10
    const double c_paleo_nd = c_paleo / c_35;                                   // [non-dim]

    // ========================================================================
    // Step 2: Print diagnostics
    // ========================================================================
    std::cout.precision(3);
    std::cout << "\n       Temperature increase at paleo times: ............ t increase         = "
                  << t_paleo_add << " °C"
              << "\n       Salinity increase at paleo times: ............... salinity increase   = "
                  << c_paleo << " psu"
              << "\n       Mean salinity at modern times: ................... salinity modern     = "
                  << c_average << " psu"
              << "\n       Mean salinity at paleo times: .................... salinity paleo      = "
                  << c_average + c_paleo << " psu\n\n";

    // ========================================================================
    // Step 3: Sea-surface salinity
    //   use_NASA_salinity: observed NASA sea-surface salinity climatology.
    //     Ma == 0 -> the full 2-D field (modern geography matches).
    //     Ma  > 0 -> its zonal-mean latitude profile. The E-P-driven latitudinal
    //                band structure (salty subtropics, fresh equator/poles) is
    //                set by the latitude-organised atmospheric circulation and
    //                transfers across paleogeographies; the modern LONGITUDINAL
    //                pattern is tied to today's coastlines and does not.
    //   Otherwise (toggle off, or the file is missing) -> invert the Gill (1982)
    //   density equation for surface salinity (the historical synthetic IC).
    //   All branches add the paleo mean-salinity offset c_paleo_nd.
    // ========================================================================
    const int i_max = im - 1;

    // HYD_SSS_FILL: 1 = fill the NASA SSS file's missing-data cells (default, the repair),
    // 0 = the shipped branch, which copied the -32767 sentinel into the salinity field.
    // Only the Ma==0 (2-D field) branch is affected; the Ma>0 zonal-mean branch has skipped
    // the sentinel since `1cba198` and is unchanged either way.
    // HYD_SSS_FILL (on since 2026-09-08) -- retired 2026-09-30 (KNOB-INV plan C); the switch and its old branch are in git history.

    bool nasa_sss = false;
    if (use_NASA_salinity) {
        struct stat info;
        if (stat(salinity_file.c_str(), &info) == 0) {
            Array_2D sss(jm, km, 0.0);
            read_IC(salinity_file, sss.y, jm, km);                          // [psu]

            // The NASA SSS file uses -32767 as its missing-data sentinel over
            // ice-masked ocean (increasingly poleward of ~60°: ~70% of ocean cells at
            // 60-90°N, 41% south of 60°S, a few per cent in marginal seas elsewhere;
            // 20.5% of the modern ocean surface in total). It is the ONLY one of the
            // five NASA/reconstruction input fields that carries a sentinel at all --
            // measured: SurfaceTemperature, SurfacePrecipitation, v_surface and
            // w_surface have none -- so this guard belongs here and nowhere else.
            //
            // The zonal mean is taken over ocean cells with VALID data: averaging the
            // sentinels in poisons zmean to hugely negative values -> the surface
            // salinity clamped to 0 poleward of ±60° (fresh-cap artefact + wrong polar
            // density/buoyancy). A fully ice-masked latitude gets n=0 -> zmean=0 and is
            // filled from the nearest valid row below. Used by BOTH branches now: the
            // Ma>0 profile IS this mean, and Ma==0 uses it to fill the missing cells.
            std::vector<double> zmean(jm, 0.0);
            for (int j = 0; j < jm; j++) {
                double sum = 0.0; int n = 0;
                for (int k = 0; k < km; k++)
                    if (is_water(h, i_max, j, k) && sss.y[j][k] > 0.0) { sum += sss.y[j][k]; ++n; }
                zmean[j] = (n > 0) ? sum / (double)n : 0.0;
            }
            // fill all-land / all-ice-masked latitude rows from the nearest valid neighbour
            for (int j = 0; j < jm; j++) if (zmean[j] == 0.0)
                for (int d = 1; d < jm; d++) {
                    if (j-d >= 0   && zmean[j-d] > 0.0) { zmean[j] = zmean[j-d]; break; }
                    if (j+d < jm   && zmean[j+d] > 0.0) { zmean[j] = zmean[j+d]; break; }
                }

            if (Ma_slice == 0) {
                // HYD_SSS_FILL=1 (default) fills the sentinel cells from zmean[j];
                // =0 restores the shipped branch, which copied -32767 psu straight in.
                //
                // WHAT THE SHIPPED BRANCH DID, and it is why this is a repair and not a
                // re-tune: the sentinel enters as c_surf = -32767/c_35 = -936 non-dim, and
                // Step 4's linear profile c(i) = c_floor*(1-s) + c_surf*s then crosses zero
                // at s = 0.0011 -- i.e. between i=0 and i=1 -- so EVERY level above the
                // seafloor cell hits the `if (c < 0) c = 0` clamp. A sentinel column is
                // therefore 0 psu from i=1 to the surface. That is the ~12% of fluid cells
                // below 5 psu (median 0.028 psu, spanning every level) that
                // HYD_PHYDRO_SALT's plausibility floor rejects, and the reason its
                // fallback to r_water manufactures the very horizontal density gradient
                // the salt-aware field is being built to provide.
                //
                // The Ma>0 branch was given this guard on 2026-07-18 (`1cba198`); the
                // Ma==0 branch was recorded as the remaining half and never got it, and
                // Ma==0 is what every ocean run in this tree uses.
                long n_fill_w = 0, n_fill_l = 0;
                for (int k = 0; k < km; k++) {
                    for (int j = 0; j < jm; j++) {
                        double s_psu = sss.y[j][k];                              // [psu]
                        if (!(s_psu > 0.0)) {
                            s_psu = zmean[j];
                            if (is_water(h, i_max, j, k)) ++n_fill_w; else ++n_fill_l;
                        }
                        c.x[i_max][j][k] = s_psu / c_35 + c_paleo_nd;
                    }
                }
                long n_water = 0;
                for (int j = 0; j < jm; j++)
                    for (int k = 0; k < km; k++)
                        if (is_water(h, i_max, j, k)) ++n_water;
                printf("       SSS missing-data fill: %ld ocean surface cells filled"
                       " (%.2f %% of %ld), %ld land cells\n",
                       n_fill_w, n_water > 0 ? 1e2 * (double)n_fill_w / (double)n_water : 0.0,
                       n_water, n_fill_l);
            } else {
                #pragma omp parallel for collapse(2)
                for (int k = 0; k < km; k++)
                    for (int j = 0; j < jm; j++)
                        c.x[i_max][j][k] = zmean[j] / c_35 + c_paleo_nd;
            }
            nasa_sss = true;
            std::cout << "       sea-surface salinity IC: NASA "
                      << (Ma_slice == 0 ? "2-D field" : "zonal-mean latitude profile")
                      << " (+ " << c_paleo << " psu paleo offset)\n";
        } else {
            std::cout << "       use_NASA_salinity set but " << salinity_file
                      << " not found — falling back to the Gill density inversion\n";
        }
    }

    if (!nasa_sss) {
        #pragma omp parallel for collapse(2)
        for (int k = 0; k < km; k++) {
            for (int j = 0; j < jm; j++) {
                const double t_Celsius = t.x[i_max][j][k] * t_0 - t_0;      // [°C]
                const double alfa_t_p  = ALPHA_T * (1.0 + ALPHA_T2 * t_Celsius);
                const double gamma_t_p = GAMMA_T * (1.0 - GAMMA_T2 * t_Celsius);
                const double rho       = (iter_n == 1) ? r_0_saltwater
                                                       : r_salt_water.x[i_max][j][k];

                c.x[i_max][j][k] =
                    ((rho - C_P + (alfa_t_p + 35.0 * gamma_t_p) * t_Celsius)
                     / (BETA_P + gamma_t_p * t_Celsius)) / c_35
                    + c_paleo_nd;                                            // apply paleo offset
            }
        }
    }

    // ========================================================================
    // Step 4: Linear salinity profile from surface to ocean floor
    // ========================================================================
    // Deep-ocean salinity is anchored at 34.7 psu (Antarctic Bottom Water /
    // North Atlantic Deep Water average), independent of the local surface value.
    // Where the surface is saltier (tropics), salinity decreases with depth.
    // Where the surface is fresher (poles), it increases — both physically correct.
    // The paleo correction shifts the entire water column uniformly.

    const double c_floor_nd = 34.7 / c_35 + c_paleo_nd;                       // [non-dim] floor anchor

    #pragma omp parallel for collapse(2)
    for (int k = 0; k < km; k++) {
        for (int j = 0; j < jm; j++) {
            const double c_surf = c.x[i_max][j][k];

            for (int i = 0; i < im; i++) {
                const double s = (double)i / (double)i_max;                   // 0 = floor, 1 = surface
                c.x[i][j][k]  = c_floor_nd * (1.0 - s) + c_surf * s;

                if (c.x[i][j][k] >= SAL_MAX_PSU / c_35)  c.x[i][j][k] = SAL_MAX_PSU / c_35;
                if (c.x[i][j][k] < 0.0)                 c.x[i][j][k] = 0.0;
                if (is_land(h, i, j, k))                 c.x[i][j][k] = 0.0;
            }
        }
    }

    auto end     = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" Time measured: %.3f seconds for initSalinity\n", elapsed.count() * 1e-9);

    std::cout << "      OGCM: initSalinity ended" << std::endl;
}
/*
*
*/
// ============================================================================
// Ocean / Land Fraction and CO2 Budget
// ============================================================================
void cHydrosphereModel::LandOceanFraction() {

    std::cout << "\n\n\n      OGCM: LandOceanFraction" << std::endl;

    auto begin = std::chrono::high_resolution_clock::now();

    // ========================================================================
    // Step 1: Count ocean and land grid points at the sea surface
    // ========================================================================
    const int h_point_max = (jm - 1) * (km - 1);
    int       h_land      = 0;

    for (int j = 0; j < jm; j++)
        for (int k = 0; k < km; k++)
            if (is_land(h, 0, j, k))  h_land += h.x[0][j][k];

    const int    h_ocean    = h_point_max - h_land;
    const double ocean_land = (double)h_ocean / (double)h_land;

    // ========================================================================
    // Step 2: Print diagnostics
    // ========================================================================
    std::cout.precision(3);
    std::cout << "\n       Total number of points at constant height: ....... = " << h_point_max
              << "\n       Number of points on the ocean surface: ........... = " << h_ocean
              << "\n       Number of points on the land surface: ............. = " << h_land
              << "\n       Ocean / land ratio: ............................... = " << ocean_land
              << "\n"
              << "\n       Addition of CO2 by ocean surface: ................. = " << co2_ocean
              << "\n       Addition of CO2 by land surface: .................. = " << co2_land
              << "\n       Subtraction of CO2 by vegetation: ................. = " << co2_vegetation
              << "\n       (valid for one single point on the surface)\n\n";

    auto end     = std::chrono::high_resolution_clock::now();
    auto elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(end - begin);
    printf(" Time measured: %.3f seconds for LandOceanFraction\n", elapsed.count() * 1e-9);

    std::cout << "      OGCM: LandOceanFraction ended" << std::endl;
}
/*
*
*/
// HYD_THC_IC (2026-12-12, user: "restore it with v/w only and depth-based levels").
// ThermoHalineConveyorBelt places every current by LEVEL INDEX on the grid it was written for: a
// uniform column with L_hyd/(im-1) = 150 m per level in deep mode ("i=1 compares to a depth of 150 m",
// EUC at i = im-2..im-1 = 0..150 m, ACC "-5000 m deep"). The model grid is sinh-stretched (top layer
// ~83 m, ~1600 m at im/2), so the same indices would put every current at the wrong depth. Instead:
//   1. build a scratch DESIGN grid: same (im, jm, km), level i at depth (im-1-i)*L_hyd/(im-1);
//      land where that depth lies below the seafloor (Bathymetry) or the surface cell is land;
//   2. seed its v/w from the model's current v/w (the wind-driven gyres) interpolated by depth,
//      because IC_v_w_WestEastCoast READS the existing surface currents (sign flips, smoothing);
//   3. run the routines unchanged on the design arrays; u and c are scratch and discarded;
//   4. add the CHANGE (design after - design before), interpolated linearly in depth, to the model's
//      v/w. Where the routines wrote nothing the gyres are untouched; where they assigned a value the
//      result is that value to within the interpolation error of the gyre seed.
// mode 1: all depths. mode 2: only below 200 m (the Ekman layer keeps the wind-driven gyres).
// The radial u is NOT taken: the July runaway came from its O(1 m/s) strips; the initial projection
// derives u from div(v, w).
void cHydrosphereModel::applyThermohalineIC(int mode){
    const double dz_d = L_hyd / static_cast<double>(im - 1);           // design level spacing [m]
    auto z_act = [&](int i){ return (rad.z[im-1] - rad.z[i]) * L_hyd; };  // model level depth [m]
    auto z_des = [&](int i){ return (im - 1 - i) * dz_d; };             // design level depth [m]

    Array hD(im, jm, km, 0.0), uD(im, jm, km, 0.0), vD(im, jm, km, 0.0), wD(im, jm, km, 0.0);
    Array cD(c);                                                         // scratch, discarded

    // 1 + 2: design mask and gyre seed
    #pragma omp parallel for collapse(2) schedule(static)
    for(int j = 0; j < jm; j++)
        for(int k = 0; k < km; k++){
            const bool land_col = is_land(h, im-1, j, k);
            const double floor_m = Bathymetry.y[j][k];                   // positive depth of the seafloor [m]
            for(int i = 0; i < im; i++){
                const double z = z_des(i);
                hD.x[i][j][k] = (land_col || z > floor_m) ? 1.0 : 0.0;
                // model levels bracketing depth z (z_act decreases with i)
                int a = im - 1;
                while(a > 0 && z_act(a) < z) a--;                        // z_act(a) >= z, z_act(a+1) < z
                if(a == im - 1){ vD.x[i][j][k] = v.x[im-1][j][k]; wD.x[i][j][k] = w.x[im-1][j][k]; continue; }
                const double za = z_act(a), zb = z_act(a+1);
                const double f = (za > zb) ? (za - z) / (za - zb) : 0.0;  // 0 at level a, 1 at a+1
                vD.x[i][j][k] = (1.0 - f) * v.x[a][j][k] + f * v.x[a+1][j][k];
                wD.x[i][j][k] = (1.0 - f) * w.x[a][j][k] + f * w.x[a+1][j][k];
            }
        }
    Array vB(vD), wB(wD);

    // HYD_THC_IC_SALT (2026-12-12, user: "option 1 with 0.3 psu"): the routines treat c as a MARKER (c = ca_max = 1
    // along their currents, IC_DeepWater's 0..1 shape factor; a few blocks copy or interpolate what is there). So
    // they run on a field that starts at 0 everywhere; what comes back is clipped to 0..1 and becomes a salinity
    // anomaly S += amplitude * marker [psu], depth-mapped (and smoothed) exactly like the v/w change.
    const double thc_salt = knob::real(knob::HYD_THC_IC_SALT);
    if(thc_salt != 0.0)
        for(int i = 0; i < im; i++) for(int j = 0; j < jm; j++) for(int k = 0; k < km; k++) cD.x[i][j][k] = 0.0;

    // 3: the user's routines, unchanged
    // HYD_THC_IC_DEEP_BOTTOM (2026-12-13, THC-DEEP-PLACE): IC_DeepWater writes design levels i_bottom = 0 .. i_deep =
    // im/4, i.e. 6000-4500 m ABSOLUTE, so wherever the seafloor is shallower than 4500 m (the Mid-Atlantic Ridge box
    // 40-58N 38-26W, 1470-4380 m) it finds only land and the bottom branch never enters the model. With the knob the
    // other routines run as before, then IC_DeepWater runs alone on a copy of the design grid in which every column is
    // shifted DOWN by its own first water level f: shifted level i = design level i + f, so the routine's i_bottom is
    // the local seafloor and its 0..1 profile spans the 1500 m above it. It runs LAST in run() and only ASSIGNS, so
    // seeding the shifted copy with the state after the other routines keeps its overwrite semantics. Columns whose
    // seafloor leaves no room for the whole layer below the skin level (f + i_deep > im-2, i.e. shallower than ~1650 m
    // at im = 41) get no deep water; IC_DeepWater found none there before either.
    // In columns at least 6000 m deep f = 0 and the result is the shipped one.
    const bool deep_bottom = knob::on(knob::HYD_THC_IC_DEEP_BOTTOM);
    {
        ThermoHalineConveyorBelt thc(*this);
        thc.skip_deep_water = deep_bottom;
        thc.run(hD, uD, vD, wD, cD);
        if(deep_bottom){
            const int layer = thc.i_deep - thc.i_bottom;
            std::vector<std::vector<int>> fD(jm, std::vector<int>(km, -1));   // shift, -1 = no deep water
            long n_col = 0, n_shift = 0, n_skip = 0;
            for(int j = 0; j < jm; j++)
                for(int k = 0; k < km; k++){
                    int f = -1;
                    for(int i = 0; i < im; i++) if(hD.x[i][j][k] == 0.0){ f = i; break; }
                    if(f < 0) continue;                                      // land column
                    n_col++;
                    if(f + layer > im - 2){ n_skip++; continue; }            // seafloor shallower than the layer
                    fD[j][k] = f; if(f > 0) n_shift++;
                }
            Array hS(im, jm, km, 1.0), uS(im, jm, km, 0.0), vS(im, jm, km, 0.0), wS(im, jm, km, 0.0), cS(im, jm, km, 0.0);
            for(int j = 0; j < jm; j++)
                for(int k = 0; k < km; k++){
                    const int f = fD[j][k];
                    if(f < 0) continue;
                    for(int i = 0; i + f < im; i++){
                        hS.x[i][j][k] = hD.x[i+f][j][k];
                        uS.x[i][j][k] = uD.x[i+f][j][k]; vS.x[i][j][k] = vD.x[i+f][j][k];
                        wS.x[i][j][k] = wD.x[i+f][j][k]; cS.x[i][j][k] = cD.x[i+f][j][k];
                    }
                }
            Array vS0(vS), wS0(wS);
            thc.IC_DeepWater(hS, uS, vS, wS, cS);
            // HYD_THC_IC_DEEP_RETURN (2026-12-13, user: "give the deep branch a return flow"). IC_DeepWater's
            // branch only flows one way (e.g. south at 40-58N), so each column carries a net transport and the
            // projection removes it (HYD_KE_ATTRIB_BOX: -2 to -3 cm/s of a 2.3 cm/s branch). Return that transport
            // in the same column, opposite and uniform over the water from the top of the deep layer to the surface
            // (to 200 m in mode 2, whose upper 200 m is discarded below; the design skin im-1 never), so the change
            // integrates to zero per column: an overturning, whose vertical branch the projection supplies.
            if(knob::on(knob::HYD_THC_IC_DEEP_RETURN)){
                long n_ret = 0, n_noroom = 0, n_rc = 0; double t2 = 0, r2 = 0;
                for(int j = 0; j < jm; j++)
                    for(int k = 0; k < km; k++){
                        const int f = fD[j][k];
                        if(f < 0) continue;
                        double tv = 0, tw = 0;                                   // design levels are uniform: sum = integral / dz
                        for(int i = 0; i + f < im; i++){
                            if(hS.x[i][j][k] != 0.0) continue;
                            tv += vS.x[i][j][k] - vS0.x[i][j][k];  tw += wS.x[i][j][k] - wS0.x[i][j][k];
                        }
                        if(tv == 0.0 && tw == 0.0) continue;
                        std::vector<int> up;
                        for(int i = layer + 1; i + f < im - 1; i++){
                            if(hS.x[i][j][k] != 0.0) continue;
                            if(mode == 2 && z_des(i + f) <= 200.0) continue;
                            up.push_back(i);
                        }
                        if(up.empty()){ n_noroom++; continue; }
                        const double rv = tv / up.size(), rw = tw / up.size();
                        for(int i : up){ vS.x[i][j][k] -= rv; wS.x[i][j][k] -= rw; }
                        n_ret++; t2 += tv*tv + tw*tw; r2 += (rv*rv + rw*rw) * up.size(); n_rc += up.size();
                    }
                cout << "      OGCM: HYD_THC_IC_DEEP_RETURN  deep-branch transport returned in " << n_ret << " columns (" << n_noroom
                     << " without room above the layer, left open); rms column transport " << (n_ret ? std::sqrt(t2/n_ret) * u_0 * dz_d : 0.0)
                     << " m2/s, rms return speed " << (n_rc ? std::sqrt(r2/n_rc) * u_0 * 100.0 : 0.0) << " cm/s over " << n_rc << " design cells" << endl;
            }
            long n_set = 0;
            for(int j = 0; j < jm; j++)
                for(int k = 0; k < km; k++){
                    const int f = fD[j][k];
                    if(f < 0) continue;
                    for(int i = 0; i + f < im; i++){
                        if(hS.x[i][j][k] != 0.0) continue;
                        if(vD.x[i+f][j][k] != vS.x[i][j][k] || wD.x[i+f][j][k] != wS.x[i][j][k]) n_set++;
                        uD.x[i+f][j][k] = uS.x[i][j][k]; vD.x[i+f][j][k] = vS.x[i][j][k];
                        wD.x[i+f][j][k] = wS.x[i][j][k]; cD.x[i+f][j][k] = cS.x[i][j][k];
                    }
                }
            cout << "      OGCM: HYD_THC_IC_DEEP_BOTTOM  IC_DeepWater relative to the local seafloor (" << layer * dz_d
                 << " m layer): " << n_col << " water columns, " << n_shift << " shifted, " << n_skip
                 << " too shallow (no deep water), " << n_set << " design cells changed" << endl;
        }
    }

    // 3b: the change itself, on the design grid (vD, wD now hold dv, dw)
    for(int i = 0; i < im; i++)
        for(int j = 0; j < jm; j++)
            for(int k = 0; k < km; k++){
                vD.x[i][j][k] -= vB.x[i][j][k];
                wD.x[i][j][k] -= wB.x[i][j][k];
                if(thc_salt != 0.0) cD.x[i][j][k] = std::min(1.0, std::max(0.0, cD.x[i][j][k]));   // marker 0..1
            }

    // 3c: HYD_THC_IC_SMOOTH (2026-12-12, user: "they might be a little peaky"). The routines set currents
    // as index bands with sharp edges. N passes of the land-aware 1-2-1 filter on the CHANGE, all three
    // axes, on the uniform design grid (so the vertical pass is a plain 150 m smoothing); land neighbours
    // are no-flux. Each pass removes the 2-cell mode and widens a step by ~1 cell; the effective Gaussian
    // width is ~sqrt(N/2) cells. Printed before and after: rms, max, and rms(horizontal 2nd diff)/rms.
    auto peaky = [&](const char* tag){
        double s2 = 0, l2 = 0, mx = 0; long n = 0;
        for(int i = 0; i < im; i++)
            for(int j = 1; j < jm-1; j++)
                for(int k = 0; k < km; k++){
                    if(hD.x[i][j][k] != 0.0) continue;
                    const double a2 = vD.x[i][j][k]*vD.x[i][j][k] + wD.x[i][j][k]*wD.x[i][j][k];
                    if(a2 == 0.0) continue;
                    const int kp = (k+1) % km, km1 = (k-1+km) % km;
                    auto lap = [&](Array& f){ return f.x[i][j+1][k] + f.x[i][j-1][k] + f.x[i][j][kp] + f.x[i][j][km1] - 4.0*f.x[i][j][k]; };
                    const double lv = lap(vD), lw = lap(wD);
                    s2 += a2; l2 += lv*lv + lw*lw; mx = std::max(mx, std::sqrt(a2)); n++;
                }
        cout << "      OGCM: HYD_THC_IC change on the design grid, " << tag << ": rms " << (n ? std::sqrt(s2/n)*u_0 : 0.0)
             << " m/s  max " << mx*u_0 << " m/s  grid-scale index rms(lap)/rms " << (s2 > 0 ? std::sqrt(l2/s2) : 0.0)
             << "  (" << n << " cells)" << endl;
    };
    const int thc_smooth = knob::integer(knob::HYD_THC_IC_SMOOTH);
    if(thc_smooth > 0){
        peaky("before smoothing");
        std::vector<std::vector<int>> isurfD(jm, std::vector<int>(km, static_cast<int>(+im)));
        for(int j = 0; j < jm; j++)
            for(int k = 0; k < km; k++)
                for(int i = 0; i < im; i++)
                    if(hD.x[i][j][k] == 0.0){ isurfD[j][k] = i; break; }   // water is i >= first water level
        AtomUtils::damp_wiggles(vD, &isurfD, true, true, true, 1.0, thc_smooth);
        AtomUtils::damp_wiggles(wD, &isurfD, true, true, true, 1.0, thc_smooth);
        if(thc_salt != 0.0) AtomUtils::damp_wiggles(cD, &isurfD, true, true, true, 1.0, thc_smooth);
        peaky((std::to_string(thc_smooth) + " passes").c_str());
    }

    // HYD_THC_IC_SALT: the routines' salinity change is applied like v/w. Copy of c to report what changed.
    Array c_before(thc_salt != 0.0 ? c : Array());

    // 4: add the change, interpolated by depth, to water cells of the model grid
    const double z_ekman = (mode == 2) ? 200.0 : -1.0;
    double sq_up = 0, sq_lo = 0, mx = 0; long n_up = 0, n_lo = 0, n_set = 0;
    #pragma omp parallel for collapse(2) schedule(static) reduction(+:sq_up,sq_lo,n_up,n_lo,n_set) reduction(max:mx)
    for(int j = 0; j < jm; j++)
        for(int k = 0; k < km; k++)
            for(int i = 0; i < im; i++){
                if(is_land(h, i, j, k)) continue;
                const double z = z_act(i);
                if(z <= z_ekman) continue;
                const double s  = z / dz_d;                              // depth in design levels
                const int    d0 = std::min(im - 1, static_cast<int>(std::floor(s)));
                const int    d1 = std::min(im - 1, d0 + 1);
                const double f  = s - d0;
                const int    i0 = im - 1 - d0, i1 = im - 1 - d1;         // design indices
                const double dv = (1.0 - f) * vD.x[i0][j][k] + f * vD.x[i1][j][k];
                const double dw = (1.0 - f) * wD.x[i0][j][k] + f * wD.x[i1][j][k];
                if(thc_salt != 0.0){
                    const double mk = (1.0 - f) * cD.x[i0][j][k] + f * cD.x[i1][j][k];      // marker, 0..1
                    if(mk != 0.0) c.x[i][j][k] += thc_salt * mk / c_35;                       // psu -> c = S/c_35
                }
                if(dv == 0.0 && dw == 0.0) continue;
                v.x[i][j][k] += dv;  w.x[i][j][k] += dw;
                const double a2 = dv*dv + dw*dw;
                if(z <= 200.0){ sq_up += a2; n_up++; } else { sq_lo += a2; n_lo++; }
                n_set++; mx = std::max(mx, std::sqrt(a2));
            }
    cout << "      OGCM: HYD_THC_IC=" << mode << "  ThermoHalineConveyorBelt v/w added on depth-mapped levels"
         << " (design grid " << dz_d << " m/level): " << n_set << " cells changed"
         << ";  rms |dV| upper 200 m " << (n_up ? std::sqrt(sq_up/n_up) * u_0 : 0.0) << " m/s (" << n_up << " cells)"
         << ", below " << (n_lo ? std::sqrt(sq_lo/n_lo) * u_0 : 0.0) << " m/s (" << n_lo << " cells)"
         << ";  max |dV| " << mx * u_0 << " m/s" << endl;
    if(thc_salt != 0.0){
        std::vector<double> sc;  long n_neg = 0, n_fresh = 0, n_hyper = 0; double dsum = 0;
        for(int i = 0; i < im; i++)
            for(int j = 0; j < jm; j++)
                for(int k = 0; k < km; k++){
                    if(is_land(h, i, j, k) || c.x[i][j][k] == c_before.x[i][j][k]) continue;
                    const double psu = c.x[i][j][k] * c_35;
                    sc.push_back(psu); dsum += (c.x[i][j][k] - c_before.x[i][j][k]) * c_35;
                    if(psu < 0.0) n_neg++; else if(psu < 30.0) n_fresh++; else if(psu > 40.0) n_hyper++;
                }
        std::sort(sc.begin(), sc.end());
        auto pc = [&](double q){ return sc.empty() ? 0.0 : sc[static_cast<std::size_t>(q * (sc.size() - 1))]; };
        cout << "      OGCM: HYD_THC_IC_SALT=" << thc_salt << " psu  salinity changed in " << sc.size() << " cells: resulting psu min " << pc(0.0)
             << "  p05 " << pc(0.05) << "  p50 " << pc(0.5) << "  p95 " << pc(0.95) << "  max " << pc(1.0)
             << ";  mean change " << (sc.empty() ? 0.0 : dsum / sc.size()) << " psu;  cells < 0 psu " << n_neg
             << ", 0-30 psu " << n_fresh << ", > 40 psu " << n_hyper << endl;
    }
}
/*
*
*/
// HYD_THC_TW (2026-12-12, user: build the thermal-wind initial state). Called after the initial projection and the
// barotropic seed, so it balances the currents the time loop actually starts from. It inverts the model's OWN chain:
//   rhs_v:  -bcl_the + C cos(theta) w = 0,   bcl_the = eu (p[j+1]-p[j-1]) / (2 dthe)
//   rhs_w:  -bcl_phi - C cos(theta) v = 0,   bcl_phi = eu (p[k+1]-p[k-1]) / (2 dphi) / sin_c(theta)
//   p_hydro[i] = p_hydro[i+1] + rho[i+1] g step_m / 1e5        (ThermoHyd, uniform step_m = L_hyd/(im-1))
//   rho = Gill(T, S, depth (im-1-i) step_km)                     (r_salt_water, HYD_PHYDRO_SALT=1)
// with C = 2 omega L_hyd / u_0, eu = HYD_BAROCLINIC_PGF * 1e5 L_hyd / (rho_0 u_0^2 R_Earth).
// 1. per level, the coordinate pressure gradient that balances the current DIFFERENCE from level im-2 (the top
//    prognostic level; the skin im-1 is re-pinned to the SST and cannot carry a density anomaly), tapered to 0
//    within 5 deg of the equator (sin^2 ramp);
// 2. per level, the least-squares pressure p' for that gradient on the sphere (a gradient field has no curl,
//    the currents in general do): red-black SOR on the weighted normal equations, coasts no-flux, zero mean;
// 3. rho'(i+1) = (p'(i) - p'(i+1)) 1e5 / (g step_m), T' = rho' / (d rho/dT) from the Gill formula at that cell.
// Printed: the fraction of the Coriolis target the model's own central-difference force reaches, and T' by depth.
void cHydrosphereModel::applyThermalWindIC(){
    const double bcl = knob::real(knob::HYD_BAROCLINIC_PGF);
    if(bcl == 0.0){ cout << "      OGCM: HYD_THC_TW needs HYD_BAROCLINIC_PGF != 0 -- skipped" << endl; return; }
    if(!knob::on(knob::HYD_PHYDRO_SALT))
        cout << "      OGCM: HYD_THC_TW WARNING: HYD_PHYDRO_SALT=0, the model integrates r_water (no T in the lateral density); the balance will not act" << endl;
    const double C   = 2.0 * omega * L_hyd / u_0;
    const double eu  = bcl * 1.0e5 * L_hyd / (r_0_water * u_0 * u_0 * r_Earth * 1.0e3);
    const double step_m = L_hyd / static_cast<double>(im - 1), step_km = step_m / 1000.0;
    const int ir = im - 2;                                              // reference level
    auto colat_deg_to_lat = [&](int j){ return 90.0 - the.z[j] * 180.0 / M_PI; };
    auto taper = [&](int j){ const double a = std::min(1.0, std::fabs(colat_deg_to_lat(j)) / 5.0);
                             const double sn = std::sin(0.5 * M_PI * a); return sn * sn; };
    auto sc = [&](int j){ return std::max(std::sin(the.z[j]), hydMetricSinFloor()); };
    auto water = [&](int i, int j, int k){ return !is_land(h, i, j, k); };

    std::vector<double> pp(static_cast<std::size_t>(im) * jm * km, 0.0);
    auto P = [&](int i, int j, int k) -> double& { return pp[(static_cast<std::size_t>(i) * jm + j) * km + k]; };
    double fit_num = 0, fit_den = 0;
    int max_sweeps = 0;

    #pragma omp parallel for schedule(dynamic, 1) reduction(+:fit_num, fit_den) reduction(max:max_sweeps)
    for(int i = 0; i < ir; i++){
        // targets: coordinate gradients Gt = dp/dtheta, Gp = dp/dphi [bar/rad] at cell centres
        std::vector<double> Gt(jm * km, 0.0), Gp(jm * km, 0.0);
        std::vector<char>   wet(jm * km, 0);
        for(int j = 1; j < jm-1; j++)
            for(int k = 0; k < km; k++){
                if(!water(i, j, k) || !water(ir, j, k)) continue;
                wet[j*km + k] = 1;
                const double dw = w.x[i][j][k] - w.x[ir][j][k], dv = v.x[i][j][k] - v.x[ir][j][k];
                const double f  = C * std::cos(the.z[j]) * taper(j);
                Gt[j*km + k] =  f * dw / eu;
                Gp[j*km + k] = -f * dv * sc(j) / eu;
            }
        // red-black SOR on the normal equations of  min sum_faces w_f ((p_nb - p_c)/d - G_f)^2
        std::vector<double> q(jm * km, 0.0);
        const double omega_sor = 1.9;
        double last = 0.0; int sweep = 0;
        for(sweep = 0; sweep < 6000; sweep++){
            double dmax = 0.0, pmax = 1e-30;
            for(int colour = 0; colour < 2; colour++)
                for(int j = 1; j < jm-1; j++)
                    for(int k = 0; k < km; k++){
                        if(((j + k) & 1) != colour || !wet[j*km + k]) continue;
                        double a = 0.0, b = 0.0;
                        const double st = std::sin(the.z[j]);
                        // theta faces (j+1: + side, j-1: - side), weight sin(theta_face)/dthe^2
                        for(int s = -1; s <= 1; s += 2){
                            const int jn = j + s;
                            if(jn < 1 || jn > jm-2 || !wet[jn*km + k]) continue;
                            const double wf = std::sin(0.5 * (the.z[j] + the.z[jn]));
                            const double Gf = 0.5 * (Gt[j*km + k] + Gt[jn*km + k]);
                            a += wf / (dthe * dthe);  b += wf / (dthe * dthe) * q[jn*km + k] - s * wf * Gf / dthe;
                        }
                        // phi faces, periodic, weight 1/(sin(theta) dphi^2)
                        for(int s = -1; s <= 1; s += 2){
                            const int kn = (k + s + km) % km;
                            if(!wet[j*km + kn]) continue;
                            const double wf = 1.0 / std::max(st, 1e-3);
                            const double Gf = 0.5 * (Gp[j*km + k] + Gp[j*km + kn]);
                            a += wf / (dphi * dphi);  b += wf / (dphi * dphi) * q[j*km + kn] - s * wf * Gf / dphi;
                        }
                        if(a <= 0.0) continue;
                        const double nv = (1.0 - omega_sor) * q[j*km + k] + omega_sor * b / a;
                        dmax = std::max(dmax, std::fabs(nv - q[j*km + k]));
                        q[j*km + k] = nv;  pmax = std::max(pmax, std::fabs(nv));
                    }
            last = dmax / pmax;
            if(sweep > 50 && last < 1.0e-9) break;
        }
        max_sweeps = std::max(max_sweeps, sweep);
        // zero mean (cos-lat weighted) over the level's wet cells
        double sm = 0, sw = 0;
        for(int j = 1; j < jm-1; j++) for(int k = 0; k < km; k++)
            if(wet[j*km + k]){ const double cw = std::sin(the.z[j]); sm += cw * q[j*km + k]; sw += cw; }
        const double mean = sw > 0 ? sm / sw : 0.0;
        for(int j = 1; j < jm-1; j++) for(int k = 0; k < km; k++)
            if(wet[j*km + k]) P(i, j, k) = q[j*km + k] - mean;
        // fit with the model's own operator: central differences, land faces substituted by the centre value
        for(int j = 1; j < jm-1; j++)
            for(int k = 1; k < km-1; k++){
                if(!wet[j*km + k]) continue;
                const double pc = P(i, j, k);
                const double pTp = water(i, j+1, k) ? P(i, j+1, k) : pc, pTm = water(i, j-1, k) ? P(i, j-1, k) : pc;
                const double pPp = water(i, j, k+1) ? P(i, j, k+1) : pc, pPm = water(i, j, k-1) ? P(i, j, k-1) : pc;
                const double ft = eu * (pTp - pTm) / (2.0 * dthe), fp = eu * (pPp - pPm) / (2.0 * dphi) / sc(j);
                const double f  = C * std::cos(the.z[j]) * taper(j);
                const double ct = f * (w.x[i][j][k] - w.x[ir][j][k]), cp = -f * (v.x[i][j][k] - v.x[ir][j][k]);
                const double cw = std::sin(the.z[j]);
                fit_num += cw * ((ft - ct) * (ft - ct) + (fp - cp) * (fp - cp));
                fit_den += cw * (ct * ct + cp * cp);
            }
    }

    // 3: density and temperature anomaly, level i+1 from the pressure step between i+1 and i
    const double bands[5] = {0, 200, 1000, 3000, 1e9};
    double s2[4] = {0, 0, 0, 0}, sw2[4] = {0, 0, 0, 0}, tmax = 0; long n_set = 0;
    for(int j = 1; j < jm-1; j++)
        for(int k = 0; k < km; k++)
            for(int i = 0; i < ir; i++){
                const int l = i + 1;                                     // level whose density sets p[i] - p[i+1]
                if(!water(i, j, k) || !water(l, j, k) || !water(ir, j, k)) continue;
                const double drho = (P(i, j, k) - (l < ir ? P(l, j, k) : 0.0)) * 1.0e5 / (g * step_m);
                if(drho == 0.0) continue;
                const double p_km = (im - 1 - l) * step_km;
                const double S  = c.x[l][j][k] * c_35;
                auto gill = [&](double tc){
                    const double C_p = 999.83 + 5.053 * p_km - 0.048 * p_km * p_km;
                    const double beta_p = 0.808 - 0.0085 * p_km;
                    const double alfa = 0.0708 * (1.0 + 0.351 * p_km + 0.068 * (1.0 - 0.0683 * p_km) * tc);
                    const double gam  = 0.003 * (1.0 - 0.059 * p_km - 0.012 * (1.0 - 0.064 * p_km) * tc);
                    return C_p + beta_p * S - alfa * tc - gam * (35.0 - S) * tc; };
                const double tc = t.x[l][j][k] * t_0 - t_0;
                const double drdT = (gill(tc + 0.01) - gill(tc - 0.01)) / 0.02;   // kg/m3 per K, < 0
                if(drdT > -1e-3) continue;                                         // near the density maximum: skip
                const double dT = drho / drdT;                                     // K
                t.x[l][j][k] += dT / t_0;
                tn.x[l][j][k] = t.x[l][j][k];         // RK4 integrates from tn: without this the anomaly is discarded at iteration 1
                n_set++; tmax = std::max(tmax, std::fabs(dT));
                const double z = (im - 1 - l) * step_m;                            // the model's own (uniform) depth here
                for(int b = 0; b < 4; b++) if(z >= bands[b] && z < bands[b+1]){ s2[b] += dT*dT; sw2[b] += 1; }
            }
    cout << "      OGCM: HYD_THC_TW  thermal-wind temperature anomaly in " << n_set << " cells"
         << ";  balance reached by the model's own force: " << (fit_den > 0 ? 100.0 * (1.0 - std::sqrt(fit_num / fit_den)) : 0.0)
         << " % (1 - rms residual / rms Coriolis), SOR sweeps <= " << max_sweeps
         << ";  rms T' 0-200 / 200-1000 / 1000-3000 / >3000 m: ";
    for(int b = 0; b < 4; b++) cout << (sw2[b] > 0 ? std::sqrt(s2[b] / sw2[b]) : 0.0) << (b < 3 ? " / " : " K");
    cout << ";  max |T'| " << tmax << " K" << endl;
}
