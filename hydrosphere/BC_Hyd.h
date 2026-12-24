#pragma once

#include "Knobs.h"
#include "cHydrosphereModel.h"
#include "Utils.h"

#include <iostream>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace AtomUtils;

// ============================================================================
// BC_Hyd — friend class of cHydrosphereModel
//
// Provides all boundary condition logic for the hydrosphere grid:
//   bcRadius()          — deep-ocean (i=0) and sea-surface (i=im-1) BCs
//   bcTheta()           — north/south pole BCs
//   bcPhi()             — Greenwich meridian BCs (periodic wrap)
//   bcSolidGround()     — zero land cells; extrapolate p_dyn and salinity at
//                         land-ocean interfaces
//   boundaryCondition() — damp velocity components adjacent to solid walls
// ============================================================================
class BC_Hyd {
public:
    explicit BC_Hyd(cHydrosphereModel& model)
        : m(model)
    {}

    // ------------------------------------------------------------------
    // bcRadius — radial boundary conditions
    //
    // Extrapolation key:
    //   cubic:      x[a] = x[a+3d] - 3·x[a+2d] + 3·x[a+d]
    //   von Neumann: x[a] = c43·x[a+d] - c13·x[a+2d]
    // ------------------------------------------------------------------
    void bcRadius()
    {
        // Pattern A: cubic at i=0 AND i=im-1
        // NB: salinity c is deliberately NOT here — the cubic c[0]=c[3]-3c[2]+3c[1]
        // overshot at both boundaries (e.g. +126 psu at the 80°N surface, -52 psu at
        // the -6000 m floor), unphysical extremes the [0,45] clamp could not catch
        // because valueLimitationHyd runs BEFORE this BC. Same failure (and same fix)
        // as the bottom temperature cubic. c now gets a zero-gradient bottom below,
        // and its surface is set by the SalinityEvaporation flux BC (not re-extrapolated).
        Array* both_cubic[] = {
            &m.u, &m.v, &m.w,
            &m.BuoyancyForce, &m.CoriolisForce,
            &m.CentrifugalForce, &m.PresGradForce
        };
        constexpr int n_both = sizeof(both_cubic) / sizeof(both_cubic[0]);

        const int iml = m.im - 1;
        static const bool top_zero_grad = knob::on(knob::HYD_TOP_VEL_BC);
        static const bool bot_zero_grad = knob::on(knob::HYD_VW_BOTTOM_ZG);

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < m.jm; j++) {
            for (int k = 0; k < m.km; k++) {

                // t bottom BC: zero-gradient (insulating seafloor). The previous
                // cubic t[0]=t[3]-3t[2]+3t[1] (condition number ~7) overshot at
                // deep water columns with a sharp near-bottom T gradient, leaking
                // an unphysical cold extreme at i=0 (-10 C and growing) that the
                // [-4,40] C clamp (applied before this BC) did not catch. A
                // zero-gradient bottom is also the physically standard no-heat-flux
                // seafloor and cannot overshoot.
                m.t.x[0][j][k] = m.t.x[1][j][k];

                // c bottom BC: zero-gradient (no salt flux through the seafloor),
                // mirror of the temperature treatment above. Replaces the cubic
                // c[0]=c[3]-3c[2]+3c[1] that overshot to negative salinity (-52 psu)
                // at deep columns. The surface salinity (i=im-1) is left untouched
                // here — it is set every heavy block by SalinityEvaporation (the
                // virtual salt-flux BC), which the previous surface cubic clobbered.
                m.c.x[0][j][k] = m.c.x[1][j][k];

                // Pattern A
                for (int f = 0; f < n_both; f++) {
                    double*** xf = both_cubic[f]->x;
                    xf[0][j][k]   = xf[3][j][k]       - 3.0 * xf[2][j][k]       + 3.0 * xf[1][j][k];
                    xf[iml][j][k] = xf[iml-3][j][k]   - 3.0 * xf[iml-2][j][k]   + 3.0 * xf[iml-1][j][k];
                }

                // Radial velocity: no-normal-flow = u VANISHES (Dirichlet u=0) at BOTH the
                // impermeable seafloor (i=0) and the rigid-lid sea surface (i=im-1),
                // overriding the cubic above. The cubic u[end]=u[e-3]-3u[e-2]+3u[e-1]
                // (condition ~7) AMPLIFIES the boundary radial velocity ~2x per level and
                // ran away fast once the face-consistent projection made the vertical
                // dynamics active (seafloor -> 45 m/s @42S/139W ~iter150; sea surface ->
                // 9 m/s @53N/153E ~iter500, NaN ~595).
                //
                // ⚠ This BC was previously ZERO-GRADIENT (u[0]=u[1], u[im-1]=u[im-2]),
                // mislabeled "no-normal-flow." Zero-gradient is NOT no-normal-flow: it sets
                // the boundary velocity EQUAL to the interior (non-zero), which leaves the
                // column's constant-in-depth vertical-velocity mode UNPINNED. That mode has
                // ∂u/∂z≈0, so it adds no divergence and is invisible to the divergence-based
                // projection -> never removed, no restoring -> it drifts up every iter (a
                // slow global radial-velocity runaway: u_rms 1.7->3.2 cm/s over iters
                // 400->1000, the whole ocean-KE ramp; see project_hydro_radial_velocity_
                // runaway). Zero-gradient killed the FAST cubic blow-up but not this SLOW
                // drift. The radial velocity genuinely VANISHES at an impermeable floor and a
                // rigid lid, so Dirichlet u=0 is the physical no-normal-flow BC; it pins the
                // vertical mode and pairs consistently with the projection's Neumann pressure
                // BC. (At the truncated bottom in shallow mode this imposes a rigid bottom at
                // the truncation depth — standard for a truncated model.) v,w keep the cubic
                // (boundary horizontal currents are real; the instability is radial only).
                m.u.x[0][j][k]   = 0.0;
                m.u.x[iml][j][k] = 0.0;
                // HYD_TOP_VEL_BC (2026-12-14, user: probe the deep-mode KE growth): the cubic extrapolation above puts a
                // surface value LARGER than the top layer wherever speed rises toward the surface, and vertical diffusion
                // then pulls the layer up toward it -- a self-feeding loop. 1 = zero gradient at the rigid lid for v, w.
                if (top_zero_grad) { m.v.x[iml][j][k] = m.v.x[iml-1][j][k]; m.w.x[iml][j][k] = m.w.x[iml-1][j][k]; }

                // HYD_VW_BOTTOM_ZG=<0|1>, default 0 = shipped (the cubic above stands).
                // In shallow mode (L_hyd = 200 m, the default) i = 0 is NOT a seafloor, it is
                // the TRUNCATION of the column at 200 m, and the cubic extrapolation above is
                // the only thing setting the horizontal current there. It amplifies the trend
                // of the three levels above it: on the metric-fixed ladder seeds (2026-09-21,
                // iteration 1000) the rms horizontal speed is 1.558 cm/s at i = 1 and 2.047 at
                // i = 0 -- the recorded "+52 % bottom intensification" was read off that
                // extrapolated value. Zero-gradient v[0] = v[1], w[0] = w[1] is the neutral
                // truncation condition: no shear across the cut, no extrapolated trend. The
                // surface (i = im-1) is untouched. u stays Dirichlet 0 either way.
                // Retired 2026-09-30 (measured null in shallow mode), BACK 2026-12-17 (user) for the deep mode: with
                // HYD_PROJ_CELL_CORR=1 a walled-in v[1] is 0, the cubic then gives v[0] ~ -3*v[2], and that runs away
                // in the columns that have water at i = 0 (output_pcc2: 488 cm/s at 51N 160E by iteration 1600).
                if (bot_zero_grad) { m.v.x[0][j][k] = m.v.x[1][j][k]; m.w.x[0][j][k] = m.w.x[1][j][k]; }
            }
        }
    }
/*
* 
*/
    // ------------------------------------------------------------------
    // bcTheta — polar boundary conditions (j = 0, j = jm-1)
    // ------------------------------------------------------------------
    void bcTheta()
    {
        // Pole BC: zero-gradient (copy from first interior cell). At the spherical
        // singularity sin θ → 0, any extrapolation amplifies grid noise:
        //   - (4/3, -1/3) form has amplification factor 4/3
        //   - cubic p[0] = p[3] − 3 p[2] + 3 p[1] has condition number ~7
        // With strong bulk flow these are washed out, but with a weak / spinning-up
        // velocity field the amplified noise dominates and reaches NaN at the pole
        // (atmosphere experience: NaN at 90°N within ~150 iter). Plain copy gives
        // factor 1.0 — same as an axisymmetric-pole assumption to first order.
        // Turbulence scalars (tke, dis, nue, prod, tke_source, dis_source) included
        // so the polar metric singularity does not amplify them either.
        Array* fields_vn[] = {
            &m.t, &m.u, &m.v, &m.w, &m.c,
            &m.BuoyancyForce, &m.CoriolisForce,
            &m.CentrifugalForce, &m.PresGradForce,
            &m.tke, &m.dis, &m.nue, &m.prod, &m.tke_source, &m.dis_source
        };
        constexpr int n_vn = sizeof(fields_vn) / sizeof(fields_vn[0]);

        const int jml = m.jm - 1;
        static const bool pole_water = knob::on(knob::HYD_POLE_WATER_AVG);

        #pragma omp parallel for schedule(static)
        for (int i = 0; i < m.im; i++) {
            std::vector<double> own;                       // t, c of both pole rows before the copy
            if (pole_water) {
                own.resize(4 * static_cast<std::size_t>(m.km));
                for (int k = 0; k < m.km; k++) {
                    own[4*k]   = m.t.x[i][0][k];    own[4*k+1] = m.c.x[i][0][k];
                    own[4*k+2] = m.t.x[i][jml][k];  own[4*k+3] = m.c.x[i][jml][k];
                }
            }
            for (int k = 0; k < m.km; k++) {
                for (int f = 0; f < n_vn; f++) {
                    double*** xf = fields_vn[f]->x;
                    xf[i][0][k]   = xf[i][1][k];
                    xf[i][jml][k] = xf[i][jml-1][k];
                }
            }
            // HYD_POLE_WATER_AVG=1 (2026-12-24, user, OCN-POLE-SALT; DEFAULT, 0 = the plain copy above). The copy does not ask
            // whether the neighbour is water: below ~1.6 km half of the 89N row is rock, which carries salinity 0 and t = 1
            // (0 C), so the pole row's deep water became fresh every iteration and HYD_CONV_ADJ mixed the light water up
            // to the surface layer (10-33 psu in 180 of 360 columns, python/thcchk_tools/polesalt.py). The pole is ONE
            // point, so every pole WATER cell takes the mean t and c of the neighbouring row's WATER cells at its level;
            // no water there: own value kept. k = km-1 repeats k = 0 and is left out of the mean. Other fields: copy kept.
            if (pole_water) {
                for (int s = 0; s < 2; s++) {
                    const int jp = (s == 0) ? 0 : jml, jn = (s == 0) ? 1 : jml - 1;
                    double st = 0.0, sc = 0.0; int n = 0;
                    for (int k = 0; k < m.km-1; k++)
                        if (is_water(m.h, i, jn, k)) { st += m.t.x[i][jn][k]; sc += m.c.x[i][jn][k]; n++; }
                    for (int k = 0; k < m.km; k++) {
                        if (!is_water(m.h, i, jp, k)) continue;
                        m.t.x[i][jp][k] = n > 0 ? st / n : own[4*k + 2*s];
                        m.c.x[i][jp][k] = n > 0 ? sc / n : own[4*k + 2*s + 1];
                    }
                }
            }
        }
    }
/*
* 
*/
    // ------------------------------------------------------------------
    // bcPhi — Greenwich meridian boundary conditions (k = 0, k = km-1)
    // All fields: von Neumann extrapolation + periodic averaging
    // ------------------------------------------------------------------
    void bcPhi()
    {
        Array* fields_avg[] = {
            &m.t, &m.u, &m.v, &m.w, &m.c,
            &m.BuoyancyForce, &m.CoriolisForce,
            &m.CentrifugalForce, &m.PresGradForce
        };
        constexpr int n_avg = sizeof(fields_avg) / sizeof(fields_avg[0]);
        static const bool water_avg = knob::on(knob::HYD_SEAM_WATER_AVG);

        // HYD_SEAM_PERIODIC=<0|1>, DEFAULT 1 SINCE 2026-09-28 (written the same day default 0), at the user's
        // instruction: sp_ship (knob on, second order elsewhere) = the first-order run to 6 digits in max|u| and to
        // 1e-8 rms away from the seam, where the default blew up to 79 m/s and changed the WHOLE ocean ~100 %.
        // HYD_SEAM_PERIODIC=0 restores the two-sided extrapolation. The ocean twin of ATM_SEAM_PERIODIC
        // (BC_Atm.h). The seam k = 0 (== km-1) is the point BETWEEN k = km-2 and k = 1 on a periodic circle, not a
        // wall. With the first-order constants (c43 = 1, c13 = 0, the accidental `int` values until 0571bc1) the
        // line below is exactly 0.5*(x[1] + x[km-2]), the correct periodic interpolation; with the second-order
        // constants (HYD_BC_SECOND_ORDER default 1 since 2026-09-23) it becomes a two-sided EXTRAPOLATION with no
        // damping. MEASURED 2026-09-28 (run_sm0928.sh, shipped metric, restart 1000 -> 1200 from oc_ctl, -O2):
        // HYD_BC_SECOND_ORDER=1 grows max|u| 0.128 -> 0.43 -> 1.67 -> 6.4 -> 23.8 -> 66 -> 79 m/s at 55N 0E
        // (~3.9x per 20 iterations, then saturating); =0 stays at 0.128 m/s. Every shipped-metric ocean restart
        // since 09-27 carried it (osf_*, ohs_sh1, probably bn_sh1). =1 uses the centred average whatever c43/c13
        // are -- the pre-0571bc1 seam exactly, second order kept everywhere else; at first order a no-op by
        // arithmetic.
        // HYD_SEAM_PERIODIC (on since 2026-09-28) -- retired 2026-09-30 (KNOB-INV plan C); the switch and its old branch are in git history.

        #pragma omp parallel for schedule(static)
        for (int i = 0; i < m.im; i++) {
            for (int j = 0; j < m.jm; j++) {
                const double t_own = m.t.x[i][j][0], c_own = m.c.x[i][j][0];
                for (int f = 0; f < n_avg; f++) {
                    double** xij = fields_avg[f]->x[i];
                    double v0   = xij[j][1];
                    double vend = xij[j][m.km-2];
                    xij[j][0] = xij[j][m.km-1] = 0.5 * (v0 + vend);
                }
                // HYD_SEAM_WATER_AVG=1 (2026-12-19, user, default 0 = the plain average above): temperature and salinity of a
                // seam WATER cell come from its water neighbours only. Land carries salinity 0, so beside a coast the
                // plain average halves it (5N: 17.4 psu next to 34.7, density 1030 against 1044), and the density
                // pressure force drives the cell beside it (pcbd1, 3.4 m/s at 600). Land on both sides: own value kept.
                // Velocity is left alone: there the half value beside land is a wall effect, not an error.
                if (water_avg && is_water(m.h, i, j, 0)) {
                    const bool wE = is_water(m.h, i, j, 1), wW = is_water(m.h, i, j, m.km-2);
                    if (!(wE && wW)) {
                        const int ks = wE ? 1 : m.km-2;
                        m.t.x[i][j][0] = m.t.x[i][j][m.km-1] = (wE || wW) ? m.t.x[i][j][ks] : t_own;
                        m.c.x[i][j][0] = m.c.x[i][j][m.km-1] = (wE || wW) ? m.c.x[i][j][ks] : c_own;
                    }
                }
            }
        }
    }
/*
* 
*/
    // ------------------------------------------------------------------ 
    // bcSolidGround — enforce no-flow on land; extrapolate scalars at
    // land-ocean interfaces in all three coordinate directions
    // ------------------------------------------------------------------
    void bcSolidGround()
    {
        using namespace std;
        cout << endl << "      OGCM: BC_SolidGround" << endl;

        // 6-neighbour water averaging.
        //
        // Replaces the previous (4/3)·x_near − (1/3)·x_far one-sided Neumann
        // extrapolation, which amplified any boundary noise by 4/3 and was
        // direction-dependent (only the first matching side was used).  At steep
        // bathymetric features (mid-ocean ridges, continental shelves) that
        // single-direction stencil could overshoot, producing spurious p_dyn
        // anomalies that propagated into the interior pressure field.  This
        // mirrors the atmosphere fix for bcSolidGround Pass 2 (Himalaya peak).
        //
        // For each land ghost cell, look at the 6 face neighbours (i±1, j±1, k±1
        // with k periodic).  Average whichever of those are water cells, with
        // equal weights.  Amplification factor 1.0, direction-independent, and
        // naturally degrades to plain copy when only one neighbour is water.
        // Fully buried cells (no water neighbour) are left at the Step-1 default
        // state and continue to anchor the Poisson Dirichlet for p_dyn.
        //
        // Non-negative fields (tke, dis, nue, c, t in non-dim form) are wrapped
        // in std::max(0.0, ...) defensively — averaging non-negative values can
        // only produce non-negative results, but the clamp protects against any
        // pre-existing negative value in a contributing neighbour.
        auto average_from_water_neighbors = [&](int i, int j, int k) {
            int kp = (k + 1)        % m.km;
            int kn = (k - 1 + m.km) % m.km;
            bool w_ip = (i + 1 < m.im) && is_water(m.h, i+1, j, k);
            bool w_im = (i - 1 >= 0)    && is_water(m.h, i-1, j, k);
            bool w_jp = (j + 1 < m.jm) && is_water(m.h, i, j+1, k);
            bool w_jm = (j - 1 >= 0)    && is_water(m.h, i, j-1, k);
            bool w_kp = is_water(m.h, i, j, kp);
            bool w_km = is_water(m.h, i, j, kn);

            int count = (int)w_ip + (int)w_im + (int)w_jp + (int)w_jm + (int)w_kp + (int)w_km;
            if (count == 0) return;
            const double inv = 1.0 / static_cast<double>(count);

            auto avg = [&](const Array& f) -> double {
                double sum = 0.0;
                if (w_ip) sum += f.x[i+1][j][k];
                if (w_im) sum += f.x[i-1][j][k];
                if (w_jp) sum += f.x[i][j+1][k];
                if (w_jm) sum += f.x[i][j-1][k];
                if (w_kp) sum += f.x[i][j][kp];
                if (w_km) sum += f.x[i][j][kn];
                return sum * inv;
            };

            // Turbulence scalars (tke, dis, nue) are deliberately NOT averaged
            // into land cells: doing so leaked non-zero eddy-viscosity / TKE /
            // dissipation into seamount flanks and continental slopes (lateral
            // land-water interfaces that apply_wall_bc does not re-zero), so the
            // ParaView output showed turbulence inside solid ground. They stay at
            // the Step-1 zero in every land cell.

            // Thermodynamic / dynamic scalars.
            m.t.x[i][j][k]            = avg(m.t);
            m.c.x[i][j][k]            = std::max(0.0, avg(m.c));
            m.p_dyn.x[i][j][k]        = avg(m.p_dyn);
            m.p_hydro.x[i][j][k]      = avg(m.p_hydro);
            m.r_water.x[i][j][k]      = avg(m.r_water);
            m.r_salt_water.x[i][j][k] = avg(m.r_salt_water);

            // Body-force diagnostics — averaged so cross-sections show smooth
            // fields across the seafloor instead of a sharp zero step.
            m.BuoyancyForce.x[i][j][k]    = avg(m.BuoyancyForce);
            m.CoriolisForce.x[i][j][k]    = avg(m.CoriolisForce);
            m.CentrifugalForce.x[i][j][k] = avg(m.CentrifugalForce);
            m.PresGradForce.x[i][j][k]    = avg(m.PresGradForce);
        };

        // ---- Step 1: Zero all land cells --------------------------------
        #pragma omp parallel for collapse(3)
        for (int i = 0; i < m.im; i++) {
            for (int j = 0; j < m.jm; j++) {
                for (int k = 0; k < m.km; k++) {
                    if (is_land(m.h, i, j, k)) {
                        m.u.x[i][j][k]                = 0.0;
                        m.v.x[i][j][k]                = 0.0;
                        m.w.x[i][j][k]                = 0.0;
                        m.un.x[i][j][k]               = 0.0;
                        m.vn.x[i][j][k]               = 0.0;
                        m.wn.x[i][j][k]               = 0.0;
                        m.p_dyn.x[i][j][k]            = 0.0;
                        m.p_hydro.x[i][j][k]          = 0.0;
                        m.r_water.x[i][j][k]          = m.r_0_water;
                        m.r_salt_water.x[i][j][k]     = m.r_0_saltwater;
                        // Reset temperature in solid ground (mirror of the
                        // atmosphere, BC_Atm.h). bcRadius applies an unconditional
                        // cubic at i=0 (t[0]=t[3]-3t[2]+3t[1]) to every column; where
                        // i=0..3 straddle the seafloor that high-condition stencil
                        // overshoots to garbage (observed t≈-400°C at i=0,j=140), and
                        // without this reset a fully-buried bottom cell (no water
                        // neighbour for the Step-2 average) keeps it. 1.0 = 0°C in the
                        // non-dim T/t_0 convention.
                        m.t.x[i][j][k]                = 1.0;
//                        m.c.x[i][j][k]                = 0.0;
                        m.BuoyancyForce.x[i][j][k]    = 0.0;   // was r_0_saltwater*g (~10072): wrong scale + convention, swamped the diagnostic; zero like the sibling forces
                        m.CoriolisForce.x[i][j][k]    = 0.0;
                        m.CentrifugalForce.x[i][j][k] = 0.0;
                        m.PresGradForce.x[i][j][k]    = 0.0;

                        // Turbulence: zero all scalars at solid surfaces.
                        m.tke.x[i][j][k]              = 0.0;
                        m.tken.x[i][j][k]             = 0.0;
                        m.dis.x[i][j][k]              = 0.0;
                        m.disn.x[i][j][k]             = 0.0;
                        m.nue.x[i][j][k]              = 0.0;
                        m.prod.x[i][j][k]             = 0.0;
                        m.tke_source.x[i][j][k]       = 0.0;
                        m.dis_source.x[i][j][k]       = 0.0;
                    }
                }
            }
        }

        // ---- Step 1b (inviscid spin-up only): free-slip override on surface land cells ---
        // Step 1 above zeroed velocity in every land cell. Here we overwrite the velocity
        // of land cells that border water with a reflecting condition: wall-normal component
        // zero, tangential components mirrored from the adjacent water cell. The choice of
        // "normal" follows the first water neighbour found (priority i+1, then j-faces, then
        // k-faces with Greenwich wrap). One face per cell is enough for spin-up.
        if (m.inviscid_phase) {
            #pragma omp parallel for collapse(3)
            for (int i = 0; i < m.im; i++) {
                for (int j = 0; j < m.jm; j++) {
                    for (int k = 0; k < m.km; k++) {
                        if (!is_land(m.h, i, j, k)) continue;

                        bool water_above = (i + 1 <= m.im - 1) && is_water(m.h, i+1, j, k);
                        if (water_above) {
                            m.u.x[i][j][k] = 0.0;
                            m.v.x[i][j][k] = m.v.x[i+1][j][k];
                            m.w.x[i][j][k] = m.w.x[i+1][j][k];
                        } else if (j > 0 && is_water(m.h, i, j-1, k)) {
                            m.u.x[i][j][k] = m.u.x[i][j-1][k];
                            m.v.x[i][j][k] = 0.0;
                            m.w.x[i][j][k] = m.w.x[i][j-1][k];
                        } else if (j < m.jm-1 && is_water(m.h, i, j+1, k)) {
                            m.u.x[i][j][k] = m.u.x[i][j+1][k];
                            m.v.x[i][j][k] = 0.0;
                            m.w.x[i][j][k] = m.w.x[i][j+1][k];
                        } else {
                            int k_prev = (k > 0)        ? k - 1 : m.km - 1;
                            int k_next = (k < m.km - 1) ? k + 1 : 0;
                            if (is_water(m.h, i, j, k_prev)) {
                                m.u.x[i][j][k] = m.u.x[i][j][k_prev];
                                m.v.x[i][j][k] = m.v.x[i][j][k_prev];
                                m.w.x[i][j][k] = 0.0;
                            } else if (is_water(m.h, i, j, k_next)) {
                                m.u.x[i][j][k] = m.u.x[i][j][k_next];
                                m.v.x[i][j][k] = m.v.x[i][j][k_next];
                                m.w.x[i][j][k] = 0.0;
                            }
                            // else: fully buried — leave at the zero set by Step 1.
                        }
                        m.un.x[i][j][k] = m.u.x[i][j][k];
                        m.vn.x[i][j][k] = m.v.x[i][j][k];
                        m.wn.x[i][j][k] = m.w.x[i][j][k];
                    }
                }
            }
        }

        // ---- Step 2: 6-neighbour water averaging at every land ghost cell ---
        // Replaces direction-biased (4/3, -1/3) Neumann extrapolation.  Buried
        // interior cells (no water neighbour) are left at the Step-1 zero/default
        // state and continue to serve as the Poisson Dirichlet anchor for p_dyn.
        #pragma omp parallel for schedule(static)
        for (int i = 1; i < m.im-1; i++) {
            for (int j = 0; j < m.jm; j++) {
                for (int k = 0; k < m.km; k++) {
                    if (is_land(m.h, i, j, k)) {
                        average_from_water_neighbors(i, j, k);
                    }
                }
            }
        }

        // ---- Step 3: defensive bit-level sanitization of turbulence fields ---
        // Under -ffast-math, std::max / std::clamp are unreliable on NaN inputs
        // (the compiler assumes operands are finite).  A NaN intermediate in
        // `prod` (computed in TurbulenceHyd / RHS_Hyd_Turb near the polar metric
        // singularity or a steep bathymetric corner) could leak through max(0,...)
        // and contaminate the next RK4 cycle.  Use the same bit-level non-finite
        // check as Paraview_Hyd::safe_val to reset non-finite values to physically
        // sane defaults, then clip to physical ceilings.  Last operation here so
        // all fields are bounded by the time the next solver step reads them.
        const double tke_max_phys = 1000.0;
        const double tke_max_nd   = tke_max_phys / (m.u_0 * m.u_0);
        const double nue_max      = 1000.0 / (m.u_0 * m.L_hyd);
        const double prod_max     = 1.0e4;            // [m²/s³] — generous
        const double dis_max      = 1.0e6;            // [m²/s³] — generous for ω*

        auto safe_clamp = [](double v, double lo, double hi) -> double {
            std::uint64_t bits;
            std::memcpy(&bits, &v, sizeof(bits));
            if ((bits & 0x7FF0000000000000ULL) == 0x7FF0000000000000ULL) return lo;
            return (v < lo) ? lo : (v > hi) ? hi : v;
        };

        #pragma omp parallel for schedule(static)
        for (int i = 0; i < m.im; i++) {
            for (int j = 0; j < m.jm; j++) {
                for (int k = 0; k < m.km; k++) {
                    m.tke.x[i][j][k]        = safe_clamp(m.tke.x[i][j][k],        0.0,        tke_max_nd);
                    m.tken.x[i][j][k]       = safe_clamp(m.tken.x[i][j][k],       0.0,        tke_max_nd);
                    m.dis.x[i][j][k]        = safe_clamp(m.dis.x[i][j][k],        1.0e-10,    dis_max);
                    m.disn.x[i][j][k]       = safe_clamp(m.disn.x[i][j][k],       1.0e-10,    dis_max);
                    m.nue.x[i][j][k]        = safe_clamp(m.nue.x[i][j][k],        0.0,        nue_max);
                    m.prod.x[i][j][k]       = safe_clamp(m.prod.x[i][j][k],       0.0,        prod_max);
                    m.tke_source.x[i][j][k] = safe_clamp(m.tke_source.x[i][j][k], -prod_max,  prod_max);
                    m.dis_source.x[i][j][k] = safe_clamp(m.dis_source.x[i][j][k], -prod_max,  prod_max);
                }
            }
        }

        cout << "      OGCM: BC_SolidGround ended" << endl;
    }
/*
* 
*/
    // ------------------------------------------------------------------
    // boundaryCondition — damp velocity components adjacent to solid walls
    // ------------------------------------------------------------------
    void boundaryCondition()
    {
        using namespace std;
        cout << endl << "      OGCM: BoundaryCondition" << endl;

        constexpr double coeff   = 0.1;
        constexpr double coeff_5 = 5.0 * coeff;

        // Each block scatters into ONE axis only: the u-block writes [i±][j][k], the
        // w-block writes [i][j][k±].  A single collapse(3) loop over all three axes
        // therefore lets several source cells hit the same target, and `omp atomic`
        // makes each read-modify-write indivisible WITHOUT ordering them — so the
        // product a cell accumulates was applied in a thread-scheduling-dependent
        // order.  The maths is order-independent (the decisions read only the constant
        // land mask h, and every write is a plain multiply), but the FP ROUNDING is
        // not, so the model was not bit-reproducible run-to-run (measured: up to
        // 4.7e-4 K drift over 60 iters on 24 threads, which exceeded the signals we
        // were trying to A/B).
        //
        // Fix: split per axis and parallelise over the two axes each block does NOT
        // write across, so every target cell is owned by exactly one thread and its
        // sources are visited in ascending order.  No atomics, and the result now
        // matches the serial one bit-for-bit.  The blocks are independent (they touch
        // u and w respectively, and only read h), so splitting the fused loop is
        // semantics-preserving.

        // i-direction: damp u near vertical land walls.
        // Targets share (j,k) with their source, so own a whole column per thread.
        #pragma omp parallel for collapse(2) schedule(static)
        for (int j = 1; j < m.jm-1; j++) {
            for (int k = 1; k < m.km-1; k++) {
                for (int i = 1; i < m.im-2; i++) {
                    if (is_land(m.h, i, j, k) && is_water(m.h, i+1, j, k)) {
                        m.u.x[i+1][j][k] *= coeff;
                        m.u.x[i+2][j][k] *= coeff_5;
                    }
                }
            }
        }

        // k-direction: damp w near zonal land walls.
        // Targets share (i,j) with their source, so own a whole zonal line per thread.
        // Need k-2 >= 0 and k+2 <= m.km-1 for the two-cell reach.
        #pragma omp parallel for collapse(2) schedule(static)
        for (int i = 1; i < m.im-1; i++) {
            for (int j = 1; j < m.jm-1; j++) {
                for (int k = 2; k < m.km-2; k++) {
                    if (is_land(m.h, i, j, k) && is_water(m.h, i, j, k+1) && is_water(m.h, i, j, k+2)) {
                        m.w.x[i][j][k+1] *= coeff;
                        m.w.x[i][j][k+2] *= coeff_5;
                    }
                    if (is_land(m.h, i, j, k) && is_water(m.h, i, j, k-1) && is_water(m.h, i, j, k-2)) {
                        m.w.x[i][j][k-1] *= coeff;
                        m.w.x[i][j][k-2] *= coeff_5;
                    }
                }
            }
        }

        // NOTE: a j-direction v-damping block used to sit between these two, guarded by
        // `if (j == 0 && ...)` inside a loop starting at j = 1 — it could never execute,
        // so it is removed here rather than left as dead weight (removing it is exactly
        // behaviour-preserving).  Restoring it is a PHYSICS change, not a cleanup: v has
        // never been wall-damped while u and w always have.  See the separate change that
        // reinstates it with the correct `j >= 2 && j < m.jm-2` bound.
        cout << "      OGCM: BoundaryCondition ended" << endl;
    }

private:
    cHydrosphereModel& m;
};
