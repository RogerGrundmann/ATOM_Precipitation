/*
 * Ocean General Circulation Modell(OGCM) applied to laminar flow
 * program for the computation of geo-atmospherical circulating flows in a spherical shell
 * finite difference scheme for the solution of the 3D Navier-Stokes equations
 * with 1 additional transport equations to describe the salinity
 * 4th order Runge-Kutta scheme to solve 2nd order differential equations inside an inner iterational loop
 * Poisson equation for the pressure solution in an outer iterational loop
 * temperature distribution given as a parabolic distribution from pole to pole, zonaly constant
 * code developed by Roger Grundmann, Zum Marktsteig 1, D-01728 Bannewitz(roger.grundmann@web.de)
*/

#include "Knobs.h"
#include <string>
void rollRestart(const std::string& out, const char* model, int Ma, int iter, int explicit_iter);  // cAtmosphereModel.cpp
#include <cstdlib>
#include <string>

#include "cHydrosphereModel.h"
#include "BC_Hyd.h"
#include "PressureSolverHyd.h"
#include "ThermoHyd.h"
#include "UtilsHyd.h"
#include "HydTAttrib.h"
#include "HydConvAdjust.h"
#include "HydHorizViscosity.h"
#include "HydKEJet.h"
#include "TurbulenceHyd.h"

using namespace std;
using namespace tinyxml2;
using namespace AtomUtils;

// HYD_THC_BT (2026-12-12): column means (unweighted over water cells, the barotropic split's own definition) taken
// before and after applyThermohalineIC, file-scope so that sizeof(cHydrosphereModel) does not move.
namespace {
    // HYD_BATHY_FILTER_FIX (2026-12-13, default 0 = shipped). init_bathymetry marks levels i_floor..i_top as land
    // INCLUSIVE and stores i_bathymetry = i_top, the topmost LAND cell (the convention TurbulenceHyd.h:12 states and
    // the turbulence code follows). AtomUtils::damp_wiggles and polar_zonal_filter read their index as the FIRST
    // FLUID cell (the atmosphere's i_topography convention), so in the ocean they filtered the rock cell under every
    // column as water: salinity smoothed once at setup against rock at 0 psu (seafloor cell 34.7 -> ~27 psu), t every
    // iteration against rock at t = 1.0 (0 C), velocities against rock at 0. With the switch these filters get the
    // true first water level from h (land columns: im-1, as i_bathymetry has there). Recomputed per time slice.
    std::vector<std::vector<int>> hyd_first_water;
    void refresh_first_water(const cHydrosphereModel& m){
        hyd_first_water.assign(m.jm, std::vector<int>(m.km, m.im - 1));
        for(int j = 0; j < m.jm; j++)
            for(int k = 0; k < m.km; k++)
                for(int i = 0; i < m.im; i++)
                    if(is_water(m.h, i, j, k)){ hyd_first_water[j][k] = i; break; }
    }
    const std::vector<std::vector<int>>* filt_floor(const cHydrosphereModel& m){
        static const bool fix = knob::on(knob::HYD_BATHY_FILTER_FIX);
        return fix ? &hyd_first_water : &m.i_bathymetry;
    }
    std::vector<double> thcbt_v0, thcbt_w0;   // before the conveyor
    std::vector<char>   thcbt_mask;           // columns the conveyor changed
    void thcbt_colmeans(const cHydrosphereModel& m, std::vector<double>& mv, std::vector<double>& mw){
        mv.assign(m.jm * m.km, 0.0); mw.assign(m.jm * m.km, 0.0);
        if(HydBclMean::pocketN() > 0){                          // HYD_BT_SPLIT_POCKET: the split's own mean, open levels only
            HydBclMean::buildPocket(m);
            const bool wt = knob::on(knob::HYD_BT_SPLIT_WEIGHTED);
            #pragma omp parallel for schedule(static)
            for(int j = 0; j < m.jm; j++)
                for(int k = 0; k < m.km; k++){
                    bool hv, hw;
                    HydBclMean::openMeans(m, wt, j, k, mv[j*m.km + k], mw[j*m.km + k], hv, hw);
                }
            return;
        }
        #pragma omp parallel for schedule(static)
        for(int j = 0; j < m.jm; j++)
            for(int k = 0; k < m.km; k++){
                int c = 0; double sv = 0, sw = 0;
                if(!knob::on(knob::HYD_BT_SPLIT_WEIGHTED)){
                    for(int i = 0; i < m.im; i++)
                        if(is_water(m.h, i, j, k)){ sv += m.v.x[i][j][k]; sw += m.w.x[i][j][k]; ++c; }
                    if(c){ mv[j*m.km + k] = sv / c; mw[j*m.km + k] = sw / c; }
                } else {                                        // the split's own mean (2026-12-14)
                    double sz = 0;
                    for(int i = 0; i < m.im; i++)
                        if(is_water(m.h, i, j, k)){
                            const double dz = 0.5 * (m.rad.z[std::min(m.im-1, i+1)] - m.rad.z[std::max(0, i-1)]);
                            sv += dz * m.v.x[i][j][k]; sw += dz * m.w.x[i][j][k]; sz += dz; ++c; }
                    if(c){ mv[j*m.km + k] = sv / sz; mw[j*m.km + k] = sw / sz; }
                }
            }
    }
}

extern std::vector<std::vector<double> > m_node_weights;

cHydrosphereModel* cHydrosphereModel::m_model = NULL;

const double cHydrosphereModel::pi180 = 180.0/M_PI;                     // pi180 = 57.3

const double cHydrosphereModel::the_degree = 1.0;                       // compares to 1° step size laterally
const double cHydrosphereModel::phi_degree = 1.0;                       // compares to 1° step size longitudinally

const double cHydrosphereModel::dr = 0.025;                             // 0.025 x 40 = 1.0 compares to 200m : 40 = 5m for 1 radial step

const double cHydrosphereModel::dthe = the_degree/pi180;                // dthe = the_degree/pi180 = 1.0/57.3 = 0.01745, 180 * .01745 = 3.141
const double cHydrosphereModel::dphi = phi_degree/pi180;                // dphi = phi_degree/pi180 = 1.0/57.3 = 0.01745, 360 * .01745 = 6.282
    
const double cHydrosphereModel::the0 = 0.0;                             // North Pole
const double cHydrosphereModel::phi0 = 0.0;                             // zero meridian in Greenwich

//earth's radius is r_earth = 6731 km, here it is assumed to be infinity, circumference of the earth 40074 km 
const double cHydrosphereModel::r0 = 1.0;                               // non-dimensional
const double cHydrosphereModel::dr_stretch = 2.0;                       // sinh stretching for radial grid: cosh(2)≈3.76 step ratio surface/bottom
//const double cHydrosphereModel::r_Earth = 6731.001;                      // in km

//const double cHydrosphereModel::residuum_ref_hyd = 1.0e-4;            // criterium to finish global iterations

cHydrosphereModel::cHydrosphereModel():
    i_bathymetry(std::vector<std::vector<int> >(jm, std::vector<int>(km, 0))),

    has_printed_welcome_msg(false){

    // If Ctrl-C is pressed, quit
    signal(SIGINT, exit);

    // set default configuration
    SetDefaultConfig();

    m_model = this;

    //  Coordinate system in form of a spherical shell
    //  rad for r-direction bottom to the surface of the earth, the for lateral and phi for longitudinal direction
    rad.initArray_1D(im, 0);
    the.initArray_1D(jm, 0);
    phi.initArray_1D(km, 0);
}

cHydrosphereModel::~cHydrosphereModel(){
    m_model = NULL;
    logger().close();
}

#include "cHydrosphereDefaults.cpp.inc"

void cHydrosphereModel::LoadConfig(const char *filename){
    XMLDocument doc;
    XMLError err = doc.LoadFile(filename);
    try{
        if(err){
            doc.PrintError();
            throw std::invalid_argument(std::string("unable to load config file:  ") 
                + filename);
        }
        XMLElement *atom = doc.FirstChildElement("atom"), *elem_common = NULL, 
            *elem_hydrosphere = NULL;
        if(!atom){
            throw std::invalid_argument(std::string
                ("Failed to find the 'atom' element in config file: ") 
                + filename);
        }else{
            elem_common = atom->FirstChildElement("common");
            if(!elem_common){
                throw std::invalid_argument(std::string
                    ("Failed to find the 'common' element in 'atom' element in config file: ") 
                    + filename);
            }
            elem_hydrosphere = atom->FirstChildElement("hydrosphere");
            if(!elem_hydrosphere){
                throw std::invalid_argument(std::string(
                    "Failed to find the 'hydrosphere' element in 'atom' element in config file: ") 
                    + filename);
            }
        }
        #include "HydrosphereLoadConfig.cpp.inc"
        // <knobs>: environment knobs set from the config file (lib/Knobs.h, plan D). The environment still overrides.
        if (XMLElement* kn = atom->FirstChildElement("knobs")) {
            std::vector<std::pair<std::string, std::string>> kv;
            for (XMLElement* e = kn->FirstChildElement(); e; e = e->NextSiblingElement())
                kv.emplace_back(e->Name(), e->GetText() ? e->GetText() : "");
            knob::load_config(kv, filename);
        }
    }catch(const std::exception &exc){
        std::cerr << exc.what() << std::endl;
        abort();
    }
}
/*
*
*/
// Build the per-i non-uniform 3-point radial finite-difference coefficients from
// the actual (stretched) rad.z spacing. On a uniform grid these reduce exactly to
// the textbook (f[i+1]-f[i-1])/(2dr) and (f[i+1]-2f[i]+f[i-1])/dr2 stencils; on the
// stretched hydro grid they give the correct derivative w.r.t. the rad coordinate,
// which the constant-dr stencils did not. exp_rm and all metric factors are left
// untouched — they multiply d/drad and are unaffected by how d/drad is discretised.
void cHydrosphereModel::setupRadialStencilCoeffs(){
    rc1m.assign(im, 0.0); rc10.assign(im, 0.0); rc1p.assign(im, 0.0);
    rc2m.assign(im, 0.0); rc20.assign(im, 0.0); rc2p.assign(im, 0.0);
    rf10.assign(im, 0.0); rf11.assign(im, 0.0); rf12.assign(im, 0.0);
    rf20.assign(im, 0.0); rf21.assign(im, 0.0); rf22.assign(im, 0.0);

    // Central stencil (points i-1, i, i+1)
    for(int i = 1; i < im-1; i++){
        const double hm = rad.z[i]   - rad.z[i-1];     // spacing below
        const double hp = rad.z[i+1] - rad.z[i];       // spacing above
        const double hs = hm + hp;
        rc1m[i] = -hp / (hm * hs);
        rc10[i] =  (hp - hm) / (hm * hp);
        rc1p[i] =  hm / (hp * hs);
        rc2m[i] =  2.0 / (hm * hs);
        rc20[i] = -2.0 / (hm * hp);
        rc2p[i] =  2.0 / (hp * hs);
    }

    // Forward stencil (points i, i+1, i+2)
    for(int i = 0; i < im-2; i++){
        const double h1 = rad.z[i+1] - rad.z[i];
        const double h2 = rad.z[i+2] - rad.z[i+1];
        const double hs = h1 + h2;
        rf10[i] = -(2.0 * h1 + h2) / (h1 * hs);
        rf11[i] =  hs / (h1 * h2);
        rf12[i] = -h1 / (h2 * hs);
        rf20[i] =  2.0 / (h1 * hs);
        rf21[i] = -2.0 / (h1 * h2);
        rf22[i] =  2.0 / (h2 * hs);
    }
}
/*
*
*/
void cHydrosphereModel::RunTimeSlice(int Ma){

    #ifdef _OPENMP
        printf("\n\n   number of processors: %d\n\n", omp_get_num_procs());

    #pragma omp parallel
        {
            printf("   thread %d of %d in \"Desktop-Dell-XPS 8960\"\n", 
                omp_get_thread_num(), omp_get_num_threads());
        }
    #else
        printf("   OpenMP is not supported\n");
    #endif
        printf("   ended\n\n");

    int start = AtomUtils::RunStart(hy);

    m_current_time = m_time_list.insert(int(Ma)).first;

    use_presets(use_earthbyte_reconstruction,
        use_NASA_temperature, use_NASA_velocity);

    // Apply depth mode.  "shallow" targets Ekman/near-surface flows (200 m, 5 m/step).
    // "deep" targets the thermohaline conveyor belt (6000 m, 150 m/step).
    // An empty or unrecognised mode leaves L_hyd at the value loaded from config.
    if (ocean_depth_mode == "shallow") {
        L_hyd = 200.0;
    } else if (ocean_depth_mode == "deep") {
        L_hyd = 6000.0;
    } else if (!ocean_depth_mode.empty()) {
        std::cerr << "WARNING: unknown ocean_depth_mode \"" << ocean_depth_mode
                  << "\" — using L_hyd = " << L_hyd << " m from config.\n";
    }

    // HYD_A_H_BIHARM_DT_SCALE (default 1, OCN-DEEP-BIHARM): B is the shallow-grid value (L_hyd = 200 m, where
    // om_b1e19 measured it); 200/L_hyd keeps its 2dx e-folding in ITERATIONS the same in every depth mode.
    // Exactly 1.0 in shallow mode. See HydHorizViscosity.h.
    HydHorizVisc::biharm_dt_scale = knob::on(knob::HYD_A_H_BIHARM_DT_SCALE) ? 200.0 / L_hyd : 1.0;

    UtilsHyd(*this).resetArrays();

    dt = dt_visc;                                                       //  no dimension; toggled to dt_inviscid during spin-up

    iter_n = 0;
    total_iter_count = 0;                                               // reset per time slice so the inviscid spin-up fires at the start of every Ma slice

    rad.StretchedCoordinates(im, r0, dr, dr_stretch);
    initMetricRadius();                      // HYD_METRIC_RADIUS; must follow the coordinates
    the.Coordinates(jm, the0, dthe);
    phi.Coordinates(km, phi0, dphi);

    setupRadialStencilCoeffs();   // non-uniform radial FD coefficients for the stretched rad grid

    read_Hydrosphere_Surface_Data(Ma);

    initTemperature(Ma);

    // Snapshot the prescribed surface SST as a sustained surface heat-flux forcing.
    // The atmosphere only INITIALISES the ocean surface temperature; rhs_t has no
    // surface heat-flux source term and bcRadius never re-pins the surface (it sets
    // only the insulating bottom t[0]=t[1]), so the ocean thermal state is unforced
    // and drifts — a hot grid-mode runaway without t-smoothing, or a cold collapse
    // with it (the warm surface bleeds into the vast cold deep ocean, nothing
    // re-warms it). Re-pinning t.x[im-1] to this fixed field every iteration in
    // run_3D_loop is a standard ocean-spin-up surface data BC; it is the thermal
    // analogue of the surface wind-stress forcing. Captured here, before the IC
    // damp_wiggles, so it holds the raw prescribed SST.
    for (int j = 0; j < jm; j++)
        for (int k = 0; k < km; k++)
            t_surf_fix.y[j][k] = t.x[im-1][j][k];

    refresh_first_water(*this);                                         // HYD_BATHY_FILTER_FIX (h is final here)
    AtomUtils::damp_wiggles(t, filt_floor(*this), true, true, true);

    initSalinity();

    // Fixed surface-salinity baseline for the E-P virtual salt flux, captured
    // ONCE from the prescribed IC (NASA SSS / paleo profile). SalinityEvaporation
    // applies the (bounded ±1 psu) evaporation offset ON TOP OF this fixed field
    // every iteration — it must NOT re-read the running surface salinity, or the
    // flux accumulates unboundedly (E>P pins to the 45-psu clamp, P>E to 0). This
    // is the salinity analogue of the t_surf_fix surface-temperature forcing above.
    for (int j = 0; j < jm; j++)
        for (int k = 0; k < km; k++)
            c_fix.y[j][k] = c.x[im-1][j][k];

    // ==================================================================================
    // HYD_T_FREEZE_SFC -- give the PRESCRIBED SURFACE FORCING a salinity-dependent
    // freezing floor, in place of the constant t_pole_salt. Default 0 = shipped and
    // bit-identical.
    //
    // THE SURFACE ALREADY HAS A FREEZING FLOOR AND IT IS A CONSTANT. InitValues_Hyd's
    // initTemperature clamps the prescribed SST at t_pole_salt = 0.993 nd = -1.912 C,
    // which is T_f for about 34.8 psu, and t_surf_fix then re-pins the surface row to
    // that field every iteration -- AFTER valueLimitationHyd has run. So the interior
    // floor (HYD_T_FREEZE) cannot reach the surface at all: measured 2026-09-05 over
    // iterations 300-500, mean dT at i = im-1 is +0.00000 C with 101 cells changed,
    // against +0.274 C at the seafloor, and 2 859 of the 2 961 cells sitting at exactly
    // -1.912 C are the surface pin.
    //
    // AND A CONSTANT FLOOR IS WRONG WHEREVER THE WATER IS NOT 34.8 psu. Fresher water
    // freezes WARMER: at 31.6 psu T_f is -1.731 C, so the pin holds such a cell 0.18 C
    // BELOW its own freezing point and manufactures supercooled surface water. That is
    // where the residual supercooling of the HYD_T_FREEZE arm lives -- 2 731 of its
    // 15 282 remaining supercooled cells are AT the surface. This raises the pin to
    // max(t_surf_fix, T_f(S)), so it can only ever warm, never cool.
    //
    // Applied to the PRESCRIBED fields and once, here rather than in the loop, because
    // t_surf_fix is a fixed forcing snapshot by design: it is floored against c_fix, the
    // prescribed surface salinity captured on the line above, not against the running
    // c.x[im-1] that SalinityEvaporation moves. (The floor is idempotent, so re-reading
    // the running field would not accumulate the way c_fix's offset would -- it would
    // simply make the forcing time-dependent, which is the one property this field has
    // to keep.) Note the capture of t_surf_fix itself is 20 lines above and runs BEFORE
    // initSalinity, so this could not have been folded into it: there is no surface
    // salinity to floor against at that point.
    //
    // Cells below 5 psu are left alone, the same guard the interior floor carries: ~12 %
    // of this ocean is spuriously fresh (the salinity-IC defect) and T_f(0) = 0 C would
    // warm the Arctic surface by four degrees.
    // ==================================================================================
    {
        // HYD_T_FREEZE_SFC (on since 2026-09-05) -- retired 2026-09-30 (KNOB-INV plan C); the switch and its old branch are in git history.
        {
            int    n_seen = 0, n_fresh = 0, n_raised = 0;
            double raise_max = 0.0;
            double t_sfc_min = 1.0e30;            // coldest prescribed SST, [C]
            double margin_max = -1.0e30;          // largest T_f - t_surf_fix, [C], even if <= 0
            for (int j = 0; j < jm; j++)
                for (int k = 0; k < km; k++){
                    if (!is_water(h, im-1, j, k))  continue;
                    const double t_c = (t_surf_fix.y[j][k] - 1.0) * t_0;
                    if (t_c < t_sfc_min)  t_sfc_min = t_c;
                    const double S = c_fix.y[j][k] * c_35;               // psu
                    if (S < 5.0){ n_fresh++; continue; }                 // fresh: leave alone
                    n_seen++;
                    const double Tf   = seawater_freezing_point_C(S);
                    const double cand = (t_0 + Tf) / t_0;
                    const double d    = (cand - t_surf_fix.y[j][k]) * t_0;
                    if (d > margin_max)  margin_max = d;
                    if (cand > t_surf_fix.y[j][k]){
                        if (d > raise_max)  raise_max = d;
                        t_surf_fix.y[j][k] = cand;
                        n_raised++;
                    }
                }
            // Report the whole census, not just the count. A null here is ambiguous
            // otherwise -- "the floor found nothing to do" and "the floor is not connected"
            // print the same line -- and the FIRST arm of this knob was a null for a third
            // reason again: the atmosphere transfer file was absent, so the prescribed SST
            // came from the NASA field whose minimum is -0.01 C, 1.9 C above any freezing
            // point. margin_max says which: it is the largest T_f - t_surf_fix over the
            // scored cells, so a value near 0 means the floor is only just inactive and a
            // large negative one means the prescribed SST is nowhere near freezing.
            cout << "      OGCM: HYD_T_FREEZE_SFC=1  surface SST forcing floored at T_f(S): "
                 << n_raised << " of " << n_seen << " salty ocean cells raised (" << n_fresh
                 << " skipped as < 5 psu), largest raise " << raise_max
                 << " C, coldest prescribed SST " << t_sfc_min
                 << " C, max (T_f - SST) " << margin_max << " C" << endl;
        }
    }

    AtomUtils::damp_wiggles(c, filt_floor(*this), true, true, true);

    ThermoHyd(*this).SaltWaterDens();
//    UtilsHyd(*this).valueLimitationHyd();
    ThermoHyd(*this).SalinityEvaporation();
    ThermoHyd(*this).Forces();
    LandOceanFraction();

    // Wind-driven surface-current IC. SverdrupGyre seeds the wind-stress-curl
    // geostrophic gyres (Sverdrup interior + western intensification), which is
    // what actually dominates the observed circulation and what the sustained
    // wind-stress body force spins up toward — a better-matched start than the
    // local Ekman spiral. EkmanSpiral() is the alternative (thin ageostrophic
    // drift only); swap the call to A/B them. Both are general over Ma bathymetry.
    SverdrupGyre();                                                     // wind-stress-curl gyres (Sverdrup/Stommel)
//  EkmanSpiral();                                                      // local Ekman drift (alternative IC)

    // ThermoHalineConveyorBelt REMOVED 2026-07-12. After its surface v/w overwrite
    // was stripped (204f50d) and its prescribed radial u discarded (below), its ONLY
    // remaining effect was a hard-coded deep-salinity seeding painted on top of the
    // observed/paleo initSalinity field — an externally-forced "conveyor" that the
    // thermohaline circulation should develop on its own. Dropped entirely; the
    // salinity is initSalinity's (NASA SSS / paleo + Gill interior).

    // HYD_THC_IC (2026-12-12; default 1 since 2026-12-17): the user's conveyor-belt currents, restored from
    // 06e80fb^ with v/w only and depth-based levels; see applyThermohalineIC (InitValues_Hyd.cpp).
    // 2026-12-13 (user): PRESENT DAY ONLY. The routines place every current by hard-coded grid indices of today's
    // geography (k 322-332 = Mid-Atlantic 38-28W, the Brazil, Peru and Kuroshio boxes, ...); on another time slice's
    // continents they would land on unrelated water or on land. Skipped, with a warning, for Ma != 0. The HYD_THC_BT
    // mask is file-scope, so it is cleared here for every slice: a 0 Ma mask must not act on a later slice.
    // 2026-12-17 (user: "bring my THC initial conditions back and put the new THC conditions behind a knob"): HYD_THC_IC
    // defaults to 1 again and runs the user's box routines (applyThermohalineIC, restored from a84de98^) at all depths,
    // their surface currents included; HYD_THC_ANALYTIC=1 selects the analytic field of a84de98 instead. At the default
    // the inapplicable cases (paleo slices, shallow mode) skip it silently; an explicit setting still warns.
    thcbt_mask.clear();
    const bool thc_explicit = knob::is_set(knob::HYD_THC_IC);
    if(const int thc = knob::integer(knob::HYD_THC_IC); thc != 0 && Ma != 0){
        if(thc_explicit)
            cout << "      OGCM: WARNING: HYD_THC_IC=" << thc << " ignored at " << Ma
                 << " Ma: the conveyor-belt routines are written for present-day geography (0 Ma only)" << endl;
    }
    else if(thc != 0){
        if(ocean_depth_mode == "deep"){
            const bool bt = knob::on(knob::HYD_THC_BT);
            if(bt) thcbt_colmeans(*this, thcbt_v0, thcbt_w0);
            if(knob::on(knob::HYD_THC_ANALYTIC)) applyThermohalineAnalyticIC(thc);
            else                                 applyThermohalineIC(thc);
            if(bt){
                std::vector<double> v1, w1; thcbt_colmeans(*this, v1, w1);
                thcbt_mask.assign(jm * km, 0);
                for(int q = 0; q < jm * km; q++) thcbt_mask[q] = (v1[q] != thcbt_v0[q] || w1[q] != thcbt_w0[q]);
            }
        }
        else if(thc_explicit) cout << "      OGCM: HYD_THC_IC=" << thc << " ignored: ocean_depth_mode is not \"deep\"" << endl;
    }

    // Vertical (radial) velocity is DIAGNOSTIC, not prescribed: SverdrupGyre sets
    // only the horizontal wind-driven currents, so zero any u here; the
    // divergence-free projection (project_initial_velocity) then derives u from
    // div(v,w) via continuity, the physically correct source of ocean vertical velocity.
    for(int i = 0; i < im; i++)
        for(int j = 0; j < jm; j++)
            for(int k = 0; k < km; k++)
                u.x[i][j][k] = 0.0;

    // HYD_THC_NO_SETUP_FILTER (2026-12-15, default 0 = shipped): this filter runs after applyThermohalineIC and
    // smooths the prescribed one-cell jets; =1 skips it when the conveyor IC was applied.
    const bool skip_setup_filter = knob::on(knob::HYD_THC_NO_SETUP_FILTER) && knob::integer(knob::HYD_THC_IC) != 0
                                   && Ma == 0 && ocean_depth_mode == "deep";
    if(!skip_setup_filter){
        AtomUtils::damp_wiggles(u, filt_floor(*this), true, true, true);
        AtomUtils::damp_wiggles(v, filt_floor(*this), true, true, true);
        AtomUtils::damp_wiggles(w, filt_floor(*this), true, true, true);
    } else cout << "      OGCM: HYD_THC_NO_SETUP_FILTER: setup Shapiro filter on u, v, w skipped (conveyor IC kept unsmoothed)" << endl;

    UtilsHyd(*this).valueLimitationHyd();

    BC_Hyd(*this).bcRadius();
    BC_Hyd(*this).bcTheta();
    BC_Hyd(*this).bcPhi();
    BC_Hyd(*this).bcSolidGround();
    BC_Hyd(*this).boundaryCondition();

    // "laminar" is the descriptive name for the no-turbulence path; accept legacy "none"
    // and empty as synonyms (runs before the turbulence init and run_3D_loop flag setup).
    if (turb_model.empty() || turb_model == "none") turb_model = "laminar";

    if (turb_model != "laminar") {
        TurbulenceHyd(*this).init();
        TurbulenceHyd(*this).apply_wall_bc();
    }

    UtilsHyd(*this).storeIntermediateData3D(1.0);


//    goto Printout;
    ThermoHyd(*this).runDataHyd();
    print_min_max_hyd();
    UtilsHyd(*this).writeFile(bathymetry_name, output_path, false);     // printing files for ParaView, AtmosphereDataTransfer and AtmospherePlotData
    // Barotropic (rigid-lid Stommel) solve — the wind-driven barotropic transport
    // the Chorin projection cannot build. Wind is fixed during a hyd run, so solve
    // once here for u_bt (m.v_bt/w_bt); apply_barotropic_mode_split() then imposes it
    // as the column depth-mean each iter (velocity mode split, not a force).
    // Runs in BOTH depth modes: u_bt = transport/H now uses the true seafloor
    // depth (Bathymetry), so shallow mode gets the same physical u_bt as deep
    // (~38 cm/s, not the ~80 cm/s CFL runaway that came from dividing by the
    // truncated 200 m column). See project_barotropic().
    PressureSolverHyd(*this).project_barotropic();
    if(Ma == 0) run_3D_loop(Ma);                                        // iterational 3D loop to solve variables in 4-step Runge-Kutta time scheme


    cout << endl << endl;
    if(Ma > 0) run_3D_loop(Ma);                                         // iterational 3D loop to solve variables in 4-step Runge-Kutta time scheme
    cout << endl << endl;

/*
    Printout:
    print_min_max_hyd();
    UtilsHyd(*this).writeFile(bathymetry_name, output_path, true);
*/

    RunEnd(hy, Ma, start);
    print_final_remarks();
    return;
/*
    t.printArray("OGCM", im, jm, km);
    v.printArray("OGCM", im, jm, km);
    w.printArray("OGCM", im, jm, km);
    temperature_NASA.printArray_2D(jm, km);
    temp_reconst.printArray_2D(jm, km);
    temp_landscape.printArray_2D(jm, km);
*/
}
/*
*
*/
void cHydrosphereModel::Run(){

    std::time_t Run_start;

    struct tm * timeinfo_begin;

    std::time(&Run_start);

    timeinfo_begin = std::localtime(&Run_start);

    std::cout << std::endl << std::endl;
    std::cout << " ... ATOM: time and date at run time begin:   " 
        << std::asctime(timeinfo_begin);
    std::cout << std::endl << std::endl;

    mkdir(output_path.c_str(), 0777);

    if(!has_printed_welcome_msg)  print_welcome_msg();

    for(int i = time_start; i <= time_end; i+=time_step){
        RunTimeSlice(i);
    }

    print_final_remarks();

    std::time_t Run_end;

    struct tm * timeinfo_end;

    std::time(&Run_end);

    timeinfo_end = std::localtime(&Run_end);

    std::cout << " ... ATOM: time and date at run time end:   " 
        << std::asctime(timeinfo_end) << std::endl;

    int Run_total = Run_end - Run_start;
    int Run_total_minutes = Run_total/60;
    int Run_total_hours = Run_total_minutes/60;

    std::cout <<  " ... ATOM: computer time needed for Ma = " << time_start 
        << " to Ma = " << time_end << " in " << time_step << " Ma steps:     "
        << Run_total << " seconds" << std::endl
        << " ... compares to:" << std::endl << std::endl
        << setw(30) << setfill(' ') << Run_total_hours 
        << " hours" << std::endl
        << setw(30) << setfill(' ') << Run_total_minutes 
        << " minutes" << std::endl
        << setw(30) << setfill(' ') << Run_total%60 
        << " seconds" << std::endl << std::endl
        << std::endl;

    return;
}
/*
*
*/
void cHydrosphereModel::initMetricRadius(){
    // One rad.z unit in metres. The ocean grid maps a radial step to a depth as
    // (rad.z[i+1]-rad.z[i])*L_hyd (see the dz lines in this file), and rad.z spans exactly 1.0
    // from r0 = 1.0, so one unit is L_hyd metres EXACTLY and uniformly -- simpler than the
    // atmosphere, whose exponential stretch makes its metricShellLength() an average.
    static const double r_km = [this](){
        return knob::real(knob::HYD_METRIC_RADIUS); }();       // DEFAULT ON SINCE 2026-09-30 (user, OCN-METRIC): om_b1e19 = metric 6370 km + RUN_NEUMANN + B 1e19 sin^4-scaled, 1000 from scratch: grid noise 0.515 (shipped 0.549), radial u 2400x below shipped, KE drift 1.59 %; B 3e19 ran away at the surface. The four go together -- set HYD_METRIC_RADIUS=0 HYD_RUN_NEUMANN=0 HYD_A_H_BIHARM=0 HYD_A_H_BIHARM_SCALED=0 to restore the shipped branch.

    if(r_km <= 0.0){
        m_metric_r0 = 0.0;
        cout << "      OGCM: HYD_METRIC_RADIUS off - horizontal metric left on the grid"
             << " coordinate (rad.z ~ 1..2, i.e. a " << L_hyd << " m planet)" << endl;
        return;
    }
    m_metric_r0 = r_km * 1.0e3 / L_hyd;
    cout << "      OGCM: HYD_METRIC_RADIUS = " << r_km << " km, one rad.z unit = " << L_hyd
         << " m  ->  metric r0 = " << m_metric_r0
         << " (grid r0 stays " << rad.z[0] << ")" << endl;
}
/*
*
*/
void cHydrosphereModel::run_3D_loop(int Ma){

cout << endl << endl << endl << "      OGCM: run_3D_loop ..........................." << endl;

    // [RUN CONFIG] for the hydrosphere's environment knobs, unconditional, so no run has to be
    // reconstructed from a shell history. The atmosphere gained this banner on 2026-09-02 after
    // two "flipped on" claims in CLAUDE.md turned out to be wrong about a default; the ocean had
    // no knobs to print until now. `*` marks a compiled-in default not set in the environment.
    {
        // Every HYD_* and ATOM_* knob, generated from lib/Knobs.h -- nothing to keep in step by hand.
        cout << knob::banner("      OGCM: ", {"HYD_", "ATOM_"});
        cout << "      OGCM: [SCALES] L_hyd = " << L_hyd << " m   u_0 = " << u_0
             << " m/s   L_hyd/u_0 = " << L_hyd / u_0 << " s   one iteration = "
             << dt * L_hyd / u_0 << " s" << endl;
        // HYD_BUOY_CONSISTENT: the consistent buoyancy coefficient against the shipped one.
        // The shipped term carries a spurious dt; the ratio is the size of that defect.
        cout << "      OGCM: [SCALES] buoyancy coefficient: shipped g*dt/u_0 = " << g * dt / u_0
             << "   consistent g*L_hyd/u_0^2 = " << g * L_hyd / (u_0 * u_0)
             << "   ratio = " << (L_hyd / (u_0 * dt)) << endl;

        // Horizontal-mixing scales, printed unconditionally because every argument about
        // HYD_METRIC_RADIUS and HYD_A_H has had to re-derive them. dx is the equatorial
        // 1-degree cell; the 2*dx e-folding is 1/(A_h*k^2) with k = pi/dx.
        {
            const double dx    = 2.0 * M_PI * r_Earth * 1.0e3 / 360.0;
            const double k2    = (M_PI / dx) * (M_PI / dx);
            const double s_per = dt * L_hyd / u_0;
            // what the GRID metric implies today: rm runs 1..2, so the horizontal metric
            // radius is rm*L_hyd unless HYD_METRIC_RADIUS moved it.
            const double rh_sfc = metricRadius(2.0) * L_hyd;                  // [m]
            cout << "      OGCM: [SCALES] dx(eq) = " << dx / 1.0e3
                 << " km   horizontal metric radius at the surface = " << rh_sfc
                 << " m (Earth: " << r_Earth * 1.0e3 << ")" << endl;
            // domain-scale wavenumber, for the selectivity line below
            const double kL  = 2.0 * M_PI / 2.0e7;
            const double a_h = knob::real(knob::HYD_A_H);
            if(a_h != 0.0)
                cout << "      OGCM: [SCALES] A_H = " << a_h << " m2/s -> 2dx e-folding "
                     << 1.0 / (a_h * k2) << " s = " << 1.0 / (a_h * k2) / s_per
                     << " iterations,  domain-scale e-folding "
                     << 1.0 / (a_h * kL * kL) / 86400.0 << " d" << endl;
            // air-sea flux timescale: tau = rho*cp*dz/c_H over the TOP PROGNOSTIC layer,
            // which is where HYD_SFC_FLUX puts it (im-1 is the prescribed skin).
            const double dz_top = (rad.z[im-1] - rad.z[im-2]) * L_hyd;
            const double c_H = knob::real(knob::HYD_SFC_FLUX);
            cout << "      OGCM: [SCALES] top prognostic layer (i = im-2) = " << dz_top
                 << " m" << endl;
            if(c_H != 0.0){
                const double tau = r_0_water * cp_w * dz_top / c_H;
                cout << "      OGCM: [SCALES] SFC_FLUX c_H = " << c_H
                     << " W/m2/K -> tau = " << tau << " s = " << tau / 86400.0
                     << " d = " << tau / s_per << " iterations" << endl;
            }
            if(knob::real(knob::HYD_SAL_KV) >= 0.0){       // re_turb is set later (TurbulenceHyd::init), so only the knob value here
                const double kv = knob::real(knob::HYD_SAL_KV);
                cout << "      OGCM: [SCALES] SAL_KV = " << kv << " m2/s -> diffusion length over " << nm << " iterations "
                     << sqrt(2.0 * kv * nm * s_per) << " m" << endl;
            }
            if(knob::real(knob::HYD_VEL_KV) >= 0.0){
                const double kv = knob::real(knob::HYD_VEL_KV);
                cout << "      OGCM: [SCALES] VEL_KV = " << kv << " m2/s -> diffusion length over " << nm << " iterations "
                     << sqrt(2.0 * kv * nm * s_per) << " m" << endl;
            }
            // the EFFECTIVE B, i.e. with HYD_A_H_BIHARM_DT_SCALE's 200/L_hyd (1.0 in shallow mode)
            const double b_h = knob::real(knob::HYD_A_H_BIHARM) * HydHorizVisc::biharm_dt_scale;
            if(b_h != 0.0 && HydHorizVisc::biharm_dt_scale != 1.0)
                cout << "      OGCM: [SCALES] A_H_BIHARM_DT_SCALE: B = " << knob::real(knob::HYD_A_H_BIHARM)
                     << " x 200/L_hyd = " << HydHorizVisc::biharm_dt_scale << endl;
            if(b_h != 0.0)
                cout << "      OGCM: [SCALES] A_H_BIHARM = " << b_h << " m4/s -> 2dx e-folding "
                     << 1.0 / (b_h * k2 * k2) << " s = " << 1.0 / (b_h * k2 * k2) / s_per
                     << " iterations,  domain-scale e-folding "
                     << 1.0 / (b_h * kL * kL * kL * kL) / 86400.0 << " d" << endl;
        }
    }

    // Set turbulence model flags once, before the iteration loop
    if (!turb_model.empty() && turb_model != "laminar") {
        use_turbulence_model             = true;
        use_k_epsilon_turbulence_model   = (turb_model == "k_epsilon");
        use_k_omega_turbulence_model     = (turb_model == "k_omega");
        use_k_omega_SST_turbulence_model = (turb_model == "k_omega_SST");
    }

    // Resume from a binary checkpoint if requested (mirror of cAtmosphereModel).
    // load_state restores total_iter_count so the inviscid-phase schedule below
    // continues from where the saved run left off; a missing/mismatched file is a
    // no-op and the run proceeds from the IC.
    if(restart_from_iter >= 0)
        load_state(restart_from_iter, Ma);
    // HYD_THC_BT on a restart (2026-12-17, user): v_bt/w_bt are not in the restart file; project_barotropic rebuilt
    // them from the wind alone, so the split would subtract the conveyor's column mean again from iteration 1. In the
    // columns the conveyor changed (thcbt_mask, set by the IC sequence that also runs on a restart) the target is the
    // column mean of the RESTORED state, taken here before any pre-loop projection: the split held the column mean on
    // its target in the run that wrote the file, so this restores that target to within that run's last-iteration
    // stages after the split.
    std::vector<double> thcbt_vr, thcbt_wr;
    if(restart_from_iter >= 0 && !thcbt_mask.empty()) thcbt_colmeans(*this, thcbt_vr, thcbt_wr);

    // ---- Dump-only mode: regenerate a checkpoint's ParaView output, don't advance ----
    // nm == 0 with a restart re-emits the VTK/panorama for the RESTORED state and returns.
    // Placed immediately after load_state and BEFORE the pre-loop projections below, so
    // what is written is exactly the saved field, untouched. The stamp is total_iter_count
    // (restored by load_state), so the files carry their true cumulative iteration.
    // iter_n is set to match only so writeFile's `iter_n % panorama_print` cadence test
    // fires — writeFile itself stamps from total_iter_count (see UtilsHyd.h::writeFile).
    // Exists because the old iter_n-based naming let a restart overwrite the original
    // run's VTK, and the surviving restart .bin files are the only intact record; this
    // rebuilds the lost/mislabelled output from them. nm == 0 was previously a no-op
    // (`for(iter_n = 1; iter_n <= 0; ...)` never executes), so this steals nothing.
    if(nm == 0 && restart_from_iter >= 0){
        iter_n = total_iter_count;
        cout << endl << "      OGCM: DUMP-ONLY — re-emitting ParaView output for restored"
             << " total_iter_count " << total_iter_count << " (no time stepping)" << endl;
        ThermoHyd(*this).runDataHyd();
        print_min_max_hyd();
        UtilsHyd(*this).writeFile(bathymetry_name, output_path, true);
        return;
    }

    // Project the initial velocity field divergence-free before time-stepping
    // (mirror of the atmosphere, cAtmosphereModel.cpp). The ocean IC (EkmanSpiral
    // + thermohaline currents) is NOT divergence-free, and the in-loop projection
    // can never fully catch up — leaving residual divergence that drove the
    // tropical-Indian-Ocean radial-velocity runaway (see project_hydro_polar_blowup).
    // Only on a fresh start; a restart resumes an already-evolved (projected) field.
    if(restart_from_iter < 0)
        PressureSolverHyd(*this).project_initial_velocity(200);

    // Seed the divergence-free face fluxes (uf/vf/wf) once before the loop so the
    // first advection step (before the first heavy block) transports with them
    // rather than a zero field. Also projects the (restored, on restart) field.
    PressureSolverHyd(*this).project_velocity(60);
    PressureSolverHyd(*this).apply_barotropic_mode_split();   // seed the barotropic mode into the IC (both depth modes)
    // HYD_THC_BT (2026-12-12): the split re-pins every column's depth mean to v_bt/w_bt every iteration, and
    // HYD_KE_ATTRIB measured it removing 66 % of the conveyor's kinetic energy in 50 iterations. Add the conveyor's
    // own column mean, as it stands AFTER the initial projection, to the target in the columns the conveyor changed.
    if(restart_from_iter < 0 && !thcbt_mask.empty()){
        std::vector<double> v2, w2; thcbt_colmeans(*this, v2, w2);
        long n = 0; double s2 = 0, sw = 0, mx = 0;
        for(int j = 0; j < jm; j++)
            for(int k = 0; k < km; k++){
                const int q = j*km + k;
                if(!thcbt_mask[q]) continue;
                const double dv = v2[q] - thcbt_v0[q], dw = w2[q] - thcbt_w0[q];
                v_bt.y[j][k] += dv; w_bt.y[j][k] += dw; ++n;
                const double sp = std::sqrt(dv*dv + dw*dw) * u_0, cw = sin(the.z[j]);
                s2 += cw * sp * sp; sw += cw; mx = std::max(mx, sp);
            }
        cout << "      OGCM: HYD_THC_BT  conveyor column mean added to the barotropic target in " << n
             << " columns: rms " << (sw > 0 ? 100.0 * std::sqrt(s2 / sw) : 0.0) << " cm/s, max " << 100.0 * mx << " cm/s" << endl;
    }
    else if(restart_from_iter >= 0 && !thcbt_vr.empty()){
        long n = 0; double s2 = 0, sw = 0, mx = 0;
        for(int j = 0; j < jm; j++)
            for(int k = 0; k < km; k++){
                const int q = j*km + k;
                if(!thcbt_mask[q]) continue;
                const double dv = thcbt_vr[q] - v_bt.y[j][k], dw = thcbt_wr[q] - w_bt.y[j][k];   // change against the wind-only target
                v_bt.y[j][k] = thcbt_vr[q]; w_bt.y[j][k] = thcbt_wr[q]; ++n;
                const double sp = std::sqrt(dv*dv + dw*dw) * u_0, cw = sin(the.z[j]);
                s2 += cw * sp * sp; sw += cw; mx = std::max(mx, sp);
            }
        cout << "      OGCM: HYD_THC_BT  restart: barotropic target set to the restored column mean in " << n
             << " conveyor columns: rms change " << (sw > 0 ? 100.0 * std::sqrt(s2 / sw) : 0.0) << " cm/s, max "
             << 100.0 * mx << " cm/s" << endl;
    }
    // HYD_THC_TW (2026-12-12): balance the projected currents with a temperature anomaly (fresh deep runs only).
    if(restart_from_iter < 0 && knob::on(knob::HYD_THC_TW)){
        if(ocean_depth_mode == "deep") applyThermalWindIC();
        else cout << "      OGCM: HYD_THC_TW ignored: ocean_depth_mode is not \"deep\"" << endl;
    }
    // HYD_IC_STORE (2026-12-14, user): RK4 integrates from un/vn/wn/tn, last written at the setup store above, before the
    // initial projection, the barotropic seed and HYD_THC_BT/_TW. Store again so iteration 1 starts from the state set up.
    if(restart_from_iter < 0 && knob::on(knob::HYD_IC_STORE)){
        UtilsHyd(*this).storeIntermediateData3D(1.0);
        cout << "      OGCM: HYD_IC_STORE  time-level-n arrays refreshed after the setup projection" << endl;
    }

    // ---- Convergence monitor (report-only), mirror of the atmosphere's ------------
    // Every conv_stride iters, sample two slow volume-integral metrics — mean ocean
    // temperature (thermodynamics) and mean kinetic energy (circulation) — and report the
    // drift of the last conv_window samples' mean vs the previous window's. Window
    // averaging cancels per-iter wobble so the drift is the SECULAR trend. Never stops the
    // run (nm is the hard ceiling); also logged to output_path/convergence.csv.
    //
    // Two deliberate DIFFERENCES from the atmosphere's monitor:
    //  1. OCEAN MASK. Land/unused cells are excluded (is_water). The atmosphere averages
    //     its whole domain; here land cells hold 0 and would drag both means.
    //  2. TEMPERATURE DRIFT IS REPORTED IN ABSOLUTE K/window, and the converged flag uses
    //     it. A PERCENT drift relative to Kelvin is meaningless for an ocean: the mean sits
    //     near 287 K, so a real cooling of ~0.07 K/100 iters is only ~0.024 % — under the
    //     atmosphere's 1 % tolerance, which would report CONVERGED while the ocean visibly
    //     cools ~1 K over 900 iters. KE keeps the percent test (its zero IS physical, so a
    //     relative drift is meaningful there). The percent T drift is still logged for
    //     comparability with the atmosphere's CSV.
    // NOTE the pinned surface row (t.x[im-1] = t_surf_fix every iter) is INCLUDED: it is
    // ~1/41 of the column and constant, so it only damps the reported T drift by ~5%.
    constexpr int    conv_stride   = 25;     // sample cadence [iters]
    constexpr int    conv_window   = 4;      // samples per window (-> 100-iter trailing window)
    constexpr double conv_tol_pct  = 1.0;    // KE convergence threshold [% drift per window]
    constexpr double conv_tol_T_K  = 0.01;   // T convergence threshold [K drift per window]
    std::vector<double> conv_histT, conv_histKE;
    auto ocean_mean_T = [&]() -> double {
        double sum = 0.0, wsum = 0.0;
        #pragma omp parallel for reduction(+:sum,wsum) schedule(static)
        for(int j = 0; j < jm; j++){
            const double coslat = sin(the.z[j]);                 // the.z = colatitude
            for(int i = 0; i < im; i++){
                const double dz = (i < im-1) ? (rad.z[i+1] - rad.z[i]) * L_hyd : 0.0;
                const double wt = coslat * dz;
                for(int k = 0; k < km; k++)
                    if(is_water(h, i, j, k)){ sum += wt * t.x[i][j][k] * t_0; wsum += wt; }
            }
        }
        return (wsum > 0.0) ? sum / wsum : 0.0;                  // [K]
    };
    auto ocean_mean_KE = [&]() -> double {
        double sum = 0.0, wsum = 0.0;
        #pragma omp parallel for reduction(+:sum,wsum) schedule(static)
        for(int j = 0; j < jm; j++){
            const double coslat = sin(the.z[j]);
            for(int i = 0; i < im; i++){
                const double dz = (i < im-1) ? (rad.z[i+1] - rad.z[i]) * L_hyd : 0.0;
                const double wt = coslat * dz;
                for(int k = 0; k < km; k++){
                    if(!is_water(h, i, j, k)) continue;
                    const double uu = u.x[i][j][k], vv = v.x[i][j][k], ww = w.x[i][j][k];
                    sum += wt * 0.5 * (uu*uu + vv*vv + ww*ww); wsum += wt;
                }
            }
        }
        return (wsum > 0.0) ? (sum / wsum) * (u_0 * u_0) : 0.0;  // [m2/s2] (velocities are /u_0)
    };
    // ---- HYD_KE_SPLIT: WHICH MODE IS THE KE RAMP IN? ----------------------------------------
    //
    // The recorded root cause of the ocean's non-convergence is "no velocity-proportional
    // momentum sink: the only sink is viscous diffusion, which damps GRADIENTS and not the
    // large-scale flow, so wind pumps momentum in with almost no sink and mean KE ramps".
    // The recorded FIX is "put bottom friction INSIDE the Stommel solve, not the RHS", after an
    // A/B in which a body-force drag -r*(v,w) bit 28 % by iteration 450 and then recovered.
    //
    // READING THE CODE MAKES BOTH HALVES DOUBTFUL, WHICH IS WHY THIS PRINT EXISTS.
    //   (a) `project_barotropic` is called ONCE, before the loop (cHydrosphereModel.cpp:383),
    //       so v_bt/w_bt are a FIXED prescribed field.
    //   (b) `apply_barotropic_mode_split` adds (v_bt - column depth-mean) uniformly down each
    //       column every iteration, i.e. it re-pins the depth-MEAN and leaves the DEVIATION
    //       untouched.
    // Together those say the barotropic KE is CONSTANT by construction after the 120-iteration
    // ramp, so a ramp can only live in the baroclinic residual -- which the split does not
    // touch and a body force therefore CAN reach. On that reading the old A/B's "recovery" was
    // KE returning to the floor set by the pinned mode, not the drag being erased, and the
    // monotonic dose-response it recorded (9.97 / 9.77 / 9.46) is the drag working on the only
    // part it can. And friction inside the Stommel solve would change the PINNED value, i.e.
    // the constant, not the ramp.
    //
    // The Stommel solve also already HAS a friction parameter -- `eps` = 3.0e-6, carried by
    // cTp/cTm/cP in PressureSolverHyd.h:935 -- so "put friction inside the Stommel solve" is in
    // part already done.
    //
    // None of that is worth acting on unmeasured, so: split the same cos-lat, dz-weighted mean
    // KE this monitor already reports into the column depth-mean (barotropic) part and the
    // deviation (baroclinic) part, and print both with the total. If the barotropic part is
    // flat and the baroclinic one climbs, the target is a sink on the DEVIATION and the
    // recorded fix is aimed at the wrong mode. Print-only, default off, changes no field.
    static const bool ke_split = [](){
                                       return knob::on(knob::HYD_KE_SPLIT); }();
    auto ocean_KE_split = [&](double& ke_bt, double& ke_bc) {
        double sbt = 0.0, sbc = 0.0, wsum = 0.0;
        #pragma omp parallel for reduction(+:sbt,sbc,wsum) schedule(static)
        for(int j = 0; j < jm; j++){
            const double coslat = sin(the.z[j]);
            for(int k = 0; k < km; k++){
                // column depth-mean, on the same water cells and dz weights as the total
                double mu = 0.0, mv = 0.0, mw = 0.0, cw = 0.0;
                for(int i = 0; i < im; i++){
                    if(!is_water(h, i, j, k)) continue;
                    const double dz = (i < im-1) ? (rad.z[i+1] - rad.z[i]) * L_hyd : 0.0;
                    mu += dz * u.x[i][j][k]; mv += dz * v.x[i][j][k]; mw += dz * w.x[i][j][k];
                    cw += dz;
                }
                if(cw <= 0.0) continue;
                mu /= cw; mv /= cw; mw /= cw;
                for(int i = 0; i < im; i++){
                    if(!is_water(h, i, j, k)) continue;
                    const double dz = (i < im-1) ? (rad.z[i+1] - rad.z[i]) * L_hyd : 0.0;
                    const double wt = coslat * dz;
                    const double du = u.x[i][j][k] - mu, dv = v.x[i][j][k] - mv,
                                 dw = w.x[i][j][k] - mw;
                    sbt  += wt * 0.5 * (mu*mu + mv*mv + mw*mw);
                    sbc  += wt * 0.5 * (du*du + dv*dv + dw*dw);
                    wsum += wt;
                }
            }
        }
        const double f = (wsum > 0.0) ? (u_0 * u_0) / wsum : 0.0;
        ke_bt = sbt * f; ke_bc = sbc * f;
    };

    // Returns the trailing-window drift of `metric`, or -1 while still warming up
    // (fewer than 2 full windows). `abs_out` receives the drift in the metric's own units.
    auto conv_drift = [&](std::vector<double>& hist, double metric, double& abs_out) -> double {
        hist.push_back(metric);
        const int n = (int)hist.size();
        if(n < 2*conv_window){ abs_out = -1.0; return -1.0; }
        double cur = 0.0, prev = 0.0;
        for(int i = n-conv_window;   i < n;             i++) cur  += hist[i];
        for(int i = n-2*conv_window; i < n-conv_window; i++) prev += hist[i];
        cur /= conv_window; prev /= conv_window;
        abs_out = std::fabs(cur - prev);
        return 100.0 * abs_out / std::max(1e-12, std::fabs(cur));
    };
    if(restart_from_iter < 0){                                   // fresh run: (re)create with header
        std::ofstream cf(output_path + "/convergence_hyd.csv");
        if(cf) cf << "iter,mean_T_K,drift_T_pct,drift_T_K,mean_KE_m2s2,drift_KE_pct,converged\n";
    }

    // HYD_T_ATTRIB (2026-12-12, print-only, default off): charges the change of the volume-mean ocean
    // temperature to each stage of the loop, split into the upper 200 m and the water below, on the
    // SAME cos-lat * dz weights as ocean_mean_T (so the skin level im-1, dz = 0, carries no weight and
    // the SST pin shows up only through what it does to i = im-2). Reads t, writes nothing.
    static const bool t_attrib = [](){ return knob::on(knob::HYD_T_ATTRIB); }();
    const char* ta_name[] = {"RK4", "heavy (proj+Thermo+turb)", "valueLimitation", "BC + wall BC",
                             "polar filter", "damp_wiggles(t)", "SST pin", "storeIntermediate", "convective adjustment"};
    constexpr int ta_n = 9;
    double ta_cum[ta_n][3] = {};          // [stage][all, upper 200 m, below]
    double ta_prev[3] = {0.0, 0.0, 0.0};
    auto ta_means = [&](double out[3]){
        double s0 = 0, w0 = 0, s1 = 0, w1 = 0, s2 = 0, w2 = 0;
        #pragma omp parallel for reduction(+:s0,w0,s1,w1,s2,w2) schedule(static)
        for(int j = 0; j < jm; j++){
            const double coslat = sin(the.z[j]);
            for(int i = 0; i < im-1; i++){
                const double dz = (rad.z[i+1] - rad.z[i]) * L_hyd;
                const double depth = (rad.z[im-1] - rad.z[i]) * L_hyd;
                const double wt = coslat * dz;
                const bool up = depth <= 200.0;
                for(int k = 0; k < km; k++)
                    if(is_water(h, i, j, k)){
                        const double tv = wt * t.x[i][j][k] * t_0;
                        s0 += tv; w0 += wt;
                        if(up){ s1 += tv; w1 += wt; } else { s2 += tv; w2 += wt; }
                    }
            }
        }
        out[0] = w0 > 0 ? s0/w0 : 0; out[1] = w1 > 0 ? s1/w1 : 0; out[2] = w2 > 0 ? s2/w2 : 0;
    };
    auto ta_mark = [&](int st){
        if(!t_attrib) return;
        double now[3]; ta_means(now);
        for(int q = 0; q < 3; q++){ ta_cum[st][q] += now[q] - ta_prev[q]; ta_prev[q] = now[q]; }
    };
    double ta_start[3] = {0.0, 0.0, 0.0};
    if(t_attrib){ ta_means(ta_prev); for(int q = 0; q < 3; q++) ta_start[q] = ta_prev[q]; }
    if(t_attrib) hyd_tattrib::allocate(static_cast<std::size_t>(im) * jm * km);
    auto ta_print = [&](){
        if(!t_attrib) return;
        double now[3]; ta_means(now);
        cout << "      OGCM: [T ATTRIB] iter " << total_iter_count
             << "  cumulative change of the mean ocean T [K]:  all / upper 200 m / below 200 m" << endl;
        double sum[3] = {0, 0, 0};
        for(int st = 0; st < ta_n; st++){
            cout << "      OGCM: [T ATTRIB]   " << std::left << std::setw(28) << ta_name[st] << std::right
                 << std::scientific << std::setprecision(4)
                 << std::setw(13) << ta_cum[st][0] << std::setw(13) << ta_cum[st][1]
                 << std::setw(13) << ta_cum[st][2] << std::defaultfloat << endl;
            for(int q = 0; q < 3; q++) sum[q] += ta_cum[st][q];
        }
        {   // RK4 split: volume-weighted mean of the accumulated dt-weighted rhs_t terms (same weights)
            const char* tn_[] = {"  RK4: pressure work", "  RK4: advection", "  RK4: diffusion", "  RK4: dissipation heat"};
            double r[hyd_tattrib::nterm][3] = {};
            for(int q = 0; q < hyd_tattrib::nterm; q++){
                double s0 = 0, w0 = 0, s1 = 0, w1 = 0, s2 = 0, w2 = 0;
                #pragma omp parallel for reduction(+:s0,w0,s1,w1,s2,w2) schedule(static)
                for(int j = 0; j < jm; j++){
                    const double coslat = sin(the.z[j]);
                    for(int i = 0; i < im-1; i++){
                        const double dz = (rad.z[i+1] - rad.z[i]) * L_hyd;
                        const bool up = (rad.z[im-1] - rad.z[i]) * L_hyd <= 200.0;
                        const double wt = coslat * dz;
                        for(int k = 0; k < km; k++)
                            if(is_water(h, i, j, k)){
                                const double a = wt * hyd_tattrib::acc[q][(static_cast<std::size_t>(i) * jm + j) * km + k] * t_0;
                                s0 += a; w0 += wt;
                                if(up){ s1 += a; w1 += wt; } else { s2 += a; w2 += wt; }
                            }
                    }
                }
                r[q][0] = w0 > 0 ? s0/w0 : 0; r[q][1] = w1 > 0 ? s1/w1 : 0; r[q][2] = w2 > 0 ? s2/w2 : 0;
                cout << "      OGCM: [T ATTRIB]   " << std::left << std::setw(28) << tn_[q] << std::right
                     << std::scientific << std::setprecision(4)
                     << std::setw(13) << r[q][0] << std::setw(13) << r[q][1] << std::setw(13) << r[q][2] << std::defaultfloat << endl;
            }
            cout << "      OGCM: [T ATTRIB]   " << std::left << std::setw(28) << "  RK4: remainder" << std::right
                 << std::scientific << std::setprecision(4);
            for(int c3 = 0; c3 < 3; c3++)
                cout << std::setw(13) << ta_cum[0][c3] - (r[0][c3] + r[1][c3] + r[2][c3] + r[3][c3]);
            cout << std::defaultfloat << endl;
        }
        cout << "      OGCM: [T ATTRIB]   " << std::left << std::setw(28) << "NET (sum)" << std::right
             << std::scientific << std::setprecision(4)
             << std::setw(13) << sum[0] << std::setw(13) << sum[1] << std::setw(13) << sum[2] << endl;
        cout << "      OGCM: [T ATTRIB]   " << std::left << std::setw(28) << "unattributed" << std::right
             << std::setw(13) << (now[0]-ta_start[0]) - sum[0] << std::setw(13) << (now[1]-ta_start[1]) - sum[1]
             << std::setw(13) << (now[2]-ta_start[2]) - sum[2] << std::defaultfloat << endl;
    };

    // HYD_KE_ATTRIB (2026-12-12, print-only, default off): the kinetic-energy twin of HYD_T_ATTRIB. Volume-mean
    // 0.5 |V|^2 [m2/s2] (cos-lat * dz weights, water cells i <= im-2, the skin carries dz = 0) differenced after each
    // stage and charged to it, in four depth bands of the STRETCHED grid. Reads u, v, w; writes nothing.
    static const bool ke_attrib = [](){ return knob::on(knob::HYD_KE_ATTRIB); }();
    const char* ka_name[] = {"RK4", "project_velocity", "barotropic mode split", "damp_baroclinic_deviation",
                             "Thermo + turbulence", "valueLimitation", "BC + wall BC", "polar filter", "rest (t filter, pin, store)"};
    constexpr int ka_n = 9;
    double ka_cum[ka_n][5] = {};
    double ka_prev[5] = {0, 0, 0, 0, 0}, ka_start[5] = {0, 0, 0, 0, 0};
    // HYD_KE_ATTRIB_BOX (2026-12-13, print-only): a fifth column, the mean meridional current (south +, cm/s) in a
    // box of rows j0..j1, columns k0..k1, water cells within h m above the local seafloor (first water level of
    // the column), unweighted. Charged to each stage like the KE bands; printed as an absolute change in cm/s.
    int kb_j0 = 0, kb_j1 = -1, kb_k0 = 0, kb_k1 = -1; double kb_h = 0.0;
    if(ke_attrib){
        const std::string bx = knob::text(knob::HYD_KE_ATTRIB_BOX);
        if(!bx.empty() && std::sscanf(bx.c_str(), "%d,%d,%d,%d,%lf", &kb_j0, &kb_j1, &kb_k0, &kb_k1, &kb_h) != 5){
            cout << "      OGCM: HYD_KE_ATTRIB_BOX=\"" << bx << "\" not of the form j0,j1,k0,k1,h -- ignored" << endl;
            kb_j1 = -1;
        }
    }
    const bool kb_on = ke_attrib && kb_j1 >= kb_j0 && kb_k1 >= kb_k0;
    auto kb_mean = [&](){
        double s = 0; long n = 0;
        for(int j = std::max(0, kb_j0); j <= std::min(jm-1, kb_j1); j++)
            for(int k = std::max(0, kb_k0); k <= std::min(km-1, kb_k1); k++){
                int f = -1;
                for(int i = 0; i < im-1; i++) if(is_water(h, i, j, k)){ f = i; break; }
                if(f < 0) continue;
                const double zf = (rad.z[im-1] - rad.z[f]) * L_hyd;
                for(int i = f; i < im-1; i++){
                    if(!is_water(h, i, j, k)) continue;
                    if((rad.z[im-1] - rad.z[i]) * L_hyd < zf - kb_h) break;
                    s += v.x[i][j][k] * u_0 * 100.0; n++;
                }
            }
        return n ? s / n : 0.0;
    };
    auto ka_means = [&](double out[5]){
        double s[4] = {0, 0, 0, 0}, wsum[4] = {0, 0, 0, 0};
        double s0 = 0, s1 = 0, s2 = 0, s3 = 0, w0 = 0, w1 = 0, w2 = 0, w3 = 0;
        #pragma omp parallel for reduction(+:s0,s1,s2,s3,w0,w1,w2,w3) schedule(static)
        for(int j = 0; j < jm; j++){
            const double coslat = sin(the.z[j]);
            for(int i = 0; i < im-1; i++){
                const double dz = (rad.z[i+1] - rad.z[i]) * L_hyd;
                const double depth = (rad.z[im-1] - rad.z[i]) * L_hyd;
                const double wt = coslat * dz;
                const int b = depth <= 200.0 ? 1 : (depth <= 3000.0 ? 2 : 3);
                for(int k = 0; k < km; k++)
                    if(is_water(h, i, j, k)){
                        const double uu = u.x[i][j][k] * u_0, vv = v.x[i][j][k] * u_0, ww = w.x[i][j][k] * u_0;
                        const double e = wt * 0.5 * (uu*uu + vv*vv + ww*ww);
                        s0 += e; w0 += wt;
                        if(b == 1){ s1 += e; w1 += wt; } else if(b == 2){ s2 += e; w2 += wt; } else { s3 += e; w3 += wt; }
                    }
            }
        }
        s[0] = s0; s[1] = s1; s[2] = s2; s[3] = s3; wsum[0] = w0; wsum[1] = w1; wsum[2] = w2; wsum[3] = w3;
        for(int q = 0; q < 4; q++) out[q] = wsum[q] > 0 ? s[q] / wsum[q] : 0.0;
        out[4] = kb_on ? kb_mean() : 0.0;
    };
    auto ka_mark = [&](int st){
        if(!ke_attrib) return;
        double now[5]; ka_means(now);
        for(int q = 0; q < 5; q++){ ka_cum[st][q] += now[q] - ka_prev[q]; ka_prev[q] = now[q]; }
    };
    if(ke_attrib){ ka_means(ka_prev); for(int q = 0; q < 5; q++) ka_start[q] = ka_prev[q]; }
    auto ka_print = [&](){
        if(!ke_attrib) return;
        double now[5]; ka_means(now);
        cout << "      OGCM: [KE ATTRIB] iter " << total_iter_count << "  mean KE now [m2/s2]  all / 0-200 m / 200-3000 m / >3000 m: "
             << std::scientific << std::setprecision(4) << now[0] << " / " << now[1] << " / " << now[2] << " / " << now[3]
             << std::defaultfloat << endl;
        cout << "      OGCM: [KE ATTRIB]   cumulative change since the loop start, as a percentage of the start value per band" << endl;
        if(kb_on) cout << "      OGCM: [KE ATTRIB] box rows " << kb_j0 << "-" << kb_j1 << ", cols " << kb_k0 << "-" << kb_k1
                        << ", lowest " << kb_h << " m: mean v (south +) start " << ka_start[4] << " cm/s, now " << now[4]
                        << " cm/s; last column = cumulative change in cm/s" << endl;
        double sum[5] = {0, 0, 0, 0, 0};
        for(int st = 0; st <= ka_n; st++){
            const bool net = (st == ka_n);
            cout << "      OGCM: [KE ATTRIB]   " << std::left << std::setw(30) << (net ? "NET (sum)" : ka_name[st]) << std::right
                 << std::fixed << std::setprecision(2);
            for(int q = 0; q < 4; q++){
                const double v = net ? sum[q] : ka_cum[st][q];
                if(!net) sum[q] += ka_cum[st][q];
                cout << std::setw(11) << (ka_start[q] > 0 ? 100.0 * v / ka_start[q] : 0.0) << " %";
            }
            if(kb_on){
                const double v = net ? sum[4] : ka_cum[st][4];
                if(!net) sum[4] += ka_cum[st][4];
                cout << std::setw(11) << std::setprecision(3) << v << " cm/s";
            }
            cout << std::defaultfloat << endl;
        }
        cout << "      OGCM: [KE ATTRIB]   unattributed " << std::scientific << std::setprecision(2);
        for(int q = 0; q < (kb_on ? 5 : 4); q++) cout << " " << (now[q] - ka_start[q]) - sum[q];
        cout << std::defaultfloat << endl;
    };

    int hyd_last_saved = -1;   // last periodic restart written by this loop (rolling restarts, 2026-09-27)
    for(iter_n = 1; iter_n <= nm; iter_n++){

        print_loop_3D_headings();

        // Inviscid spin-up: zero diffusion for the first `inviscid_spinup_iters`
        // cumulative iterations, then ramp linearly to full over `inviscid_ramp_iters`.
        total_iter_count++;
        if(inviscid_spinup_iters <= 0){
            inviscid_phase = false;
            diffusion_ramp = 1.0;
        } else if(total_iter_count <= inviscid_spinup_iters){
            inviscid_phase = true;
            diffusion_ramp = 0.0;
        } else {
            inviscid_phase = false;
            int over = total_iter_count - inviscid_spinup_iters;
            diffusion_ramp = (inviscid_ramp_iters > 0)
                ? std::min(1.0, static_cast<double>(over) / inviscid_ramp_iters)
                : 1.0;
        }
        dt = inviscid_phase ? dt_inviscid : dt_visc;
        cout << "      OGCM: iter = " << total_iter_count
             << "  inviscid_phase = " << (inviscid_phase ? "true" : "false")
             << "  diffusion_ramp = " << std::fixed << std::setprecision(3) << diffusion_ramp
             << "  dt = " << std::scientific << std::setprecision(4) << dt
             << std::defaultfloat << endl;

        // w-momentum-budget diagnostic: on checkpoint iters, snapshot the
        // zonal-mean zonal velocity before the RK4 and have RHS_Hyd store its
        // per-term split this step (see write_w_momentum_budget).
        wbudget_capture = (iter_n % checkpoint == 0);
        if(wbudget_capture && HydKEJet::on()) HydKEJet::ensure(im, jm, km);
        if(wbudget_capture){
            wbar_before.assign(im, std::vector<double>(jm, 0.0));
            zonal_mean_w(wbar_before);
        }

        // Stage-resolved velocity-change decomposition: on checkpoint iters,
        // locate the deep blow-up cell and snapshot u,v,w after each iteration
        // stage (record_stage 0..4) to attribute the net Δ to RK4 / projection /
        // BC / polar-filter. See write_stage_budget / project_hydro_polar_blowup.
        stage_capture = (iter_n % checkpoint == 0);
        if(stage_capture){ locate_blowup_cell(); record_stage(0); }

        // Single hyd dynamical core (2026-07-08): the turbulent RHS reduces to LAMINAR when
        // use_turbulence_model is false (molecular diffusion, zeroed turbulence) and to EULER
        // when diffusion_ramp=0 (inviscid spin-up). The former separate laminar
        // solveRungeKutta_Hydrosphere / RHS_Hyd.cpp path was dropped — inviscid is now an
        // independent switch (diffusion_ramp), decoupled from the turbulence selection.
        solveRungeKutta_Hydrosphere_Turb();

        if(wbudget_capture && HydKEJet::on()) report_ke_jet();
        wbudget_capture = false;   // wbud_* now hold this iter's term split
        record_stage(1);           // stage 1: after RK4
        ta_mark(0);
        ka_mark(0);

        // First-NaN scanner — pinpoint the prognostic field + cell + iter of the
        // ~iter700 polar-velocity blow-up (project RESUME 2026-06-28). Runs right
        // after the RK4 solve, before BC/filters can relocate or mask the NaN, so
        // the report names the field that fails first (suspected v/w near N Pole).
        if(scanForNaN_hyd(total_iter_count, "post-RK4")){
            print_min_max_hyd();
            cout << endl << "      OGCM: aborting at first NaN (post-RK4 scan)." << endl;
            std::exit(1);
        }

        // Heavy block (pressure solver, salinity/thermo, turbulence update) runs every 2
        // iterations in the viscous phase, but only every 10 iterations during the inviscid
        // spin-up — dt_inviscid is 10× smaller so the physical-time cadence stays comparable.
        int heavy_block_stride = inviscid_phase ? 10 : 2;
        if(iter_n % heavy_block_stride == 0){

            // Continuity via the face-consistent fractional-step projection: solve
            // the masked-Neumann Poisson (source/Laplacian/gradient a single face-
            // consistent triple), correct the cell velocity, and fill the divergence-
            // free face fluxes uf/vf/wf that RHS_Hyd(_Turb) advect with. Replaces the
            // pressure-as-force run() (which left div(u)~2, radial u~0.5). Earlier
            // half-Rhie-Chow (face advection + run()'s rc1 cell projection) blew up;
            // the consistent source is blind to the cell checkerboard so it no longer
            // feeds back. See project_hydro_continuity_checkerboard.
            PressureSolverHyd(*this).project_velocity(60);
            ka_mark(1);
            PressureSolverHyd(*this).apply_barotropic_mode_split();   // impose wind-driven barotropic mode (both depth modes)
            ka_mark(2);
            // HYD_BC_DRAG, default 0 = off. The velocity-proportional sink the ocean lacks,
            // applied to the BAROCLINIC deviation -- the component the re-pin above leaves
            // alone. Order relative to the split is immaterial: the two act on orthogonal
            // parts of the column. See PressureSolverHyd::damp_baroclinic_deviation.
            PressureSolverHyd(*this).damp_baroclinic_deviation();
            ka_mark(3);
            record_stage(2);   // stage 2: after the pressure projection + barotropic mode split
            AtomUtils::damp_wiggles(p_dyn, filt_floor(*this), true, true, true);

            ThermoHyd(*this).SaltWaterDens();
//            UtilsHyd(*this).valueLimitationHyd();
            ThermoHyd(*this).SalinityEvaporation();
            ThermoHyd(*this).runDataHyd();
            ThermoHyd(*this).Forces();

            if (use_turbulence_model && !inviscid_phase) {
                TurbulenceHyd(*this).run();
                AtomUtils::damp_wiggles(tke, filt_floor(*this), true, true, true);
                AtomUtils::damp_wiggles(dis, filt_floor(*this), true, true, true);
                AtomUtils::damp_wiggles(nue, filt_floor(*this), true, true, true);
            }
        }  // iter_n % heavy_block_stride == 0
        ta_mark(1);
        ka_mark(4);

        // Post-heavy-block NaN scan — the post-RK4 scan above showed the prognostic
        // fields stay finite while the EkmanPumping diagnostic goes NaN ~iter700, so
        // the NaN is born in the heavy block (PressureSolver / SaltWaterDens /
        // runDataHyd). This scan covers the derived 3D fields (aux_v/aux_w/
        // r_salt_water/r_water) + the 2D EkmanPumping to attribute the first NaN to
        // its real source, before valueLimitation/BC/filters can move or mask it.
        if(scanForNaN_hyd(total_iter_count, "post-heavy")){
            print_min_max_hyd();
            cout << endl << "      OGCM: aborting at first NaN (post-heavy scan)." << endl;
            std::exit(1);
        }

        UtilsHyd(*this).valueLimitationHyd();
        ta_mark(2);
        ka_mark(5);

        BC_Hyd(*this).bcRadius();
        BC_Hyd(*this).bcTheta();
        BC_Hyd(*this).bcPhi();
        BC_Hyd(*this).bcSolidGround();

        if (use_turbulence_model && !inviscid_phase) {
            TurbulenceHyd(*this).apply_wall_bc();
        }
        record_stage(3);   // stage 3: after valueLimitation + BC + wall BC
        ta_mark(3);
        ka_mark(6);

        // Polar zonal (φ) filter — root-cause stabiliser for the high-latitude blow-up,
        // ported from the atmosphere (cAtmosphereModel.cpp). The ocean grid has the same
        // lat-lon polar singularity (zonal cell width rm·sinθ·dφ → 0 at the pole), but the
        // hydrosphere had no filter, so a long spin-up diverged at the North Pole (90°N
        // velocities → NaN ~iter 1500-1700, see project_hydro_polar_blowup). Damp the short
        // zonal wavelengths in u,v,w with a latitude-dependent pass count, every iteration
        // on the freshly-solved + BC'd field; filtered values flow into un,vn,wn via
        // storeIntermediateData3D below. Same params as the atmosphere (start=30°, gain=3).
        // HYD_POLAR_FILTER_LAT (2026-12-13): where the filter starts. Default "mode" (2026-12-26, user): 60 in deep mode, 30 in
        // shallow mode (unchanged); a number overrides it in both. At 30 deg it applies 1-5
        // zonal 1-2-1 passes per iteration at 40-58N and removed the seafloor-placed THC branch there (THC-DEEP-PLACE).
        static const double pzf_lat = knob::is_set(knob::HYD_POLAR_FILTER_LAT)
                                    ? knob::real(knob::HYD_POLAR_FILTER_LAT)
                                    : (ocean_depth_mode == "deep" ? 60.0 : 30.0);
        AtomUtils::polar_zonal_filter(u, the.z, filt_floor(*this), pzf_lat, 12, 3.0);
        AtomUtils::polar_zonal_filter(v, the.z, filt_floor(*this), pzf_lat, 12, 3.0);
        AtomUtils::polar_zonal_filter(w, the.z, filt_floor(*this), pzf_lat, 12, 3.0);

        record_stage(4);   // stage 4: after the polar zonal filter (final u,v,w)
        ta_mark(4);
        ka_mark(7);

        // Temperature wiggle damping — cure the deep high-latitude T instability.
        // The momentum/pressure/turbulence fields are de-checkerboarded every iter
        // (damp_wiggles on p_dyn/tke/dis/nue, polar filter on u/v/w) but T had NO
        // smoothing at all, so with the stronger wind-driven circulation a growing
        // 2Δ (checkerboard) temperature mode at the deepest cells ran away to
        // hundreds of degrees -> NaN (the T-clamp only masked it). A 1-2-1 Shapiro
        // step is curvature-selective: it damps the 2Δ mode strongly while leaving
        // the smooth thermocline essentially unchanged. Applied every iter, all
        // axes (the deep mode is not purely vertical), like the p_dyn treatment.
        // HYD_DAMP_T_VERT (2026-12-12, default 1 = shipped): the radial pass of this filter is a 1-2-1 in
        // INDEX space; on the sinh-stretched grid that conserves the level sum, not the heat content, and
        // HYD_T_ATTRIB charges it with 96 % of the deep-mode warming. 0 skips the radial pass only.
        static const bool damp_t_vert = knob::on(knob::HYD_DAMP_T_VERT);
        // HYD_DAMP_T_MASS (2026-12-12, default 0 = shipped): the same filter in flux form with each
        // neighbour exchange weighted by cell VOLUME, m = cos(lat) * dz(i) on water cells
        // i_bathymetry <= i <= im-2 (the same weights as ocean_mean_T), so SUM(m*t) -- the heat content
        // -- is conserved to round-off on the stretched grid and on the sphere. The skin level im-1
        // (re-pinned every iteration, dz = 0 in the mean) and land carry m = 0 and are excluded. Reduces
        // exactly to the 1-2-1 step where neighbours have equal volume. HYD_DAMP_T_VERT still selects
        // whether the radial pass runs.
        static const bool damp_t_mass = knob::on(knob::HYD_DAMP_T_MASS);
        static std::vector<double> t_mass;
        if(damp_t_mass && t_mass.empty()){
            t_mass.assign(static_cast<std::size_t>(im) * jm * km, 0.0);
            for(int i = 0; i < im-1; i++){
                const double dz = (rad.z[i+1] - rad.z[i]) * L_hyd;
                for(int j = 0; j < jm; j++){
                    const double coslat = sin(the.z[j]);
                    for(int k = 0; k < km; k++)
                        if(is_water(h, i, j, k) && i >= std::max(i_bathymetry[j][k], 0))
                            t_mass[(static_cast<std::size_t>(i) * jm + j) * km + k] = coslat * dz;
                }
            }
        }
        // HYD_DAMP_T_VERT_STRENGTH (2026-12-12, default 1.0 = shipped): strength of the radial pass alone.
        // Both filters run the axes in the order k, j, i, so a horizontal call followed by a radial call
        // is the same arithmetic as the single call; at 1.0 the single call is kept (byte-identical).
        // Default "mode" (2026-12-15, user): 0.0333 in deep mode, 1.0 (single call, byte-identical) in shallow mode.
        static const double t_vert_s = knob::is_set(knob::HYD_DAMP_T_VERT_STRENGTH)
                                     ? knob::real(knob::HYD_DAMP_T_VERT_STRENGTH)
                                     : (ocean_depth_mode == "deep" ? 0.0333 : 1.0);
        if(t_vert_s == 1.0){
            if(damp_t_mass) AtomUtils::damp_wiggles_mass(t, t_mass, damp_t_vert, true, true);
            else            AtomUtils::damp_wiggles(t, filt_floor(*this), damp_t_vert, true, true);
        } else {
            if(damp_t_mass) AtomUtils::damp_wiggles_mass(t, t_mass, false, true, true);
            else            AtomUtils::damp_wiggles(t, filt_floor(*this), false, true, true);
            if(damp_t_vert && t_vert_s > 0.0){
                if(damp_t_mass) AtomUtils::damp_wiggles_mass(t, t_mass, true, false, false, t_vert_s);
                else            AtomUtils::damp_wiggles(t, filt_floor(*this), true, false, false, t_vert_s);
            }
        }
        ta_mark(5);

        // Sustained surface heat-flux forcing: relax the ocean surface temperature
        // toward the prescribed atmospheric SST (snapshot in t_surf_fix at init) every
        // iteration. rhs_t carries no surface heat source and the surface BC never
        // re-pins t.x[im-1], so without this the ocean thermal state is unforced and
        // drifts (cold collapse / hot runaway, the corvalid/windtest failure). Applied
        // after damp_wiggles so the surface forcing is the final word each iter; the
        // smoother then only mixes the interior (deep-checkerboard protection). Ocean
        // cells only — land surface temperature is handled by bcSolidGround. Thermal
        // analogue of the wind-stress forcing (see project_hydro_no_surface_heat_flux).
        //
        // sst_relax_alpha selects the BC strength:
        //   1.0 (default) = hard Dirichlet re-pin, i.e. exactly t.x = t_surf_fix — the
        //                   long-standing behaviour, reproduced BIT-IDENTICALLY.
        //   <1            = Haney-type flux BC. The surface keeps a fraction of its own
        //                   advective/diffusive tendency, so ocean dynamics can build an
        //                   SST anomaly instead of having it erased every iteration. The
        //                   steady anomaly scales as ~dt*tendency/alpha.
        //   0             = unforced; this is the cold-collapse regime, do not ship it.
        // NOTE this is a NUMERICAL knob, not a physical restoring timescale. A calibrated
        // Haney tau (~59 d at 40 W/m^2/K over a 50 m mixed layer) is tau_nd ~6.1e3 given
        // L_hyd/u_0 = 833 s, hence alpha = dt/tau_nd ~1.6e-8 with dt = 1e-4 — numerically
        // identical to unforced. Physical restoring is unreachable in this model's
        // iteration budget, so alpha is tuned for stability like the atmosphere's
        // omega_teq (which exists for exactly the same reason: Held-Suarez at physical
        // k_s is inert here).
        for (int j = 0; j < jm; j++)
            for (int k = 0; k < km; k++)
                if (is_water(h, im-1, j, k)){
                    if (sst_relax_alpha >= 1.0)
                        t.x[im-1][j][k] = t_surf_fix.y[j][k];       // exact legacy path
                    else
                        t.x[im-1][j][k] += sst_relax_alpha
                                         * (t_surf_fix.y[j][k] - t.x[im-1][j][k]);
                }

//        UtilsHyd(*this).findResiduumHyd();

        ta_mark(6);
        // HYD_CONV_ADJ (2026-12-13, default 0 = off): mix statically unstable neighbours in t and c, after the pin so
        // the top of every column is this iteration's surface forcing. See HydConvAdjust.h.
        static const int conv_adj = knob::integer(knob::HYD_CONV_ADJ);
        static const int conv_adj_passes = knob::integer(knob::HYD_CONV_ADJ_PASSES);
        if(conv_adj > 0){
            static const double conv_adj_qmax = knob::real(knob::HYD_CONV_ADJ_QMAX);
            HydConvAdjust::run(*this, conv_adj, conv_adj_passes, iter_n % checkpoint == 0, conv_adj_qmax);
            ta_mark(8);
        }
        UtilsHyd(*this).storeIntermediateData3D(1.0);
        ta_mark(7);
        ka_mark(8);

        // Convergence monitor: sample the slow integral metrics and report secular drift.
        // Report-only — never stops the run. See the setup block before the loop for why
        // T is gated on an ABSOLUTE K drift while KE keeps the percent test.
        if(conv_stride > 0 && total_iter_count > 0 && total_iter_count % conv_stride == 0){
            double dT_K = 0.0, dKE_abs = 0.0;
            const double mT   = ocean_mean_T();
            const double mKE  = ocean_mean_KE();
            if(ke_split){
                double ke_bt = 0.0, ke_bc = 0.0;
                ocean_KE_split(ke_bt, ke_bc);
                std::cout << "      OGCM: [KE SPLIT] iter " << total_iter_count
                          << "   barotropic (pinned depth-mean) " << std::scientific
                          << std::setprecision(6) << ke_bt
                          << "   baroclinic (free deviation) " << ke_bc
                          << "   total " << (ke_bt + ke_bc)
                          << "   baroclinic share " << std::fixed << std::setprecision(2)
                          << (ke_bt + ke_bc > 0.0 ? 100.0*ke_bc/(ke_bt+ke_bc) : 0.0) << " %"
                          << std::defaultfloat << std::endl;
            }
            const double dT   = conv_drift(conv_histT,  mT,  dT_K);
            const double dKE  = conv_drift(conv_histKE, mKE, dKE_abs);
            const bool warming = (dT < 0.0) || (dKE < 0.0);      // < 2 windows of samples yet
            const bool converged = !warming && dT_K < conv_tol_T_K && dKE < conv_tol_pct;
            cout << "      [conv] iter " << total_iter_count
                 << "  T=" << mT << " K  KE=" << mKE << " m2/s2";
            if(warming) cout << "  (warming up)";
            else cout << "  drift: T=" << dT_K << " K (" << dT << "%)  KE=" << dKE
                      << "%/window" << (converged ? "  -> CONVERGED (both < tol)" : "");
            cout << std::endl;
            std::ofstream cf(output_path + "/convergence_hyd.csv", std::ios::app);
            if(cf) cf << total_iter_count << "," << mT << "," << (warming?0.0:dT) << ","
                      << (warming?0.0:dT_K) << "," << mKE << "," << (warming?0.0:dKE) << ","
                      << (converged?1:0) << "\n";
        }

//        print_min_max_hyd();

        if(iter_n % checkpoint == 0){
            ta_print();
            ka_print();
            print_min_max_hyd();

            UtilsHyd(*this).writeFile(bathymetry_name, output_path, true);
            cout << endl << "      OGCM: write_file in run_3D_loop ......................." << endl;

            // Binary restart checkpoint. Grouped with the panorama VTS cadence
            // (every panorama_print iters) rather than the VTK cadence (`checkpoint`),
            // so the large .bin + .vts share the coarser interval while the VTK
            // slices write more often. Falls back to every checkpoint if disabled.
            if (panorama_print <= 0 || iter_n % panorama_print == 0){
                save_state(total_iter_count, Ma);
                rollRestart(output_path, "hyd", Ma, total_iter_count, -1);   // keep only the newest (2026-09-27)
                hyd_last_saved = total_iter_count;
            }

            // Zonal-mean w-momentum budget CSV (uses the wbud_* term split
            // captured this iter + the wbar_before snapshot for the net Δwbar).
            write_w_momentum_budget(total_iter_count);

            // Local per-longitude, depth-integrated MERIDIONAL (v) momentum
            // budget at gyre latitudes (uses the vbud_* split) — diagnoses why
            // the gyres close on the EASTERN boundary instead of forming a
            // western-boundary current. See project_hydro_eastern_boundary_current.
            write_v_momentum_budget(total_iter_count);

            // Radial (u) momentum budget at the self-located deep blow-up cell
            // (uses the ubud_* split captured this iter) — appends one row to
            // deep_momentum_budget.csv + a console [ubudget] line. Diagnoses the
            // ~1500-iter polar radial-velocity runaway. See project_hydro_polar_blowup.
            write_deep_momentum_budget(total_iter_count);

            // Stage-resolved net-Δ(u,v,w) decomposition at the same cell —
            // attributes the growth to RK4 / projection / BC / polar-filter.
            write_stage_budget(total_iter_count);
        }
    }  // end iter_n

    // FINAL checkpoint (2026-09-27): if the loop saved at least once but not at its last iteration, write the
    // final state so the run ends with a usable seed. Runs that never saved (short byte checks) are unchanged.
    if(hyd_last_saved >= 0 && hyd_last_saved != total_iter_count){
        save_state(total_iter_count, Ma);
        rollRestart(output_path, "hyd", Ma, total_iter_count, -1);
    }

    cout << endl << "      OGCM: run_3D_loop ended ..........................." << endl;
    return;
}
/*
*
*/



// HYD_KE_JET_DIAG (2026-12-15, print-only): energy change of each v/w tendency term over the jet cores of four
// conveyor boxes, in % of their KE per iteration. See HydKEJet.h.
void cHydrosphereModel::report_ke_jet(){
    struct Box { const char* name; double z, la0, la1; int k0, k1; };
    const Box boxes[] = {{"Gulf Stream 83 m", 83, 34, 41, 285, 300}, {"Kuroshio 83 m", 83, 30, 37, 130, 146},
                         {"Agulhas 83 m", 83, -38, -30, 25, 36}, {"NADW 1944 m", 1944, 20, 50, 285, 330}};
    const char* tn[] = {"pgf", "coriolis", "advection", "diff radial", "diff horiz", "extra visc", "wind+rest", "TOTAL"};
    for(const Box& b : boxes){
        int il = 1; double best = 1e30;
        for(int i = 1; i < im-1; i++){ const double d = std::fabs((rad.z[im-1] - rad.z[i]) * L_hyd - b.z); if(d < best){ best = d; il = i; } }
        double smax = 0.0;
        for(int la = (int)b.la0; la <= (int)b.la1; la++) for(int k = b.k0; k < b.k1; k++){
            const int j = 90 - la, kk = k % km; if(!is_water(h, il, j, kk)) continue;
            smax = std::max(smax, std::hypot(v.x[il][j][kk], w.x[il][j][kk])); }
        double ke = 0.0, nus = 0.0, t[8] = {0}; int n = 0;
        for(int la = (int)b.la0; la <= (int)b.la1; la++) for(int k = b.k0; k < b.k1; k++){
            const int j = 90 - la, kk = k % km; if(!is_water(h, il, j, kk)) continue;
            const double vv = v.x[il][j][kk], ww = w.x[il][j][kk];
            if(std::hypot(vv, ww) < 0.5 * smax) continue;
            const std::size_t p = HydKEJet::idx(il, j, kk);
            const double tv[7] = {vbud_pgf.x[il][j][kk], vbud_cor.x[il][j][kk], vbud_adv.x[il][j][kk],
                                  HydKEJet::rad_v[p], HydKEJet::hor_v[p], HydKEJet::ext_v[p], 0.0};
            const double tw[7] = {wbud_pgf.x[il][j][kk], wbud_cor.x[il][j][kk], wbud_adv.x[il][j][kk],
                                  HydKEJet::rad_w[p], HydKEJet::hor_w[p], HydKEJet::ext_w[p], 0.0};
            double sv = 0.0, sw = 0.0; for(int q = 0; q < 6; q++){ sv += tv[q]; sw += tw[q]; }
            for(int q = 0; q < 6; q++) t[q] += vv * tv[q] + ww * tw[q];
            t[6] += vv * (HydKEJet::tot_v[p] - sv) + ww * (HydKEJet::tot_w[p] - sw);
            t[7] += vv * HydKEJet::tot_v[p] + ww * HydKEJet::tot_w[p];
            ke += 0.5 * (vv*vv + ww*ww); nus += HydKEJet::nu[p]; n++;
        }
        if(n == 0 || ke <= 0.0) continue;
        cout << "      OGCM: [KE JET] iter " << iter_n << "  " << b.name << " (level " << il << ", " << n << " core cells, max "
             << std::fixed << std::setprecision(1) << smax * u_0 * 100.0 << " cm/s, mean viscosity "
             << std::scientific << std::setprecision(2) << nus / n * u_0 * L_hyd << " m2/s)  % of KE per iteration:";
        for(int q = 0; q < 8; q++) cout << "  " << tn[q] << " " << std::fixed << std::setprecision(2) << 100.0 * t[q] * dt / ke;
        cout << std::defaultfloat << endl;
    }
}
