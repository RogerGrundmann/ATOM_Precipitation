#pragma once

#include "Knobs.h"
#include <vector>
#include <cstdlib>
#include <cstddef>

// ======================================================================================
// Scratch state for the HORIZONTAL biharmonic viscosity, HYD_A_H_BIHARM.
//
// A biharmonic operator is not computable from one cell's own derivatives: nabla^4 = the
// Laplacian applied twice, so the outer application needs its NEIGHBOURS' Laplacians. The
// RHS here is evaluated cell by cell, so the inner application has to be a separate pass
// over the grid, and its result has to live somewhere both translation units can see.
//
// It lives HERE, in inline variables, rather than as Array members of cHydrosphereModel,
// deliberately: adding members moves sizeof(cHydrosphereModel), which is the stack-canary
// hazard this tree has already been bitten by once (see CLAUDE.md, "The build hazard").
// Two doubles per cell is ~43 MB at 41x181x361, allocated only when the knob is on.
//
// The inner pass is evaluated on the TIME-LEVEL-n fields vn/wn, not on the running v/w.
// That is a real choice and it is the conservative one: this RK4 is POINTWISE -- all four
// stages are taken at one cell before the sweep moves on -- so a neighbour's v is at a
// stage that depends on the sweep order, and an operator built from it would be
// thread-order dependent in a model already documented as not bit-reproducible under
// OpenMP. vn/wn are written once per iteration by storeIntermediateData3D and are constant
// through the sweep, so this operator is deterministic and sweep-order independent. The
// price is that the biharmonic is lagged by one iteration, which for a small linear
// dissipation is standard.
// ======================================================================================
namespace HydHorizVisc {

// H(v,w): the ANGULAR part of the horizontal vector Laplacian -- the 1/r^2 metric is NOT
// folded in, so the buffer is a pure angular operator and each application's metric factor
// is supplied once, in the RHS coefficient. Applying it twice gives r^4 in the denominator.
inline std::vector<double>        lap_v;
inline std::vector<double>        lap_w;
inline std::vector<unsigned char> ok;      // 1 where the inner pass actually ran
inline int s_jm = 0, s_km = 0;

inline std::size_t idx(int i, int j, int k){
    return (static_cast<std::size_t>(i) * s_jm + j) * s_km + k;
}

// B in m^4/s. DEFAULT ON SINCE 2026-09-30 (user, OCN-METRIC): om_b1e19 = metric 6370 km + RUN_NEUMANN + B 1e19 sin^4-scaled, 1000 from scratch: grid noise 0.515 (shipped 0.549), radial u 2400x below shipped, KE drift 1.59 %; B 3e19 ran away at the surface. The four go together -- set HYD_METRIC_RADIUS=0 HYD_RUN_NEUMANN=0 HYD_A_H_BIHARM=0 HYD_A_H_BIHARM_SCALED=0 to restore the shipped branch.
inline double biharm_strength(){
    static const double b = [](){
        return knob::real(knob::HYD_A_H_BIHARM); }();
    return b;
}

// HYD_A_H_BIHARM_SCALED=<0|1>: scale B by sin(theta)^4 (grid-scaled biharmonic). Default 1 since 2026-09-30 (see above).
inline bool biharm_scaled(){
    static const bool b = [](){
        return knob::on(knob::HYD_A_H_BIHARM_SCALED); }();
    return b;
}

// HYD_A_H_BIHARM_DT_SCALE=<0|1> (default 1 since 2026-12-14, user, OCN-DEEP-BIHARM). B was sized for the SHALLOW
// grid, where one iteration is dt*L_hyd/u_0 = 0.083 s (om_b1e19, L_hyd = 200 m). The explicit damping per iteration
// goes as B*dt*L_hyd/u_0, so in deep mode (L_hyd = 6000 m, 2.5 s per iteration) the same B is 30x stronger per
// iteration: its 2dx e-folding is 0.06 iterations and the run NaN'd at iteration 19. The factor 200/L_hyd holds the
// e-folding in ITERATIONS at the shallow value in every depth mode (deep: B_eff = 3.33e17; 3.3e17 ran 300 clean).
// Set once per time slice by cHydrosphereModel after the depth mode fixes L_hyd. It stays exactly 1.0 in shallow
// mode, and the RHS does not multiply by it then, so the shallow branch is byte-identical.
inline double biharm_dt_scale = 1.0;

}  // namespace HydHorizVisc
