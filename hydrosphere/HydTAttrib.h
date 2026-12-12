#pragma once

#include <vector>
#include <cstddef>

// ======================================================================================
// HYD_T_ATTRIB, the RK4 split (2026-12-12). The loop-level probe in run_3D_loop charges the
// whole RK4 step as one stage. This splits it into the four parts of rhs_t:
//     rhs_t = pressure_t - transport_t + diffusion_t + dissip_heat_t   (RHS_Hyd_Turb.cpp)
// RHS writes the four terms of the stage it just computed into term[q] (one value per cell,
// overwritten every stage); RK4 reads them straight after each stage at the same cell and adds
// w_s * dt/6 * term to acc[q], w = 1, 2, 2, 1 -- exactly the weights of the update
// t = tn + (k1 + 2k2 + 2k3 + k4) dt/6. Each cell is written only by the thread that owns it, so
// there is no race. acc is the cumulative non-dimensional change of t per cell; the probe takes
// its volume-weighted mean. Lives here, not as model members, for the sizeof hazard (see
// HydHorizViscosity.h). Allocated only when HYD_T_ATTRIB is on; print-only, writes no model field.
// ======================================================================================
namespace hyd_tattrib {
    inline bool on = false;
    constexpr int nterm = 4;          // 0 pressure work, 1 -advection, 2 diffusion, 3 dissipation heating
    inline std::vector<double> term[nterm];
    inline std::vector<double> acc[nterm];
    inline void allocate(std::size_t n){
        for(int q = 0; q < nterm; q++){ term[q].assign(n, 0.0); acc[q].assign(n, 0.0); }
        on = true;
    }
}
