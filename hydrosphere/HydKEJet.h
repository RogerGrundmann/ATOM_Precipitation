#pragma once
// HYD_KE_JET_DIAG (2026-12-15, user: "write the diagnostic and run the probe"; Diag, print-only, default 0).
//
// THC-DECAY: with the setup filter skipped and the barotropic split off, the narrow boundary currents of the
// conveyor IC still lose about half their speed in ~10 deep iterations, and HYD_KE_ATTRIB charges the loss to
// RK4. Advection and Coriolis conserve kinetic energy, so the candidates are the pressure gradient and the
// diffusion -- and the diffusion is ONE number in the shipped v/w budgets. This splits it into
//   rad : the radial part of the shipped Laplacian, (d2v/dr2*exp_2_rm + dv/dr*2/rm*exp_rm)*diffusion_vel_re
//   hor : the rest of the shipped Laplacian (horizontal + metric + u-coupling terms, + cross terms)
//   ext : everything added to diffusion_v/w after that (HYD_A_H, the biharmonic, HYD_NUE_GRAD, ...)
// and charges each term's energy change, sum(v*term_v + w*term_w)*dt / sum(0.5*(v^2+w^2)), in % of the KE per
// iteration, over the JET CORE of four boxes (cells at the box's level whose speed is >= half the box maximum):
// Gulf Stream, Kuroshio, Agulhas at ~83 m, NADW at ~1944 m. Also the mean physical viscosity there,
// diffusion_vel_re*u_0*L_hyd [m2/s]. The terms are those of the LAST RK4 stage of a checkpoint iteration (the
// v/w budget arrays use the same capture). Nothing the model integrates reads these buffers. Not model members
// (sizeof(cHydrosphereModel) and the stack-canary hazard): inline vectors, allocated only when the knob is on.
#include "Knobs.h"
#include <vector>
#include <cstddef>

namespace HydKEJet {
inline std::vector<double> rad_v, rad_w, hor_v, hor_w, ext_v, ext_w, tot_v, tot_w, nu;
inline int s_jm = 0, s_km = 0;
inline bool on(){ static const bool b = knob::on(knob::HYD_KE_JET_DIAG); return b; }
inline std::size_t idx(int i, int j, int k){ return (static_cast<std::size_t>(i) * s_jm + j) * s_km + k; }
inline void ensure(int im, int jm, int km){
    const std::size_t n = static_cast<std::size_t>(im) * jm * km;
    if(rad_v.size() == n) return;
    s_jm = jm; s_km = km;
    for(auto* a : {&rad_v, &rad_w, &hor_v, &hor_w, &ext_v, &ext_w, &tot_v, &tot_w, &nu}) a->assign(n, 0.0);
}
}
