#pragma once

#include "Knobs.h"
#include "Array.h"
#include "Utils.h"
#include <vector>
#include <algorithm>
#include <cmath>
#include <cstdlib>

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

}  // namespace HydBclMean
