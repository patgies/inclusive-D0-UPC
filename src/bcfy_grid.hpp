#ifndef BCFY_GRID_HPP
#define BCFY_GRID_HPP

#include <functional>
#include <memory>
#include "interpolation.hpp"

// BCFY c -> D0 fragmentation function D(z_h) at the scale Q(z_h) [GeV],
// from the DGLAP-evolved grid input/BCFY_EKO/bcfy_eko_0000.dat.
std::unique_ptr<Interpolator> MakeBCFYInterpolator(const std::function<double(double)>& Q_of_z);

#endif
