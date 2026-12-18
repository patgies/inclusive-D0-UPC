#include "bcfy_grid.hpp"
#include "hymnd_grid.hpp"
#include <cstdlib>

namespace {
const char* DefaultGridPath() { return "input/BCFY_EKO/bcfy_eko_0000.dat"; }
const int kCharmPid = 4;
}

std::unique_ptr<Interpolator> MakeBCFYInterpolator(const std::function<double(double)>& Q_of_z)
{
    // BCFY_EKO_FILE: use another grid file.
    const char* path = std::getenv("BCFY_EKO_FILE");
    return MakeHymnDZInterpolator(path ? path : DefaultGridPath(), kCharmPid, Q_of_z);
}
