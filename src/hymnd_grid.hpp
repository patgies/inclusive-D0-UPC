#ifndef HYMND_GRID_HPP
#define HYMND_GRID_HPP

#include <functional>
#include <memory>
#include <string>
#include "interpolation.hpp"

std::unique_ptr<Interpolator> MakeHymnDZInterpolator(
    const std::string& member_file, int pdg_flavor, const std::function<double(double)>& Q_of_z);

#endif
