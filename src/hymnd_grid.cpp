#include "hymnd_grid.hpp"
#include <algorithm>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace {

std::vector<double> ParseDoubles(const std::string& line)
{
    std::vector<double> out;
    std::istringstream iss(line);
    double v;
    while (iss >> v) out.push_back(v);
    return out;
}

std::vector<int> ParseInts(const std::string& line)
{
    std::vector<int> out;
    std::istringstream iss(line);
    int v;
    while (iss >> v) out.push_back(v);
    return out;
}

struct QGridBlock {
    std::vector<double> xgrid;
    std::vector<double> qgrid;
    std::vector<std::vector<double>> values;
};

}

std::unique_ptr<Interpolator> MakeHymnDZInterpolator(
    const std::string& member_file, int pdg_flavor, const std::function<double(double)>& Q_of_z)
{
    std::ifstream in(member_file);
    if (!in) throw std::runtime_error("MakeHymnDZInterpolator: cannot open " + member_file);

    std::string line;
    while (std::getline(in, line)) {
        if (line.compare(0, 3, "---") == 0) break;
    }

    std::vector<QGridBlock> blocks;

    while (std::getline(in, line)) {
        std::vector<double> xgrid = ParseDoubles(line);
        if (xgrid.empty()) break;

        if (!std::getline(in, line))
            throw std::runtime_error("MakeHymnDZInterpolator: truncated Q-grid line in " + member_file);
        std::vector<double> qgrid = ParseDoubles(line);

        if (!std::getline(in, line))
            throw std::runtime_error("MakeHymnDZInterpolator: truncated flavor line in " + member_file);
        std::vector<int> flavors = ParseInts(line);

        int flavor_col = -1;
        for (size_t i = 0; i < flavors.size(); i++) {
            if (flavors[i] == pdg_flavor) { flavor_col = (int)i; break; }
        }
        if (flavor_col < 0)
            throw std::runtime_error("MakeHymnDZInterpolator: flavor id not found in grid " + member_file);

        size_t nx = xgrid.size();
        size_t nq = qgrid.size();
        std::vector<std::vector<double>> values(nx, std::vector<double>(nq));

        for (size_t ix = 0; ix < nx; ix++) {
            for (size_t iq = 0; iq < nq; iq++) {
                if (!std::getline(in, line))
                    throw std::runtime_error("MakeHymnDZInterpolator: truncated value grid in " + member_file);
                std::vector<double> row = ParseDoubles(line);
                if ((int)row.size() <= flavor_col)
                    throw std::runtime_error("MakeHymnDZInterpolator: short value row in " + member_file);
                values[ix][iq] = row[flavor_col];
            }
        }

        std::getline(in, line);

        blocks.push_back({std::move(xgrid), std::move(qgrid), std::move(values)});
    }

    if (blocks.empty())
        throw std::runtime_error("MakeHymnDZInterpolator: no Q subgrids found in " + member_file);

    // all subgrids must share the z grid
    const std::vector<double>& xgrid = blocks.front().xgrid;
    for (const auto& block : blocks)
        if (block.xgrid != xgrid)
            throw std::runtime_error("MakeHymnDZInterpolator: subgrids with different z grids in " + member_file);

    // D(z, Q(z)) at the z nodes, linear in Q; Q clamped to the grid
    const double q_min = blocks.front().qgrid.front(), q_max = blocks.back().qgrid.back();
    std::vector<double> zvals(xgrid.size()), dvals(xgrid.size());
    for (size_t ix = 0; ix < xgrid.size(); ix++) {
        double q = std::min(std::max(Q_of_z(xgrid[ix]), q_min), q_max);
        const QGridBlock* block = nullptr;
        for (const auto& b : blocks)
            if (q >= b.qgrid.front() && q <= b.qgrid.back()) { block = &b; break; }
        if (!block)
            throw std::runtime_error("MakeHymnDZInterpolator: Q not found in any subgrid in " + member_file);

        const std::vector<double>& qgrid = block->qgrid;
        size_t iq_hi = 1;
        while (iq_hi < qgrid.size() - 1 && qgrid[iq_hi] < q) iq_hi++;
        size_t iq_lo = iq_hi - 1;
        double q_lo = qgrid[iq_lo], q_hi = qgrid[iq_hi];
        double t = (q_hi > q_lo) ? (q - q_lo) / (q_hi - q_lo) : 0.0;

        double xf = block->values[ix][iq_lo] * (1.0 - t) + block->values[ix][iq_hi] * t;
        zvals[ix] = xgrid[ix];
        dvals[ix] = xf / zvals[ix];
    }
    return std::unique_ptr<Interpolator>(new Interpolator(zvals, dvals));
}
