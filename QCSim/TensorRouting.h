#pragma once

#include <algorithm>
#include <array>
#include <limits>
#include <vector>

namespace QC::TensorNetworks::detail
{
// Internal bond i joins sites i and i+1. Both exterior bonds have rank one.
template <class Index, class Bond>
Index EstimateMeetingPosition(const Bond &bond, Index left, Index right, int d, double cap)
{
    const Index span = right - left;
    if (span <= 1)
        return left;
    const auto cube = [](double x) { return x * x * x; };
    const auto crossing = [&](double endpoint, double cut) {
        return std::max(0., cube(std::min(endpoint, d * cut)) - cube(cut));
    };

    // The rank after an adjacent exchange cannot exceed d times
    // either neighboring rank. Zero denotes a path for which that
    // bound has exceeded the cap at some point. Preserve the cost
    // ordering unless another path can certify every cut fits.
    const auto advance = [&](double previous, double neighbor) {
        const double next = d * std::min(previous, neighbor);
        return next <= cap ? next : 0.;
    };
    const double a = std::max(bond(left - 1), bond(left));
    const double b = std::max(bond(right - 1), bond(right));
    const bool favorRight = bond(right - 1) * bond(right) > bond(left - 1) * bond(left);

    struct Path
    {
        double cost, rank;
    };

    std::array<Path, 128> local;
    std::vector<Path> heap;
    if (span > Index(local.size()))
        heap.resize(span);
    Path *suffix = heap.empty() ? local.data() : heap.data();
    suffix[span - 1] = {0., bond(right)};
    for (Index i = span - 1; i > 0; --i)
        suffix[i - 1] = {suffix[i].cost + crossing(b, bond(left + i)), advance(suffix[i].rank, bond(left + i - 1))};

    double best = std::numeric_limits<double>::infinity(), prefix = 0., rank = bond(left - 1);
    Index choice = left;
    bool certified = false;
    for (Index i = left; i < right; ++i)
    {
        const Path tail = suffix[i - left];
        const bool fits = advance(rank, tail.rank) != 0.;
        if (fits || !certified)
        {
            const double mid = bond(i);
            const double score = cube(mid) + .5 * (prefix + tail.cost) + .05 * (bond(i - 1) * mid * bond(i + 1)) +
                                 1e-6 * (favorRight ? right - 1 - i : i - left);
            if (score < best || fits != certified)
            {
                choice = i;
                best = score;
                certified = fits;
            }
        }
        prefix += crossing(a, bond(i));
        rank = advance(rank, bond(i + 1));
    }
    return choice;
}
} // namespace QC::TensorNetworks::detail
