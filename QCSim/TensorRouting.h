#pragma once

#include <algorithm>
#include <array>
#include <limits>
#include <vector>

namespace QC::TensorNetworks::detail
{
// Moving a sparse, deterministic site through a small bond can be
// cheaper than moving a rotated endpoint in the opposite direction.
// Do not use the number of future swaps to overturn that route.
template <class Tensor> bool CheapRoutingSite(const Tensor &site)
{
    if (site.size() > 64)
        return false;
    auto remaining = site.dimension(0);
    for (decltype(remaining) i = 0; i < site.size(); ++i)
        if (site.data()[i] != 0. && --remaining < 0)
            return false;
    return true;
}

// Internal bond i joins sites i and i+1. Both exterior bonds have rank one.
template <class Index, class Bond>
Index EstimateMeetingPosition(const Bond &bond, Index left, Index right, int d, double cap, Index nextA = -1,
                              Index nextB = -1)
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
    bool certified = false, bestAdjacent = false;
    for (Index i = left; i < right; ++i)
    {
        const Path tail = suffix[i - left];
        const bool fits = advance(rank, tail.rank) != 0.;
        if (fits || !certified)
        {
            const double mid = bond(i);
            const double score = cube(mid) + .5 * (prefix + tail.cost) + .05 * (bond(i - 1) * mid * bond(i + 1));
            // Break cost ties only. Favor a second gate sharing one of
            // these endpoints if the two become adjacent and the second
            // cut fits too. Its outer bond on one side is this gate's
            // output, so another factor d bounds its possible rank.
            bool adjacent = false;
            if (fits && nextA >= 0 && bond(left) > 1 && bond(right - 1) > 1 && d * d * std::min(rank, tail.rank) <= cap)
            {
                const auto touches = [&](Index x, Index y) {
                    // Moving the left endpoint right shifts each crossed
                    // site one step left, and conversely on the right.
                    return (x == left && y == (i == left ? i - 1 : i)) ||
                           (x == right && y == (i + 1 == right ? i + 2 : i + 1));
                };
                adjacent = touches(nextA, nextB) || touches(nextB, nextA);
            }
            if (fits != certified || score < best ||
                (score == best && (adjacent != bestAdjacent ? adjacent : favorRight)))
            {
                choice = i;
                best = score;
                bestAdjacent = adjacent;
                certified = fits;
            }
        }
        prefix += crossing(a, bond(i));
        rank = advance(rank, bond(i + 1));
    }
    return choice;
}
} // namespace QC::TensorNetworks::detail
