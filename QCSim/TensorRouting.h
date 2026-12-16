#pragma once

#include <algorithm>
#include <array>
#include <cstdlib>
#include <limits>
#include <vector>

namespace QC::TensorNetworks::detail
{
// In cap-aware mode a batch can supply its own one-interaction lookahead.
// Single-site gates leave the placement alone. Stop at any other interaction.
template <class Gates, class Index, class Apply>
void ApplyBatchGate(const Gates &gates, size_t i, size_t sites, bool infer, Index &a, Index &b, Apply apply)
{
    const auto &gate = gates[i];
    if (infer && a == -1 && b == -1 && gate.getQubitsNumber() >= 2)
    {
        for (size_t j = i + 1; j < gates.size(); ++j)
        {
            const auto &next = gates[j];
            const size_t arity = next.getQubitsNumber();
            if (arity == 1)
                continue;
            if (arity != 2 || next.getQubit1() >= sites || next.getQubit2() >= sites ||
                next.getQubit1() == next.getQubit2())
                break;
            // Both compact and dense gates keep their first two indices here.
            a = static_cast<Index>(next.getQubit1());
            b = static_cast<Index>(next.getQubit2());

            struct ClearHint
            {
                Index &a, &b;

                ~ClearHint()
                {
                    a = b = -1;
                }
            } clear{a, b};

            apply(gate);
            return;
        }
    }
    apply(gate);
}

// Predict the largest cut before truncation for two placements of
// three active sites. A diagonal, controlled or multiplexed gate carries
// at most two labels (four for the density operator). A general gate
// may carry both the input and output physical indices.
enum class TriplePlacement
{
    Automatic,
    Gather,
    Preserve
};

template <class Index, class Bond>
TriplePlacement EstimateTriplePlacement(const Bond &bond, std::array<Index, 3> sites, Index a, Index b, int d,
                                        double cap, bool structured)
{
    std::sort(sites.begin(), sites.end());
    const Index left = sites[0], middle = sites[1], right = sites[2];
    if (right - left <= 2)
        return TriplePlacement::Automatic;
    const auto moved = [&](Index x) {
        if (x == left)
            return middle - 1;
        if (x == right)
            return middle + 1;
        if (left < x && x < middle)
            return x - 1;
        if (middle < x && x < right)
            return x + 1;
        return x;
    };
    const Index before = std::abs(a - b), after = std::abs(moved(a) - moved(b));
    if (before == after)
        return TriplePlacement::Automatic;

    // Each swap changes just one cut, bounded by its two neighbors.
    // The two cuts around the median retain their old widths until
    // the gate acts, when its operator rank also bounds their growth.
    const double factor = structured ? d : d * d;
    double l = bond(left - 1), r = bond(right);
    double gather = 1., preserve = 1.;
    for (Index i = left; i < middle - 1; ++i)
    {
        l = d * std::min(l, bond(i + 1));
        gather = std::max(gather, l);
        preserve = std::max(preserve, factor * bond(i));
    }
    for (Index i = right - 1; i > middle; --i)
    {
        r = d * std::min(r, bond(i - 1));
        gather = std::max(gather, r);
        preserve = std::max(preserve, factor * bond(i));
    }
    const double x = factor * bond(middle - 1), y = factor * bond(middle);
    gather = std::max({gather, std::min(x, d * l), std::min(y, d * r)});
    preserve = std::max({preserve, x, y});

    // Prefer a placement certified to fit. If neither bound fits,
    // a hint may not increase the peak beyond the competing bound.
    if (gather <= cap && preserve > cap)
        return TriplePlacement::Gather;
    if (preserve <= cap && gather > cap)
        return TriplePlacement::Preserve;
    if (after < before && gather <= std::max(cap, preserve))
        return TriplePlacement::Gather;
    if (after > before && preserve <= std::max(cap, gather))
        return TriplePlacement::Preserve;
    return TriplePlacement::Automatic;
}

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
