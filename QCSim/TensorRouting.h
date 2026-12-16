#pragma once

#include "TensorFactors.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <utility>
#include <vector>

namespace QC::TensorNetworks::detail
{
// A label exchange or a product of local gates never joins two sites.
// Check the same exact factorizations used at execution. The only dense
// matrix needed for a compact pair is the 4-by-4 gate itself.
inline bool NeedsPairJoin(const Eigen::MatrixXcd &matrix)
{
    if (matrix.rows() != 4 || matrix.cols() != 4)
        return false;
    // Controlled flips violate a necessary product identity.
    if (matrix(0, 0) != 0. && matrix(2, 2) == 0. && matrix(3, 2) != 0.)
        return true;
    int from[2];
    if (ClassifyWirePermutation(matrix, from) || DropSpectator(matrix, 0, nullptr) || DropSpectator(matrix, 1, nullptr))
        return false;
    Eigen::MatrixXcd local[3];
    double gain;
    return !ScaledLocalProduct(matrix, local, gain);
}

// In cap-aware mode a batch can supply its own one-interaction lookahead.
// Single-site gates leave the placement alone. Stop at any other interaction.
template <class Gates, class Map, class Index, class Apply>
void ApplyBatchGate(const Gates &gates, size_t i, const Map &map, bool infer, Index &a, Index &b, Apply apply)
{
    const auto &gate = gates[i];
    const auto sites = map.size();
    if (infer && gate.getQubitsNumber() == 2 && gate.getQubit1() < sites && gate.getQubit2() < sites &&
        std::abs(map[gate.getQubit1()] - map[gate.getQubit2()]) == 1)
        infer = false;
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
            const auto *compact = next.getStructuredGate();
            if (!(compact ? NeedsPairJoin(compact->template DenseMatrix<Eigen::MatrixXcd>(2))
                          : NeedsPairJoin(next.getRawOperatorMatrix())))
                break;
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

// For each possible placement, estimate moving the next pair's left
// endpoint all the way to the right, and vice versa. A swap can grow
// the untouched inner cut by at most d. Compare cap risk first, then
// sum the cubic split costs. The two scans share the placement walk.
template <class Index> class NextPairCost
{
    using Cost = std::pair<bool, double>;
    Index lo, hi;
    double d, cap;
    double left = 1., first = 1., last = 1., right = 1.;
    Cost forward{}, backward{};

    void Add(Cost &cost, double width) const
    {
        cost.first |= width > cap;
        width = std::min(cap, width);
        cost.second += width * width * width;
    }

  public:
    NextPairCost(Index a, Index b, int dim, double limit) : lo(std::min(a, b)), hi(std::max(a, b)), d(dim), cap(limit)
    {
    }

    void Observe(Index cut, double width)
    {
        if (cut == lo - 1)
            left = width;
        if (cut == hi)
            right = width;
        if (cut == lo)
            first = width;
        if (cut == hi - 1)
            last = width;
        if (lo < cut && cut < hi)
            Add(forward, d * width);
        if (lo <= cut && cut < hi - 1)
            Add(backward, d * width);
    }

    template <class Bond> Cost Finish(const Bond &bond, Index begin, Index end)
    {
        // Include unchanged cuts outside the triple and the final join.
        for (Index i = lo - 1; i < begin && i <= hi; ++i)
            Observe(i, bond(i));
        for (Index i = std::max(end, lo - 1); i <= hi; ++i)
            Observe(i, bond(i));
        const bool adjacent = lo + 1 == hi;
        Add(forward, d * std::min(adjacent ? left : d * last, right));
        Add(backward, d * std::min(left, adjacent ? right : d * first));
        return std::min(forward, backward);
    }
};

template <class Index, class Bond>
TriplePlacement EstimateTriplePlacement(const Bond &bond, std::array<Index, 3> sites, Index a, Index b, int d,
                                        double cap, bool structured, bool requireRisk = false)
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
    // Moving a product endpoint just shifts the crossed cuts. Its
    // physical dimension cannot multiply the intervening ranks.
    const bool leftProduct = l == 1. && bond(left) == 1.;
    const bool rightProduct = r == 1. && bond(right - 1) == 1.;
    double gather = 1., preserve = 1.;
    NextPairCost<Index> original(a, b, d, cap), routed(moved(a), moved(b), d, cap);
    const auto record = [&](Index i, double width) {
        const double expanded = factor * bond(i);
        gather = std::max(gather, width);
        preserve = std::max(preserve, expanded);
        original.Observe(i, expanded);
        routed.Observe(i, width);
    };
    for (Index i = left; i < middle - 1; ++i)
    {
        l = leftProduct ? bond(i + 1) : d * std::min(l, bond(i + 1));
        record(i, l);
    }
    for (Index i = right - 1; i > middle; --i)
    {
        r = rightProduct ? bond(i - 1) : d * std::min(r, bond(i - 1));
        record(i, r);
    }
    const double x = factor * bond(middle - 1), y = factor * bond(middle);
    record(middle - 1, std::min(x, d * l));
    record(middle, std::min(y, d * r));

    // Prefer a placement certified to fit. If neither bound fits,
    // a hint may not increase the peak beyond the competing bound.
    if (gather <= cap && preserve > cap)
        return TriplePlacement::Gather;
    if (preserve <= cap && gather > cap)
        return TriplePlacement::Preserve;
    if (gather <= cap && preserve <= cap)
    {
        const auto g = routed.Finish(bond, left, right), p = original.Finish(bond, left, right);
        // A nonadjacent pair can still meet at a cheaper intermediate
        // cut. On the CPU MPS path spend an extra sweep only when the
        // gathered pair has a single possible join and that join is at risk.
        if (requireRisk && (after != 1 || g.first == p.first))
            return TriplePlacement::Automatic;
        if (g != p && (!g.first || !p.first))
            return g < p ? TriplePlacement::Gather : TriplePlacement::Preserve;
    }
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

// Uncomputation can leave a product site between two nontrivial bonds.
// In (left, physical, right) storage its physical slices are proportional.
// This small, approximate test only breaks routing ties. Never use it to
// discard entries or to prove that a split fits.
template <class Tensor> bool ProductRoutingSite(const Tensor &site, int d)
{
    const auto left = site.dimension(0);
    if (site.size() > 64 || left <= 1 || site.size() <= left * d)
        return false;
    const auto *v = site.data();
    int pivot = 0;
    for (int i = 1; i < site.size(); ++i)
        if (std::abs(v[i]) > std::abs(v[pivot]))
            pivot = i;
    const double scale = std::abs(v[pivot]);
    if (!(scale > 0.) || !std::isfinite(scale))
        return false;
    const auto slice = [&](int i) { return (i / left) % d; };
    for (int i = 0; i < site.size(); ++i)
    {
        const auto offset = (slice(i) - slice(pivot)) * left;
        const auto expected = (v[pivot + offset] / v[pivot]) * v[i - offset];
        if (!(std::abs(v[i] - expected) <= 64. * std::numeric_limits<double>::epsilon() * scale))
            return false;
    }
    return true;
}

// Internal bond i joins sites i and i+1. Both exterior bonds have rank one.
template <class Index, class Bond, class Product = bool (*)(Index)>
Index EstimateMeetingPosition(
    const Bond &bond, Index left, Index right, int d, double cap, Index nextA = -1, Index nextB = -1,
    Product product = [](Index) { return false; })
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
    // Equal endpoint widths give the two end meetings the same cubic
    // work. Check that the full prefix and suffix both fit. Moving an
    // interior pair outward then gives its next split a rank-one exterior
    // and may also detach a product site left by uncomputation.
    if (nextA >= 0 && span >= 3 && std::abs(nextA - nextB) == 1 && cap >= d && std::isfinite(cap) && a == b &&
        bond(left) == bond(right - 1) && rank != 0. && advance(bond(left - 1), suffix[0].rank) != 0.)
    {
        if (choice == right - 1 && std::max(nextA, nextB) == right - 1 && bond(right) == 1. && product(right - 1))
            return left;
        if (choice == left && std::min(nextA, nextB) == left + 1 && bond(left - 1) == 1. && product(left + 1))
            return right - 1;
    }
    return choice;
}
} // namespace QC::TensorNetworks::detail
