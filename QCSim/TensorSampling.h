#pragma once

#include <algorithm>
#include <complex>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>
#include <vector>

namespace QC
{
namespace TensorNetworks
{
// A group of shots shares the same large site tensors while they are still in cache.
template <class Vector, class BondSize>
size_t TensorSampleBlockSize(size_t sites, size_t depth, size_t shots, BondSize bondSize)
{
    constexpr size_t maxBytes = 1024 * 1024;
    if (shots < 16 || depth == sites || sites > maxBytes)
        return 1;
    size_t largestBond = 0;
    for (size_t site = depth ? depth - 1 : 0; site < sites; ++site)
        largestBond = std::max(largestBond, bondSize(site));
    if (largestBond < 32 || largestBond > maxBytes / sizeof(std::complex<double>))
        return 1;
    const size_t bytesPerShot = sizeof(Vector) + sizeof(std::vector<unsigned char>) + sites +
                                (sites - depth) * sizeof(double) + largestBond * sizeof(std::complex<double>);
    return std::max<size_t>(1, std::min({shots, size_t{32}, maxBytes / bytesPerShot}));
}

// Each node holds a normalized left environment for a physical outcome prefix. Reuse is
// confined to this batch. Draw one random value per site in exactly the original shot order.
template <class Vector, class BondSize, class Branches, class Normalize, class Engine, class Draw, class Pick,
          class Emit>
void ForEachTensorSample(size_t sites, size_t shots, BondSize bondSize, Branches branches, Normalize normalize,
                         Engine &rng, Draw draw, Pick pick, Emit emit)
{
    struct Node
    {
        Vector left;
        double probability = -1.;
        unsigned children = 0;
        bool normalized = false;
    };

    // Beyond log2(shots) fairly balanced prefixes seldom recur. Bound the worst-case
    // scratch space as well: the environment size may double from one cut to the next.
    size_t depth = 0, level = 1, remaining = 8 * 1024 * 1024;
    while (depth < sites && level <= shots / 2)
    {
        const size_t children = 2 * level;
        const size_t perChild = remaining / children;
        const size_t dimension = bondSize(depth);
        if (perChild < sizeof(Node) || dimension > (perChild - sizeof(Node)) / sizeof(std::complex<double>))
            break;
        remaining -= children * (sizeof(Node) + dimension * sizeof(std::complex<double>));
        level = children;
        ++depth;
    }
    std::vector<Node> tree;
    if (depth)
    {
        tree.resize(2 * level);
        tree[1].left.setOnes(1, 1);
    }
    // An MPS can resolve a close draw from both projected amplitudes.
    // Pass the prefix itself, even when its zero probability was cached.
    const auto select = [&](double sample, double probability, size_t site, const Vector &left) {
        if constexpr (std::is_invocable_v<Pick, double, double, size_t, const Vector &>)
            return pick(sample, probability, site, left);
        else
            return pick(sample, probability);
    };
    const auto cached = [&](auto &engine, size_t site, Node &parent, Node *children) {
        if (parent.probability < 0.)
            parent.probability = branches(site, parent.left, children[0].left, children[1].left);
        const bool bit = select(draw(engine), parent.probability, site, parent.left);
        Node &child = children[bit];
        if (!child.normalized)
        {
            normalize(site, bit, parent.probability, parent.left, child.left);
            child.normalized = true;
        }
        return bit;
    };
    const auto prefix = [&](auto &engine, auto &bits, Vector &left) {
        size_t node = 1;
        for (size_t site = 0; site < depth; ++site)
        {
            bits[site] = cached(engine, site, tree[node], &tree[2 * node]);
            node = 2 * node + bits[site];
        }
        if (depth < sites)
        {
            if (depth)
                left = tree[node].left;
            else
                left.setOnes(1, 1);
        }
        return node;
    };
    Vector zero, one;
    const auto advance = [&](size_t site, Vector &left, const auto &choose) {
        const double probability = branches(site, left, zero, one);
        const bool bit = select(choose(), probability, site, left);
        Vector &next = bit ? one : zero;
        normalize(site, bit, probability, left, next);
        left.swap(next);
        return bit;
    };

    const size_t block = TensorSampleBlockSize<Vector>(sites, depth, shots, bondSize);
    if (block == 1)
    {
        std::vector<unsigned char> bits(sites);
        Vector left;
        const auto choose = [&]() { return draw(rng); };
        size_t completed = 0;
        const auto ordinary = [&](size_t until) {
            for (; completed < until; ++completed)
            {
                prefix(rng, bits, left);
                for (size_t site = depth; site < sites; ++site)
                    bits[site] = advance(site, left, choose);
                emit(bits);
            }
        };
        // A cat state or a few syndrome bits can leave the same prefixes
        // recurring long past log2(shots). Count the leaves reached by the
        // first real shots, keeping the ordinary loop for broad distributions.
        size_t pairs = 0;
        if (shots >= 256 && depth && sites - depth >= 8)
        {
            ordinary(16);
            size_t used = 0;
            for (size_t i = level; i < 2 * level && used <= 4; ++i)
                used += tree[i].normalized;
            if (used <= 4)
            {
                // Use the rest of the original scratch budget. Allow eight
                // distinct prefixes per remaining site on average, up to 4096.
                size_t largest = 0;
                for (size_t site = depth; site < sites; ++site)
                    largest = std::max(largest, bondSize(site));
                if (largest <= remaining / sizeof(std::complex<double>))
                {
                    const auto bytes = sizeof(Node) + largest * sizeof(std::complex<double>);
                    pairs = std::min(8 * std::min<size_t>(512, sites - depth), remaining / (2 * bytes));
                }
            }
        }
        if (!pairs)
            return ordinary(shots);

        std::vector<Node> tail;
        tail.reserve(2 * pairs); // Appending children must never invalidate their parent.
        for (; completed < shots; ++completed)
        {
            Node *parent = &tree[prefix(rng, bits, left)];
            size_t site = depth;
            for (; site < sites; ++site)
            {
                if (!parent->children)
                {
                    if (tail.size() == 2 * pairs)
                        break;
                    tail.resize(tail.size() + 2);
                    parent->children = static_cast<unsigned>(tail.size());
                }
                Node *children = &tail[parent->children - 2];
                bits[site] = cached(rng, site, *parent, children);
                parent = &children[bits[site]];
            }
            if (site < sites)
                left = parent->left;
            for (; site < sites; ++site)
                bits[site] = advance(site, left, choose);
            emit(bits);
        }
        return;
    }

    std::vector<Vector> left(block);
    std::vector<std::vector<unsigned char>> bits(block, std::vector<unsigned char>(sites));
    std::vector<double> draws((sites - depth) * block);
    for (size_t remainingShots = shots; remainingShots;)
    {
        const size_t count = std::min(remainingShots, block);
        // Generate each shot's draws in order, then visit the unshared suffix site by site.
        // Commit the generator only after the corresponding shots have been emitted.
        auto nextRng = rng;
        for (size_t i = 0; i < count; ++i)
        {
            prefix(nextRng, bits[i], left[i]);
            for (size_t site = depth; site < sites; ++site)
                draws[(site - depth) * block + i] = draw(nextRng);
        }
        for (size_t site = depth; site < sites; ++site)
        {
            const double *siteDraws = draws.data() + (site - depth) * block;
            for (size_t i = 0; i < count; ++i)
                bits[i][site] = advance(site, left[i], [&]() { return siteDraws[i]; });
        }
        for (size_t i = 0; i < count; ++i)
            emit(bits[i]);
        rng = nextRng;
        remainingShots -= count;
    }
}

// Pack the requested logical qubits in caller order. A repeated index repeats the sampled bit.
template <class Key, class Index, class Sample>
std::unordered_map<Key, size_t> TensorSampleCounts(const std::vector<Index> &logicalToPhysical,
                                                   const std::vector<size_t> &qubits, size_t shots, Sample sample)
{
    if constexpr (std::is_same_v<Key, size_t>)
        if (qubits.size() > std::numeric_limits<size_t>::digits)
            throw std::invalid_argument("Use SampleCountsMany for outcomes wider than size_t");
    std::vector<size_t> physical;
    physical.reserve(qubits.size());
    for (size_t q : qubits)
        physical.push_back(static_cast<size_t>(logicalToPhysical.at(q)));
    std::unordered_map<Key, size_t> counts;
    if (shots == 0 || qubits.empty())
        return counts;
    Key key{};
    if constexpr (!std::is_same_v<Key, size_t>)
        key.resize(qubits.size());
    const size_t sites = 1 + *std::max_element(physical.begin(), physical.end());
    // For compact outcomes count directly and build the hash table once.
    // Bound the scratch to 4096 counters and the scan to four entries per shot.
    std::vector<size_t> frequency;
    size_t occupied = 0;
    if constexpr (std::is_same_v<Key, size_t>)
    {
        if (shots >= 128 && physical.size() <= 12 && (size_t{1} << physical.size()) / 4 <= shots)
            frequency.resize(size_t{1} << physical.size());
    }
    sample(sites, [&](const auto &bits) {
        if constexpr (std::is_same_v<Key, size_t>)
        {
            key = 0;
            for (size_t i = 0; i < physical.size(); ++i)
                key |= static_cast<size_t>(bits[physical[i]]) << i;
            if (!frequency.empty())
            {
                occupied += frequency[key]++ == 0;
                return;
            }
        }
        else
            for (size_t i = 0; i < physical.size(); ++i)
                key[i] = bits[physical[i]];
        ++counts[key];
    });
    if constexpr (std::is_same_v<Key, size_t>)
        if (!frequency.empty())
        {
            counts.reserve(occupied);
            for (size_t i = 0; i < frequency.size(); ++i)
                if (frequency[i])
                    counts.emplace(i, frequency[i]);
        }
    return counts;
}
} // namespace TensorNetworks
} // namespace QC
