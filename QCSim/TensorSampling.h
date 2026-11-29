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
// Each node holds a normalized left environment for a physical outcome prefix. Reuse is
// confined to this batch. Draw one random value per site in exactly the original shot order.
template <class Vector, class BondSize, class Branches, class Normalize, class Draw, class Emit>
void ForEachTensorSample(size_t sites, size_t shots, BondSize bondSize, Branches branches, Normalize normalize,
                         Draw draw, Emit emit)
{
    struct Node
    {
        Vector left;
        double probability = -1.;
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
    std::vector<unsigned char> bits(sites);
    Vector left, zero, one;
    for (size_t shot = 0; shot < shots; ++shot)
    {
        size_t node = 1;
        for (size_t site = 0; site < depth; ++site)
        {
            Node &parent = tree[node];
            if (parent.probability < 0.)
                parent.probability = branches(site, parent.left, tree[2 * node].left, tree[2 * node + 1].left);
            const bool bit = draw(parent.probability);
            bits[site] = bit;
            node = 2 * node + bit;
            Node &child = tree[node];
            if (!child.normalized)
            {
                normalize(site, bit, parent.probability, parent.left, child.left);
                child.normalized = true;
            }
        }
        if (depth < sites)
        {
            if (depth)
                left = tree[node].left;
            else
                left.setOnes(1, 1);
            for (size_t site = depth; site < sites; ++site)
            {
                const double probability = branches(site, left, zero, one);
                const bool bit = draw(probability);
                bits[site] = bit;
                Vector &next = bit ? one : zero;
                normalize(site, bit, probability, left, next);
                left.swap(next);
            }
        }
        emit(bits);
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
    sample(sites, [&](const auto &bits) {
        if constexpr (std::is_same_v<Key, size_t>)
        {
            key = 0;
            for (size_t i = 0; i < physical.size(); ++i)
                key |= static_cast<size_t>(bits[physical[i]]) << i;
        }
        else
            for (size_t i = 0; i < physical.size(); ++i)
                key[i] = bits[physical[i]];
        ++counts[key];
    });
    return counts;
}
} // namespace TensorNetworks
} // namespace QC
