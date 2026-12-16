#pragma once

#include "StructuredGate.h"

#include <Eigen/Eigen>

#include <algorithm>
#include <array>
#include <complex>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace QC
{
namespace TensorNetworks
{

// A narrow controlled operation can otherwise incur several routing cuts
// before its dense matrix ever reaches the target. Call after validation.
// Only exact tensor support certifies a bit. A rounded probability cannot.
template <class BitOf> bool InactiveControl(const Gates::StructuredGate &gate, const BitOf &bitOf)
{
    const auto &u = gate.matrix;
    const bool fixesZero = u[0] == 1. && u[2] == 0.;
    const bool fixesOne = u[3] == 1. && u[1] == 0.;
    if (fixesZero && fixesOne)
        return true;
    if ((fixesZero || fixesOne) && bitOf(gate.target) == int(fixesOne))
        return true;
    for (size_t j = 0; j < gate.qubits.size(); ++j)
    {
        const int bit = bitOf(gate.qubits[j]);
        if (bit >= 0 && bit != int((gate.controlState >> j) & 1))
            return true;
    }
    return false;
}

// A fixed wire may be removed only if it cannot change on output. Verify
// the off-block entries exactly. The remaining matrix is in the original
// little-endian order and can be an identity, local gate or logical SWAP.
template <class Matrix, class BitOf>
int RestrictedGate(const Matrix &matrix, const BitOf &bitOf, int active[2], Matrix &reduced)
{
    const int d = static_cast<int>(matrix.rows()), n = d == 4 ? 2 : 3;
    // The mask for a column includes every bit that can change on
    // output. A dense gate changing all bits on every input needs no
    // support query.
    int changes[8]{}, alwaysChanged = d - 1;
    for (int c = 0; c < d; ++c)
    {
        for (int r = 0; r < d; ++r)
            if (matrix(r, c) != 0.)
                changes[c] |= r ^ c;
        alwaysChanged &= changes[c];
    }
    if (alwaysChanged == d - 1)
        return -1;
    int fixed = 0, ones = 0;
    for (int j = 0; j < n; ++j)
    {
        if (alwaysChanged & (1 << j))
            continue;
        const int bit = bitOf(j);
        if (bit >= 0)
        {
            fixed |= 1 << j;
            ones |= bit << j;
        }
    }
    // A Fredkin with equal fixed targets is inactive even when the
    // control is unknown. Test the fixed bits together. Releasing any
    // bit enlarges the block, so also check all newly admitted columns.
    while (fixed)
    {
        int keep = fixed;
        for (int c = 0; c < d; ++c)
            if ((c & fixed) == ones)
                keep &= ~changes[c];
        if (keep == fixed)
            break;
        fixed = keep;
        ones &= fixed;
    }
    if (!fixed)
        return -1;
    if (fixed == d - 1)
    {
        const auto z = matrix(ones, ones);
        if (z == 1.)
            return 0;
        active[0] = 0;
        reduced = z * Matrix::Identity(2, 2);
        return 1;
    }
    int index[4], dimension = 0, count = 0;
    for (int j = 0; j < n; ++j)
        if (!(fixed & (1 << j)))
            active[count++] = j;
    for (int j = 0; j < d; ++j)
        if ((j & fixed) == ones)
            index[dimension++] = j;
    reduced.resize(dimension, dimension);
    bool identity = true;
    for (int c = 0; c < dimension; ++c)
        for (int r = 0; r < dimension; ++r)
        {
            reduced(r, c) = matrix(index[r], index[c]);
            identity &= reduced(r, c) == double(r == c);
        }
    return identity ? 0 : count;
}

// The operator of a diagonal or multiplexed gate on many qubits, as a chain of site matrices.
//
// A table with one two-valued index per position is a product of matrices,
//   t[i_0 ... i_(m-1)] = G_0[i_0] G_1[i_1] ... G_(m-1)[i_(m-1)],
// one pair of matrices per position (a tensor train). The sizes of the matrices, the ranks of
// the table, say how much the gate couples the two sides of each cut: a product of one-qubit
// phases has rank one everywhere, a sum of nearest-neighbour couplings rank two, a table without
// structure up to 2^(m/2). Read along the chain, the pairs are the site tensors of the operator:
// a diagonal applies G[s] where the site holds s, and a multiplexed rotation, whose matrix is
// cos(theta/2) 1 - i sin(theta/2) P, takes the cosines and the sines as the two values of one
// more index, sitting at its target. Sites between the qubits of the gate pass the bond on.
//
// Remove exactly idle inputs before decomposition. The relative rounding floor for the
// remaining singular values is independent of the width of the unfolded table.
struct ChainOperator
{
    using Matrix = Eigen::MatrixXcd;
    // The matrices of one site by (output bit, input bit): operators[2 * out + in], each of
    // size (rank of the left bond) x (rank of the right bond). An empty one is zero.
    using Site = std::array<Matrix, 4>;

    Eigen::Index first = 0;
    std::vector<Site> sites;
    // Exactly verified local factors need no virtual bonds.
    std::vector<std::pair<Eigen::Index, Matrix>> local;
    Eigen::Index maxRank = 1;
};

// An active triple is small enough to test its two outer operator
// indices directly. Equal (or opposite) slices share one label. This
// gives an exact two-label train for diagonal gates, CCX and Pauli
// multiplexers without distributing a phase or dropping a weak entry.
// Leave wider operators on the routed path.
inline bool MakeTripleTrain(const Eigen::MatrixXcd &matrix, const std::array<Eigen::Index, 3> &sites,
                            ChainOperator &chain)
{
    std::array<int, 3> order{0, 1, 2};
    std::sort(order.begin(), order.end(), [&](int a, int b) { return sites[a] < sites[b]; });
    const auto entry = [&](int left, int middle, int right) {
        const auto index = [&](int shift) {
            return (((left >> shift) & 1) << order[0]) | (((middle >> shift) & 1) << order[1]) |
                   (((right >> shift) & 1) << order[2]);
        };
        return matrix(index(1), index(0));
    };

    struct End
    {
        int label[4]{}, sign[4]{}, representative[2]{}, width = 0;
    } ends[2];

    for (int side = 0; side < 2; ++side)
    {
        auto &end = ends[side];
        const auto value = [&](int p, int i) { return side ? entry(i / 4, i % 4, p) : entry(p, i % 4, i / 4); };
        for (int p = 0; p < 4; ++p)
        {
            int first = 0;
            while (first < 16 && value(p, first) == 0.)
                ++first;
            if (first == 16)
                continue;
            for (int j = 0; j < end.width; ++j)
            {
                const int ref = end.representative[j];
                const int sign = value(p, first) == value(ref, first) ? 1 : -1;
                int i = 0;
                while (i < 16 && value(p, i) == double(sign) * value(ref, i))
                    ++i;
                if (i == 16)
                {
                    end.label[p] = j;
                    end.sign[p] = sign;
                    break;
                }
            }
            if (!end.sign[p])
            {
                if (end.width == 2)
                    return false;
                end.sign[p] = 1;
                end.label[p] = end.width;
                end.representative[end.width++] = p;
            }
        }
    }

    chain.first = sites[order[0]];
    const auto last = sites[order[2]], middle = sites[order[1]];
    chain.maxRank = std::max(ends[0].width, ends[1].width);
    chain.sites.resize(last - chain.first + 1);
    for (int p = 0; p < 4; ++p)
    {
        for (int side = 0; side < 2; ++side)
        {
            const auto &end = ends[side];
            if (end.sign[p])
            {
                auto &part = (side ? chain.sites.back() : chain.sites.front())[p];
                part = ChainOperator::Matrix::Zero(side ? end.width : 1, side ? 1 : end.width);
                part(end.label[p]) = end.sign[p];
            }
        }
        auto &core = chain.sites[middle - chain.first][p];
        core.resize(ends[0].width, ends[1].width);
        for (int a = 0; a < ends[0].width; ++a)
            for (int b = 0; b < ends[1].width; ++b)
                core(a, b) = entry(ends[0].representative[a], p, ends[1].representative[b]);
    }
    for (auto q = chain.first + 1; q < last; ++q)
        if (q != middle)
        {
            const int width = ends[q > middle].width;
            auto &parts = chain.sites[q - chain.first];
            parts[0] = parts[3] = ChainOperator::Matrix::Identity(width, width);
        }
    return true;
}

namespace TableTrainDetail
{
// The tensor train of `table`, whose index holds position 0 in its highest bit. The ranks may
// not exceed rankLimit.
inline std::vector<std::array<Eigen::MatrixXcd, 2>> DecomposeTable(std::vector<std::complex<double>> table,
                                                                   size_t positions, Eigen::Index rankLimit)
{
    using Matrix = Eigen::MatrixXcd;
    std::vector<std::array<Matrix, 2>> cores(positions);
    Eigen::Index rank = 1;
    // rest(row, col): what remains to be split, rows = (left bond, next bit), row major in the table.
    Eigen::Index cols = static_cast<Eigen::Index>(table.size() / 2);
    Matrix rest = Eigen::Map<Eigen::Matrix<std::complex<double>, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(
        table.data(), 2, cols);
    std::vector<std::complex<double>>().swap(table);
    for (size_t position = 0; position + 1 < positions; ++position)
    {
        const Eigen::JacobiSVD<Matrix, Eigen::ComputeThinU> svd(rest);
        const auto &values = svd.singularValues();
        // At most three active positions need rank at most two, even with
        // every computed nonzero direction. Keep their tiny couplings too.
        const double floor = positions <= 3 ? 0. : values[0] * (4. * std::numeric_limits<double>::epsilon());
        Eigen::Index kept = 0;
        while (kept < values.size() && values[kept] > floor)
            ++kept;
        if (kept == 0)
            kept = 1; // a table of zeros
        if (kept > rankLimit)
            throw std::invalid_argument("The table of this gate couples the chain too strongly for a tensor network: "
                                        "its rank along the chain exceeds the limit");
        for (int bit = 0; bit < 2; ++bit)
        {
            cores[position][bit].resize(rank, kept);
            for (Eigen::Index a = 0; a < rank; ++a)
                cores[position][bit].row(a) = svd.matrixU().row(2 * a + bit).head(kept);
        }
        // Project the original columns, preserving repeated entries exactly and avoiding
        // the large right singular vectors. Move the next bit from columns to rows.
        const Matrix carried = svd.matrixU().leftCols(kept).adjoint() * rest;
        const Eigen::Index half = cols / 2;
        Matrix next(2 * kept, half);
        for (Eigen::Index b = 0; b < kept; ++b)
            for (int bit = 0; bit < 2; ++bit)
                next.row(2 * b + bit) = carried.row(b).segment(bit * half, half);
        rest = std::move(next);
        rank = kept;
        cols = half;
    }
    for (int bit = 0; bit < 2; ++bit)
    {
        cores[positions - 1][bit].resize(rank, 1);
        for (Eigen::Index a = 0; a < rank; ++a)
            cores[positions - 1][bit](a, 0) = rest(2 * a + bit, 0);
    }
    return cores;
}
} // namespace TableTrainDetail

// The chain operator of a diagonal or of a multiplexed rotation. siteOf(qubit) is the position
// of a qubit of the gate in the chain; the qubits must sit at distinct sites.
template <class SiteOf>
ChainOperator MakeChainOperator(const Gates::StructuredGate &gate, const SiteOf &siteOf, Eigen::Index rankLimit,
                                size_t fixed = 0, size_t ones = 0, bool localPhases = false)
{
    using Complex = std::complex<double>;
    using Kind = Gates::StructuredGate::Kind;
    if (gate.kind == Kind::Controlled)
        throw std::invalid_argument("A controlled gate has its own chain operator");
    const bool multiplexed = gate.kind == Kind::MultiplexedRotation;
    // A Z multiplexer is the diagonal with exp(-+ i theta / 2) on the two values of its target.
    const bool channel = multiplexed && gate.axis != Gates::RotationAxis::Z;
    const size_t inputs = gate.qubits.size() + (multiplexed ? 1 : 0);
    if (inputs < 2 || inputs >= std::numeric_limits<size_t>::digits)
        throw std::invalid_argument("A chain operator needs a table on two or more qubits");
    // (site, table bit); the last table bit of a multiplexer is its target.
    std::vector<std::pair<Eigen::Index, unsigned>> positions;
    for (size_t k = 0; k < gate.qubits.size(); ++k)
        positions.emplace_back(static_cast<Eigen::Index>(siteOf(gate.qubits[k])), static_cast<unsigned>(k));
    if (multiplexed)
        positions.emplace_back(static_cast<Eigen::Index>(siteOf(gate.target)),
                               static_cast<unsigned>(gate.qubits.size()));
    std::sort(positions.begin(), positions.end());
    for (size_t p = 1; p < positions.size(); ++p)
        if (positions[p].first == positions[p - 1].first)
            throw std::invalid_argument("Gate qubits must sit at distinct sites");

    // Keep the original table bit numbers, even when the chain order is a
    // permutation of the argument order. Test paired entries for exact equality.
    const size_t selectors = size_t{1} << gate.qubits.size();
    const auto idle = [&](const auto &position) {
        const size_t stride = size_t{1} << position.second;
        if (stride == selectors)
            return false; // rotation target
        if (stride & fixed)
            return true;
        for (size_t base = 0; base < selectors; base += 2 * stride)
            for (size_t i = base; i < base + stride; ++i)
                if ((i & fixed) == ones && (multiplexed ? gate.angles[i] != gate.angles[i + stride]
                                                        : gate.diagonal[i] != gate.diagonal[i + stride]))
                    return false;
        return true;
    };
    const auto first = positions.front();
    positions.erase(std::remove_if(positions.begin(), positions.end(), idle), positions.end());
    if (positions.empty())
        positions.push_back(first); // a constant diagonal still carries its phase or scale
    const size_t tableBits = positions.size(), entries = size_t{1} << tableBits;
    size_t targetMask = 0;
    if (multiplexed)
        for (size_t p = 0; p < tableBits; ++p)
            if (positions[p].second == gate.qubits.size())
                targetMask = size_t{1} << (tableBits - 1 - p);
    // The table in the order of the chain: position 0 in the highest bit of the index.
    std::vector<Complex> ordered(entries);
    for (size_t index = 0; index < entries; ++index)
    {
        if (index & targetMask)
            continue; // both target values are filled from one angle
        size_t source = 0;
        for (size_t p = 0; p < tableBits; ++p)
            source |= ((index >> (tableBits - 1 - p)) & 1) << positions[p].second;
        source = (source & ~fixed) | ones;
        if (!multiplexed)
            ordered[index] = gate.diagonal[source];
        else
        {
            double c, s;
            QC::detail::RotationHalfAngleCosSin(gate.angles[source], c, s);
            ordered[index] = channel ? Complex(c) : Complex(c, -s);
            ordered[index | targetMask] = channel ? Complex(s) : Complex(c, s);
        }
    }
    ChainOperator result;
    if (localPhases && !multiplexed && ordered[0] != Complex{})
    {
        // The first factor carries the common (possibly nonunit) scale.
        // Verify every remaining phase and reconstruct the exact table.
        // Even a tiny conditional phase must follow the general path.
        std::vector<Complex> factors(tableBits);
        bool product = true;
        for (size_t p = 0; product && p < tableBits; ++p)
        {
            const auto v = ordered[entries >> (p + 1)];
            if (std::abs(v) > 2. * std::abs(ordered[0]))
                product = false;
            else
            {
                factors[p] = v / ordered[0];
                product = std::abs(std::norm(factors[p]) - 1.) <= 1E-12;
            }
        }
        for (size_t i = 1; product && i < entries; ++i)
        {
            Complex value = ordered[i & (entries / 2)];
            for (size_t p = 1; p < tableBits; ++p)
                if (i & (entries >> (p + 1)))
                    value *= factors[p];
            product = value == ordered[i];
        }
        if (product || tableBits == 1)
        {
            for (size_t p = 0; p < tableBits; ++p)
            {
                ChainOperator::Matrix factor = ChainOperator::Matrix::Identity(2, 2);
                factor(0, 0) = p == 0 ? ordered[0] : Complex(1.);
                factor(1, 1) = p == 0 ? ordered[entries / 2] : factors[p];
                result.local.emplace_back(positions[p].first, std::move(factor));
            }
            return result;
        }
    }

    const auto cores = TableTrainDetail::DecomposeTable(std::move(ordered), tableBits, rankLimit);
    result.first = positions.front().first;
    const Eigen::Index last = positions.back().first;
    result.sites.resize(static_cast<size_t>(last - result.first + 1));
    size_t next = 0;
    Eigen::Index bond = 1;
    for (Eigen::Index site = result.first; site <= last; ++site)
    {
        ChainOperator::Site &operators = result.sites[static_cast<size_t>(site - result.first)];
        if (positions[next].first != site)
        {
            // not a qubit of the gate: the bond passes through
            operators[0] = operators[3] = ChainOperator::Matrix::Identity(bond, bond);
            continue;
        }
        const auto &core = cores[next];
        if (channel && positions[next].second == gate.qubits.size())
        {
            // cos 1 - i sin P on the target: -iX = [[0, -i], [-i, 0]], -iY = [[0, -1], [1, 0]]
            operators[0] = operators[3] = core[0];
            if (gate.axis == Gates::RotationAxis::X)
                operators[1] = operators[2] = Complex(0., -1.) * core[1];
            else
            {
                operators[1] = -core[1];
                operators[2] = core[1];
            }
        }
        else
        {
            operators[0] = core[0];
            operators[3] = core[1];
        }
        bond = core[0].cols();
        result.maxRank = std::max(result.maxRank, bond);
        ++next;
    }
    return result;
}

template <class SiteOf, class BitOf>
ChainOperator MakeUnitaryTable(const Gates::StructuredGate &gate, const SiteOf &siteOf, Eigen::Index rankLimit,
                               const BitOf &bitOf)
{
    size_t fixed = 0, ones = 0;
    for (size_t j = 0; j < gate.qubits.size(); ++j)
    {
        const int bit = bitOf(siteOf(gate.qubits[j]));
        if (bit < 0)
            continue;
        fixed |= size_t{1} << j;
        ones |= size_t(bit) << j;
    }
    // Admission of a unitary table is independent of the current state.
    // No unfolding can exceed the limit below this width.
    if (fixed && (size_t{1} << (gate.Arity() / 2)) > static_cast<size_t>(rankLimit))
        (void)MakeChainOperator(gate, siteOf, rankLimit);
    return MakeChainOperator(gate, siteOf, rankLimit, fixed, ones, true);
}

} // namespace TensorNetworks
} // namespace QC
