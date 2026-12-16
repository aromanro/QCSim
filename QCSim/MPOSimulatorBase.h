#pragma once

#include "BondDimensionSummary.h"
#include "TensorPauli.h"
#include "TensorSampling.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <mutex>
#include <random>
#include <sstream>
#include <stdexcept>
#include <typeinfo>
#include <utility>
#include <vector>

#include <unsupported/Eigen/CXX11/Tensor>

#include "MPOSimulatorInterface.h"
#include "SingleThreaded.h"

namespace QC
{

namespace TensorNetworks
{

class MPOSimulatorBaseState : public MPOSimulatorStateInterface
{
  public:
    MPOSimulatorBaseState() = default;
    MPOSimulatorBaseState(const MPOSimulatorBaseState &) = default;
    MPOSimulatorBaseState(MPOSimulatorBaseState &&) = default;
    MPOSimulatorBaseState &operator=(const MPOSimulatorBaseState &) = default;
    MPOSimulatorBaseState &operator=(MPOSimulatorBaseState &&) = default;
    virtual ~MPOSimulatorBaseState() = default;

    std::vector<MPOSimulatorInterface::LambdaType> lambdas;
    std::vector<MPOSimulatorInterface::TensorType> gammas;
    // rho = 2^scaleExponent * B[0] B[1] ... B[N-1] (see MPOSimulatorBase)
    int64_t scaleExponent = 0;
};

// As for the MPS simulator, this base class is separated from the actual
// simulator to reduce class complexity. It holds the data structures, the
// initialization functions, the single qubit gate (which is local, so it does
// not need the SVD machinery) and the 'observables': the trace, qubit
// probabilities, basis-state matrix elements and the (costly) reconstruction of
// the full density matrix, used for comparing against other simulators.
//
// Each site is a rank-4 tensor with leg order (leftBond, ket, bra, rightBond).
// As for the MPS simulator, the 'gammas' are NOT the Vidal Gamma tensors, they hold
// B[i] = Gamma[i] Lambda[i] (Hastings' form, see M. B. Hastings, J. Math. Phys. 50, 095207 (2009)),
// the last site has no right lambda, so there B = Gamma. The represented density matrix is the product
//        rho = B[0] B[1] ... B[N-1]   ( = Gamma[0] Lambda[0] Gamma[1] Lambda[1] ... Gamma[N-1] )
// where the physical indices are pairs (ket, bra).
// The lambdas (the operator space singular values on the bonds) are needed only as the left
// environment in the two site SVD, so the two qubit gates never divide by them.
//
// IMPORTANT difference from the MPS simulator: the singular values (lambdas) and the B tensors
// are NOT renormalized after the SVD. The trace is linear in rho, so keeping
// the raw singular values keeps Tr(rho) = 1 to numerical precision under
// unitary evolution when user-requested compression is disabled
// (L2-normalizing the lambdas, as the MPS does to keep <psi|psi> = 1, would
// instead rescale the trace).
// Local nonunitary operations leave the lambdas stale. Queries still contract the exact
// represented operator, but SVD rank decisions require valid environments. The implementation
// uses local QR transport to supply orthonormal environments for a two-site update.
// Between full ReCanonicalize calls the tensors may use a mixed canonical gauge;
// then only the most recently split bond has current Schmidt weights.
//
// Scale: the represented operator is 2^scaleExponent * B[0] ... B[N-1]. The exponent stays 0
// for ordinary unitary evolution. A scalar filter can contribute directly to it; QR
// transport, local filters and splits also move a power of two out of a tensor when
// its largest component leaves [2^-64, 2^64]. Without that, the
// transport piles the norm of every visited site into one tensor (2^-n/2 for a maximally mixed
// chain), and Householder QR silently drops columns whose squared norm underflows: the trace
// of a 1030-qubit maximally mixed chain became 2^-9 after ReCanonicalize. The lambdas only
// weight SVD inputs, so they are rescaled freely and do not enter the exponent. Readers
// rescale their contractions the same way and restore the exponent in the result. Powers of
// two are exact, so nothing changes for ordinary magnitudes.
//
// Compression caveat: limiting the bond dimension or dropping singular values
// is ordinary operator-space MPO truncation. It minimizes a local SVD error, but
// it does not enforce the density-matrix constraints globally. After truncation
// the represented operator can have trace drift, small non-Hermitian components
// and negative eigenvalues. Query functions normalize by the current trace where
// appropriate, but they cannot make a truncated MPO positive semidefinite.
class MPOSimulatorBase : public MPOSimulatorInterface
{
  public:
    struct CanonicalMetadata
    {
        bool valid = true;
        IndexType first = 0, last = 0;
    };

    MPOSimulatorBase() = delete;

    MPOSimulatorBase(size_t N, unsigned int addseed = 0)
        : lambdas(N > 0 ? N - 1 : 0, LambdaType::Ones(1)), gammas(N, TensorType(1, 2, 2, 1))
    {
        if (N == 0)
            throw std::invalid_argument("MPOSimulator requires at least one qubit");

        for (auto &gamma : gammas)
            SetSiteToBasis(gamma, 0); // |0><0|

        if (addseed == 0)
        {
            std::random_device rdl;
            addseed = rdl();
        }

        const uint64_t timeSeed = std::chrono::high_resolution_clock::now().time_since_epoch().count() + addseed;
        std::seed_seq seed{uint32_t(timeSeed & 0xffffffff), uint32_t(timeSeed >> 32)};
        rng.seed(seed);
    }

    MPOSimulatorBase(const MPOSimulatorBase &) = default;
    MPOSimulatorBase(MPOSimulatorBase &&) = default;
    MPOSimulatorBase &operator=(const MPOSimulatorBase &) = default;
    MPOSimulatorBase &operator=(MPOSimulatorBase &&) = default;

    // Seeds the engine with the value itself. A std::seed_seq costs about ten
    // microseconds per call, too much for callers that reseed for every shot.
    void SetSeed(uint64_t theSeed)
    {
        rng.seed(theSeed);
    }

    size_t getNrQubits() const override
    {
        return gammas.size();
    }

    void Clear() override
    {
        InvalidateTraceBoundaries();
        scaleExponent = 0;
        canonicalFormValid = true;
        centerFirst = centerLast = 0;
        const size_t szm1 = lambdas.size();
        for (size_t i = 0; i < szm1; ++i)
        {
            gammas[i].resize(1, 2, 2, 1);
            SetSiteToBasis(gammas[i], 0);

            lambdas[i].resize(1);
            lambdas[i](0) = 1.;
            bondDimensions.Update(i, 1);
        }

        gammas[szm1].resize(1, 2, 2, 1);
        SetSiteToBasis(gammas[szm1], 0);
    }

    void InitOnesState() override
    {
        InvalidateTraceBoundaries();
        scaleExponent = 0;
        canonicalFormValid = true;
        centerFirst = centerLast = 0;
        const size_t szm1 = lambdas.size();
        for (size_t i = 0; i < szm1; ++i)
        {
            gammas[i].resize(1, 2, 2, 1);
            SetSiteToBasis(gammas[i], 1);

            lambdas[i].resize(1);
            lambdas[i](0) = 1.;
            bondDimensions.Update(i, 1);
        }

        gammas[szm1].resize(1, 2, 2, 1);
        SetSiteToBasis(gammas[szm1], 1);
    }

    void setToQubitState(IndexType q) override
    {
        if (q < 0 || q >= static_cast<IndexType>(gammas.size()))
            throw std::invalid_argument("Qubit index out of bounds");
        Clear();

        SetSiteToBasis(gammas[q], 1);
    }

    void setToBasisState(size_t State) override
    {
        constexpr size_t stateBits = std::numeric_limits<size_t>::digits;
        if (gammas.size() < stateBits && State >= (size_t{1} << gammas.size()))
            throw std::invalid_argument("Basis state is outside the MPO register");

        Clear();

        size_t pos = 0;
        while (State)
        {
            if (State & 1)
                SetSiteToBasis(gammas[pos], 1);

            State >>= 1;
            ++pos;
        }
    }

    void setToBasisState(const std::vector<bool> &State) override
    {
        if (State.size() > gammas.size())
            throw std::invalid_argument("Basis state has more bits than the MPO register");

        Clear();

        for (size_t i = 0; i < State.size(); ++i)
            if (State[i])
                SetSiteToBasis(gammas[i], 1);
    }

    // rho = sum_k prob_k |state_k><state_k|, with the basis states given as bit
    // masks (bit i is qubit i). The probabilities are normalized so Tr(rho) = 1.
    void setToMixtureOfBasisStates(const std::vector<std::pair<size_t, double>> &mixture) override
    {
        const size_t nrQubits = gammas.size();
        constexpr size_t stateBits = std::numeric_limits<size_t>::digits;

        std::vector<std::pair<std::vector<bool>, double>> bitMixture;
        bitMixture.reserve(mixture.size());

        for (const auto &[state, prob] : mixture)
        {
            if (!std::isfinite(prob))
                throw std::invalid_argument("Mixture weights must be finite");
            if (prob <= 0.)
                continue;
            if (nrQubits < stateBits && state >= (size_t{1} << nrQubits))
                continue;

            std::vector<bool> bits(nrQubits, false);
            size_t s = state;
            for (size_t i = 0; i < nrQubits && i < stateBits; ++i)
            {
                bits[i] = (s & 1) == 1;
                s >>= 1;
            }
            bitMixture.emplace_back(std::move(bits), prob);
        }

        setToMixtureOfBasisStates(bitMixture);
    }

    // rho = sum_k prob_k |state_k><state_k|, with the basis states given as bit
    // vectors. The probabilities are normalized so Tr(rho) = 1.
    //
    // Each distinct bit string has one path of diagonal physical entries.
    // Small lists keep a separate bond label per term. Larger lists share
    // identical prefixes and suffixes and store the weights where they meet.
    void setToMixtureOfBasisStates(const std::vector<std::pair<std::vector<bool>, double>> &mixture) override
    {
        const size_t nrQubits = gammas.size();

        // Validate the complete input before building replacement storage. Oversized
        // bit vectors describe out-of-range states and, like out-of-range integer
        // states, are ignored. Shorter vectors are zero-extended.
        double maxWeight = 0.;
        for (const auto &[state, prob] : mixture)
        {
            if (!std::isfinite(prob))
                throw std::invalid_argument("Mixture weights must be finite");
            if (prob > 0. && state.size() <= nrQubits)
                maxWeight = std::max(maxWeight, prob);
        }

        if (maxWeight <= 0.)
            throw std::invalid_argument("Mixture must contain at least one valid positive weight");

        // Scale by the largest usable weight before accumulation. This keeps both
        // subnormal-only and near-DBL_MAX mixtures normalizable without underflowing
        // the total to zero or overflowing it to infinity.
        std::map<std::vector<bool>, double> merged;
        double total = 0.;
        for (const auto &[state, prob] : mixture)
        {
            if (prob <= 0. || state.size() > nrQubits)
                continue;

            std::vector<bool> bits(nrQubits, false);
            for (size_t i = 0; i < state.size(); ++i)
                bits[i] = state[i];

            const double scaledWeight = prob / maxWeight;
            merged[bits] += scaledWeight;
            total += scaledWeight;
        }

        if (merged.empty() || !std::isfinite(total) || total <= 0.)
            throw std::invalid_argument("Mixture must contain at least one valid positive weight");

        const IndexType nrTerms = static_cast<IndexType>(merged.size());

        std::vector<std::vector<bool>> states;
        std::vector<double> probs;
        states.reserve(merged.size());
        probs.reserve(merged.size());
        for (const auto &[state, prob] : merged)
        {
            states.push_back(state);
            probs.push_back(prob / total); // normalize so Tr(rho) = 1
        }

        // Build the complete replacement before mutating the simulator, so invalid
        // input and allocation failures leave the existing state untouched.
        std::vector<LambdaType> newLambdas(lambdas.size());
        std::vector<TensorType> newGammas(nrQubits);
        const bool shared = nrTerms >= 16;
        IndexType center = 0;
        if (shared)
            center = BuildSharedMixture(states, probs, newGammas, newLambdas);
        else
        {
            for (auto &bond : newLambdas)
                bond = LambdaType::Ones(nrTerms);
            for (size_t i = 0; i < nrQubits; ++i)
            {
                auto &gamma = newGammas[i];
                gamma.resize(i == 0 ? 1 : nrTerms, 2, 2, i + 1 == nrQubits ? 1 : nrTerms);
                gamma.setZero();
                for (IndexType k = 0; k < nrTerms; ++k)
                {
                    const int bit = states[k][i] ? 1 : 0;
                    gamma(i == 0 ? 0 : k, bit, bit, i + 1 == nrQubits ? 0 : k) = i == 0 ? probs[k] : 1.;
                }
            }
        }

        lambdas.swap(newLambdas);
        bondDimensions.Refresh(lambdas);
        gammas.swap(newGammas);
        scaleExponent = 0;
        InvalidateCanonicalForm();
        if (shared)
            centerFirst = centerLast = center;
    }

    void setLimitBondDimension(IndexType chival) override
    {
        if (chival <= 0)
            throw std::invalid_argument("Bond dimension limit must be positive");

        limitSize = true;
        chi = chival;
    }

    void setLimitEntanglement(double svdThreshold) override
    {
        if (!std::isfinite(svdThreshold) || svdThreshold < 0.)
            throw std::invalid_argument("Singular-value threshold must be finite and non-negative");

        limitEntanglement = true;
        singularValueThreshold = svdThreshold;
    }

    void dontLimitBondDimension() override
    {
        limitSize = false;
    }

    void dontLimitEntanglement() override
    {
        limitEntanglement = false;
    }

    bool setTruncationMode(TruncationMode mode) override
    {
        switch (mode)
        {
        case TruncationMode::RelativeToMax:
        case TruncationMode::DiscardedWeight:
            truncationMode = mode;
            return true;
        default:
            throw std::invalid_argument("Unrecognized truncation mode");
        }
    }

    TruncationMode getTruncationMode() const override
    {
        return truncationMode;
    }

    void SetMultithreading(bool enable = true) override
    {
        enableMultithreading = enable;
    }

    bool GetMultithreading() const override
    {
        return enableMultithreading;
    }

    bool setKrausCompletenessCheck(KrausCompletenessCheck mode) override
    {
        switch (mode)
        {
        case KrausCompletenessCheck::Ignore:
        case KrausCompletenessCheck::Warn:
        case KrausCompletenessCheck::Strict:
            krausCompletenessCheck = mode;
            return true;
        default:
            throw std::invalid_argument("Unrecognized Kraus completeness check mode");
        }
    }

    KrausCompletenessCheck getKrausCompletenessCheck() const override
    {
        return krausCompletenessCheck;
    }

    void setRestoreTraceAfterTruncation(bool enable) override
    {
        restoreTraceAfterTruncation = enable;
    }

    bool getRestoreTraceAfterTruncation() const override
    {
        return restoreTraceAfterTruncation;
    }

    void setHermitizeAfterTruncation(bool enable) override
    {
        hermitizeAfterTruncation = enable;
    }

    bool getHermitizeAfterTruncation() const override
    {
        return hermitizeAfterTruncation;
    }

    void RestoreTrace() override
    {
        const std::complex<double> tr = Trace();
        if (!HasSafelyPositiveTrace(tr))
            throw std::runtime_error("Cannot restore trace of an MPO operator whose trace is not safely positive");

        ScaleSite(canonicalFormValid ? 0 : centerFirst, 1. / tr);
    }

    std::complex<double> Trace() const override
    {
        return TraceWithScale().Absolute();
    }

    std::complex<double> TraceOfSquare() const override
    {
        // the environment matrix products are parallelized by Eigen
        std::complex<double> result;
        RunMaybeSingleThreaded(enableMultithreading, [&]() { result = TraceOfSquareImpl(); });

        return result;
    }

    std::complex<double> TraceOfSquareImpl(std::complex<double> normalizer = 1.) const
    {
        const size_t n = gammas.size();
        if (n == 0)
            return 0.;

        MatrixClass env = MatrixClass::Ones(1, 1);
        int64_t exponent = 2 * scaleExponent;

        for (size_t q = 0; q < n; ++q)
        {
            const auto &g = gammas[q];
            const IndexType R = g.dimension(3);
            MatrixClass next = MatrixClass::Zero(R, R);

            for (IndexType ket = 0; ket < 2; ++ket)
                for (IndexType bra = 0; bra < 2; ++bra)
                {
                    const auto Gkb = MapSiteSlice(g, ket, bra);
                    const auto Gbk = MapSiteSlice(g, bra, ket);
                    next.noalias() += Gkb.transpose() * env * Gbk;
                }

            // the lambdas are already included in the B tensors
            env = std::move(next);
            RescaleIfOutOfRange(env, exponent);
        }

        // Raw Tr(rho^2) and the squared trace can both overflow even though
        // their quotient is one. Cancel binary exponents before conversion.
        const int e = OutOfRangeExponent(std::abs(normalizer));
        const auto mantissa = ScaleByPowerOfTwo(normalizer, -e);
        return ScaleByPowerOfTwo(env(0, 0) / (mantissa * mantissa), exponent - 2 * e);
    }

    double Purity() const override
    {
        const std::complex<double> tr = Trace();
        if (!HasSafelyPositiveTrace(tr))
            throw std::runtime_error("Cannot compute purity of an MPO operator whose trace is not safely positive");

        double result = 0.;
        RunMaybeSingleThreaded(enableMultithreading, [&]() { result = TraceOfSquareImpl(tr).real(); });
        return result;
    }

    double HermiticityResidual() const override
    {
        if (gammas.empty())
            return 0.;
        // QR the difference MPO itself. Subtracting two squared norms would lose
        // sensitivity near Hermiticity and cannot support the default 1e-10 test.
        auto difference = gammas;
        auto bonds = lambdas;
        std::vector<TensorType> negativeAdjoint;
        negativeAdjoint.reserve(gammas.size());
        for (const auto &gamma : gammas)
            negativeAdjoint.emplace_back(AdjointSite(gamma));
        for (IndexType i = 0; i < negativeAdjoint[0].size(); ++i)
            negativeAdjoint[0].data()[i] *= -1.;
        AddState(bonds, difference, negativeAdjoint);
        double residual = 0.;
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            MatrixClass transfer = MatrixClass::Ones(1, 1);
            int64_t exponent = scaleExponent;
            for (const auto &gamma : difference)
            {
                const IndexType R = gamma.dimension(3), rows = transfer.rows();
                const Eigen::Map<const MatrixClass> site(gamma.data(), gamma.dimension(0), 4 * R);
                MatrixClass expanded = transfer * site;
                // keep the QR input in range: the transfer accumulates the norm of the sweep
                RescaleIfOutOfRange(expanded, exponent);
                const Eigen::Map<const MatrixClass> matrix(expanded.data(), 4 * rows, R);
                Eigen::HouseholderQR<MatrixClass> qr(matrix);
                transfer = qr.matrixQR().topRows(std::min(4 * rows, R)).template triangularView<Eigen::Upper>();
            }
            residual = std::ldexp(transfer.stableNorm(), ClampExponent(exponent));
        });
        return residual;
    }

    bool IsHermitian(double eps = 1E-10) const override
    {
        return HermiticityResidual() < eps;
    }

    MatrixClass PartialTrace(const std::vector<IndexType> &keepQubits) const override
    {
        const size_t nrQubits = getNrQubits();
        const size_t numKeep = keepQubits.size();
        if (numKeep > nrQubits)
            throw std::invalid_argument("Keep qubits set size exceeds total qubits");

        std::vector<bool> isKept(nrQubits, false);
        for (IndexType q : keepQubits)
        {
            if (q < 0 || static_cast<size_t>(q) >= nrQubits)
                throw std::invalid_argument("Qubit index out of bounds");
            if (isKept[static_cast<size_t>(q)])
                throw std::invalid_argument("Duplicate qubit index in keepQubits");
            isKept[static_cast<size_t>(q)] = true;
        }

        const size_t dimA = CheckedDensityMatrixDimension(numKeep);
        const std::complex<double> tr = Trace();
        RequireNormalizableTrace(tr);
        if (numKeep == 0)
            return MatrixClass::Ones(1, 1);

        // After the first retained site the gap is a square matrix, so the products with it are matrix
        // products, which Eigen parallelizes: they run under the guard, unlike the vector contractions.
        MatrixClass rhoA(dimA, dimA);
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            // Absorb traced segments once, including gaps between retained sites.
            // Reuse prefix vectors along the output tree: temporary storage stays
            // polynomial in bond dimension, even for the largest dense result.
            MatrixClass gap = MatrixClass::Ones(1, 1);
            // each rescale of the gap scales exactly one factor of every output element
            int64_t exponent = scaleExponent;
            std::vector<std::array<MatrixClass, 4>> reduced;
            std::vector<size_t> orderedPositions;
            for (size_t q = 0; q < nrQubits; ++q)
            {
                if (!isKept[q])
                {
                    gap = (gap * SiteTraceMatrix(q)).eval();
                    RescaleIfOutOfRange(gap, exponent);
                    continue;
                }
                reduced.emplace_back();
                for (int bra = 0; bra < 2; ++bra)
                    for (int ket = 0; ket < 2; ++ket)
                        reduced.back()[ket + 2 * bra].noalias() = gap * SiteSelectMatrix(q, ket, bra);
                const IndexType R = gammas[q].dimension(3);
                gap = MatrixClass::Identity(R, R);
                orderedPositions.push_back(
                    static_cast<size_t>(std::find(keepQubits.begin(), keepQubits.end(), q) - keepQubits.begin()));
            }
            for (auto &last : reduced.back())
                last = (last * gap).eval();
            std::vector<MatrixClass> prefix(reduced.size() + 1);
            prefix[0] = MatrixClass::Ones(1, 1);
            // A retained prefix can overflow before reaching a compensating site.
            // Unlike a traced gap its exponent belongs to one path through the tree.
            auto expand = [&](auto &&self, size_t depth, size_t row, size_t col, int64_t power) -> void {
                if (depth == reduced.size())
                {
                    rhoA(row, col) = ScaleByPowerOfTwo(prefix[depth](0, 0), power) / tr;
                    return;
                }
                for (size_t physical = 0; physical < 4; ++physical)
                {
                    prefix[depth + 1].noalias() = prefix[depth] * reduced[depth][physical];
                    auto nextPower = power;
                    if (depth + 1 < reduced.size())
                        RescaleIfOutOfRange(prefix[depth + 1], nextPower);
                    self(self, depth + 1, row | ((physical & 1) << orderedPositions[depth]),
                         col | ((physical >> 1) << orderedPositions[depth]), nextPower);
                }
            };
            expand(expand, 0, 0, 0, exponent);
        });
        return rhoA;
    }

    std::complex<double> HilbertSchmidtOverlap(const MPOSimulatorInterface &other) const override
    {
        const size_t n = getNrQubits();
        if (other.getNrQubits() != n)
            throw std::invalid_argument("MPO register sizes do not match");
        const auto tr1 = Trace(), tr2 = other.Trace();
        RequireNormalizableTrace(tr1);
        RequireNormalizableTrace(tr2);

        const auto *otherBase = dynamic_cast<const MPOSimulatorBase *>(&other);
        if (!otherBase)
        {
            // A decorator knows its logical mapping and can align a copy with this
            // physical chain. Conjugation reverses the inner-product arguments.
            return std::conj(other.OverlapWithPhysicalChain(*this));
        }

        if (n == 0)
            return 0.;

        MatrixClass env = MatrixClass::Ones(1, 1);
        int64_t exponent = scaleExponent + otherBase->scaleExponent;

        // the environment matrix products are parallelized by Eigen
        RunMaybeSingleThreaded(enableMultithreading, [&]() {
            for (size_t q = 0; q < n; ++q)
            {
                const auto &g1 = gammas[q];
                const auto &g2 = otherBase->gammas[q];

                const IndexType R1 = g1.dimension(3);
                const IndexType R2 = g2.dimension(3);

                MatrixClass next = MatrixClass::Zero(R1, R2);

                for (IndexType ket = 0; ket < 2; ++ket)
                    for (IndexType bra = 0; bra < 2; ++bra)
                    {
                        const auto G1 = MapSiteSlice(g1, ket, bra);
                        const auto G2 = MapSiteSlice(g2, ket, bra);
                        next.noalias() += G1.adjoint() * env * G2;
                    }

                // the lambdas are already included in the B tensors
                env = std::move(next);
                RescaleIfOutOfRange(env, exponent);
            }
        });

        const int e1 = OutOfRangeExponent(std::abs(tr1)), e2 = OutOfRangeExponent(std::abs(tr2));
        const auto denominator = std::conj(ScaleByPowerOfTwo(tr1, -e1)) * ScaleByPowerOfTwo(tr2, -e2);
        return ScaleByPowerOfTwo(env(0, 0) / denominator, exponent - e1 - e2);
    }

    double FidelityWithStatevector(const VectorClass &psi) const override
    {
        const size_t nrQubits = getNrQubits();
        const size_t dim = CheckedStatevectorDimension(nrQubits);
        if (psi.size() < 0 || static_cast<size_t>(psi.size()) != dim)
            throw std::invalid_argument("Statevector dimension does not match the register");

        const std::complex<double> tr = Trace();
        RequireNormalizableTrace(tr);
        // Preserve the cheap path for basis states and other sparse vectors.
        // Dense vectors stop this scan early and use the contraction below.
        const auto nonzero = CollectSparseStatevector(psi);
        if (nonzero.size() <= sparseStatevectorLimit)
            return FidelityWithSparseStatevector(nonzero, tr);
        // Apply the MPO to the dense vector. At step q, low bits are output
        // ket bits and high bits are uncontracted input bra bits: 2^N entries
        // per open bond rather than 4^N separately contracted matrix elements.
        MatrixClass current = psi;
        for (size_t q = 0; q < nrQubits; ++q)
        {
            const auto &gamma = gammas[q];
            const IndexType L = gamma.dimension(0), R = gamma.dimension(3);
            const size_t bit = size_t{1} << q;
            if (dim > static_cast<size_t>(std::numeric_limits<IndexType>::max()) / sizeof(std::complex<double>) /
                          static_cast<size_t>(R))
                throw std::length_error("MPO-statevector contraction workspace is too large");
            MatrixClass next = MatrixClass::Zero(static_cast<IndexType>(dim), R);
            for (IndexType r = 0; r < R; ++r)
                for (IndexType l = 0; l < L; ++l)
                    for (IndexType bra = 0; bra < 2; ++bra)
                        for (IndexType ket = 0; ket < 2; ++ket)
                        {
                            const auto value = gamma(l, ket, bra, r);
                            if (value == std::complex<double>{})
                                continue;
                            for (size_t high = 0; high < dim; high += 2 * bit)
                                next.col(r).segment(high + ket * bit, bit) +=
                                    value * current.col(l).segment(high + bra * bit, bit);
                        }
            current = std::move(next);
        }
        return std::clamp((ScaleByPowerOfTwo(psi.dot(current.col(0)), scaleExponent) / tr).real(), 0., 1.);
    }

    std::complex<double> UnnormalizedExpectationValue(const std::string &pauliString) const override
    {
        ValidatePauliString(pauliString, gammas.size());
        return ContractPauliChain(&pauliString);
    }

    std::complex<double> ExpectationValue(const std::string &pauliString) const override
    {
        const auto num = UnnormalizedExpectationValue(pauliString);
        const auto trace = Trace();
        RequireNormalizableTrace(trace);
        return num / trace;
    }

    std::vector<std::complex<double>> ExpectationValues(const std::vector<std::string> &paulis,
                                                        bool normalized = true) const
    {
        std::vector<std::complex<double>> result;
        result.reserve(paulis.size());
        if (paulis.empty())
            return result;
        const size_t n = gammas.size();
        for (const auto &pauli : paulis)
            ValidatePauliString(pauli, n);

        size_t bytes = 2 * (n + 1) * sizeof(ScaledObservableEnvironment);
        for (const auto &gamma : gammas)
        {
            if (bytes > ObservableCacheBytes)
                break;
            bytes += sizeof(std::complex<double>) * (gamma.dimension(0) + gamma.dimension(3));
        }
        if (paulis.size() == 1 || bytes > ObservableCacheBytes)
        {
            const auto trace = normalized ? Trace() : std::complex<double>(1.);
            if (normalized)
                RequireNormalizableTrace(trace);
            for (const auto &pauli : paulis)
                result.push_back(ContractPauliChain(&pauli) / trace);
            return result;
        }

        const auto guard = PrepareBoundaries(n, 0);
        const auto &prefix = boundaries.prefix, &suffix = boundaries.suffix;
        const auto trace = ScaleByPowerOfTwo(prefix[n].value(0, 0), scaleExponent + prefix[n].exponent);
        if (normalized)
            RequireNormalizableTrace(trace);
        MatrixClass left, next;
        for (const auto &pauli : paulis)
        {
            size_t first = 0, last = n;
            while (first < n && CanonicalPauli(pauli[first]) == 'I')
                ++first;
            if (first == n)
            {
                result.push_back(normalized ? std::complex<double>(1.) : trace);
                continue;
            }
            while (CanonicalPauli(pauli[last - 1]) == 'I')
                --last;
            left = prefix[first].value;
            int64_t exponent = scaleExponent + prefix[first].exponent;
            for (size_t q = first; q < last; ++q)
            {
                ContractPauliSite(q, CanonicalPauli(pauli[q]), left, next);
                RescaleIfOutOfRange(next, exponent);
                left.swap(next);
            }
            const auto value = (left.array() * suffix[last].value.transpose().array()).sum();
            const auto raw = ScaleByPowerOfTwo(value, exponent + suffix[last].exponent);
            result.push_back(normalized ? raw / trace : raw);
        }
        return result;
    }

    double GetProbability(IndexType qubit, bool zeroVal = true) const override
    {
        if (qubit < 0 || qubit >= static_cast<IndexType>(gammas.size()))
            throw std::invalid_argument("Qubit index out of bounds");

        int64_t exponent;
        const auto weights = LocalWeights(qubit, exponent);
        const auto total = MeasurementTotal(weights);
        RequireMeasurementTrace(total, exponent);
        return ClampProbability((weights[zeroVal ? 0 : 1] / total).real());
    }

    // samples a full computational basis outcome from the density matrix populations without
    // collapsing the state, by sampling qubit after qubit conditioned on the previous outcomes
    std::unordered_map<IndexType, bool> MeasureNoCollapse() override
    {
        const IndexType n = static_cast<IndexType>(gammas.size());
        if (n == 0)
            return {};

        return MeasureNoCollapseUpTo(n - 1);
    }

    bool setSamplingMode(SamplingMode mode)
    {
        switch (mode)
        {
        case SamplingMode::Automatic:
        case SamplingMode::Dense:
        case SamplingMode::Sparse:
            samplingMode = mode;
            return true;
        default:
            throw std::invalid_argument("Unrecognized MPO sampling mode");
        }
    }

    SamplingMode getSamplingMode() const
    {
        return samplingMode;
    }

    // Both values explicitly select a draw order. The boolean getter
    // reports a forced sparse mode, not the result of an automatic choice.
    void setSparseSampling(bool enable)
    {
        samplingMode = enable ? SamplingMode::Sparse : SamplingMode::Dense;
    }

    bool getSparseSampling() const
    {
        return samplingMode == SamplingMode::Sparse;
    }

    std::unordered_map<IndexType, bool> MeasureNoCollapse(const std::set<IndexType> &qubits) override
    {
        if (qubits.empty())
            return {};
        for (const IndexType qubit : qubits)
            if (qubit < 0 || qubit >= static_cast<IndexType>(gammas.size()))
                throw std::invalid_argument("Qubit index out of bounds");

        std::unordered_map<IndexType, bool> res;
        if (UseSparseSampling(qubits.size(), static_cast<size_t>(*qubits.rbegin()) + 1))
        {
            const std::vector<size_t> sites(qubits.begin(), qubits.end());
            ForEachSample(sites.size(), 1, sites.data(), [&](const auto &bits) {
                for (size_t i = 0; i < sites.size(); ++i)
                    res.emplace(static_cast<IndexType>(sites[i]), bits[i] != 0);
            });
            return res;
        }
        const auto sampled = MeasureNoCollapseUpTo(*qubits.crbegin());
        for (const IndexType qubit : qubits)
        {
            const auto it = sampled.find(qubit);
            if (it != sampled.end())
                res[qubit] = it->second;
        }

        return res;
    }

    // the impl works directly on the physical chain, so there's nothing to move here;
    // the qubit reordering is handled by the MPOSimulator decorator
    void MoveAtBeginningOfChain(const std::set<IndexType> &qubits) override
    {
        for (const IndexType qubit : qubits)
            if (qubit < 0 || qubit >= static_cast<IndexType>(gammas.size()))
                throw std::invalid_argument("Qubit index out of bounds");

        // do nothing, it's here just to provide an implementation
    }

    std::complex<double> getBasisStateMatrixElement(size_t row, size_t col) const override
    {
        const size_t nrQubits = getNrQubits();

        std::vector<bool> rowState(nrQubits, false);
        std::vector<bool> colState(nrQubits, false);

        for (size_t i = 0; i < nrQubits; ++i)
        {
            rowState[i] = (row & 1) == 1;
            row >>= 1;
        }

        for (size_t i = 0; i < nrQubits; ++i)
        {
            colState[i] = (col & 1) == 1;
            col >>= 1;
        }

        return getBasisStateMatrixElement(rowState, colState);
    }

    std::complex<double> getBasisStateMatrixElement(const std::vector<bool> &row,
                                                    const std::vector<bool> &col) const override
    {
        const size_t nrQubits = getNrQubits();
        if (nrQubits == 0)
            return 0.;

        return ContractChain([this, &row, &col](IndexType q) {
            const int ket = (static_cast<size_t>(q) < row.size() && row[q]) ? 1 : 0;
            const int bra = (static_cast<size_t>(q) < col.size() && col[q]) ? 1 : 0;
            return SiteSelectMatrix(q, ket, bra);
        });
    }

    double getBasisStateProbability(size_t State) const override
    {
        std::vector<bool> bits(gammas.size());
        for (size_t q = 0; State && q < bits.size(); ++q, State >>= 1)
            bits[q] = (State & 1) != 0;
        return getBasisStateProbability(bits);
    }

    double getBasisStateProbability(const std::vector<bool> &State) const override
    {
        const auto tr = TraceWithScale();
        RequireMeasurementTrace(tr.value, tr.exponent - scaleExponent);
        const auto entry = ContractScaledChain([&](IndexType q) {
            const int bit = static_cast<size_t>(q) < State.size() && State[q];
            return SiteSelectMatrix(q, bit, bit);
        });
        const auto ratio = ScaleByPowerOfTwo(entry.value / tr.value, entry.exponent - tr.exponent);
        if (!IsFinite(ratio) ||
            std::max(std::abs(ratio.real()), std::abs(ratio.imag())) >= 1. / std::numeric_limits<double>::epsilon())
            throw std::runtime_error("Cannot resolve an MPO basis probability after trace cancellation");
        return ClampProbability(ratio.real());
    }

    // this is costly (it builds the full 2^N x 2^N matrix) and it's meant only
    // for comparing the results against other simulators, not for simulation.
    //
    // getDensityMatrix returns rho / Tr(rho), matching getBasisStateProbability() and
    // ExpectationValue(). That scale matches a state; it cannot restore positivity.
    // It throws if Re(Tr(rho)) is not safely positive — dividing by a vanished or
    // negative trace would produce a sign-flipped or non-finite "state".
    // getUnnormalizedDensityMatrix returns the raw MPO operator.
    MatrixClass getUnnormalizedDensityMatrix() const override
    {
        return ReconstructOperatorMatrix();
    }

    MatrixClass getDensityMatrix() const override
    {
        MatrixClass rho = ReconstructOperatorMatrix();
        if (rho.size() == 0)
            return rho;

        const std::complex<double> tr = Trace();
        if (!HasSafelyPositiveTrace(tr))
            throw std::runtime_error("Cannot normalize an MPO operator whose trace is not safely positive");

        rho /= tr;
        return rho;
    }

    std::shared_ptr<MPOSimulatorStateInterface> getState() const override
    {
        auto state = std::make_shared<MPOSimulatorBaseState>();
        state->lambdas = lambdas;
        state->gammas = gammas;
        state->scaleExponent = scaleExponent;

        return state;
    }

    void setState(const std::shared_ptr<MPOSimulatorStateInterface> &state) override
    {
        if (!state)
            return;

        const auto stateRef = CheckedBaseState(state);
        std::vector<LambdaType> newLambdas = stateRef->lambdas;
        std::vector<TensorType> newGammas = stateRef->gammas;
        lambdas.swap(newLambdas);
        bondDimensions.Refresh(lambdas);
        gammas.swap(newGammas);
        scaleExponent = stateRef->scaleExponent;
        InvalidateCanonicalForm();
    }

    void setStateDestructive(std::shared_ptr<MPOSimulatorStateInterface> &state) override
    {
        if (!state)
            return;

        auto stateRef = CheckedBaseState(state);
        lambdas.swap(stateRef->lambdas);
        bondDimensions.Refresh(lambdas);
        gammas.swap(stateRef->gammas);
        std::swap(scaleExponent, stateRef->scaleExponent);
        InvalidateCanonicalForm();
    }

    void print() const override
    {
        for (size_t i = 0; i < gammas.size(); ++i)
        {
            std::cout << std::endl << "B (Gamma * Lambda) " << i << " (leftBond, ket, bra, rightBond):" << std::endl;
            PrintGamma(i);
            if (i < lambdas.size())
                std::cout << "Lambda " << i << ":\n" << lambdas[i] << std::endl;
        }
    }

    void EnableBondDimensionSummary(bool enabled)
    {
        bondDimensions.Enable(enabled, lambdas);
    }

    IndexType getMaxBondDimension() const
    {
        return bondDimensions.Maximum(lambdas);
    }

    // Dimension of the bond between sites bond and bond + 1.
    IndexType getBondDimension(IndexType bond) const
    {
        return lambdas[bond].size();
    }

    std::vector<IndexType> getBondDimensions() const
    {
        std::vector<IndexType> dims(lambdas.size());
        for (size_t i = 0; i < lambdas.size(); ++i)
            dims[i] = lambdas[i].size();
        return dims;
    }

    void printBondDimensions() const
    {
        std::cout << "Bond dimensions: ";
        for (const auto &lambda : lambdas)
            std::cout << lambda.size() << " ";
        std::cout << std::endl;
    }

  protected:
    // A path through either exterior is identified by its previous label
    // and one more bit. Assign each distinct transition one new label.
    // This gives an isometry towards the center, with no QR, SVD or cutoff.
    IndexType BuildSharedMixture(const std::vector<std::vector<bool>> &states, const std::vector<double> &probs,
                                 std::vector<TensorType> &sites, std::vector<LambdaType> &bonds)
    {
        const size_t terms = states.size();
        if (terms > std::numeric_limits<size_t>::max() / (sites.size() + 1))
            throw std::length_error("MPO mixture path table is too large");
        std::vector<IndexType> paths(terms * (sites.size() + 1)), edge(2 * terms);
        // Each frontier grows monotonically. Compare the next widths so
        // that long runs of fixed or repeated bits cannot bias a tie. Moving
        // the center one site changes storage by the width difference times
        // the sum of the two outer widths. Cache the unchosen frontier.
        size_t first = 0, last = sites.size() - 1;
        std::vector<IndexType> prefix(terms), suffix(terms);
        const auto extend = [&](size_t q, size_t sourceBond, IndexType width, auto &labels) {
            const auto *source = paths.data() + terms * sourceBond;
            std::fill_n(edge.begin(), 2 * width, IndexType{-1});
            IndexType count = 0;
            for (size_t k = 0; k < terms; ++k)
            {
                auto &id = edge[2 * source[k] + states[k][q]];
                if (id < 0)
                    id = count++;
                labels[k] = id;
            }
            return count;
        };
        IndexType left = extend(first, first, 1, prefix);
        IndexType right = extend(last, last + 1, 1, suffix);
        while (first < last)
        {
            const bool forward = left < right || (left == right && first < sites.size() - last);
            const size_t cut = forward ? ++first : last--;
            const auto &labels = forward ? prefix : suffix;
            std::copy_n(labels.data(), terms, paths.data() + terms * cut);
            bonds[cut - 1] = LambdaType::Ones(forward ? left : right);
            if (first < last)
            {
                if (forward)
                    left = extend(first, first, left, prefix);
                else
                    right = extend(last, last + 1, right, suffix);
            }
        }

        // Allocate every changed shape before touching the old state.
        // Consecutive imports can reuse matching tensors without depending
        // on the allocator to retain or remap their large buffers.
        for (size_t q = 0; q < sites.size(); ++q)
        {
            const IndexType L = q ? bonds[q - 1].size() : 1, R = q + 1 < sites.size() ? bonds[q].size() : 1;
            if (gammas[q].dimension(0) != L || gammas[q].dimension(3) != R)
                sites[q].resize(L, 2, 2, R);
        }
        for (size_t q = 0; q < sites.size(); ++q)
        {
            auto &site = sites[q];
            if (!site.size())
                site = std::move(gammas[q]);
            site.setZero();
            const auto *ids = paths.data() + q * terms;
            for (size_t k = 0; k < terms; ++k)
            {
                // Shared exterior transitions must be assigned, never
                // accumulated. Each center entry identifies one merged mask.
                const int bit = states[k][q];
                site(ids[k], bit, bit, ids[terms + k]) = q == first ? probs[k] : 1.;
            }
        }
        return static_cast<IndexType>(first);
    }

    using SiteSliceMap = Eigen::Map<const MatrixClass, 0, Eigen::OuterStride<>>;

    static SiteSliceMap MapSiteSlice(const TensorType &gamma, IndexType ket, IndexType bra)
    {
        const IndexType L = gamma.dimension(0);
        // Tensor storage is (left, ket, bra, right); adjacent columns are 4L apart.
        return SiteSliceMap(gamma.data() + L * (ket + 2 * bra), L, gamma.dimension(3), Eigen::OuterStride<>(4 * L));
    }

    static constexpr size_t sparseStatevectorLimit = 32;
    using SparseStatevector = std::vector<std::pair<IndexType, std::complex<double>>>;

    static SparseStatevector CollectSparseStatevector(const VectorClass &psi)
    {
        SparseStatevector nonzero;
        nonzero.reserve(sparseStatevectorLimit + 1);
        for (IndexType i = 0; i < psi.size(); ++i)
            if (psi[i] != std::complex<double>{})
            {
                nonzero.emplace_back(i, psi[i]);
                if (nonzero.size() > sparseStatevectorLimit)
                    break;
            }
        return nonzero;
    }

    double FidelityWithSparseStatevector(const SparseStatevector &psi, const std::complex<double> &trace) const
    {
        std::complex<double> overlap = 0.;
        for (const auto &row : psi)
            for (const auto &col : psi)
                overlap += std::conj(row.second) * getBasisStateMatrixElement(row.first, col.first) * col.second;
        return std::clamp((overlap / trace).real(), 0., 1.);
    }

    // Outside this interval the left prefix / right suffix are orthonormal.
    // A valid Vidal form additionally has current Schmidt weights on every bond.
    CanonicalMetadata GetCanonicalMetadata() const
    {
        return {canonicalFormValid, centerFirst, centerLast};
    }

    void RestoreCanonicalMetadata(const CanonicalMetadata &metadata)
    {
        bondDimensions.Refresh(lambdas);
        canonicalFormValid = metadata.valid;
        centerFirst = metadata.first;
        centerLast = metadata.last;
        InvalidateTraceBoundaries();
    }

    void InvalidateTraceBoundaries()
    {
        boundaries.leftEnd = 0;
        boundaries.rightBegin = gammas.size();
        boundaries.reuses = 0;
    }

    void InvalidateTraceRange(IndexType first, IndexType last, bool preservesTrace = false)
    {
        // A trace-preserving map leaves B00 + B11 invariant in exact arithmetic.
        // Periodically refresh even certified transfers to limit accumulated roundoff.
        if (preservesTrace)
        {
            if (++boundaries.reuses >= 256)
                InvalidateTraceBoundaries();
            return;
        }
        boundaries.leftEnd = std::min(boundaries.leftEnd, static_cast<size_t>(first));
        boundaries.rightBegin = std::max(boundaries.rightBegin, static_cast<size_t>(last + 1));
    }

    void InvalidateCanonicalForm(IndexType first, IndexType last, bool preservesTrace = false)
    {
        if (canonicalFormValid)
            centerFirst = centerLast = 0;
        canonicalFormValid = false;
        centerFirst = std::min(centerFirst, first);
        centerLast = std::max(centerLast, last);
        InvalidateTraceRange(first, last, preservesTrace);
    }

    void InvalidateCanonicalForm()
    {
        InvalidateCanonicalForm(0, static_cast<IndexType>(gammas.size()) - 1);
    }

    std::shared_ptr<MPOSimulatorBaseState> CheckedBaseState(
        const std::shared_ptr<MPOSimulatorStateInterface> &state) const
    {
        if (typeid(*state) != typeid(MPOSimulatorBaseState))
            throw std::invalid_argument("State type is incompatible with MPOSimulatorImpl");

        auto baseState = std::dynamic_pointer_cast<MPOSimulatorBaseState>(state);
        if (!baseState || baseState->gammas.size() != gammas.size() || baseState->lambdas.size() != lambdas.size())
            throw std::invalid_argument("MPO state dimensions do not match the simulator");

        const size_t n = baseState->gammas.size();
        for (size_t q = 0; q < n; ++q)
        {
            const auto &gamma = baseState->gammas[q];
            const IndexType leftBond = gamma.dimension(0);
            const IndexType rightBond = gamma.dimension(3);
            if (leftBond <= 0 || rightBond <= 0 || gamma.dimension(1) != 2 || gamma.dimension(2) != 2 ||
                (q == 0 && leftBond != 1) || (q + 1 == n && rightBond != 1))
                throw std::invalid_argument("MPO state contains an invalid site tensor");

            for (IndexType i = 0; i < gamma.size(); ++i)
            {
                const auto value = gamma.data()[i];
                if (!std::isfinite(value.real()) || !std::isfinite(value.imag()))
                    throw std::invalid_argument("MPO state contains a non-finite tensor value");
            }

            if (q + 1 < n)
            {
                const auto &lambda = baseState->lambdas[q];
                if (lambda.size() <= 0 || rightBond != lambda.size() ||
                    baseState->gammas[q + 1].dimension(0) != rightBond || !lambda.allFinite() ||
                    (lambda.array() < 0.).any())
                    throw std::invalid_argument("MPO state contains an invalid bond");
            }
        }

        return baseState;
    }

    static double ClampProbability(double probability)
    {
        constexpr double tolerance = 1E-12;
        if (probability < 0. && probability > -tolerance)
            return 0.;
        if (probability > 1. && probability < 1. + tolerance)
            return 1.;

        return probability;
    }

    // ---- power-of-two scale handling (see the class comment) ----
    static constexpr int scaleWindowExponent = 64;

    // The exponent e with x / 2^e in [0.5, 1) when the magnitude x is outside the window,
    // otherwise 0. Zero and non-finite magnitudes are left alone.
    static int OutOfRangeExponent(double magnitude)
    {
        // frexp returns an exponent in [-64, 64] throughout this window.
        // Ordinary operator columns and trace boundaries stay here.
        if (magnitude >= std::ldexp(1., -scaleWindowExponent - 1) && magnitude < std::ldexp(1., scaleWindowExponent))
            return 0;
        if (!(magnitude > 0.) || !std::isfinite(magnitude))
            return 0;
        int e = 0;
        std::frexp(magnitude, &e);
        return e;
    }

    // The largest real or imaginary component: within sqrt(2) of the largest magnitude, which
    // is all the window needs, and without a hypot per element.
    template <class Derived> static double MaxAbs(const Eigen::MatrixBase<Derived> &m)
    {
        if (m.size() == 0)
            return 0.;
        return std::max(m.real().cwiseAbs().maxCoeff(), m.imag().cwiseAbs().maxCoeff());
    }

    // Divides m by 2^e, with e from its largest component when that is out of the window,
    // and adds e to exponent. Returns e.
    template <class Derived> static int RescaleIfOutOfRange(Eigen::MatrixBase<Derived> &m, int64_t &exponent)
    {
        const int e = OutOfRangeExponent(MaxAbs(m));
        if (e != 0)
        {
            const double factor = std::ldexp(1., -e);
            if (std::isfinite(factor) && factor > 0.)
                m *= factor;
            else
                for (Eigen::Index column = 0; column < m.cols(); ++column)
                    for (Eigen::Index row = 0; row < m.rows(); ++row)
                    {
                        const auto value = m(row, column);
                        m(row, column) = {std::ldexp(value.real(), -e), std::ldexp(value.imag(), -e)};
                    }
            exponent += e;
        }
        return e;
    }

    static int ClampExponent(int64_t exponent)
    {
        constexpr int64_t limit = int64_t{1} << 20; // far beyond the double range; ldexp saturates
        return static_cast<int>(std::clamp<int64_t>(exponent, -limit, limit));
    }

    static std::complex<double> ScaleByPowerOfTwo(const std::complex<double> &value, int64_t exponent)
    {
        const int e = ClampExponent(exponent);
        return {std::ldexp(value.real(), e), std::ldexp(value.imag(), e)};
    }

    static bool IsFinite(const std::complex<double> &value)
    {
        return std::isfinite(value.real()) && std::isfinite(value.imag());
    }

    static bool HasSafelyPositiveTrace(const std::complex<double> &trace)
    {
        return IsFinite(trace) && trace.real() > std::numeric_limits<double>::epsilon();
    }

    static void RequireNormalizableTrace(const std::complex<double> &trace)
    {
        if (!HasSafelyPositiveTrace(trace))
            throw std::runtime_error("Cannot normalize an MPO operator whose trace is not safely positive");
    }

    // Keep the exponent separate until a caller actually needs an absolute
    // value. Even an ordinary relative probability can have an absolute
    // weight outside the range of a double.
    struct ScaledScalar
    {
        std::complex<double> value;
        int64_t exponent;

        std::complex<double> Absolute() const
        {
            return ScaleByPowerOfTwo(value, exponent);
        }
    };

    ScaledScalar TraceWithScale() const
    {
        // Compression can split degenerate operator-Schmidt subspaces. Keep
        // the original normalization arithmetic in that mode: tiny rounding
        // changes fed back into evolution can select a different truncation.
        if (limitSize || limitEntanglement)
            return ContractScaledChain([this](IndexType q) { return SiteTraceMatrix(q); });
        return ContractScaledPauliChain(nullptr);
    }

    // Compare Re(post) > DensityRounding * |prior| without forming either
    // absolute trace or their ratio. A large finite filter can have a
    // squared gain beyond double range. Its exponent cancels on normalization.
    static bool HasResolvedWeight(const ScaledScalar &weight, const ScaledScalar &traceBefore)
    {
        const double prior = std::abs(traceBefore.value);
        if (!IsFinite(weight.value) || !(weight.value.real() > 0.) || !std::isfinite(prior) || !(prior > 0.))
            return false;
        const double cutoff = DensityRounding * prior;
        if (weight.exponent == traceBefore.exponent)
            return weight.value.real() > cutoff;
        int w = 0, c = 0;
        const double fraction = std::frexp(weight.value.real(), &w), limit = std::frexp(cutoff, &c);
        const auto power = weight.exponent + w, bound = traceBefore.exponent + c;
        return power > bound || (power == bound && fraction > limit);
    }

    static void RequireResolvedWeight(const ScaledScalar &weight, const ScaledScalar &traceBefore)
    {
        if (HasResolvedWeight(weight, traceBefore))
            return;
        std::ostringstream message;
        message << "Cannot normalize an MPO state: the trace after the operator is " << std::setprecision(6)
                << weight.value.real() << " * 2^" << weight.exponent << " (it was " << traceBefore.value.real()
                << " * 2^" << traceBefore.exponent
                << " before). The relative weight is zero, negative, non-finite or within rounding of zero";
        throw std::runtime_error(message.str());
    }

    // The probability a measurement draws with. An outcome whose probability is within the rounding of the
    // contractions is never taken: the collapse onto it would normalize that rounding into the state.
    static double ResolvedProbability(double probability)
    {
        return probability < DensityRounding ? 0. : probability > 1. - DensityRounding ? 1. : probability;
    }

    MatrixClass ReconstructOperatorMatrix() const
    {
        const size_t sz = gammas.size();
        if (sz == 0)
            return {};
        const size_t NrBasisStates = CheckedDensityMatrixDimension(sz);
        MatrixClass rho(NrBasisStates, NrBasisStates);

        for (size_t r = 0; r < NrBasisStates; ++r)
            for (size_t c = 0; c < NrBasisStates; ++c)
                rho(r, c) = getBasisStateMatrixElement(r, c);

        return rho;
    }

    // Brings a measurement probability into [0, 1]. One that is outside by more than rounding is reported on cerr,
    // with its value and what the settings say of the cause, and the simulation goes on with the clamped value.
    double ValidMeasurementProbability(double probability) const
    {
        if (!std::isfinite(probability))
            throw std::runtime_error("Cannot measure an MPO with a non-finite probability");
        constexpr double toleranceLow = 1E-9;
        constexpr double toleranceHigh = 1E-5;
        if (probability < -toleranceLow || probability > 1. + toleranceHigh)
            ReportInvalidProbability(probability);

        return ClampProbability(std::clamp(probability, 0., 1.));
    }

    // Only what is already known goes into the message: the probability, the truncation settings and the bond
    // dimensions. A truncated operator need not be positive, which is what a probability out of range shows.
    void ReportInvalidProbability(double probability) const
    {
        std::ostringstream message;
        message << "Invalid measurement probability produced by the MPO state: " << std::setprecision(12) << probability
                << std::setprecision(3);
        if (probability > 1.)
            message << " (above 1 by " << probability - 1. << "). ";
        else
            message << " (below 0 by " << -probability << "). ";
        const IndexType largest = getMaxBondDimension();
        if (limitSize && largest >= chi)
            message << "The largest bond is at its limit of " << chi
                    << ": the operator is being truncated and is no longer positive; the truncation may be too "
                       "aggressive for it.";
        else if (limitEntanglement)
            message << "Singular values are cut at a threshold of " << singularValueThreshold << " ("
                    << (truncationMode == TruncationMode::RelativeToMax ? "relative to the largest"
                                                                        : "discarded weight")
                    << ", largest bond " << largest
                    << "): the truncated operator is no longer positive; the truncation may be too aggressive for it.";
        else if (limitSize)
            message
                << "The bond limit of " << chi << " is not reached (largest bond " << largest
                << "), so truncation is not the cause: the operator is not a normalized positive one, as after a map "
                   "that is not trace preserving.";
        else
            message
                << "No truncation is set (largest bond " << largest
                << "): the operator is not a normalized positive one, as after a map that is not trace preserving or "
                   "through accumulated rounding.";
        std::cerr << message.str() << std::endl;
    }

    // Decide from the number of distinct physical sites and the length
    // of their prefix. A batch consumes the same draws as scalar calls.
    bool UseSparseSampling(size_t requested, size_t span) const
    {
        if (samplingMode != SamplingMode::Automatic)
            return samplingMode == SamplingMode::Sparse && requested < span;
        // Gap transfers still visit the intervening tensors. Amortize
        // subset indexing and packing over a substantial number of skips.
        return requested <= span / 2 && span - requested >= 8;
    }

    // The shared tree indexes only the sites that draw a bit. Each visited
    // prefix traces its intervening sites once, in O(sum of L*R) work with
    // two scratch rows. No dense transfer matrix or reduced state is needed.
    template <class Emit> void ForEachSample(size_t sites, size_t shots, const size_t *selected, Emit emit)
    {
        const auto physical = [&](size_t i) { return selected ? selected[i] : i; };
        const size_t first = physical(0);
        const auto guard = PrepareBoundaries(first, first + 1);
        MatrixClass current, gapStep;
        using SiteMap = Eigen::Map<const MatrixClass, 0, Eigen::OuterStride<>>;
        const auto branches = [&](size_t i, const MatrixClass &left, MatrixClass &zero, MatrixClass &one) {
            const size_t site = physical(i);
            const MatrixClass *row = &left;
            if (selected)
            {
                if (!i)
                    row = &boundaries.prefix[first].value;
                else
                {
                    // The common scales of this prefix and the cached suffix
                    // cancel in the conditional ratio for the two outcomes.
                    int64_t exponent = 0;
                    for (size_t q = selected[i - 1] + 1; q < site; ++q)
                    {
                        // The prefix is a single contiguous row. Expose its
                        // unit stride so Eigen can vectorize the contraction.
                        const Eigen::Map<const Eigen::RowVectorXcd> prefix(row->data(), row->size());
                        ContractPauliSite(gammas[q], 'I', prefix, gapStep);
                        RescaleIfOutOfRange(gapStep, exponent);
                        current.swap(gapStep);
                        row = &current;
                    }
                }
            }
            const auto &g = gammas[site];
            const IndexType L = g.dimension(0), R = g.dimension(3);
            zero.noalias() = *row * SiteMap(g.data(), L, R, Eigen::OuterStride<>(4 * L));
            one.noalias() = *row * SiteMap(g.data() + 3 * L, L, R, Eigen::OuterStride<>(4 * L));
            const auto &right = boundaries.suffix[site + 1].value;
            const auto weight0 = (zero * right)(0, 0);
            const auto weight1 = (one * right)(0, 0);
            const auto total = weight0 + weight1;
            if (!std::isfinite(total.real()) || !std::isfinite(total.imag()) || std::abs(total) == 0.)
                throw std::runtime_error("Cannot sample an MPO with zero or non-finite conditional weight");
            const double probability = (weight0 / total).real();
            if (!std::isfinite(probability))
                throw std::runtime_error("Cannot sample an MPO with a non-finite probability");
            return ValidMeasurementProbability(probability);
        };
        ForEachTensorSample<MatrixClass>(
            sites, shots, [&](size_t i) { return size_t(gammas[physical(i)].dimension(3)); }, branches,
            [](size_t, bool, double, const MatrixClass &, MatrixClass &next) { RescaleSamplingEnvironment(next); }, rng,
            [&](auto &engine) { return uniformZeroOne(engine); },
            [](double sample, double prob0) { return !(sample < prob0); }, emit);
    }

    // samples qubits [0, limit] one after the other, each conditioned on the previous outcomes,
    // without collapsing the state; the remaining qubits are traced out. Shared by both the
    // full and the subset MeasureNoCollapse overloads.
    std::unordered_map<IndexType, bool> MeasureNoCollapseUpTo(IndexType limit)
    {
        std::unordered_map<IndexType, bool> result;
        if (gammas.empty())
            return result;
        limit = std::clamp<IndexType>(limit, 0, static_cast<IndexType>(gammas.size()) - 1);
        ForEachSample(static_cast<size_t>(limit) + 1, 1, nullptr, [&](const auto &bits) {
            result.reserve(bits.size());
            for (size_t q = 0; q < bits.size(); ++q)
                result.emplace(static_cast<IndexType>(q), bits[q] != 0);
        });
        return result;
    }

    static void RescaleSamplingEnvironment(MatrixClass &environment)
    {
        const double scale = environment.cwiseAbs().maxCoeff();
        if (!environment.allFinite() || !std::isfinite(scale) || scale == 0.)
            throw std::runtime_error("Cannot sample an MPO with zero or non-finite weight");
        environment /= scale;
    }

    static void SetSiteToBasis(TensorType &gamma, int basis)
    {
        gamma.setZero();
        gamma(0, basis, basis, 0) = 1.; // |basis><basis|
    }

    void PrintGamma(size_t i) const
    {
        assert(i < gammas.size());

        const auto &g = gammas[i];
        for (IndexType ket = 0; ket < 2; ++ket)
            for (IndexType bra = 0; bra < 2; ++bra)
            {
                std::cout << "ket " << ket << ", bra " << bra << " matrix:" << std::endl;
                for (IndexType l = 0; l < g.dimension(0); ++l)
                {
                    for (IndexType r = 0; r < g.dimension(3); ++r)
                        std::cout << g(l, ket, bra, r) << " ";
                    std::cout << std::endl;
                }
            }
    }

    // matrix (leftBond x rightBond) obtained by tracing out the physical index of a site (ket == bra, summed)
    MatrixClass SiteTraceMatrix(IndexType q) const
    {
        const auto &g = gammas[q];
        const IndexType L = g.dimension(0);
        const IndexType R = g.dimension(3);

        MatrixClass m = MatrixClass::Zero(L, R);
        for (IndexType s = 0; s < 2; ++s)
            for (IndexType r = 0; r < R; ++r)
                for (IndexType l = 0; l < L; ++l)
                    m(l, r) += g(l, s, s, r);

        return m;
    }

    // matrix (leftBond x rightBond) obtained by selecting fixed ket and bra physical indices of a site
    MatrixClass SiteSelectMatrix(IndexType q, int ket, int bra) const
    {
        const auto &g = gammas[q];
        const IndexType L = g.dimension(0);
        const IndexType R = g.dimension(3);

        MatrixClass m(L, R);
        for (IndexType r = 0; r < R; ++r)
            for (IndexType l = 0; l < L; ++l)
                m(l, r) = g(l, ket, bra, r);

        return m;
    }

    struct ScaledObservableEnvironment
    {
        MatrixClass value;
        int64_t exponent = 0;
    };

    // An entry at cut i excludes the site on the other side of the cut.
    // Store only tensor factors here. The global exponent is applied on read.
    struct TraceBoundaries
    {
        std::mutex mutex;
        std::vector<ScaledObservableEnvironment> prefix, suffix;
        size_t leftEnd = 0, rightBegin = 0, reuses = 0;

        // Copies of a simulator start cold and never share mutable storage.
        TraceBoundaries() = default;

        TraceBoundaries(const TraceBoundaries &)
        {
        }

        TraceBoundaries &operator=(const TraceBoundaries &)
        {
            prefix.clear();
            suffix.clear();
            leftEnd = rightBegin = reuses = 0;
            return *this;
        }
    };

    // Keep the lock until the last use of the cached rows, including sampling.
    // State mutations and access to the RNG still require an exclusive caller.
    [[nodiscard]] std::unique_lock<std::mutex> PrepareBoundaries(size_t left, size_t right) const
    {
        const size_t n = gammas.size();
        auto &cache = boundaries;
        std::unique_lock<std::mutex> guard(cache.mutex);
        if (cache.prefix.size() != n + 1)
        {
            std::vector<ScaledObservableEnvironment> prefix(n + 1), suffix(n + 1);
            prefix[0].value = suffix[n].value = MatrixClass::Ones(1, 1);
            cache.prefix.swap(prefix);
            cache.suffix.swap(suffix);
            cache.leftEnd = 0;
            cache.rightBegin = n;
        }
        while (cache.leftEnd < left)
        {
            const size_t q = cache.leftEnd;
            auto &out = cache.prefix[q + 1];
            ContractPauliSite(q, 'I', cache.prefix[q].value, out.value);
            out.exponent = cache.prefix[q].exponent;
            RescaleIfOutOfRange(out.value, out.exponent);
            ++cache.leftEnd;
        }
        while (cache.rightBegin > right)
        {
            const size_t q = cache.rightBegin - 1;
            const auto &in = cache.suffix[q + 1];
            auto &out = cache.suffix[q];
            out.value.noalias() = MapSiteSlice(gammas[q], 0, 0) * in.value;
            out.value.noalias() += MapSiteSlice(gammas[q], 1, 1) * in.value;
            out.exponent = in.exponent;
            RescaleIfOutOfRange(out.value, out.exponent);
            --cache.rightBegin;
        }
        return guard;
    }

    // The global binary scale cancels from probabilities. Keep the legacy
    // absolute safeguard for small, unfactored inputs (e.g. imported tensors).
    void RequireMeasurementTrace(std::complex<double> total, int64_t exponent) const
    {
        // A factored attenuation may be ignored. A positive scale can
        // compensate tiny prefixes left by earlier joint projections.
        if (!exponent && scaleExponent <= 0)
            return RequireNormalizableTrace(total);
        if (IsFinite(total) && total.real() > 0.)
        {
            int e = 0;
            const double fraction = std::frexp(total.real(), &e);
            e += ClampExponent(exponent) + std::max(0, ClampExponent(scaleExponent));
            constexpr int floor = 2 - std::numeric_limits<double>::digits; // epsilon = 0.5 * 2^floor
            if (e > floor || (e == floor && fraction > .5))
                return;
        }
        throw std::runtime_error("Cannot measure an MPO whose trace is not safely positive");
    }

    static std::complex<double> MeasurementTotal(const std::array<std::complex<double>, 2> &weights)
    {
        const auto total = weights[0] + weights[1];
        // A large scale must not turn a cancellation residual into a probability.
        const double reach = std::max(std::abs(weights[0].real()), std::abs(weights[0].imag()));
        if (!IsFinite(total) ||
            std::max(std::abs(total.real()), std::abs(total.imag())) <= std::numeric_limits<double>::epsilon() * reach)
            throw std::runtime_error("Cannot measure an MPO with unresolved conditional weight");
        return total;
    }

    // Return the common environment exponent separately. The overall
    // scaleExponent cancels from both ratios and post-measurement states.
    std::array<std::complex<double>, 2> LocalWeights(IndexType q, int64_t &exponent) const
    {
        const auto guard = PrepareBoundaries(q, q + 1);
        const auto &left = boundaries.prefix[q], &right = boundaries.suffix[q + 1];
        exponent = left.exponent + right.exponent;
        std::array<std::complex<double>, 2> weights;
        for (int b = 0; b < 2; ++b)
            weights[b] = (left.value * MapSiteSlice(gammas[q], b, b) * right.value)(0, 0);
        return weights;
    }

    ScaledScalar LocalTrace(IndexType q, const TensorType &gamma, int64_t extraExponent = 0) const
    {
        const auto guard = PrepareBoundaries(q, q + 1);
        const auto &left = boundaries.prefix[q], &right = boundaries.suffix[q + 1];
        MatrixClass row;
        ContractPauliSite(gamma, 'I', left.value, row);
        const auto weight = (row.array() * right.value.transpose().array()).sum();
        const int e = OutOfRangeExponent(std::max(std::abs(weight.real()), std::abs(weight.imag())));
        return {e ? ScaleByPowerOfTwo(weight, -e) : weight,
                scaleExponent + extraExponent + left.exponent + right.exponent + e};
    }

    // Tr(rho P) uses P(bra, ket); in particular Y selects i*(B01-B10).
    void ContractPauliSite(IndexType q, char p, const MatrixClass &left, MatrixClass &next) const
    {
        ContractPauliSite(gammas[q], p, left, next);
    }

    template <class Row>
    static void ContractPauliSite(const TensorType &gamma, char p, const Row &left, MatrixClass &next)
    {
        const IndexType L = gamma.dimension(0), R = gamma.dimension(3);
        const int first = p == 'I' || p == 'Z' ? 0 : p == 'Y' ? 2 : 1;
        const int second = p == 'I' || p == 'Z' ? 3 : p == 'Y' ? 1 : 2;
        const bool subtract = p == 'Y' || p == 'Z';
        next.resize(1, R);
        for (IndexType r = 0; r < R; ++r)
        {
            const auto *column = gamma.data() + 4 * L * r;
            const Eigen::Map<const VectorClass> a(column + first * L, L), b(column + second * L, L);
            if (subtract)
                next(0, r) = (left.row(0).array() * (a - b).transpose().array()).sum();
            else
                next(0, r) = (left.row(0).array() * (a + b).transpose().array()).sum();
        }
        if (p == 'Y')
            next *= std::complex<double>(0., 1.);
    }

    std::complex<double> ContractPauliChain(const std::string *pauli) const
    {
        return ContractScaledPauliChain(pauli).Absolute();
    }

    ScaledScalar ContractScaledPauliChain(const std::string *pauli) const
    {
        MatrixClass left = MatrixClass::Ones(1, 1), next;
        int64_t exponent = scaleExponent;
        for (size_t q = 0; q < gammas.size(); ++q)
        {
            ContractPauliSite(q, pauli ? CanonicalPauli((*pauli)[q]) : 'I', left, next);
            RescaleIfOutOfRange(next, exponent);
            left.swap(next);
        }
        return {left(0, 0), exponent};
    }

    // contracts the whole chain, picking at each site a (leftBond x rightBond) matrix
    // supplied by 'siteMatrix' (the lambdas are already included in the B tensors)
    template <typename SiteMatrixFunc> std::complex<double> ContractChain(SiteMatrixFunc siteMatrix) const
    {
        return ContractScaledChain(siteMatrix).Absolute();
    }

    template <typename SiteMatrixFunc> ScaledScalar ContractScaledChain(SiteMatrixFunc siteMatrix) const
    {
        const size_t n = gammas.size();
        if (n == 0)
            return {};

        MatrixClass res = siteMatrix(0);
        int64_t exponent = scaleExponent;
        RescaleIfOutOfRange(res, exponent);

        for (size_t q = 1; q < n; ++q)
        {
            const MatrixClass sm = siteMatrix(static_cast<IndexType>(q));
            res = (res * sm).eval();
            RescaleIfOutOfRange(res, exponent);
        }

        return {res(0, 0), exponent};
    }

    void RestoreTraceIfSafe()
    {
        const std::complex<double> tr = Trace();
        if (!HasSafelyPositiveTrace(tr))
            return;

        ScaleSite(canonicalFormValid ? 0 : centerFirst, 1. / tr);
    }

    static TensorType AdjointSite(const TensorType &gamma)
    {
        TensorType adjoint(gamma.dimension(0), 2, 2, gamma.dimension(3));
        for (IndexType r = 0; r < gamma.dimension(3); ++r)
            for (IndexType bra = 0; bra < 2; ++bra)
                for (IndexType ket = 0; ket < 2; ++ket)
                    for (IndexType l = 0; l < gamma.dimension(0); ++l)
                        adjoint(l, ket, bra, r) = std::conj(gamma(l, bra, ket, r));

        return adjoint;
    }

    void ScaleSite(IndexType q, std::complex<double> factor)
    {
        InvalidateTraceRange(q, q);
        if (canonicalFormValid && q == 0 && std::isfinite(std::abs(factor)) && std::abs(factor) > 0.)
        {
            for (auto &lambda : lambdas)
                lambda *= std::abs(factor);
        }
        else
            InvalidateCanonicalForm(q, q);
        auto &g = gammas[q];
        for (IndexType r = 0; r < g.dimension(3); ++r)
            for (IndexType bra = 0; bra < 2; ++bra)
                for (IndexType ket = 0; ket < 2; ++ket)
                    for (IndexType l = 0; l < g.dimension(0); ++l)
                        g(l, ket, bra, r) *= factor;
    }

    // lhs = lhs + rhs, the operators are the products of the site tensors (the lambdas are already included in them)
    // the resulting bonds are the direct sums of the bonds, the lambdas are set to ones, they are only
    // placeholders for the left environment until the next ReCanonicalize
    static void AddState(std::vector<LambdaType> &lhsLambdas, std::vector<TensorType> &lhsGammas,
                         const std::vector<TensorType> &rhsGammas)
    {
        assert(lhsGammas.size() == rhsGammas.size());

        const size_t n = lhsGammas.size();
        if (n == 1)
        {
            lhsGammas[0] = (lhsGammas[0] + rhsGammas[0]).eval();
            return;
        }

        std::vector<TensorType> sumGammas(n);
        std::vector<LambdaType> sumLambdas(n - 1);

        for (size_t q = 0; q < n; ++q)
        {
            const auto &lg = lhsGammas[q];
            const auto &rg = rhsGammas[q];

            const IndexType lL = lg.dimension(0);
            const IndexType lR = lg.dimension(3);
            const IndexType rL = rg.dimension(0);
            const IndexType rR = rg.dimension(3);
            const IndexType sumL = q == 0 ? 1 : lL + rL;
            const IndexType sumR = q + 1 == n ? 1 : lR + rR;

            TensorType gamma(sumL, 2, 2, sumR);
            gamma.setZero();

            CopyGammaBlock(lg, gamma, 0, 0);
            CopyGammaBlock(rg, gamma, q == 0 ? 0 : lL, q + 1 == n ? 0 : lR);

            sumGammas[q] = std::move(gamma);

            if (q + 1 < n)
                sumLambdas[q] = LambdaType::Ones(sumR);
        }

        lhsGammas = std::move(sumGammas);
        lhsLambdas = std::move(sumLambdas);
    }

    static void CopyGammaBlock(const TensorType &source, TensorType &target, IndexType leftOffset,
                               IndexType rightOffset)
    {
        for (IndexType r = 0; r < source.dimension(3); ++r)
            for (IndexType bra = 0; bra < 2; ++bra)
                for (IndexType ket = 0; ket < 2; ++ket)
                    for (IndexType l = 0; l < source.dimension(0); ++l)
                        target(leftOffset + l, ket, bra, rightOffset + r) = source(l, ket, bra, r);
    }

    // applies a single qubit local operator to a site tensor: rho_site -> A rho_site A^dagger
    // the operator A is contracted with the ket leg, the conjugate operator A* with the bra leg
    static void ApplySingleQubitGate(TensorType &gamma, const GateClass &gate)
    {
        ApplySingleQubitGate(gamma, gate.getRawOperatorMatrix());
    }

    static void ApplySingleQubitGateConservative(TensorType &gamma, const MatrixClass &opMat)
    {
        static const Indexes contractKet{IntIndexPair(1, 1)}; // gamma ket (dim 1) with U column (dim 1)
        static const Indexes contractBra{IntIndexPair(1, 1)}; // intermediate bra (dim 1) with U* column (dim 1)
        static const std::array<int, 4> permute{0, 2, 3, 1};

        const Eigen::TensorMap<const OneQubitGateTensor> Utensor(opMat.data(), opMat.rows(), opMat.cols());
        const OneQubitGateTensor Uconj = Utensor.conjugate();

        // (leftBond, ket, bra, rightBond) x A(ket', ket) over ket -> (leftBond, bra, rightBond, ket')
        const TensorType tmp = gamma.contract(Utensor, contractKet);
        // (leftBond, bra, rightBond, ket') x A*(bra', bra) over bra -> (leftBond, rightBond, ket', bra')
        const TensorType res = tmp.contract(Uconj, contractBra);
        // shuffle to (leftBond, ket', bra', rightBond)
        gamma = res.shuffle(permute);
    }

    static void ApplySingleQubitGate(TensorType &gamma, const MatrixClass &opMat)
    {
        const auto a = opMat(0, 0), b = opMat(0, 1), c = opMat(1, 0), d = opMat(1, 1);
        const auto ac = std::conj(a), bc = std::conj(b), cc = std::conj(c), dc = std::conj(d);
        const IndexType L = gamma.dimension(0), R = gamma.dimension(3);
        if (b == std::complex<double>{} && c == std::complex<double>{})
        {
            if (a == 1. && d == 1.)
                return;
            for (IndexType r = 0; r < R; ++r)
                for (IndexType l = 0; l < L; ++l)
                {
                    // Retain the two stages for non-unitary diagonal gates:
                    // squaring a huge/tiny coefficient first can overflow or
                    // underflow even when the final tensor entry is finite.
                    gamma(l, 0, 0, r) = (a * gamma(l, 0, 0, r)) * ac;
                    gamma(l, 1, 0, r) = (d * gamma(l, 1, 0, r)) * ac;
                    gamma(l, 0, 1, r) = (a * gamma(l, 0, 1, r)) * dc;
                    gamma(l, 1, 1, r) = (d * gamma(l, 1, 1, r)) * dc;
                }
            return;
        }
        // For each bond pair apply A * rho * A^dagger in registers. The site
        // need not be Hermitian, so all four input components are independent.
        for (IndexType r = 0; r < R; ++r)
            for (IndexType l = 0; l < L; ++l)
            {
                const auto x00 = gamma(l, 0, 0, r), x10 = gamma(l, 1, 0, r);
                const auto x01 = gamma(l, 0, 1, r), x11 = gamma(l, 1, 1, r);
                const auto t00 = a * x00 + b * x10, t10 = c * x00 + d * x10;
                const auto t01 = a * x01 + b * x11, t11 = c * x01 + d * x11;
                gamma(l, 0, 0, r) = t00 * ac + t01 * bc;
                gamma(l, 1, 0, r) = t10 * ac + t11 * bc;
                gamma(l, 0, 1, r) = t00 * cc + t01 * dc;
                gamma(l, 1, 1, r) = t10 * cc + t11 * dc;
            }
    }

  protected:
    bool limitSize = false;
    bool limitEntanglement = false;
    IndexType chi = 10;                 // if limitSize is true
    double singularValueThreshold = 0.; // if limitEntanglement is true

    // Default is DiscardedWeight, not RelativeToMax - see MPSSimulatorBase's identical
    // field for the full rationale. Applies equally to the MPO simulator: the selection
    // criterion normalizes against this bond's own pre-truncation Schmidt weight
    // regardless of the fact that MPO does not renormalize the *kept* lambdas afterward
    // (that is a separate, unrelated choice made to keep Tr(rho) stable - see the class
    // comment above and DecomposeAndSetGammas in MPOSimulatorImpl.h).
    TruncationMode truncationMode = TruncationMode::DiscardedWeight;
    SamplingMode samplingMode = SamplingMode::Automatic;
    KrausCompletenessCheck krausCompletenessCheck = KrausCompletenessCheck::Ignore;
    // if false, the SVDs and the matrix products are done single threaded, see SetMultithreading
    bool enableMultithreading = true;
    bool restoreTraceAfterTruncation = false;
    bool hermitizeAfterTruncation = false;
    // Public snapshots are untrusted; private SaveState snapshots retain this metadata.
    bool canonicalFormValid = true;
    IndexType centerFirst = 0, centerLast = 0;
    mutable TraceBoundaries boundaries;

    BondDimensionSummary<IndexType> bondDimensions;
    std::vector<LambdaType> lambdas;
    std::vector<TensorType> gammas;
    // rho = 2^scaleExponent * B[0] ... B[N-1], see the class comment
    int64_t scaleExponent = 0;

    std::mt19937_64 rng;
    std::uniform_real_distribution<double> uniformZeroOne{0, 1};

    // What the contractions of a normalized chain carry of rounding, relative to its trace, with a margin:
    // populations that should be zero were measured up to 2e-15 and the trace itself off by up to 3e-14. A
    // branch of this weight would come out of its normalization with five digits at most.
    static constexpr double DensityRounding = 1E-12;
};

} // namespace TensorNetworks

} // namespace QC
