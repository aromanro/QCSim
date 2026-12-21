#pragma once

#include "BondDimensionSummary.h"

#include <algorithm>
#include <chrono>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>

#include <unsupported/Eigen/CXX11/Tensor>

#include "MPSSimulatorInterface.h"
#include "Operators.h"
#include "SingleThreaded.h"

namespace QC
{

namespace TensorNetworks
{

class MPSSimulatorBaseState : public MPSSimulatorStateInterface
{
  public:
    MPSSimulatorBaseState() = default;
    MPSSimulatorBaseState(const MPSSimulatorBaseState &) = default;
    MPSSimulatorBaseState(MPSSimulatorBaseState &&) = default;
    MPSSimulatorBaseState &operator=(const MPSSimulatorBaseState &) = default;
    MPSSimulatorBaseState &operator=(MPSSimulatorBaseState &&) = default;
    virtual ~MPSSimulatorBaseState() = default;

    std::vector<MPSSimulatorInterface::LambdaType> lambdas;
    std::vector<MPSSimulatorInterface::GammaType> gammas;
    // See the corresponding MPSSimulatorBase members.
    bool canonicalFormExact = true;
    MPSSimulatorInterface::IndexType canonicalBond = 0;
    bool schmidtValuesDiscarded = false;
    double weakBranchThreshold = 0.;
    // Persistent trajectories can carry noncanonical tensors. Rebuild their
    // environments lazily after restore, without storing the dense matrices.
    bool persistentGauge = false;
    bool filteredGauge = false;
};

// this is separated from the actual simulator to reduce the class complexity
// here there are the types definitions, the data structures used and some functions that are simpler and/or not so
// important for the implementation for example, the code that converts the MPS to a state vector is here, but it
// wouldn't be needed for a simulation, it's needed just for comparing the results against the statevector simulator
// also the initialization functions are here
//
// Storage: the 'gammas' are NOT the Vidal Gamma tensors, they hold B_i = Gamma_i * lambda_i (the right canonical form,
// as in Hastings' TEBD variant, see M. B. Hastings, J. Math. Phys. 50, 095207 (2009), arXiv:0903.3253). The last site
// has no right lambda, so there B = Gamma. The lambdas are still the Schmidt values on the bonds, lambdas[i] being the
// bond between site i and site i + 1. The state is simply the product B_0 B_1 ... B_{N-1}, the lambdas are needed only
// as the left 'environment' of a site (the reduced density matrix to the left of bond i is diag(lambda_i^2)). The
// advantage over storing the Vidal Gammas is that the two qubit gates never divide by the lambdas, so small singular
// values don't amplify the numerical noise.
class MPSSimulatorBase : public MPSSimulatorInterface
{
  public:
    MPSSimulatorBase() = delete;

    MPSSimulatorBase(size_t N, unsigned int addseed = 0)
        : lambdas(N > 0 ? N - 1 : 0, LambdaType::Ones(1)), gammas(N, GammaType(1, 2, 1))
    {
        if (N == 0)
            throw std::invalid_argument("MPSSimulator requires at least one qubit");

        for (auto &gamma : gammas)
        {
            gamma(0, 0, 0) = 1.;
            gamma(0, 1, 0) = 0.;
        }

        if (addseed == 0)
        {
            std::random_device rdl;
            addseed = rdl();
        }

        const uint64_t timeSeed = std::chrono::high_resolution_clock::now().time_since_epoch().count() + addseed;
        std::seed_seq seed{uint32_t(timeSeed & 0xffffffff), uint32_t(timeSeed >> 32)};
        rng.seed(seed);
    }

    MPSSimulatorBase(const MPSSimulatorBase &) = default;
    MPSSimulatorBase(MPSSimulatorBase &&) = default;
    MPSSimulatorBase &operator=(const MPSSimulatorBase &) = default;
    MPSSimulatorBase &operator=(MPSSimulatorBase &&) = default;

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
        const size_t szm1 = lambdas.size();
        for (size_t i = 0; i < szm1; ++i)
        {
            gammas[i].resize(1, 2, 1);
            gammas[i](0, 0, 0) = 1.;
            gammas[i](0, 1, 0) = 0.;

            lambdas[i].resize(1);
            lambdas[i](0) = 1.;
            bondDimensions.Update(i, 1);
        }

        gammas[szm1].resize(1, 2, 1);
        gammas[szm1](0, 0, 0) = 1.;
        gammas[szm1](0, 1, 0) = 0.;
        canonicalFormExact = true;
        schmidtValuesDiscarded = false;
        weakBranchThreshold = 0.;
    }

    void InitOnesState() override
    {
        const size_t szm1 = lambdas.size();
        for (size_t i = 0; i < szm1; ++i)
        {
            gammas[i].resize(1, 2, 1);
            gammas[i](0, 0, 0) = 0.;
            gammas[i](0, 1, 0) = 1.;

            lambdas[i].resize(1);
            lambdas[i](0) = 1.;
            bondDimensions.Update(i, 1);
        }

        gammas[szm1].resize(1, 2, 1);
        gammas[szm1](0, 0, 0) = 0.;
        gammas[szm1](0, 1, 0) = 1.;
        canonicalFormExact = true;
        schmidtValuesDiscarded = false;
        weakBranchThreshold = 0.;
    }

    void setToQubitState(IndexType q) override
    {
        if (q < 0 || q >= static_cast<IndexType>(gammas.size()))
            throw std::invalid_argument("Qubit index out of bounds");

        Clear();
        gammas[q](0, 0, 0) = 0.;
        gammas[q](0, 1, 0) = 1.;
    }

    void setToBasisState(size_t State) override
    {
        TrySetBasisState(State);
    }

    void setToBasisState(const std::vector<bool> &State) override
    {
        if (State.size() > gammas.size())
            throw std::invalid_argument("Basis state has more bits than the MPS register");

        Clear();

        for (size_t i = 0; i < State.size(); ++i)
        {
            if (State[i] == 1)
            {
                gammas[i](0, 0, 0) = 0.;
                gammas[i](0, 1, 0) = 1.;
            }
        }
    }

    double GetProbability(IndexType qubit, bool zeroVal = true) const override
    {
        if (qubit < 0 || qubit >= static_cast<IndexType>(gammas.size()))
            throw std::invalid_argument("Qubit index out of bounds");

        // the sites to the right are in the right canonical form, so only the left lambda is needed
        if (qubit > 0)
            return ClampProbability(GetProbabilityWithLeftLambda(qubit, zeroVal));

        return ClampProbability(GetProbabilityFirstQubit(zeroVal));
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

    // Keep every positive singular value returned by the solver before applying
    // explicit limits. This can also keep roundoff on otherwise rank-deficient bonds.
    void setKeepNonzeroSingularValues(bool enable)
    {
        keepNonzeroSingularValues = enable;
    }

    bool getKeepNonzeroSingularValues() const
    {
        return keepNonzeroSingularValues;
    }

    void SetMultithreading(bool enable = true) override
    {
        enableMultithreading = enable;
    }

    bool GetMultithreading() const override
    {
        return enableMultithreading;
    }

    // Materializing the full vector for comparison with QubitRegister requires 2^N complex doubles
    // plus contraction workspace. The largest dispatch is N = 31, with a lower limit on 32-bit hosts.
    VectorClass getRegisterStorage() const override
    {
        const size_t sz = gammas.size();
        if (sz >= 32 || sz > sizeof(size_t) * 4)
            throw std::runtime_error("Too many qubits to compute the state vector");

        if (sz < 8)
            return getRegisterStorage8(sz);
        else if (sz < 16)
            return getRegisterStorage16(sz);
        else if (sz < 24)
            return getRegisterStorage24(sz);
        return getRegisterStorage32(sz);
    }

    std::complex<double> getBasisStateAmplitude(size_t State) const override
    {
        std::vector<bool> state(getNrQubits());

        for (size_t i = 0; i < state.size(); ++i)
        {
            state[i] = (State & 1) == 1;
            State >>= 1;
        }

        return getBasisStateAmplitude(state);
    }

    std::complex<double> getBasisStateAmplitude(std::vector<bool> &State) const override
    {
        const size_t nrQubits = getNrQubits();
        if (nrQubits == 0)
            return 0.;
        State.resize(nrQubits, false);

        static const Indexes product_dims{IntIndexPair(1, 0)};
        MatrixTensorType res = gammas[0].chip(State[0] ? 1 : 0, 1);

        // the lambdas are already included in the B tensors
        for (size_t q = 1; q < nrQubits; ++q)
        {
            // why? Needs this intermediary variable here, not even calling eval() works if assigning directly to res
            MatrixTensorType tmp = res.contract(gammas[q].chip(State[q] ? 1 : 0, 1), product_dims);
            res = std::move(tmp);
        }

        return res(0, 0);
    }

    double getBasisStateProbability(size_t State) const override
    {
        return ClampProbability(std::norm(getBasisStateAmplitude(State)));
    }

    double getBasisStateProbability(std::vector<bool> &State) const override
    {
        return ClampProbability(std::norm(getBasisStateAmplitude(State)));
    }

    std::shared_ptr<MPSSimulatorStateInterface> getState() const override
    {
        auto state = std::make_shared<MPSSimulatorBaseState>();
        state->lambdas = lambdas;
        state->gammas = gammas;
        state->canonicalFormExact = canonicalFormExact;
        state->canonicalBond = canonicalBond;
        state->schmidtValuesDiscarded = schmidtValuesDiscarded;
        state->weakBranchThreshold = weakBranchThreshold;

        return state;
    }

    void setState(const std::shared_ptr<MPSSimulatorStateInterface> &state) override
    {
        if (!state)
            return;

        auto stateRef = std::static_pointer_cast<MPSSimulatorBaseState>(state);
        lambdas = stateRef->lambdas;
        bondDimensions.Refresh(lambdas);
        gammas = stateRef->gammas;
        canonicalFormExact = stateRef->canonicalFormExact;
        canonicalBond = stateRef->canonicalBond;
        schmidtValuesDiscarded = stateRef->schmidtValuesDiscarded;
        weakBranchThreshold = stateRef->weakBranchThreshold;
    }

    void setStateDestructive(std::shared_ptr<MPSSimulatorStateInterface> &state) override
    {
        if (!state)
            return;

        auto stateRef = std::static_pointer_cast<MPSSimulatorBaseState>(state);
        lambdas.swap(stateRef->lambdas);
        bondDimensions.Refresh(lambdas);
        gammas.swap(stateRef->gammas);
        canonicalFormExact = stateRef->canonicalFormExact;
        canonicalBond = stateRef->canonicalBond;
        schmidtValuesDiscarded = stateRef->schmidtValuesDiscarded;
        weakBranchThreshold = stateRef->weakBranchThreshold;
    }

    void print() const override
    {
        for (size_t i = 0; i < gammas.size() - 1; ++i)
        {
            std::cout << std::endl << "B (Gamma * Lambda) " << i << ":" << std::endl;
            PrintGamma(i);
            std::cout << "Lambda " << i << ":\n" << lambdas[i] << std::endl;
        }

        std::cout << std::endl << "B (Gamma) " << gammas.size() - 1 << ":" << std::endl;
        PrintGamma(gammas.size() - 1);
    }

    void MoveAtBeginningOfChain(const std::set<IndexType> &qubits) override
    {
        // do nothing, it's here just to provide an implementation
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
    // The scalar overload has historically ignored out-of-range values. The wrapper must
    // only reset its logical placement when this call actually replaces the physical state.
    bool TrySetBasisState(size_t State)
    {
        constexpr size_t stateBits = std::numeric_limits<size_t>::digits;
        if (gammas.size() < stateBits && State >= (size_t{1} << gammas.size()))
            return false;

        Clear();
        for (size_t pos = 0; State; State >>= 1, ++pos)
        {
            if (State & 1)
            {
                gammas[pos](0, 0, 0) = 0.;
                gammas[pos](0, 1, 0) = 1.;
            }
        }
        return true;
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

    void PrintGamma(size_t i) const
    {
        assert(i < gammas.size());
        assert(gammas[i].dimension(1) == 2);

        std::cout << std::endl << "Phys index 0 matrix: " << std::endl;
        for (IndexType j = 0; j < gammas[i].dimension(0); ++j)
        {
            for (IndexType k = 0; k < gammas[i].dimension(2); ++k)
                std::cout << gammas[i](j, 0, k) << " ";
            std::cout << std::endl;
        }
        std::cout << "Phys index 1 matrix: " << std::endl;
        for (IndexType j = 0; j < gammas[i].dimension(0); ++j)
        {
            for (IndexType k = 0; k < gammas[i].dimension(2); ++k)
                std::cout << gammas[i](j, 1, k) << " ";
            std::cout << std::endl;
        }
        std::cout << std::endl;
    }

    // the first site has a left bond dimension of 1, no lambda on the left
    double GetProbabilityFirstQubit(bool zeroVal = true) const
    {
        double res = 0;

        const size_t physIndex = zeroVal ? 0 : 1;
        for (IndexType j = 0; j < gammas[0].dimension(2); ++j)
            for (IndexType i = 0; i < gammas[0].dimension(0); ++i)
                res += std::norm(gammas[0](i, physIndex, j));

        return res;
    }

    double GetProbabilityWithLeftLambda(IndexType qubit, bool zeroVal = true) const
    {
        double res = 0;
        const size_t physIndex = zeroVal ? 0 : 1;

        const IndexType qbit1 = qubit - 1;
        for (IndexType j = 0; j < gammas[qubit].dimension(2); ++j)
            for (IndexType i = 0; i < lambdas[qbit1].size(); ++i)
                res += std::norm(lambdas[qbit1][i] * gammas[qubit](i, physIndex, j));

        return res;
    }

    void ApplySingleQubitGate(const GateClass &gate, IndexType qubit)
    {
        ApplySingleQubitGate(gammas[qubit], gate);
    }

    static void ApplySingleQubitGate(GammaType &gamma, const GateClass &gate)
    {
        ApplySingleQubitGate(gamma, gate.getRawOperatorMatrix());
    }

    static void ApplySingleQubitGate(GammaType &gamma, const MatrixClass &opMat)
    {
        const auto a = opMat(0, 0), b = opMat(0, 1), c = opMat(1, 0), d = opMat(1, 1);
        const IndexType L = gamma.dimension(0), R = gamma.dimension(2);
        // Only exact zeros select the diagonal path; no new numerical cutoff.
        if (b == std::complex<double>{} && c == std::complex<double>{})
        {
            if (a == 1. && d == 1.)
                return;
            for (IndexType r = 0; r < R; ++r)
                for (IndexType l = 0; l < L; ++l)
                {
                    gamma(l, 0, r) *= a;
                    gamma(l, 1, r) *= d;
                }
            return;
        }
        for (IndexType r = 0; r < R; ++r)
            for (IndexType l = 0; l < L; ++l)
            {
                const auto zero = gamma(l, 0, r), one = gamma(l, 1, r);
                gamma(l, 0, r) = a * zero + b * one;
                gamma(l, 1, r) = c * zero + d * one;
            }
    }

  private:
    // the lambdas are already included in the B tensors, so the sites are simply contracted along the bonds
    template <int N>
    static Eigen::Tensor<std::complex<double>, N + 2> ContractNQubits(
        const Eigen::Tensor<std::complex<double>, N + 1> &left, const GammaType &nextQubit)
    {
        static const Indexes productDim{IntIndexPair(N, 0)};

        return left.contract(nextQubit, productDim);
    }

    template <int N> Eigen::Tensor<std::complex<double>, N + 2> GetContractedTensor() const
    {
        return ContractNQubits<N>(GetContractedTensor<N - 1>(), gammas[N - 1]);
    }

    template <int N> static VectorClass GenerateStatevector(const Eigen::Tensor<std::complex<double>, N + 2> &tensor)
    {
        const size_t NrBasisStates = 1ULL << N;
        VectorClass res(NrBasisStates);

        // index for tensor
        std::array<IndexType, N + 2> indices;
        indices[0] = 0;
        indices[N + 1] = 0;

        for (size_t state = 0; state < NrBasisStates; ++state)
        {
            size_t tmp = state;

            for (size_t q = 1; q <= N; ++q)
            {
                indices[q] = tmp & 1;
                tmp >>= 1;
            }

            res(state) = tensor(indices);
        }

        return res;
    }

    template <int N> VectorClass GenerateStatevector() const
    {
        return GenerateStatevector<N>(GetContractedTensor<N>());
    }

    inline VectorClass getRegisterStorage8(size_t sz) const
    {
        switch (sz)
        {
        case 0:
            return {};
        case 1:
            return GenerateStatevector<1>();
        case 2:
            return GenerateStatevector<2>();
        case 3:
            return GenerateStatevector<3>();
        case 4:
            return GenerateStatevector<4>();
        case 5:
            return GenerateStatevector<5>();
        case 6:
            return GenerateStatevector<6>();
        case 7:
            return GenerateStatevector<7>();
        default:
            break;
        }

        return {};
    }

    inline VectorClass getRegisterStorage16(size_t sz) const
    {
        switch (sz)
        {
        case 8:
            return GenerateStatevector<8>();
        case 9:
            return GenerateStatevector<9>();
        case 10:
            return GenerateStatevector<10>();
        case 11:
            return GenerateStatevector<11>();
        case 12:
            return GenerateStatevector<12>();
        case 13:
            return GenerateStatevector<13>();
        case 14:
            return GenerateStatevector<14>();
        case 15:
            return GenerateStatevector<15>();
        default:
            break;
        }

        return {};
    }

    inline VectorClass getRegisterStorage24(size_t sz) const
    {
        switch (sz)
        {
        case 16:
            return GenerateStatevector<16>();
        case 17:
            return GenerateStatevector<17>();
        case 18:
            return GenerateStatevector<18>();
        case 19:
            return GenerateStatevector<19>();
        case 20:
            return GenerateStatevector<20>();
        case 21:
            return GenerateStatevector<21>();
        case 22:
            return GenerateStatevector<22>();
        case 23:
            return GenerateStatevector<23>();
        default:
            break;
        }

        return {};
    }

    inline VectorClass getRegisterStorage32(size_t sz) const
    {
        switch (sz)
        {
        case 24:
            return GenerateStatevector<24>();
        case 25:
            return GenerateStatevector<25>();
        case 26:
            return GenerateStatevector<26>();
        case 27:
            return GenerateStatevector<27>();
        case 28:
            return GenerateStatevector<28>();
        case 29:
            return GenerateStatevector<29>();
        case 30:
            return GenerateStatevector<30>();
        case 31:
            return GenerateStatevector<31>();
        default:
            break;
        }

        return {};
    }

  protected:
    bool limitSize = false;
    bool limitEntanglement = false;
    IndexType chi = 10;                 // if limitSize is true
    double singularValueThreshold = 0.; // if limitEntanglement is true

    // Default is DiscardedWeight (Qiskit Aer's / ITensor's convention), NOT RelativeToMax -
    // see MPSSimulatorInterface::TruncationMode. This is a deliberate default-behavior
    // change: bond-dimension growth under setLimitEntanglement now differs from what every
    // earlier version of this simulator produced unless RelativeToMax is requested explicitly.
    TruncationMode truncationMode = TruncationMode::DiscardedWeight;
    bool keepNonzeroSingularValues = false;

    // if false, the SVDs (and the matrix products) are done single threaded, see SetMultithreading
    bool enableMultithreading = true;

    // The right canonical form is accurate to roundoff until a user cut. A truncation at one bond leaves
    // the stored lambdas of the other bonds, and the orthonormality of the tensors to its left, approximate: whatever
    // reads the environments of a site from them (the probabilities of a measurement, of a Kraus operator) is then
    // off by an amount of the order of the weight discarded. False from such a truncation until the form is rebuilt
    // from the tensors (ReCanonicalize) or the chain is reset; the gauge mode of MPSSimulatorImpl computes its
    // environments from the tensors instead of taking them from the form while this is false.
    bool canonicalFormExact = true;
    // When only part of the chain is canonical, the last split certifies the
    // left spectra through this bond and the right isometries beyond it.
    IndexType canonicalBond = 0;
    // Numerical rank cuts can affect the relative accuracy of a tiny population even when
    // ordinary reads are accurate. Below this population, check the tensors before reporting
    // the value. A nonzero threshold also prevents seeding persistent Grams from the spectra.
    double weakBranchThreshold = 0.;
    // Whether a bond or entanglement limit has discarded Schmidt values since the last reset. Diagnostics
    // and routing rollback use this history even after the caller lifts the limit.
    bool schmidtValuesDiscarded = false;

    BondDimensionSummary<IndexType> bondDimensions;
    std::vector<LambdaType> lambdas;
    std::vector<GammaType> gammas;

    std::mt19937_64 rng;
    std::uniform_real_distribution<double> uniformZeroOne{0, 1};

    const Operators::ZeroProjection<MatrixClass> zeroProjection;
    const Operators::OneProjection<MatrixClass> oneProjection;
};

// This explicit specialization is defined in a header shared by multiple translation units.
template <> inline MPSSimulatorBase::GammaType MPSSimulatorBase::GetContractedTensor<1>() const
{
    return gammas[0];
}
} // namespace TensorNetworks
} // namespace QC
