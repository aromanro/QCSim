#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <iterator>
#include <limits>
#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "Tests.h"

#include "DensityMatrix.h"
#include "MPOSimulator.h"
#include "MPOSimulatorRegressionTests.h"
#include "ProductSwapRegressionTests.h"
#include "QubitRegister.h"
#include "TensorNetworkRegressionTests.h"
#include "ThreeQubitTensorRegressionTests.h"

#define _USE_MATH_DEFINES
#include <math.h>

#define NR_QUBITS_LIMIT_MPO 7

// Each fresh simulator gets a distinct, reproducible stream, including ensembles
// that construct a new simulator for every shot. The suite prints the starting seed.
static uint64_t mpoNextSamplingSeed = 0x4D504F26ULL;

static bool ParseMPOTestSeed(const char *text, uint64_t &seed)
{
    if (!text || !*text || *text < '0' || *text > '9')
        return false;
    try
    {
        size_t consumed = 0;
        const std::string value(text);
        const auto parsed = std::stoull(value, &consumed, 0);
        if (consumed != value.size())
            return false;
        seed = parsed;
        return true;
    }
    catch (const std::exception &)
    {
        return false;
    }
}

static bool MPOTestSeedParsing()
{
    uint64_t seed = 0;
    return ParseMPOTestSeed("0", seed) && seed == 0 && ParseMPOTestSeed("0x100000001", seed) &&
           seed == 0x100000001ULL && ParseMPOTestSeed("18446744073709551615", seed) &&
           seed == std::numeric_limits<uint64_t>::max() && !ParseMPOTestSeed("", seed) &&
           !ParseMPOTestSeed("-1", seed) && !ParseMPOTestSeed("123junk", seed) &&
           !ParseMPOTestSeed("18446744073709551616", seed);
}

template <class Sim> static void MPOSeedNext(Sim &simulator)
{
    simulator.SetSeed(mpoNextSamplingSeed++);
}

template <class Callable> static bool MPO_ExpectInvalidArgument(Callable &&callable, const char *description)
{
    try
    {
        callable();
    }
    catch (const std::invalid_argument &)
    {
        return true;
    }
    catch (const std::exception &ex)
    {
        std::cout << description << " threw the wrong exception: " << ex.what() << std::endl;
        return false;
    }

    std::cout << description << " did not throw std::invalid_argument" << std::endl;
    return false;
}

template <class Callable> static bool MPO_ExpectRuntimeError(Callable &&callable, const char *description)
{
    try
    {
        callable();
    }
    catch (const std::runtime_error &)
    {
        return true;
    }
    catch (const std::exception &ex)
    {
        std::cout << description << " threw the wrong exception: " << ex.what() << std::endl;
        return false;
    }

    std::cout << description << " did not throw std::runtime_error" << std::endl;
    return false;
}

class MPOWrongDeclaredArityGate final : public QC::Gates::AppliedGate<>
{
  public:
    explicit MPOWrongDeclaredArityGate(const Eigen::MatrixXcd &op) : QC::Gates::AppliedGate<>(op)
    {
    }

    size_t getQubitsNumber() const override
    {
        return 1;
    }
};

// these mirror the helpers from MPSSimulatorTests.cpp, kept local to avoid coupling the two test files
static void FillOneQubitGatesMPO(std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> &gates)
{
    gates.emplace_back(std::make_shared<QC::Gates::HadamardGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::HyGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::SGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::SDGGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::TGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::TDGGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::PhaseShiftGate<>>(0.38 * M_PI));
    gates.emplace_back(std::make_shared<QC::Gates::PauliXGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::PauliYGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::PauliZGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::SquareRootNOTGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::SquareRootNOTDagGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::RxGate<>>(M_PI / 3));
    gates.emplace_back(std::make_shared<QC::Gates::RyGate<>>(M_PI / 7));
    gates.emplace_back(std::make_shared<QC::Gates::RzGate<>>(M_PI / 5));
    gates.emplace_back(std::make_shared<QC::Gates::UGate<>>(M_PI / 3, M_PI / 5));
}

static void FillTwoQubitGatesMPO(std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> &gates)
{
    gates.emplace_back(std::make_shared<QC::Gates::SwapGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::iSwapGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::CNOTGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::ControlledYGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::ControlledZGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::ControlledHadamardGate<>>());
    gates.emplace_back(std::make_shared<QC::Gates::ControlledPhaseShiftGate<>>(M_PI / 3));
    gates.emplace_back(std::make_shared<QC::Gates::ControlledUGate<>>(M_PI / 3, M_PI / 7));
    gates.emplace_back(std::make_shared<QC::Gates::ControlledRxGate<>>(M_PI / 5));
}

// builds the reference density matrix rho = |psi><psi| from the statevector simulator
static Eigen::MatrixXcd ReferenceDensityMatrix(const QC::QubitRegister<> &reg)
{
    return reg.getDensityMatrix();
}

static bool CompareDensityMatrices(const Eigen::MatrixXcd &rhoRef, const Eigen::MatrixXcd &rhoMPO, int nrQubits,
                                   double err = 1E-3)
{
    if (rhoRef.rows() != rhoMPO.rows() || rhoRef.cols() != rhoMPO.cols())
    {
        std::cout << "Density matrix dimensions mismatch for the MPO simulator for " << nrQubits << " qubits"
                  << std::endl;
        return false;
    }

    for (Eigen::Index r = 0; r < rhoRef.rows(); ++r)
        for (Eigen::Index c = 0; c < rhoRef.cols(); ++c)
            if (!approxEqual(rhoRef(r, c), rhoMPO(r, c), err))
            {
                std::cout << "Density matrix element (" << r << ", " << c
                          << ") simulation test failed for the MPO simulator for " << nrQubits << " qubits"
                          << std::endl;
                std::cout << "Reference: " << rhoRef(r, c) << " vs MPO: " << rhoMPO(r, c) << std::endl;

                return false;
            }

    return true;
}

// applies the same one and two qubit gates (on adjacent qubits) to both an MPO simulator and a statevector
// register, comparing the resulting density matrix against |psi><psi| after each gate
static bool OneAndTwoQubitGatesTestMPO()
{
    std::cout << "\nMPO simulator state test for both one and two qubit gates" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    std::uniform_int_distribution nrGatesDistr(25, 50);
    std::uniform_int_distribution gateDistr(0, static_cast<int>(gates.size()) - 1);

    for (int nrQubits = 2; nrQubits < NR_QUBITS_LIMIT_MPO; ++nrQubits)
    {
        std::uniform_int_distribution qubitDistr(0, nrQubits - 1);
        std::uniform_int_distribution qubitDistr2(0, nrQubits - 2);

        for (int t = 0; t < 10; ++t)
        {
            QC::TensorNetworks::MPOSimulatorImpl mpo(nrQubits);
            MPOSeedNext(mpo);
            QC::QubitRegister<> reg(nrQubits);

            const int lim = nrGatesDistr(gen);

            for (int i = 0; i < lim; ++i)
            {
                const int gate = gateDistr(gen);
                const bool twoQubitsGate = gates[gate]->getQubitsNumber() == 2;
                int qubit1 = twoQubitsGate ? qubitDistr2(gen) : qubitDistr(gen);
                int qubit2 = qubit1 + 1;

                if (twoQubitsGate && dist_bool(gen))
                    std::swap(qubit1, qubit2);

                mpo.ApplyGate(*gates[gate], qubit1, qubit2);
                reg.ApplyGate(*gates[gate], qubit1, qubit2);
            }

            const Eigen::MatrixXcd rhoRef = ReferenceDensityMatrix(reg);
            const Eigen::MatrixXcd rhoMPO = mpo.getDensityMatrix();

            if (!CompareDensityMatrices(rhoRef, rhoMPO, nrQubits))
                return false;

            std::cout << "." << std::flush;
        }
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// like the above, but using the higher level MPOSimulator that swaps non adjacent qubits together
static bool NonAdjacentGatesTestMPO()
{
    std::cout << "\nMPO simulator state test with non adjacent two qubit gates" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    std::uniform_int_distribution nrGatesDistr(25, 50);
    std::uniform_int_distribution gateDistr(0, static_cast<int>(gates.size()) - 1);

    for (int nrQubits = 3; nrQubits < NR_QUBITS_LIMIT_MPO; ++nrQubits)
    {
        std::uniform_int_distribution qubitDistr(0, nrQubits - 1);

        for (int t = 0; t < 10; ++t)
        {
            QC::TensorNetworks::MPOSimulator mpo(nrQubits);
            MPOSeedNext(mpo);
            QC::QubitRegister<> reg(nrQubits);

            const int lim = nrGatesDistr(gen);

            for (int i = 0; i < lim; ++i)
            {
                const int gate = gateDistr(gen);
                const bool twoQubitsGate = gates[gate]->getQubitsNumber() == 2;

                int qubit1 = qubitDistr(gen);
                int qubit2 = qubit1;
                if (twoQubitsGate)
                {
                    // pick a different qubit, possibly non adjacent
                    while (qubit2 == qubit1)
                        qubit2 = qubitDistr(gen);
                }

                mpo.ApplyGate(*gates[gate], qubit1, qubit2);
                reg.ApplyGate(*gates[gate], qubit1, qubit2);
            }

            const Eigen::MatrixXcd rhoRef = ReferenceDensityMatrix(reg);
            const Eigen::MatrixXcd rhoMPO = mpo.getDensityMatrix();

            if (!CompareDensityMatrices(rhoRef, rhoMPO, nrQubits))
                return false;

            std::cout << "." << std::flush;
        }
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

static bool NumericalRankStabilityTestMPO()
{
    std::cout << "\nMPO simulator numerical rank stability test" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    struct CircuitStep
    {
        size_t gate;
        Eigen::Index qubit1;
        Eigen::Index qubit2;
    };

    // This circuit creates roundoff-only singular values and then routes a gate
    // across them. With the Vidal form (dividing by the lambdas), retaining those values
    // made the pseudoinverse amplify SVD noise into percent-level density-matrix errors.
    // The implementation does not divide by the lambdas anymore (Hastings' method),
    // but this remains a useful precision regression test.
    const std::array<CircuitStep, 11> circuit{{{2, 0, 0},
                                               {24, 2, 4},
                                               {22, 0, 1},
                                               {18, 0, 3},
                                               {0, 4, 4},
                                               {23, 0, 4},
                                               {1, 3, 3},
                                               {5, 3, 3},
                                               {0, 5, 5},
                                               {11, 0, 0},
                                               {22, 4, 1}}};

    QC::TensorNetworks::MPOSimulator mpo(6);
    MPOSeedNext(mpo);
    QC::QubitRegister<> reg(6);
    for (const auto &step : circuit)
    {
        mpo.ApplyGate(*gates[step.gate], step.qubit1, step.qubit2);
        reg.ApplyGate(*gates[step.gate], step.qubit1, step.qubit2);
    }

    if (!CompareDensityMatrices(ReferenceDensityMatrix(reg), mpo.getDensityMatrix(), 6, 1E-10))
    {
        std::cout << "MPO numerical-rank filtering did not prevent roundoff amplification" << std::endl;
        return false;
    }

    std::cout << "Success" << std::endl;
    return true;
}

// A SWAP gate is applied by exchanging the two logical qubits in the map: no routing, no tensor
// update and no bond notification, while the density matrix still matches the reference.
static bool SwapRelabelTestMPO()
{
    std::cout << "\nMPO simulator SWAP relabelling test" << std::endl;

    constexpr int nrQubits = 5;
    QC::TensorNetworks::MPOSimulator mpo(nrQubits);
    MPOSeedNext(mpo);
    QC::QubitRegister<> reg(nrQubits);

    QC::Gates::HadamardGate<> hGate;
    QC::Gates::CNOTGate<> cnotGate;
    QC::Gates::RyGate<> ryGate(M_PI / 5);
    QC::Gates::SwapGate<> swapGate;

    const auto applyBoth = [&](const auto &gate, int qubit, int controllingQubit = 0) {
        mpo.ApplyGate(gate, qubit, controllingQubit);
        reg.ApplyGate(gate, qubit, controllingQubit);
    };

    applyBoth(hGate, 0);
    applyBoth(cnotGate, 1, 0);
    applyBoth(ryGate, 3);
    applyBoth(cnotGate, 4, 3);

    int meetingCallbacks = 0, bondCallbacks = 0;
    mpo.SetMeetingPositionCallback([&](const std::vector<Eigen::Index> &) {
        ++meetingCallbacks;
        return Eigen::Index{-1};
    });
    mpo.SetBondDimensionCallback([&](const std::vector<Eigen::Index> &) { ++bondCallbacks; });

    const auto bondsBefore = mpo.getBondDimensions();
    auto expectedMap = mpo.getQubitsMap();
    std::swap(expectedMap[0], expectedMap[4]);
    std::swap(expectedMap[1], expectedMap[3]);

    applyBoth(swapGate, 0, 4); // chain ends
    applyBoth(swapGate, 3, 1); // non-adjacent, both entangled

    if (meetingCallbacks != 0 || bondCallbacks != 0 || mpo.getBondDimensions() != bondsBefore ||
        mpo.getQubitsMap() != expectedMap)
    {
        std::cout << "A SWAP gate routed qubits or changed the tensors instead of relabelling them" << std::endl;
        return false;
    }

    if (!CompareDensityMatrices(ReferenceDensityMatrix(reg), mpo.getDensityMatrix(), nrQubits))
        return false;

    // the same holds through the explicit operator API, which applies rho -> A rho A^dagger
    mpo.ApplyOperator(swapGate, 2, 4);
    reg.ApplyGate(swapGate, 2, 4);
    if (meetingCallbacks != 0 || bondCallbacks != 0 || mpo.getBondDimensions() != bondsBefore)
    {
        std::cout << "A SWAP operator routed qubits or changed the tensors instead of relabelling them" << std::endl;
        return false;
    }

    // later gates, including routed ones, act on the relabelled qubits
    applyBoth(cnotGate, 4, 1);
    applyBoth(ryGate, 0);
    applyBoth(cnotGate, 2, 0);

    if (!CompareDensityMatrices(ReferenceDensityMatrix(reg), mpo.getDensityMatrix(), nrQubits))
        return false;

    std::cout << "Success" << std::endl;

    return true;
}

static bool MeetingPositionCallbackTestMPO()
{
    std::cout << "\nMPO simulator meeting position callback test" << std::endl;

    constexpr int nrQubits = 5;
    QC::TensorNetworks::MPOSimulator mpo(nrQubits);
    MPOSeedNext(mpo);
    QC::QubitRegister<> reg(nrQubits);

    QC::Gates::HadamardGate<> hGate;
    QC::Gates::CNOTGate<> cnotGate;
    mpo.ApplyGate(hGate, 0);
    reg.ApplyGate(hGate, 0);

    const auto expectedBondDimensions = mpo.getBondDimensions();
    int callbackCalls = 0;
    bool receivedExpectedBondDimensions = false;
    mpo.SetMeetingPositionCallback([&](const std::vector<Eigen::Index> &bondDimensions) {
        ++callbackCalls;
        receivedExpectedBondDimensions = bondDimensions == expectedBondDimensions;
        return Eigen::Index{2};
    });

    // Logical qubits 0 and 4 start at the chain ends. Meeting at bond 2
    // moves them to physical positions 2 and 3, respectively.
    mpo.ApplyGate(cnotGate, 4, 0);
    reg.ApplyGate(cnotGate, 4, 0);

    if (callbackCalls != 1 || !receivedExpectedBondDimensions)
    {
        std::cout << "MPO meeting position callback was not called with the current bond dimensions" << std::endl;
        return false;
    }

    const auto state = std::static_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(mpo.getState());
    const std::vector<Eigen::Index> expectedMap{2, 0, 1, 4, 3};
    if (!state || state->qubitsMap != expectedMap)
    {
        std::cout << "MPO meeting position callback did not route the qubits to the requested bond" << std::endl;
        return false;
    }

    if (!CompareDensityMatrices(ReferenceDensityMatrix(reg), mpo.getDensityMatrix(), nrQubits))
        return false;

    // Once adjacent, applying another two-qubit gate must not invoke the routing callback.
    mpo.ApplyGate(cnotGate, 4, 0);
    if (callbackCalls != 1)
    {
        std::cout << "MPO meeting position callback was called for adjacent qubits" << std::endl;
        return false;
    }

    std::cout << "\nSuccess" << std::endl;
    return true;
}

static bool OptimalMeetingPositionTestMPO()
{
    std::cout << "\nMPO simulator optimal meeting position test" << std::endl;

    constexpr int nrQubits = 5;
    QC::Gates::HadamardGate<> hGate;
    QC::Gates::CNOTGate<> cnotGate;

    auto prepareUnevenBonds = [&](QC::TensorNetworks::MPOSimulator &mpo, QC::QubitRegister<> *reg) {
        mpo.ApplyGate(hGate, 0);
        mpo.ApplyGate(cnotGate, 1, 0);
        mpo.ApplyGate(hGate, 4);
        mpo.ApplyGate(cnotGate, 3, 4);
        if (reg)
        {
            reg->ApplyGate(hGate, 0);
            reg->ApplyGate(cnotGate, 1, 0);
            reg->ApplyGate(hGate, 4);
            reg->ApplyGate(cnotGate, 3, 4);
        }
    };

    QC::TensorNetworks::MPOSimulator probe(nrQubits);
    MPOSeedNext(probe);
    prepareUnevenBonds(probe, nullptr);
    const auto bondDimensions = probe.getBondDimensions();
    if (bondDimensions.size() != 4 || bondDimensions[0] <= bondDimensions[1] ||
        bondDimensions[3] <= bondDimensions[1] || bondDimensions[1] != bondDimensions[2])
    {
        std::cout << "MPO optimal meeting position test could not prepare uneven bond dimensions" << std::endl;
        return false;
    }

    const std::vector<Eigen::Index> expectedOptimalMap{1, 0, 3, 4, 2};
    // Product-state heuristic: qubits 0 and 4 straddle the chain middle, so they
    // meet there rather than at the lower qubit. The swap-up case moves qubit 0
    // toward qubit 2 because qubit 2 is closer to the far end.
    const std::vector<Eigen::Index> expectedHeuristicMap{1, 0, 3, 4, 2};
    const std::vector<Eigen::Index> expectedHeuristicSwapUpMap{1, 0, 2, 3, 4};

    {
        QC::TensorNetworks::MPOSimulator mpo(nrQubits);
        MPOSeedNext(mpo);
        QC::QubitRegister<> reg(nrQubits);
        prepareUnevenBonds(mpo, &reg);

        mpo.ApplyGate(cnotGate, 4, 0);
        reg.ApplyGate(cnotGate, 4, 0);

        const auto state = std::static_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(mpo.getState());
        if (!state || state->qubitsMap != expectedOptimalMap)
        {
            std::cout << "MPO default optimal meeting position did not meet at the cheapest bond" << std::endl;
            return false;
        }
        if (!CompareDensityMatrices(ReferenceDensityMatrix(reg), mpo.getDensityMatrix(), nrQubits))
            return false;
    }

    {
        QC::TensorNetworks::MPOSimulator mpo(nrQubits);
        MPOSeedNext(mpo);
        mpo.SetUseOptimalMeetingPosition(false);
        mpo.ApplyGate(cnotGate, 4, 0);

        const auto state = std::static_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(mpo.getState());
        if (!state || state->qubitsMap != expectedHeuristicMap)
        {
            std::cout << "MPO midpoint heuristic was not used after disabling optimal meeting position" << std::endl;
            return false;
        }
    }

    {
        QC::TensorNetworks::MPOSimulator mpo(nrQubits);
        MPOSeedNext(mpo);
        mpo.SetUseOptimalMeetingPosition(false);
        mpo.ApplyGate(cnotGate, 2, 0);

        const auto state = std::static_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(mpo.getState());
        if (!state || state->qubitsMap != expectedHeuristicSwapUpMap)
        {
            std::cout << "MPO heuristic did not move the nearer-end qubit toward the other" << std::endl;
            return false;
        }
    }

    {
        QC::TensorNetworks::MPOSimulator mpo(nrQubits);
        MPOSeedNext(mpo);
        prepareUnevenBonds(mpo, nullptr);
        mpo.SetMeetingPositionCallback([](const std::vector<Eigen::Index> &) { return Eigen::Index{2}; });
        mpo.ApplyGate(cnotGate, 4, 0);

        const auto state = std::static_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(mpo.getState());
        const std::vector<Eigen::Index> expectedCallbackMap{2, 0, 1, 4, 3};
        if (!state || state->qubitsMap != expectedCallbackMap)
        {
            std::cout << "MPO meeting position callback did not take priority over the local optimizer" << std::endl;
            return false;
        }
    }

    {
        QC::TensorNetworks::MPOSimulator mpo(nrQubits);
        MPOSeedNext(mpo);
        prepareUnevenBonds(mpo, nullptr);
        mpo.SetMeetingPositionCallback([](const std::vector<Eigen::Index> &) { return Eigen::Index{-1}; });
        mpo.ApplyGate(cnotGate, 4, 0);

        const auto state = std::static_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(mpo.getState());
        if (!state || state->qubitsMap != expectedOptimalMap)
        {
            std::cout << "MPO invalid meeting position did not fall back to the local optimizer" << std::endl;
            return false;
        }
    }

    {
        QC::TensorNetworks::MPOSimulator mpo(nrQubits);
        MPOSeedNext(mpo);
        mpo.SetUseOptimalMeetingPosition(false);
        mpo.SetMeetingPositionCallback([](const std::vector<Eigen::Index> &) { return Eigen::Index{-1}; });
        mpo.ApplyGate(cnotGate, 4, 0);

        const auto state = std::static_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(mpo.getState());
        if (!state || state->qubitsMap != expectedHeuristicMap)
        {
            std::cout << "MPO invalid meeting position did not fall back to the routing heuristic" << std::endl;
            return false;
        }
    }

    {
        QC::TensorNetworks::MPOSimulator mpo(nrQubits);
        MPOSeedNext(mpo);
        mpo.SetUseOptimalMeetingPosition(false);
        auto clone = mpo.Clone();
        clone->ApplyGate(cnotGate, 4, 0);

        const auto state = std::static_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(clone->getState());
        if (!state || state->qubitsMap != expectedHeuristicMap)
        {
            std::cout << "MPO clone did not copy the optimal meeting position flag" << std::endl;
            return false;
        }
    }

    std::cout << "\nSuccess" << std::endl;
    return true;
}

static bool InitialQubitsMapTestMPO()
{
    std::cout << "\nMPO simulator initial qubits map test" << std::endl;

    constexpr int nrQubits = 4;
    QC::TensorNetworks::MPOSimulator mpo(nrQubits);
    MPOSeedNext(mpo);
    QC::QubitRegister<> reg(nrQubits);
    const std::vector<long long int> initialMap{2, 0, 3, 1};
    mpo.SetInitialQubitsMap(initialMap);

    const auto mappedState = std::dynamic_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(mpo.getState());
    const std::vector<Eigen::Index> expectedMap{2, 0, 3, 1};
    const std::vector<Eigen::Index> expectedInverse{1, 3, 0, 2};
    if (!mappedState || mappedState->qubitsMap != expectedMap || mappedState->qubitsMapInv != expectedInverse)
    {
        std::cout << "MPO initial qubits map or its inverse was set incorrectly" << std::endl;
        return false;
    }

    QC::Gates::HadamardGate<> h;
    QC::Gates::CNOTGate<> cnot;
    mpo.ApplyGate(h, 0);
    mpo.ApplyGate(cnot, 3, 0);
    reg.ApplyGate(h, 0);
    reg.ApplyGate(cnot, 3, 0);
    if (!CompareDensityMatrices(ReferenceDensityMatrix(reg), mpo.getDensityMatrix(), nrQubits))
        return false;

    const Eigen::MatrixXcd beforeInvalidMap = mpo.getDensityMatrix();
    const auto stateBeforeInvalidMap = std::dynamic_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(mpo.getState());
    if (!MPO_ExpectInvalidArgument([&] { mpo.SetInitialQubitsMap({0, 1, 2}); }, "Wrong-size initial MPO qubit map") ||
        !MPO_ExpectInvalidArgument([&] { mpo.SetInitialQubitsMap({0, 1, 1, 3}); },
                                   "Duplicate entry in initial MPO qubit map") ||
        !MPO_ExpectInvalidArgument([&] { mpo.SetInitialQubitsMap({0, 1, 2, -1}); },
                                   "Negative entry in initial MPO qubit map") ||
        !MPO_ExpectInvalidArgument([&] { mpo.SetInitialQubitsMap({0, 1, 2, 4}); },
                                   "Out-of-range entry in initial MPO qubit map"))
        return false;

    const auto stateAfterInvalidMap = std::dynamic_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(mpo.getState());
    if (!stateBeforeInvalidMap || !stateAfterInvalidMap ||
        stateAfterInvalidMap->qubitsMap != stateBeforeInvalidMap->qubitsMap ||
        stateAfterInvalidMap->qubitsMapInv != stateBeforeInvalidMap->qubitsMapInv ||
        (mpo.getDensityMatrix() - beforeInvalidMap).norm() > 1E-12)
    {
        std::cout << "A rejected initial MPO qubit map changed the simulator" << std::endl;
        return false;
    }

    std::cout << "Success" << std::endl;
    return true;
}

static bool BondDimensionCallbackTestMPO()
{
    std::cout << "\nMPO simulator bond dimension callback test" << std::endl;

    QC::TensorNetworks::MPOSimulator mpo(4);
    MPOSeedNext(mpo);
    QC::Gates::HadamardGate<> hGate;
    QC::Gates::CNOTGate<> cnotGate;

    int callbackCalls = 0;
    std::vector<Eigen::Index> lastBondDimensions;
    mpo.SetBondDimensionCallback([&](const std::vector<Eigen::Index> &bondDimensions) {
        ++callbackCalls;
        lastBondDimensions = bondDimensions;
    });

    // One-qubit operations cannot change a bond dimension and do not notify.
    mpo.ApplyGate(hGate, 0);
    if (callbackCalls != 0)
    {
        std::cout << "MPO bond dimension callback was called for a one-qubit operation" << std::endl;
        return false;
    }

    // Routing qubits 0 and 3 requires two swaps, followed by the two-qubit operation.
    mpo.ApplyGate(cnotGate, 3, 0);
    if (callbackCalls != 3 || lastBondDimensions != mpo.getBondDimensions())
    {
        std::cout << "MPO bond dimension callback did not report routing and gate updates" << std::endl;
        return false;
    }

    // Collapsing measurements notify as in MPSSimulator; sampling without collapse does not.
    mpo.MeasureQubit(0);
    if (callbackCalls != 4 || lastBondDimensions != mpo.getBondDimensions())
    {
        std::cout << "MPO bond dimension callback did not report a measurement update" << std::endl;
        return false;
    }
    mpo.MeasureNoCollapse();
    if (callbackCalls != 4)
    {
        std::cout << "MPO bond dimension callback was called for sampling without collapse" << std::endl;
        return false;
    }

    // MPO-specific two-qubit mutation paths notify too.
    mpo.ApplyOperatorAndNormalize(cnotGate, 3, 0);
    std::vector<Eigen::MatrixXcd> identityChannel{Eigen::MatrixXcd::Identity(4, 4)};
    mpo.ApplyKrausOperators(identityChannel, 3, 0);
    if (callbackCalls != 6 || lastBondDimensions != mpo.getBondDimensions())
    {
        std::cout << "MPO bond dimension callback did not report normalized or Kraus updates" << std::endl;
        return false;
    }

    // Clones preserve the callback, and passing nullptr clears it.
    auto clone = mpo.Clone();
    clone->ApplyGate(cnotGate, 3, 0);
    if (callbackCalls != 7 || lastBondDimensions != clone->getBondDimensions())
    {
        std::cout << "MPO clone did not preserve the bond dimension callback" << std::endl;
        return false;
    }
    clone->SetBondDimensionCallback(nullptr);
    clone->ApplyGate(cnotGate, 3, 0);
    if (callbackCalls != 7)
    {
        std::cout << "MPO bond dimension callback was not cleared" << std::endl;
        return false;
    }

    std::cout << "\nSuccess" << std::endl;
    return true;
}

// checks the trace stays 1 and the per qubit probabilities match the statevector ones
static bool TraceAndProbabilitiesTestMPO()
{
    std::cout << "\nMPO simulator trace and qubit probabilities test" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    std::uniform_int_distribution nrGatesDistr(25, 50);
    std::uniform_int_distribution gateDistr(0, static_cast<int>(gates.size()) - 1);

    for (int nrQubits = 2; nrQubits < NR_QUBITS_LIMIT_MPO; ++nrQubits)
    {
        std::uniform_int_distribution qubitDistr(0, nrQubits - 1);
        std::uniform_int_distribution qubitDistr2(0, nrQubits - 2);

        for (int t = 0; t < 10; ++t)
        {
            QC::TensorNetworks::MPOSimulatorImpl mpo(nrQubits);
            MPOSeedNext(mpo);
            QC::QubitRegister<> reg(nrQubits);

            const int lim = nrGatesDistr(gen);

            for (int i = 0; i < lim; ++i)
            {
                const int gate = gateDistr(gen);
                const bool twoQubitsGate = gates[gate]->getQubitsNumber() == 2;
                int qubit1 = twoQubitsGate ? qubitDistr2(gen) : qubitDistr(gen);
                int qubit2 = qubit1 + 1;

                if (twoQubitsGate && dist_bool(gen))
                    std::swap(qubit1, qubit2);

                mpo.ApplyGate(*gates[gate], qubit1, qubit2);
                reg.ApplyGate(*gates[gate], qubit1, qubit2);
            }

            const std::complex<double> trace = mpo.Trace();
            if (!approxEqual(trace, std::complex<double>(1., 0.), 1E-3))
            {
                std::cout << "Trace test failed for the MPO simulator for " << nrQubits << " qubits, trace is " << trace
                          << std::endl;
                return false;
            }

            for (int q = 0; q < nrQubits; ++q)
            {
                const double probMPO = mpo.GetProbability(q, false); // probability for |1>
                const double probReg = reg.GetQubitProbability(q);

                if (!approxEqual(probMPO, probReg, 1E-3))
                {
                    std::cout << "Qubit " << q << " probability test failed for the MPO simulator for " << nrQubits
                              << " qubits" << std::endl;
                    std::cout << "Reference: " << probReg << " vs MPO: " << probMPO << std::endl;
                    return false;
                }
            }

            std::cout << "." << std::flush;
        }
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// checks the measurement statistics roughly match the statevector ones
static bool MeasurementsTestMPO()
{
    std::cout << "\nMPO simulator measurements test" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    std::uniform_int_distribution gateDistr(0, static_cast<int>(gates.size()) - 1);

    const int nrMeasurements = 10000;

    for (int nrQubits = 2; nrQubits < 5; ++nrQubits)
    {
        std::uniform_int_distribution qubitDistr(0, nrQubits - 1);
        std::uniform_int_distribution qubitDistr2(0, nrQubits - 2);

        // build a fixed random circuit (adjacent gates) to compare statistics on
        std::vector<QC::Gates::AppliedGate<>> circuit;
        const int lim = 25;
        for (int i = 0; i < lim; ++i)
        {
            const int gate = gateDistr(gen);
            const bool twoQubitsGate = gates[gate]->getQubitsNumber() == 2;
            int qubit1 = twoQubitsGate ? qubitDistr2(gen) : qubitDistr(gen);
            int qubit2 = qubit1 + 1;
            if (twoQubitsGate && dist_bool(gen))
                std::swap(qubit1, qubit2);

            QC::Gates::AppliedGate<> appliedGate(gates[gate]->getRawOperatorMatrix(), qubit1, qubit2);
            circuit.push_back(std::move(appliedGate));
        }

        std::unordered_map<std::vector<bool>, int> measurementsRegMap;
        std::unordered_map<std::vector<bool>, int> measurementsMPOMap;

        for (int t2 = 0; t2 < nrMeasurements; ++t2)
        {
            QC::TensorNetworks::MPOSimulatorImpl mpo(nrQubits);
            MPOSeedNext(mpo);
            QC::QubitRegister<> reg(nrQubits);

            for (const auto &gate : circuit)
            {
                mpo.ApplyGate(gate);
                reg.ApplyGate(gate);
            }

            std::vector<bool> measurementsReg(nrQubits);
            std::vector<bool> measurementsMPO(nrQubits);

            for (int q = 0; q < nrQubits; ++q)
            {
                measurementsReg[q] = reg.MeasureQubit(q);
                measurementsMPO[q] = mpo.MeasureQubit(q);
            }
            ++measurementsRegMap[measurementsReg];
            ++measurementsMPOMap[measurementsMPO];
        }

        std::cout << "." << std::flush;

        for (const auto &[key, value] : measurementsRegMap)
        {
            const double dif = std::abs(static_cast<double>(measurementsMPOMap[key] - value) / nrMeasurements);
            if (dif > 0.05)
            {
                std::cout << "Measurements test failed for the MPO simulator for " << nrQubits << " qubits"
                          << std::endl;
                std::cout << "Might fail due to the randomness of the measurements\n" << std::endl;
                std::cout << "Difference: " << dif << std::endl;
                return false;
            }
        }
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// builds the reference density matrix for a classical mixture sum_k prob_k |state_k><state_k|
// directly as a diagonal matrix (the probabilities are normalized to sum to 1)
static Eigen::MatrixXcd ReferenceMixtureDensityMatrix(const std::vector<std::pair<size_t, double>> &mixture,
                                                      int nrQubits)
{
    const Eigen::Index dim = static_cast<Eigen::Index>(1ULL << nrQubits);
    Eigen::MatrixXcd rho = Eigen::MatrixXcd::Zero(dim, dim);

    double total = 0.;
    for (const auto &[state, prob] : mixture)
        if (prob > 0.)
            total += prob;

    if (total <= 0.)
        return rho;

    for (const auto &[state, prob] : mixture)
        if (prob > 0.)
            rho(static_cast<Eigen::Index>(state), static_cast<Eigen::Index>(state)) += prob / total;

    return rho;
}

// checks that setToMixtureOfBasisStates produces the expected diagonal density matrix with unit trace
static bool MixtureOfBasisStatesTestMPO()
{
    std::cout << "\nMPO simulator mixture of basis states test" << std::endl;

    for (int nrQubits = 2; nrQubits < NR_QUBITS_LIMIT_MPO; ++nrQubits)
    {
        const size_t nrBasisStates = 1ULL << nrQubits;
        std::uniform_int_distribution<size_t> stateDistr(0, nrBasisStates - 1);

        for (int t = 0; t < 20; ++t)
        {
            // build a random mixture (possibly with repeated states, which should be merged)
            std::uniform_int_distribution nrTermsDistr(1, static_cast<int>(nrBasisStates));
            const int nrTerms = nrTermsDistr(gen);

            std::vector<std::pair<size_t, double>> mixture;
            for (int k = 0; k < nrTerms; ++k)
                mixture.emplace_back(stateDistr(gen), dist_ampl(gen) + 1.5); // weights in (0.5, 2.5), always positive

            QC::TensorNetworks::MPOSimulatorImpl mpo(nrQubits);
            MPOSeedNext(mpo);
            mpo.setToMixtureOfBasisStates(mixture);

            const Eigen::MatrixXcd rhoRef = ReferenceMixtureDensityMatrix(mixture, nrQubits);
            const Eigen::MatrixXcd rhoMPO = mpo.getDensityMatrix();

            if (!CompareDensityMatrices(rhoRef, rhoMPO, nrQubits))
                return false;

            const std::complex<double> trace = mpo.Trace();
            if (!approxEqual(trace, std::complex<double>(1., 0.), 1E-3))
            {
                std::cout << "Trace of the mixture is not 1 for the MPO simulator for " << nrQubits << " qubits, it's "
                          << trace << std::endl;
                return false;
            }

            std::cout << "." << std::flush;
        }
    }

    // also exercise the std::vector<bool> overload on a simple known mixture
    {
        const int nrQubits = 3;
        QC::TensorNetworks::MPOSimulatorImpl mpo(nrQubits);
        MPOSeedNext(mpo);

        // 0.25 |000><000| + 0.75 |101><101|
        std::vector<std::pair<std::vector<bool>, double>> mixture;
        mixture.emplace_back(std::vector<bool>{false, false, false}, 1.0);
        mixture.emplace_back(std::vector<bool>{true, false, true}, 3.0);
        mpo.setToMixtureOfBasisStates(mixture);

        const Eigen::MatrixXcd rhoMPO = mpo.getDensityMatrix();
        Eigen::MatrixXcd rhoRef = Eigen::MatrixXcd::Zero(8, 8);
        rhoRef(0, 0) = 0.25; // 000
        rhoRef(5, 5) = 0.75; // 101 = bit0 + bit2 = 1 + 4 = 5

        if (!CompareDensityMatrices(rhoRef, rhoMPO, nrQubits))
            return false;

        std::cout << "." << std::flush;
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// checks that evolving a mixture under a circuit equals the probability weighted average of evolving
// each pure component: U (sum_k p_k |s_k><s_k|) U^dagger = sum_k p_k (U|s_k>)(U|s_k>)^dagger
static bool MixtureEvolutionTestMPO()
{
    std::cout << "\nMPO simulator mixture evolution test" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    std::uniform_int_distribution nrGatesDistr(15, 30);
    std::uniform_int_distribution gateDistr(0, static_cast<int>(gates.size()) - 1);

    for (int nrQubits = 2; nrQubits < 5; ++nrQubits)
    {
        const size_t nrBasisStates = 1ULL << nrQubits;
        std::uniform_int_distribution<size_t> stateDistr(0, nrBasisStates - 1);
        std::uniform_int_distribution qubitDistr(0, nrQubits - 1);
        std::uniform_int_distribution qubitDistr2(0, nrQubits - 2);

        for (int t = 0; t < 10; ++t)
        {
            // random normalized mixture of distinct basis states
            std::uniform_int_distribution nrTermsDistr(1, static_cast<int>(nrBasisStates));
            const int nrTerms = nrTermsDistr(gen);

            std::vector<std::pair<size_t, double>> mixture;
            double total = 0.;
            for (int k = 0; k < nrTerms; ++k)
            {
                const double w = dist_ampl(gen) + 1.5;
                mixture.emplace_back(stateDistr(gen), w);
                total += w;
            }

            // build a fixed random circuit (adjacent gates) applied to all simulators
            const int lim = nrGatesDistr(gen);
            std::vector<QC::Gates::AppliedGate<>> circuit;
            for (int i = 0; i < lim; ++i)
            {
                const int gate = gateDistr(gen);
                const bool twoQubitsGate = gates[gate]->getQubitsNumber() == 2;
                int qubit1 = twoQubitsGate ? qubitDistr2(gen) : qubitDistr(gen);
                int qubit2 = qubit1 + 1;
                if (twoQubitsGate && dist_bool(gen))
                    std::swap(qubit1, qubit2);

                circuit.emplace_back(gates[gate]->getRawOperatorMatrix(), qubit1, qubit2);
            }

            // evolve the mixture in the MPO simulator
            QC::TensorNetworks::MPOSimulatorImpl mpo(nrQubits);
            MPOSeedNext(mpo);
            mpo.setToMixtureOfBasisStates(mixture);
            for (const auto &gate : circuit)
                mpo.ApplyGate(gate);
            const Eigen::MatrixXcd rhoMPO = mpo.getDensityMatrix();

            // build the reference as the probability weighted average of the evolved pure components
            const Eigen::Index dim = static_cast<Eigen::Index>(nrBasisStates);
            Eigen::MatrixXcd rhoRef = Eigen::MatrixXcd::Zero(dim, dim);
            for (const auto &[state, w] : mixture)
            {
                QC::QubitRegister<> reg(nrQubits);
                reg.setToBasisState(state);
                for (const auto &gate : circuit)
                    reg.ApplyGate(gate);

                const auto &psi = reg.getRegisterStorage();
                rhoRef += (w / total) * (psi * psi.adjoint());
            }

            if (!CompareDensityMatrices(rhoRef, rhoMPO, nrQubits))
                return false;

            std::cout << "." << std::flush;
        }
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// checks a non-unitary multi-Kraus channel against dense density matrix evolution
static bool KrausOperatorsTestMPO()
{
    std::cout << "\nMPO simulator Kraus operators test" << std::endl;

    constexpr int nrQubits = 2;
    constexpr double gamma = 0.37;

    Eigen::MatrixXcd k0 = Eigen::MatrixXcd::Zero(2, 2);
    k0(0, 0) = 1.;
    k0(1, 1) = std::sqrt(1. - gamma);

    Eigen::MatrixXcd k1 = Eigen::MatrixXcd::Zero(2, 2);
    k1(0, 1) = std::sqrt(gamma);

    QC::TensorNetworks::MPOSimulator mpo(nrQubits);
    MPOSeedNext(mpo);
    QC::QubitRegister<> reg(nrQubits);

    QC::Gates::HadamardGate<> hGate;
    QC::Gates::CNOTGate<> cnotGate;
    mpo.ApplyGate(hGate, 0);
    mpo.ApplyGate(cnotGate, 1, 0);
    reg.ApplyGate(hGate, 0);
    reg.ApplyGate(cnotGate, 1, 0);

    std::vector<Eigen::MatrixXcd> kraus{k0, k1};
    mpo.ApplyKrausOperators(kraus, 0);

    const Eigen::MatrixXcd rho = ReferenceDensityMatrix(reg);
    const QC::Gates::SingleQubitGate<> k0Gate(k0);
    const QC::Gates::SingleQubitGate<> k1Gate(k1);
    const Eigen::MatrixXcd k0Full = k0Gate.getOperatorMatrix(nrQubits, 0);
    const Eigen::MatrixXcd k1Full = k1Gate.getOperatorMatrix(nrQubits, 0);
    const Eigen::MatrixXcd rhoRef = k0Full * rho * k0Full.adjoint() + k1Full * rho * k1Full.adjoint();

    if (!CompareDensityMatrices(rhoRef, mpo.getDensityMatrix(), nrQubits))
        return false;

    const std::complex<double> trace = mpo.Trace();
    if (!approxEqual(trace, std::complex<double>(1., 0.), 1E-3))
    {
        std::cout << "Trace after amplitude damping is not 1 for the MPO simulator, it's " << trace << std::endl;
        return false;
    }

    std::cout << ".\nSuccess" << std::endl;

    return true;
}

// builds a random circuit of adjacent one and two qubit gates (two qubit gates act on qubit and qubit+1,
// in either order), returned as a list of AppliedGate so it can be replayed on several simulators
static std::vector<QC::Gates::AppliedGate<>> BuildRandomAdjacentCircuitMPO(
    const std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> &gates, int nrQubits, int nrGates)
{
    std::uniform_int_distribution gateDistr(0, static_cast<int>(gates.size()) - 1);
    std::uniform_int_distribution qubitDistr(0, nrQubits - 1);
    std::uniform_int_distribution qubitDistr2(0, nrQubits - 2);

    std::vector<QC::Gates::AppliedGate<>> circuit;
    circuit.reserve(nrGates);

    for (int i = 0; i < nrGates; ++i)
    {
        const int gate = gateDistr(gen);
        const bool twoQubitsGate = gates[gate]->getQubitsNumber() == 2;
        int qubit1 = twoQubitsGate ? qubitDistr2(gen) : qubitDistr(gen);
        int qubit2 = qubit1 + 1;
        if (twoQubitsGate && dist_bool(gen))
            std::swap(qubit1, qubit2);

        circuit.emplace_back(gates[gate]->getRawOperatorMatrix(), qubit1, qubit2);
    }

    return circuit;
}

// builds a random circuit where two qubit gates may act on ANY two distinct qubits (not necessarily
// adjacent), in either order. Only usable with simulators that remap/swap qubits internally (the
// MPOSimulator decorator), not with MPOSimulatorImpl which requires adjacent two qubit gates.
static std::vector<QC::Gates::AppliedGate<>> BuildRandomCircuitMPO(
    const std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> &gates, int nrQubits, int nrGates)
{
    std::uniform_int_distribution gateDistr(0, static_cast<int>(gates.size()) - 1);
    std::uniform_int_distribution qubitDistr(0, nrQubits - 1);

    std::vector<QC::Gates::AppliedGate<>> circuit;
    circuit.reserve(nrGates);

    for (int i = 0; i < nrGates; ++i)
    {
        const int gate = gateDistr(gen);
        const bool twoQubitsGate = gates[gate]->getQubitsNumber() == 2;

        int qubit1 = qubitDistr(gen);
        int qubit2 = qubit1;
        if (twoQubitsGate)
        {
            do
            {
                qubit2 = qubitDistr(gen);
            } while (qubit2 == qubit1);
        }

        circuit.emplace_back(gates[gate]->getRawOperatorMatrix(), qubit1, qubit2);
    }

    return circuit;
}

// limits are set so they never actually drop anything (sz == szm). This exercises the limitSize and
// limitEntanglement branches in ApplyTwoQubitGate that the other tests never touch.
static bool CompressionLosslessTestMPO()
{
    std::cout << "\nMPO simulator lossless compression test" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    std::uniform_int_distribution nrGatesDistr(25, 50);

    // for up to 6 qubits the operator bond dimension is at most 4^3 = 64, so this limit never truncates
    const Eigen::Index largeChi = 1 << 14;

    for (int nrQubits = 2; nrQubits < NR_QUBITS_LIMIT_MPO; ++nrQubits)
    {
        for (int t = 0; t < 10; ++t)
        {
            const auto circuit = BuildRandomCircuitMPO(gates, nrQubits, nrGatesDistr(gen));

            QC::QubitRegister<> reg(nrQubits);
            for (const auto &gate : circuit)
                reg.ApplyGate(gate);
            const Eigen::MatrixXcd rhoRef = ReferenceDensityMatrix(reg);

            // (a) a high bond dimension limit: truncation code runs but keeps every singular value
            {
                QC::TensorNetworks::MPOSimulator mpo(nrQubits);
                MPOSeedNext(mpo);
                mpo.setLimitBondDimension(largeChi);
                for (const auto &gate : circuit)
                    mpo.ApplyGate(gate);

                if (!CompareDensityMatrices(rhoRef, mpo.getDensityMatrix(), nrQubits))
                    return false;

                for (const auto bondDim : mpo.getBondDimensions())
                    if (bondDim > largeChi)
                    {
                        std::cout << "Bond dimension " << bondDim << " exceeds the limit " << largeChi << " for "
                                  << nrQubits << " qubits" << std::endl;
                        return false;
                    }
            }

            // (b) a tiny entanglement threshold: drops only numerically negligible singular values
            {
                QC::TensorNetworks::MPOSimulator mpo(nrQubits);
                MPOSeedNext(mpo);
                mpo.setLimitEntanglement(1E-12);
                for (const auto &gate : circuit)
                    mpo.ApplyGate(gate);

                if (!CompareDensityMatrices(rhoRef, mpo.getDensityMatrix(), nrQubits))
                    return false;
            }

            std::cout << "." << std::flush;
        }
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// With an aggressive bond dimension limit the represented operator is only an approximation:
// operator-space MPO truncation does not preserve trace/Hermiticity/positivity (see the simulator's
// own documentation), so exact values are NOT asserted here (those are covered by the lossless test).
// Instead this locks the guaranteed invariants: the bond dimension never exceeds the limit and the
// raw reconstructed operator stays finite. getDensityMatrix() may throw if truncation drove the
// trace through zero; that is the safe alternative to dividing by a vanished trace.
static bool CompressionTruncationTestMPO()
{
    std::cout << "\nMPO simulator bond dimension cap test" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    for (int nrQubits = 4; nrQubits < NR_QUBITS_LIMIT_MPO; ++nrQubits)
    {
        for (int t = 0; t < 10; ++t)
        {
            const Eigen::Index chi = 1 + (t % 4); // 1..4, smaller than the untruncated bond (up to 16+)

            QC::TensorNetworks::MPOSimulator mpo(nrQubits);
            MPOSeedNext(mpo);
            mpo.setLimitBondDimension(chi);

            const auto circuit = BuildRandomCircuitMPO(gates, nrQubits, 60);
            for (const auto &gate : circuit)
                mpo.ApplyGate(gate);

            for (const auto bondDim : mpo.getBondDimensions())
                if (bondDim > chi)
                {
                    std::cout << "Bond dimension " << bondDim << " exceeds the limit " << chi << " for " << nrQubits
                              << " qubits" << std::endl;
                    return false;
                }

            const Eigen::MatrixXcd rho = mpo.getUnnormalizedDensityMatrix();
            for (Eigen::Index r = 0; r < rho.rows(); ++r)
                for (Eigen::Index c = 0; c < rho.cols(); ++c)
                    if (!std::isfinite(rho(r, c).real()) || !std::isfinite(rho(r, c).imag()))
                    {
                        std::cout << "Non finite density matrix element after truncation at (" << r << ", " << c
                                  << ") for " << nrQubits << " qubits" << std::endl;
                        return false;
                    }

            std::cout << "." << std::flush;
        }
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

static bool TruncationModeTestMPO()
{
    using TruncationMode = QC::TensorNetworks::MPOSimulatorInterface::TruncationMode;
    using MPOState = QC::TensorNetworks::MPOSimulatorBaseState;

    std::cout << "\nMPO simulator truncation mode test" << std::endl;

    // The default must be DiscardedWeight (Qiskit Aer's / ITensor's convention) - a deliberate
    // default-behavior change from what every earlier version of this simulator did. Same
    // rationale and API contract as MPSSimulatorInterface::TruncationMode; see MPSSimulatorTests.cpp's
    // TruncationModeTestMPS for the full explanation of the test strategy below.
    {
        QC::TensorNetworks::MPOSimulatorImpl defaultMpo(2);
        MPOSeedNext(defaultMpo);
        if (defaultMpo.getTruncationMode() != TruncationMode::DiscardedWeight)
        {
            std::cout << "Default truncation mode is not DiscardedWeight" << std::endl;
            return false;
        }
    }

    // getter/setter round trip for both modes
    {
        QC::TensorNetworks::MPOSimulatorImpl mpo(2);
        MPOSeedNext(mpo);
        if (!mpo.setTruncationMode(TruncationMode::RelativeToMax) ||
            mpo.getTruncationMode() != TruncationMode::RelativeToMax)
        {
            std::cout << "Truncation mode round trip failed for RelativeToMax" << std::endl;
            return false;
        }

        if (!mpo.setTruncationMode(TruncationMode::DiscardedWeight) ||
            mpo.getTruncationMode() != TruncationMode::DiscardedWeight)
        {
            std::cout << "Truncation mode round trip failed for DiscardedWeight" << std::endl;
            return false;
        }
    }

    // Same construction as the MPS version: two Bell pairs (qubits 0-1 and 2-3) joined by a
    // generic two qubit unitary on qubits 1 and 2. The Bell-pair bonds stay far above any
    // threshold used below in every run, so the joining gate's theta matrix - and therefore its
    // raw SVD spectrum - is identical between the exact reference and every truncation-mode run.
    const QC::Gates::HadamardGate<> hGate;
    const QC::Gates::CNOTGate<> cnotGate;

    Eigen::MatrixXcd seed(4, 4);
    seed << std::complex<double>(0.3, 0.7), std::complex<double>(-0.5, 0.2), std::complex<double>(0.4, -0.6),
        std::complex<double>(0.1, 0.9), std::complex<double>(-0.8, 0.1), std::complex<double>(0.6, 0.5),
        std::complex<double>(0.2, 0.3), std::complex<double>(-0.4, 0.7), std::complex<double>(0.5, -0.3),
        std::complex<double>(0.9, -0.1), std::complex<double>(-0.6, 0.4), std::complex<double>(0.2, 0.2),
        std::complex<double>(-0.2, 0.6), std::complex<double>(0.3, -0.8), std::complex<double>(0.7, 0.1),
        std::complex<double>(-0.5, -0.3);
    const Eigen::MatrixXcd joinGate = Eigen::HouseholderQR<Eigen::MatrixXcd>(seed).householderQ();

    auto buildCircuit = [&](QC::TensorNetworks::MPOSimulatorImpl &mpo) {
        mpo.ApplyGate(hGate, 0);
        mpo.ApplyGate(cnotGate, 1, 0);
        mpo.ApplyGate(hGate, 2);
        mpo.ApplyGate(cnotGate, 3, 2);
        mpo.ApplyGate(QC::Gates::AppliedGate<>(joinGate, 2, 1));
    };

    constexpr Eigen::Index bondIndex = 1; // the bond between qubit 1 and qubit 2, joined last above

    QC::TensorNetworks::MPOSimulatorImpl mpoRef(4);
    MPOSeedNext(mpoRef);
    buildCircuit(mpoRef);

    const auto refState = std::static_pointer_cast<MPOState>(mpoRef.getState());
    const Eigen::VectorXd spectrum = refState->lambdas[bondIndex]; // descending-sorted, per Eigen's SVD

    if (spectrum.size() < 3)
    {
        std::cout << "Test setup did not produce a rich enough spectrum (" << spectrum.size() << " singular values)"
                  << std::endl;
        return false;
    }

    const double threshold = 0.3;

    // Independently compute, from the exact spectrum, how many singular values each mode should
    // keep - deliberately not calling MPOSimulatorImpl::ComputeCompressedRank, so this checks the
    // SPECIFICATION (as documented on MPOSimulatorInterface::TruncationMode), not just that the
    // implementation agrees with itself.
    Eigen::Index expectedRelative;
    {
        const double cutoffValue = threshold * spectrum[0];
        Eigen::Index i = spectrum.size() - 1;
        while (i >= 0 && spectrum[i] < cutoffValue)
            --i;
        expectedRelative = std::max<Eigen::Index>(i + 1, 1);
    }

    Eigen::Index expectedDiscardedWeight;
    {
        const double total = spectrum.squaredNorm();
        double discarded = 0.;
        Eigen::Index keep = spectrum.size();
        for (Eigen::Index i = spectrum.size() - 1; i > 0; --i)
        {
            const double sq = spectrum[i] * spectrum[i];
            if ((discarded + sq) / total >= threshold)
                break;

            discarded += sq;
            keep = i;
        }
        expectedDiscardedWeight = keep;
    }

    if (expectedRelative == expectedDiscardedWeight)
    {
        std::cout << "Test setup does not discriminate between the two truncation modes at threshold " << threshold
                  << " (both would keep " << expectedRelative << ")" << std::endl;
        return false;
    }

    // RelativeToMax explicitly requested must match the independently-computed expectation - this
    // is the regression test for "RelativeToMax still reproduces the original behavior".
    {
        QC::TensorNetworks::MPOSimulatorImpl mpoRel(4);
        MPOSeedNext(mpoRel);
        mpoRel.setTruncationMode(TruncationMode::RelativeToMax);
        mpoRel.setLimitEntanglement(threshold);
        buildCircuit(mpoRel);

        const auto bondDims = mpoRel.getBondDimensions();
        if (bondDims[bondIndex] != expectedRelative)
        {
            std::cout << "RelativeToMax kept " << bondDims[bondIndex] << " singular values, expected "
                      << expectedRelative << std::endl;
            return false;
        }
    }

    // DiscardedWeight explicitly requested must match the independently-computed expectation.
    {
        QC::TensorNetworks::MPOSimulatorImpl mpoWeight(4);
        MPOSeedNext(mpoWeight);
        mpoWeight.setTruncationMode(TruncationMode::DiscardedWeight);
        mpoWeight.setLimitEntanglement(threshold);
        buildCircuit(mpoWeight);

        const auto bondDims = mpoWeight.getBondDimensions();
        if (bondDims[bondIndex] != expectedDiscardedWeight)
        {
            std::cout << "DiscardedWeight kept " << bondDims[bondIndex] << " singular values, expected "
                      << expectedDiscardedWeight << std::endl;
            return false;
        }
    }

    // No explicit mode set: must match DiscardedWeight (the default), not RelativeToMax - this is
    // the regression test guarding the default-flip decision.
    {
        QC::TensorNetworks::MPOSimulatorImpl mpoDefault(4);
        MPOSeedNext(mpoDefault);
        mpoDefault.setLimitEntanglement(threshold);
        buildCircuit(mpoDefault);

        const auto bondDims = mpoDefault.getBondDimensions();
        if (bondDims[bondIndex] != expectedDiscardedWeight)
        {
            std::cout << "Default truncation mode did not match DiscardedWeight (kept " << bondDims[bondIndex]
                      << ", expected " << expectedDiscardedWeight << ")" << std::endl;
            return false;
        }
    }

    std::cout << "Success" << std::endl;

    return true;
}

// Regression test for a real bug found during review: MPOSimulator::Clone() copies
// limitSize/limitEntanglement/chi/singularValueThreshold but, before this test existed,
// silently forgot to copy truncationMode - a clone would always come back at the default
// (DiscardedWeight) even if the original had explicitly opted into RelativeToMax.
static bool CloneTestMPO()
{
    using TruncationMode = QC::TensorNetworks::MPOSimulatorInterface::TruncationMode;

    std::cout << "\nMPO simulator clone preserves truncation mode" << std::endl;

    QC::TensorNetworks::MPOSimulator mpo(2);
    MPOSeedNext(mpo);
    if (!mpo.setTruncationMode(TruncationMode::RelativeToMax))
    {
        std::cout << "Failed to set RelativeToMax on the original simulator" << std::endl;
        return false;
    }

    const auto cloned = mpo.Clone();
    if (cloned->getTruncationMode() != TruncationMode::RelativeToMax)
    {
        std::cout << "Clone did not preserve the RelativeToMax truncation mode (got DiscardedWeight instead)"
                  << std::endl;
        return false;
    }

    using KrausCompletenessCheck = QC::TensorNetworks::MPOSimulatorInterface::KrausCompletenessCheck;
    if (!mpo.setKrausCompletenessCheck(KrausCompletenessCheck::Strict) ||
        cloned->getKrausCompletenessCheck() != KrausCompletenessCheck::Ignore)
    {
        std::cout << "Clone captured Kraus completeness mode before it was set on the original" << std::endl;
        return false;
    }

    const auto clonedStrict = mpo.Clone();
    if (clonedStrict->getKrausCompletenessCheck() != KrausCompletenessCheck::Strict)
    {
        std::cout << "Clone did not preserve the Strict Kraus completeness check" << std::endl;
        return false;
    }

    if (clonedStrict->getRestoreTraceAfterTruncation() || clonedStrict->getHermitizeAfterTruncation())
    {
        std::cout << "Clone turned on optional post-truncation patches by default" << std::endl;
        return false;
    }

    mpo.setRestoreTraceAfterTruncation(true);
    mpo.setHermitizeAfterTruncation(true);
    const auto clonedPatches = mpo.Clone();
    if (!clonedPatches->getRestoreTraceAfterTruncation() || !clonedPatches->getHermitizeAfterTruncation())
    {
        std::cout << "Clone did not preserve optional post-truncation patches" << std::endl;
        return false;
    }

    std::cout << "Success" << std::endl;

    return true;
}

// rho -> A rho A^dagger / Tr(A rho A^dagger) for a non-unitary local operator A (amplitude damping K0)
static bool ApplyOperatorAndNormalizeTestMPO()
{
    std::cout << "\nMPO simulator ApplyOperatorAndNormalize test" << std::endl;

    constexpr int nrQubits = 3;
    constexpr double gamma = 0.41;

    Eigen::MatrixXcd k0 = Eigen::MatrixXcd::Zero(2, 2);
    k0(0, 0) = 1.;
    k0(1, 1) = std::sqrt(1. - gamma);

    const QC::Gates::SingleQubitGate<> k0Gate(k0);

    for (int qubit = 0; qubit < nrQubits; ++qubit)
    {
        QC::TensorNetworks::MPOSimulator mpo(nrQubits);
        MPOSeedNext(mpo);
        QC::QubitRegister<> reg(nrQubits);

        // some non trivial state with population on every qubit
        QC::Gates::HadamardGate<> hGate;
        QC::Gates::CNOTGate<> cnotGate;
        QC::Gates::RyGate<> ryGate(M_PI / 3);

        std::vector<QC::Gates::AppliedGate<>> circuit;
        circuit.emplace_back(hGate.getRawOperatorMatrix(), 0);
        circuit.emplace_back(cnotGate.getRawOperatorMatrix(), 1, 0);
        circuit.emplace_back(ryGate.getRawOperatorMatrix(), nrQubits - 1);
        circuit.emplace_back(cnotGate.getRawOperatorMatrix(), nrQubits - 1, nrQubits - 2);

        for (const auto &gate : circuit)
        {
            mpo.ApplyGate(gate);
            reg.ApplyGate(gate);
        }

        mpo.ApplyOperatorAndNormalize(k0Gate, qubit);

        // reference: dense A rho A^dagger normalized by its trace
        const Eigen::MatrixXcd rho = ReferenceDensityMatrix(reg);
        const Eigen::MatrixXcd k0Full = k0Gate.getOperatorMatrix(nrQubits, qubit);
        Eigen::MatrixXcd rhoRef = k0Full * rho * k0Full.adjoint();
        rhoRef /= rhoRef.trace();

        if (!CompareDensityMatrices(rhoRef, mpo.getDensityMatrix(), nrQubits))
            return false;

        const std::complex<double> trace = mpo.Trace();
        if (!approxEqual(trace, std::complex<double>(1., 0.), 1E-3))
        {
            std::cout << "Trace after ApplyOperatorAndNormalize on qubit " << qubit << " is not 1, it's " << trace
                      << std::endl;
            return false;
        }

        std::cout << "." << std::flush;
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// a two qubit Kraus channel rho -> (1-p) rho + p U rho U^dagger, with U a (non symmetric) CNOT.
// exercises the two qubit ApplyKrausOperators path, including the decorator swaps for non adjacent qubits
static bool TwoQubitKrausOperatorsTestMPO()
{
    std::cout << "\nMPO simulator two qubit Kraus operators test" << std::endl;

    constexpr double p = 0.3;

    QC::Gates::HadamardGate<> hGate;
    QC::Gates::CNOTGate<> cnotGate;
    QC::Gates::RyGate<> ryGate(M_PI / 5);

    // {nrQubits, channelQubit, channelControl}, including a non adjacent case to drive the swaps
    const std::vector<std::array<int, 3>> cases{{2, 1, 0}, {3, 2, 0}};

    for (const auto &c : cases)
    {
        const int nrQubits = c[0];
        const int channelQubit = c[1];
        const int channelControl = c[2];

        QC::TensorNetworks::MPOSimulator mpo(nrQubits);
        MPOSeedNext(mpo);
        QC::QubitRegister<> reg(nrQubits);

        // prepare an entangled, non trivial state
        std::vector<QC::Gates::AppliedGate<>> prep;
        prep.emplace_back(hGate.getRawOperatorMatrix(), 0);
        prep.emplace_back(cnotGate.getRawOperatorMatrix(), 1, 0);
        prep.emplace_back(ryGate.getRawOperatorMatrix(), nrQubits - 1);
        for (const auto &gate : prep)
        {
            mpo.ApplyGate(gate);
            reg.ApplyGate(gate);
        }

        const Eigen::MatrixXcd uRaw = cnotGate.getRawOperatorMatrix();
        const Eigen::MatrixXcd k0 = std::sqrt(1. - p) * Eigen::MatrixXcd::Identity(4, 4);
        const Eigen::MatrixXcd k1 = std::sqrt(p) * uRaw;

        const std::vector<Eigen::MatrixXcd> kraus{k0, k1};
        mpo.ApplyKrausOperators(kraus, channelQubit, channelControl);

        // reference via the dense full operators, using the SAME gate-to-qubits convention as the simulator
        const Eigen::MatrixXcd rho = ReferenceDensityMatrix(reg);
        const QC::Gates::TwoQubitsGate<> k0Gate(k0);
        const QC::Gates::TwoQubitsGate<> k1Gate(k1);
        const Eigen::MatrixXcd k0Full = k0Gate.getOperatorMatrix(nrQubits, channelQubit, channelControl);
        const Eigen::MatrixXcd k1Full = k1Gate.getOperatorMatrix(nrQubits, channelQubit, channelControl);
        const Eigen::MatrixXcd rhoRef = k0Full * rho * k0Full.adjoint() + k1Full * rho * k1Full.adjoint();

        if (!CompareDensityMatrices(rhoRef, mpo.getDensityMatrix(), nrQubits))
            return false;

        const std::complex<double> trace = mpo.Trace();
        if (!approxEqual(trace, std::complex<double>(1., 0.), 1E-3))
        {
            std::cout << "Trace after the two qubit Kraus channel is not 1 for " << nrQubits << " qubits, it's "
                      << trace << std::endl;
            return false;
        }

        std::cout << "." << std::flush;
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// SaveState/RestoreState and Clone must preserve the full state: tensors, bonds and, for the
// decorator, the logical->physical qubit map produced by swaps of non adjacent gates.
static bool StateSaveRestoreTestMPO()
{
    std::cout << "\nMPO simulator state save, restore and clone test" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    std::uniform_int_distribution gateDistr(0, static_cast<int>(gates.size()) - 1);

    for (int nrQubits = 3; nrQubits < NR_QUBITS_LIMIT_MPO; ++nrQubits)
    {
        std::uniform_int_distribution qubitDistr(0, nrQubits - 1);

        for (int t = 0; t < 10; ++t)
        {
            QC::TensorNetworks::MPOSimulator mpo(nrQubits);
            MPOSeedNext(mpo);

            // state A: a random circuit including non adjacent gates, so the qubit map gets permuted
            for (int i = 0; i < 20; ++i)
            {
                const int gate = gateDistr(gen);
                const bool twoQubitsGate = gates[gate]->getQubitsNumber() == 2;
                int qubit1 = qubitDistr(gen);
                int qubit2 = qubit1;
                if (twoQubitsGate)
                    while (qubit2 == qubit1)
                        qubit2 = qubitDistr(gen);

                mpo.ApplyGate(*gates[gate], qubit1, qubit2);
            }

            const Eigen::MatrixXcd rhoA = mpo.getDensityMatrix();
            mpo.SaveState();

            // Move to a known different state, then clone. The clone must copy this current state while
            // also receiving its own independent copy of the earlier saved snapshot.
            const size_t allOnes = (1ULL << nrQubits) - 1;
            mpo.setToBasisState(allOnes);
            const Eigen::MatrixXcd rhoB = mpo.getDensityMatrix();
            auto clone = mpo.Clone();
            if (!CompareDensityMatrices(rhoB, clone->getDensityMatrix(), nrQubits))
                return false;

            // A regular restore is reusable.
            mpo.RestoreState();
            if (!CompareDensityMatrices(rhoA, mpo.getDensityMatrix(), nrQubits))
                return false;
            mpo.setToBasisState(allOnes);
            mpo.RestoreState();
            if (!CompareDensityMatrices(rhoA, mpo.getDensityMatrix(), nrQubits))
                return false;

            // A destructive restore consumes the original snapshot.
            mpo.setToBasisState(allOnes);
            mpo.RestoreStateDestructive();
            if (!CompareDensityMatrices(rhoA, mpo.getDensityMatrix(), nrQubits))
                return false;
            mpo.setToBasisState(0);
            const Eigen::MatrixXcd rhoWithoutSnapshot = mpo.getDensityMatrix();
            mpo.RestoreStateDestructive();
            if (!CompareDensityMatrices(rhoWithoutSnapshot, mpo.getDensityMatrix(), nrQubits))
                return false;

            // Consuming the original snapshot must not affect the clone's saved snapshot.
            clone->RestoreState();
            if (!CompareDensityMatrices(rhoA, clone->getDensityMatrix(), nrQubits))
                return false;
            clone->setToBasisState(allOnes);
            if (!CompareDensityMatrices(rhoWithoutSnapshot, mpo.getDensityMatrix(), nrQubits))
                return false;
            clone->RestoreStateDestructive();
            if (!CompareDensityMatrices(rhoA, clone->getDensityMatrix(), nrQubits))
                return false;

            std::cout << "." << std::flush;
        }
    }

    // Clone also preserves simulation limits and the routing callback.
    {
        QC::TensorNetworks::MPOSimulator mpo(4);
        MPOSeedNext(mpo);
        mpo.setLimitBondDimension(1);
        int callbackCalls = 0;
        mpo.SetMeetingPositionCallback([&callbackCalls](const std::vector<Eigen::Index> &) {
            ++callbackCalls;
            return Eigen::Index(1);
        });

        auto clone = mpo.Clone();
        QC::Gates::HadamardGate<> h;
        QC::Gates::CNOTGate<> cnot;
        clone->ApplyGate(h, 0);
        clone->ApplyGate(cnot, 0, 3);

        if (callbackCalls != 1)
        {
            std::cout << "MPO clone did not copy the routing callback" << std::endl;
            return false;
        }

        for (const Eigen::Index dimension : clone->getBondDimensions())
            if (dimension > 1)
            {
                std::cout << "MPO clone did not copy the bond dimension limit" << std::endl;
                return false;
            }
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

static bool TrimTestMPO()
{
    std::cout << "\nMPO simulator Trim test" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    std::uniform_int_distribution nrGatesDistr(15, 30);
    std::uniform_int_distribution gateDistr(0, static_cast<int>(gates.size()) - 1);

    for (int nrQubits = 2; nrQubits < NR_QUBITS_LIMIT_MPO; ++nrQubits)
    {
        std::uniform_int_distribution qubitDistr(0, nrQubits - 1);
        std::uniform_int_distribution qubitDistr2(0, nrQubits - 2);

        for (int t = 0; t < 5; ++t)
        {
            // build a random circuit so it can be replayed identically on several simulators
            std::vector<QC::Gates::AppliedGate<>> circuit;
            const int lim = nrGatesDistr(gen);
            for (int i = 0; i < lim; ++i)
            {
                const int gate = gateDistr(gen);
                const bool twoQubitsGate = gates[gate]->getQubitsNumber() == 2;
                int qubit1 = twoQubitsGate ? qubitDistr2(gen) : qubitDistr(gen);
                int qubit2 = twoQubitsGate ? qubit1 + 1 : qubit1;

                if (twoQubitsGate && dist_bool(gen))
                    std::swap(qubit1, qubit2);

                circuit.emplace_back(gates[gate]->getRawOperatorMatrix(), qubit1, qubit2);
            }

            const int chi = 1 + (t % 4); // trim down to a bond dimension between 1 and 4

            // Reference operator from a different simulator, before requesting compression.
            QC::QubitRegister<> reference(nrQubits);
            for (const auto &g : circuit)
                reference.ApplyGate(g);
            const Eigen::MatrixXcd rhoReference = reference.getDensityMatrix();

            QC::TensorNetworks::MPOSimulatorImpl mpoTrim(nrQubits);
            MPOSeedNext(mpoTrim);
            for (const auto &g : circuit)
                mpoTrim.ApplyGate(g);
            mpoTrim.setLimitBondDimension(chi);
            mpoTrim.Trim();

            // after trimming, every bond dimension must be within the (newly lowered) limit
            for (const auto bd : mpoTrim.getBondDimensions())
                if (bd > chi)
                {
                    std::cout << "Trim did not reduce a bond dimension to the limit (" << bd << " > " << chi << ") for "
                              << nrQubits << " qubits" << std::endl;
                    return false;
                }

            // A cutoff through degenerate singular values has no unique output matrix.
            // Instead, independently unfold the dense reference at each cut. Its discarded
            // Schmidt weight is a lower bound on any rank-chi approximation's squared error;
            // their sum bounds a left-to-right SVD compression sweep from above.
            double lowerErrorSquared = 0., upperErrorSquared = 0.;
            for (int cut = 1; cut < nrQubits; ++cut)
            {
                const size_t leftStates = size_t{1} << cut;
                const size_t rightStates = size_t{1} << (nrQubits - cut);
                Eigen::MatrixXcd unfolding(leftStates * leftStates, rightStates * rightStates);
                for (Eigen::Index row = 0; row < rhoReference.rows(); ++row)
                    for (Eigen::Index col = 0; col < rhoReference.cols(); ++col)
                    {
                        const size_t left = (static_cast<size_t>(row) % leftStates) * leftStates +
                                            static_cast<size_t>(col) % leftStates;
                        const size_t right = (static_cast<size_t>(row) / leftStates) * rightStates +
                                             static_cast<size_t>(col) / leftStates;
                        unfolding(left, right) = rhoReference(row, col);
                    }
                const Eigen::JacobiSVD<Eigen::MatrixXcd> svd(unfolding);
                const auto &spectrum = svd.singularValues();
                const double discarded =
                    spectrum.size() > chi ? spectrum.tail(spectrum.size() - chi).squaredNorm() : 0.;
                lowerErrorSquared = std::max(lowerErrorSquared, discarded);
                upperErrorSquared += discarded;
            }
            const Eigen::MatrixXcd compressed = mpoTrim.getUnnormalizedDensityMatrix();
            const double errorSquared = (compressed - rhoReference).squaredNorm();
            if (!compressed.allFinite() || errorSquared < lowerErrorSquared - 1E-9 ||
                errorSquared > upperErrorSquared + 1E-9)
            {
                std::cout << "Trim error " << errorSquared << " is outside the independent SVD bounds ["
                          << lowerErrorSquared << ", " << upperErrorSquared << "] for " << nrQubits << " qubits"
                          << std::endl;
                return false;
            }
        }
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// The MPO simulator and the DensityMatrix simulator both evolve a full density matrix and can handle
// non-unitary operations (Kraus operators, noise channels, classical mixtures). The tests below cross
// check the two dense simulators directly against each other, focusing on the DensityMatrix specific
// functionality rather than only against the pure statevector reference.

// compares the density matrix of both simulators after a random unitary circuit of adjacent gates
static bool UnitaryCircuitVsDensityMatrixMPO()
{
    std::cout << "\nMPO simulator vs DensityMatrix - unitary circuits" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    std::uniform_int_distribution nrGatesDistr(25, 50);

    for (int nrQubits = 2; nrQubits < NR_QUBITS_LIMIT_MPO; ++nrQubits)
    {
        for (int t = 0; t < 10; ++t)
        {
            const auto circuit = BuildRandomCircuitMPO(gates, nrQubits, nrGatesDistr(gen));

            QC::TensorNetworks::MPOSimulator mpo(nrQubits);
            MPOSeedNext(mpo);
            QC::DensityMatrix<> dm(nrQubits);

            for (const auto &gate : circuit)
            {
                mpo.ApplyGate(gate);
                dm.ApplyGate(gate);
            }

            if (!CompareDensityMatrices(dm.getDensityMatrix(), mpo.getDensityMatrix(), nrQubits))
                return false;

            std::cout << "." << std::flush;
        }
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// applies an amplitude damping single qubit Kraus channel on every qubit in both simulators (after a
// non trivial entangling preparation) and checks the resulting density matrices agree
static bool SingleQubitKrausVsDensityMatrixMPO()
{
    std::cout << "\nMPO simulator vs DensityMatrix - single qubit Kraus channel" << std::endl;

    constexpr double gamma = 0.37;

    Eigen::MatrixXcd k0 = Eigen::MatrixXcd::Zero(2, 2);
    k0(0, 0) = 1.;
    k0(1, 1) = std::sqrt(1. - gamma);

    Eigen::MatrixXcd k1 = Eigen::MatrixXcd::Zero(2, 2);
    k1(0, 1) = std::sqrt(gamma);

    const std::vector<Eigen::MatrixXcd> kraus{k0, k1};

    QC::Gates::HadamardGate<> hGate;
    QC::Gates::CNOTGate<> cnotGate;
    QC::Gates::RyGate<> ryGate(M_PI / 3);

    for (int nrQubits = 2; nrQubits < 5; ++nrQubits)
    {
        QC::TensorNetworks::MPOSimulator mpo(nrQubits);
        MPOSeedNext(mpo);
        QC::DensityMatrix<> dm(nrQubits);

        // entangling preparation
        std::vector<QC::Gates::AppliedGate<>> prep;
        prep.emplace_back(hGate.getRawOperatorMatrix(), 0);
        for (int q = 1; q < nrQubits; ++q)
            prep.emplace_back(cnotGate.getRawOperatorMatrix(), q, q - 1);
        prep.emplace_back(ryGate.getRawOperatorMatrix(), nrQubits - 1);

        for (const auto &gate : prep)
        {
            mpo.ApplyGate(gate);
            dm.ApplyGate(gate);
        }

        // apply the same channel on every qubit
        for (int q = 0; q < nrQubits; ++q)
        {
            mpo.ApplyKrausOperators(kraus, q);
            dm.ApplyChannel(kraus, q);
        }

        if (!CompareDensityMatrices(dm.getDensityMatrix(), mpo.getDensityMatrix(), nrQubits))
            return false;

        // the trace must stay 1 for a trace preserving channel, for both simulators
        if (!approxEqual(dm.Trace(), std::complex<double>(1., 0.), 1E-3) ||
            !approxEqual(mpo.Trace(), std::complex<double>(1., 0.), 1E-3))
        {
            std::cout << "Trace after the single qubit Kraus channel is not 1 for " << nrQubits << " qubits"
                      << std::endl;
            return false;
        }

        std::cout << "." << std::flush;
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// compares the built in DensityMatrix noise channels against the equivalent Kraus operators applied
// on the MPO simulator (bit flip, phase flip, depolarizing, phase damping)
static bool NoiseChannelsVsDensityMatrixMPO()
{
    std::cout << "\nMPO simulator vs DensityMatrix - noise channels" << std::endl;

    QC::Gates::HadamardGate<> hGate;
    QC::Gates::CNOTGate<> cnotGate;
    QC::Gates::RyGate<> ryGate(M_PI / 4);

    constexpr double p = 0.2;
    constexpr double gamma = 0.3;

    for (int nrQubits = 2; nrQubits < 5; ++nrQubits)
    {
        for (int q = 0; q < nrQubits; ++q)
        {
            // bit flip / phase flip / depolarizing / phase damping / amplitude damping / reset,
            // one channel per inner iteration
            for (int channel = 0; channel < 6; ++channel)
            {
                QC::TensorNetworks::MPOSimulator mpo(nrQubits);
                MPOSeedNext(mpo);
                QC::DensityMatrix<> dm(nrQubits);

                // same entangling preparation on both
                std::vector<QC::Gates::AppliedGate<>> prep;
                prep.emplace_back(hGate.getRawOperatorMatrix(), 0);
                for (int c = 1; c < nrQubits; ++c)
                    prep.emplace_back(cnotGate.getRawOperatorMatrix(), c, c - 1);
                prep.emplace_back(ryGate.getRawOperatorMatrix(), q);

                for (const auto &gate : prep)
                {
                    mpo.ApplyGate(gate);
                    dm.ApplyGate(gate);
                }

                // use the equivalent built-in noise helpers on both simulators
                switch (channel)
                {
                case 0: // bit flip
                    mpo.ApplyBitFlipNoise(q, p);
                    dm.ApplyBitFlipNoise(q, p);
                    break;
                case 1: // phase flip
                    mpo.ApplyPhaseFlipNoise(q, p);
                    dm.ApplyPhaseFlipNoise(q, p);
                    break;
                case 2: // depolarizing
                    mpo.ApplyDepolarizingNoise(q, p);
                    dm.ApplyDepolarizingNoise(q, p);
                    break;
                case 3: // phase damping
                    mpo.ApplyPhaseDamping(q, gamma);
                    dm.ApplyPhaseDamping(q, gamma);
                    break;
                case 4: // amplitude damping
                    mpo.ApplyAmplitudeDamping(q, gamma);
                    dm.ApplyAmplitudeDamping(q, gamma);
                    break;
                default: // reset to |0>
                    mpo.ApplyReset(q);
                    dm.ApplyReset(q);
                    break;
                }

                if (!CompareDensityMatrices(dm.getDensityMatrix(), mpo.getDensityMatrix(), nrQubits))
                {
                    std::cout << "Mismatch for channel " << channel << " on qubit " << q << " for " << nrQubits
                              << " qubits" << std::endl;
                    return false;
                }
            }
        }

        std::cout << "." << std::flush;
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// a two qubit Kraus channel rho -> (1-p) rho + p U rho U^dagger applied on both simulators and compared
static bool TwoQubitKrausVsDensityMatrixMPO()
{
    std::cout << "\nMPO simulator vs DensityMatrix - two qubit Kraus channel" << std::endl;

    constexpr double p = 0.3;

    QC::Gates::HadamardGate<> hGate;
    QC::Gates::CNOTGate<> cnotGate;
    QC::Gates::RyGate<> ryGate(M_PI / 5);

    // {nrQubits, channelQubit, channelControl}, including a non adjacent case for the MPO swaps
    const std::vector<std::array<int, 3>> cases{{2, 1, 0}, {3, 2, 0}, {3, 0, 2}};

    for (const auto &c : cases)
    {
        const int nrQubits = c[0];
        const int channelQubit = c[1];
        const int channelControl = c[2];

        QC::TensorNetworks::MPOSimulator mpo(nrQubits);
        MPOSeedNext(mpo);
        QC::DensityMatrix<> dm(nrQubits);

        std::vector<QC::Gates::AppliedGate<>> prep;
        prep.emplace_back(hGate.getRawOperatorMatrix(), 0);
        prep.emplace_back(cnotGate.getRawOperatorMatrix(), 1, 0);
        prep.emplace_back(ryGate.getRawOperatorMatrix(), nrQubits - 1);
        for (const auto &gate : prep)
        {
            mpo.ApplyGate(gate);
            dm.ApplyGate(gate);
        }

        const Eigen::MatrixXcd uRaw = cnotGate.getRawOperatorMatrix();
        const Eigen::MatrixXcd k0 = std::sqrt(1. - p) * Eigen::MatrixXcd::Identity(4, 4);
        const Eigen::MatrixXcd k1 = std::sqrt(p) * uRaw;
        const std::vector<Eigen::MatrixXcd> kraus{k0, k1};

        mpo.ApplyKrausOperators(kraus, channelQubit, channelControl);
        dm.ApplyChannel(kraus, channelQubit, channelControl);

        if (!CompareDensityMatrices(dm.getDensityMatrix(), mpo.getDensityMatrix(), nrQubits))
            return false;

        if (!approxEqual(dm.Trace(), std::complex<double>(1., 0.), 1E-3) ||
            !approxEqual(mpo.Trace(), std::complex<double>(1., 0.), 1E-3))
        {
            std::cout << "Trace after the two qubit Kraus channel is not 1 for " << nrQubits << " qubits" << std::endl;
            return false;
        }

        std::cout << "." << std::flush;
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// evolves a classical mixture of basis states under a random circuit in both simulators and compares
// the resulting density matrices, exercising the DensityMatrix setToMixtureOfBasisStates handling
static bool MixtureEvolutionVsDensityMatrixMPO()
{
    std::cout << "\nMPO simulator vs DensityMatrix - mixture evolution" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    std::uniform_int_distribution nrGatesDistr(15, 30);

    for (int nrQubits = 2; nrQubits < 5; ++nrQubits)
    {
        const size_t nrBasisStates = 1ULL << nrQubits;
        std::uniform_int_distribution<size_t> stateDistr(0, nrBasisStates - 1);

        for (int t = 0; t < 10; ++t)
        {
            // random normalized mixture of basis states
            std::uniform_int_distribution nrTermsDistr(1, static_cast<int>(nrBasisStates));
            const int nrTerms = nrTermsDistr(gen);

            std::vector<std::pair<size_t, double>> mixture;
            for (int k = 0; k < nrTerms; ++k)
            {
                const double w = dist_ampl(gen) + 1.5;
                mixture.emplace_back(stateDistr(gen), w);
            }

            const auto circuit = BuildRandomCircuitMPO(gates, nrQubits, nrGatesDistr(gen));

            // evolve the mixture in the MPO simulator
            QC::TensorNetworks::MPOSimulator mpo(nrQubits);
            MPOSeedNext(mpo);
            mpo.setToMixtureOfBasisStates(mixture);
            for (const auto &gate : circuit)
                mpo.ApplyGate(gate);

            // evolve the same mixture in the DensityMatrix simulator
            QC::DensityMatrix<> dm(nrQubits);
            dm.setToMixtureOfBasisStates(mixture);
            for (const auto &gate : circuit)
                dm.ApplyGate(gate);

            if (!CompareDensityMatrices(dm.getDensityMatrix(), mpo.getDensityMatrix(), nrQubits))
                return false;

            std::cout << "." << std::flush;
        }
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// applies a random circuit in both simulators, then compares Pauli string expectation values
// computed by the MPO ExpectationValue (chain contraction) against the DensityMatrix ones
static bool PauliExpectationVsDensityMatrixMPO()
{
    std::cout << "\nMPO simulator vs DensityMatrix - Pauli string expectation values" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    std::uniform_int_distribution nrGatesDistr(15, 30);

    const char paulis[4] = {'I', 'X', 'Y', 'Z'};
    std::uniform_int_distribution pauliDistr(0, 3);

    for (int nrQubits = 2; nrQubits < NR_QUBITS_LIMIT_MPO; ++nrQubits)
    {
        for (int t = 0; t < 10; ++t)
        {
            const auto circuit = BuildRandomCircuitMPO(gates, nrQubits, nrGatesDistr(gen));

            QC::TensorNetworks::MPOSimulator mpo(nrQubits);
            MPOSeedNext(mpo);
            QC::DensityMatrix<> dm(nrQubits);

            for (const auto &gate : circuit)
            {
                mpo.ApplyGate(gate);
                dm.ApplyGate(gate);
            }

            for (int s = 0; s < 5; ++s)
            {
                std::string pauliString(nrQubits, 'I');
                for (int q = 0; q < nrQubits; ++q)
                    pauliString[q] = paulis[pauliDistr(gen)];

                const std::complex<double> expected = dm.ExpectationValue(pauliString);
                const std::complex<double> got = mpo.ExpectationValue(pauliString);

                if (!approxEqual(got, expected, 1E-9))
                {
                    std::cout << "Pauli string " << pauliString << " expectation mismatch for " << nrQubits
                              << " qubits: " << expected << " (density matrix) vs " << got << " (MPO)" << std::endl;
                    return false;
                }
            }

            std::cout << "." << std::flush;
        }
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// smallest eigenvalue of a Hermitian matrix, used to check the MPO density matrix stays positive semidefinite
static double MPO_SmallestEigenvalue(const Eigen::MatrixXcd &rho)
{
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> solver(rho);
    return solver.eigenvalues().minCoeff();
}

// physics invariants for the MPO simulator after a random non-adjacent circuit followed by noise:
// the reconstructed density matrix must be Hermitian, positive semidefinite, unit trace, and its
// purity must lie within the valid bounds; a single Kraus operator equal to a unitary must match the
// plain gate application; ReCanonicalize must not change the represented state
static bool InvariantsTestMPO()
{
    std::cout << "\nMPO simulator - physics invariants (trace, hermiticity, positivity, purity, ReCanonicalize)"
              << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    std::uniform_int_distribution nrGatesDistr(20, 40);
    std::uniform_int_distribution noiseDistr(0, 5);
    std::uniform_real_distribution<double> probDistr(0.05, 0.5);

    for (int nrQubits = 2; nrQubits < 5; ++nrQubits)
    {
        std::uniform_int_distribution qubitDistr(0, nrQubits - 1);

        for (int t = 0; t < 5; ++t)
        {
            QC::TensorNetworks::MPOSimulator mpo(nrQubits);
            MPOSeedNext(mpo);

            const auto circuit = BuildRandomCircuitMPO(gates, nrQubits, nrGatesDistr(gen));
            for (const auto &gate : circuit)
                mpo.ApplyGate(gate);

            // a few random noise channels
            for (int n = 0; n < 3; ++n)
            {
                const int q = qubitDistr(gen);
                const double p = probDistr(gen);
                switch (noiseDistr(gen))
                {
                case 0:
                    mpo.ApplyBitFlipNoise(q, p);
                    break;
                case 1:
                    mpo.ApplyPhaseFlipNoise(q, p);
                    break;
                case 2:
                    mpo.ApplyDepolarizingNoise(q, p);
                    break;
                case 3:
                    mpo.ApplyAmplitudeDamping(q, p);
                    break;
                case 4:
                    mpo.ApplyPhaseDamping(q, p);
                    break;
                default:
                    mpo.ApplyReset(q);
                    break;
                }
            }

            // keep a copy of the state before ReCanonicalize
            const Eigen::MatrixXcd rhoBefore = mpo.getDensityMatrix();

            // trace must be 1
            const std::complex<double> trace = mpo.Trace();
            if (!approxEqual(trace, std::complex<double>(1., 0.), 1E-3))
            {
                std::cout << "MPO trace is not 1 after noisy evolution: " << trace << std::endl;
                return false;
            }

            // hermiticity
            if ((rhoBefore - rhoBefore.adjoint()).norm() > 1E-3)
            {
                std::cout << "MPO density matrix is not Hermitian after noisy evolution" << std::endl;
                return false;
            }

            // positive semidefiniteness (allow numerical / truncation slack)
            const double minEig = MPO_SmallestEigenvalue(rhoBefore);
            if (minEig < -1E-3)
            {
                std::cout << "MPO density matrix is not positive semidefinite, smallest eigenvalue: " << minEig
                          << std::endl;
                return false;
            }

            // purity bounds [1/2^N, 1]
            const double purity = (rhoBefore * rhoBefore).trace().real();
            const double minPurity = 1. / static_cast<double>(1ULL << nrQubits);
            if (purity < minPurity - 1E-3 || purity > 1. + 1E-3)
            {
                std::cout << "MPO purity " << purity << " out of bounds for " << nrQubits << " qubits" << std::endl;
                return false;
            }

            const Eigen::MatrixXcd raw = mpo.getUnnormalizedDensityMatrix();
            if (!approxEqual(mpo.TraceOfSquare(), (raw * raw).trace(), 1E-8))
            {
                std::cout << "MPO TraceOfSquare does not match Tr(rho^2) from the reconstructed operator" << std::endl;
                return false;
            }
            if (!approxEqual(mpo.Purity(), purity, 1E-6) || mpo.HermiticityResidual() > 1E-3 || !mpo.IsHermitian(1E-3))
            {
                std::cout << "MPO diagnostic purity/Hermiticity disagree with the reconstructed state" << std::endl;
                return false;
            }

            // ReCanonicalize must preserve the represented state
            mpo.ReCanonicalize();
            if (!CompareDensityMatrices(rhoBefore, mpo.getDensityMatrix(), nrQubits))
            {
                std::cout << "ReCanonicalize changed the represented MPO state" << std::endl;
                return false;
            }

            std::cout << "." << std::flush;
        }
    }

    // a single Kraus operator equal to a unitary must equal the plain gate application
    {
        constexpr int nrQubits = 3;
        QC::TensorNetworks::MPOSimulator mpoGate(nrQubits);
        MPOSeedNext(mpoGate);
        QC::TensorNetworks::MPOSimulator mpoKraus(nrQubits);
        MPOSeedNext(mpoKraus);

        QC::Gates::HadamardGate<> h;
        mpoGate.ApplyGate(h, 0);
        mpoKraus.ApplyGate(h, 0);

        QC::Gates::PauliYGate<> y;
        const Eigen::MatrixXcd yMat = y.getRawOperatorMatrix();

        mpoGate.ApplyGate(y, 1);
        mpoKraus.ApplyKrausOperators(std::vector<Eigen::MatrixXcd>{yMat}, 1); // single unitary Kraus operator

        if (!CompareDensityMatrices(mpoGate.getDensityMatrix(), mpoKraus.getDensityMatrix(), nrQubits))
        {
            std::cout << "Single unitary Kraus operator does not match the plain gate application" << std::endl;
            return false;
        }
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// compares the decorator (MPOSimulator, which remaps logical qubits and inserts swaps) against the
// adjacent-only implementation (MPOSimulatorImpl) on an equivalent adjacent circuit, ensuring the two
// layers produce the same density matrix, trace and qubit probabilities
static bool DecoratorVsImplTestMPO()
{
    std::cout << "\nMPO simulator - decorator vs implementation on adjacent circuits" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    std::uniform_int_distribution nrGatesDistr(25, 50);

    for (int nrQubits = 2; nrQubits < NR_QUBITS_LIMIT_MPO; ++nrQubits)
    {
        for (int t = 0; t < 10; ++t)
        {
            // adjacent-only circuit so both the decorator and the impl accept it directly
            const auto circuit = BuildRandomAdjacentCircuitMPO(gates, nrQubits, nrGatesDistr(gen));

            QC::TensorNetworks::MPOSimulator mpo(nrQubits);
            MPOSeedNext(mpo);
            QC::TensorNetworks::MPOSimulatorImpl impl(nrQubits);
            MPOSeedNext(impl);

            for (const auto &gate : circuit)
            {
                mpo.ApplyGate(gate);
                impl.ApplyGate(gate);
            }

            if (!CompareDensityMatrices(impl.getDensityMatrix(), mpo.getDensityMatrix(), nrQubits))
            {
                std::cout << "Decorator and implementation disagree on the density matrix for " << nrQubits << " qubits"
                          << std::endl;
                return false;
            }

            if (!approxEqual(mpo.Trace(), impl.Trace(), 1E-3))
            {
                std::cout << "Decorator and implementation disagree on the trace for " << nrQubits << " qubits"
                          << std::endl;
                return false;
            }

            for (int q = 0; q < nrQubits; ++q)
                if (!approxEqual(mpo.GetProbability(q, false), impl.GetProbability(q, false), 1E-3))
                {
                    std::cout << "Decorator and implementation disagree on qubit " << q << " probability for "
                              << nrQubits << " qubits" << std::endl;
                    return false;
                }

            std::cout << "." << std::flush;
        }
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// compares the sampled measurement statistics of the MPO simulator against the DensityMatrix single
// qubit probabilities on the same prepared state, and checks the error handling of ExpectationValue,
// ApplyGate and ApplyKrausOperators for out of range / malformed arguments
static bool MeasurementVsDensityMatrixAndThrowsTestMPO()
{
    std::cout << "\nMPO simulator - measurement statistics vs DensityMatrix and error handling" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    const int nrMeasurements = 20000;

    for (int nrQubits = 2; nrQubits < 5; ++nrQubits)
    {
        // fixed random circuit replayed on both simulators
        const auto circuit = BuildRandomCircuitMPO(gates, nrQubits, 25);

        // analytic single qubit probabilities from the DensityMatrix simulator
        QC::DensityMatrix<> dm(nrQubits);
        for (const auto &gate : circuit)
            dm.ApplyGate(gate);

        std::vector<double> expectedP1(nrQubits);
        for (int q = 0; q < nrQubits; ++q)
            expectedP1[q] = dm.GetQubitProbability(q);

        // sample each qubit by re-preparing the MPO state and measuring just that qubit
        for (int q = 0; q < nrQubits; ++q)
        {
            int ones = 0;
            for (int m = 0; m < nrMeasurements; ++m)
            {
                QC::TensorNetworks::MPOSimulator mpo(nrQubits);
                MPOSeedNext(mpo);
                for (const auto &gate : circuit)
                    mpo.ApplyGate(gate);

                if (mpo.MeasureQubit(q))
                    ++ones;
            }

            const double sampled = static_cast<double>(ones) / nrMeasurements;
            if (std::abs(sampled - expectedP1[q]) > 0.05)
            {
                std::cout << "MPO measurement statistics mismatch for qubit " << q << " with " << nrQubits
                          << " qubits: " << expectedP1[q] << " (DensityMatrix) vs " << sampled << " (MPO sampled)"
                          << std::endl;
                return false;
            }
        }

        std::cout << "." << std::flush;
    }

    // error handling on the implementation layer (adjacency and index validation)
    {
        QC::TensorNetworks::MPOSimulatorImpl impl(3);
        MPOSeedNext(impl);

        // ExpectationValue with the wrong Pauli string length must throw
        bool threw = false;
        try
        {
            impl.ExpectationValue(std::string("XX"));
        } // 2 chars for 3 qubits
        catch (const std::invalid_argument &)
        {
            threw = true;
        }
        if (!threw)
        {
            std::cout << "MPO ExpectationValue did not throw on a Pauli string of the wrong length" << std::endl;
            return false;
        }

        // a two qubit gate on non-adjacent qubits must throw on the implementation
        threw = false;
        try
        {
            QC::Gates::CNOTGate<> cnot;
            impl.ApplyGate(cnot, 2, 0); // non adjacent
        }
        catch (const std::invalid_argument &)
        {
            threw = true;
        }
        if (!threw)
        {
            std::cout << "MPO implementation did not throw on a non-adjacent two qubit gate" << std::endl;
            return false;
        }

        // Kraus operators of inconsistent size must throw
        threw = false;
        try
        {
            std::vector<Eigen::MatrixXcd> kraus{Eigen::MatrixXcd::Identity(2, 2), Eigen::MatrixXcd::Identity(4, 4)};
            impl.ApplyKrausOperators(kraus, 0);
        }
        catch (const std::invalid_argument &)
        {
            threw = true;
        }
        if (!threw)
        {
            std::cout << "MPO implementation did not throw on inconsistent Kraus operator sizes" << std::endl;
            return false;
        }
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// samples the full computational basis state distribution using the MPO MeasureNoCollapse (which does
// not collapse the state, so the circuit is executed only once) and compares the empirical histogram
// against the DensityMatrix exact populations for the same prepared state
static bool SamplingNoCollapseTestMPO()
{
    std::cout << "\nMPO simulator - MeasureNoCollapse sampling against the DensityMatrix populations" << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    const int nrSamples = 100000;

    for (int nrQubits = 2; nrQubits < 5; ++nrQubits)
    {
        // fixed random circuit prepared on both simulators, plus some noise so the state is mixed
        const auto circuit = BuildRandomCircuitMPO(gates, nrQubits, 25);

        QC::DensityMatrix<> dm(nrQubits);
        QC::TensorNetworks::MPOSimulator mpo(nrQubits);
        MPOSeedNext(mpo);
        for (const auto &gate : circuit)
        {
            dm.ApplyGate(gate);
            mpo.ApplyGate(gate);
        }

        std::uniform_int_distribution qubitDistr(0, nrQubits - 1);
        const int noisyQubit = qubitDistr(gen);
        dm.ApplyDepolarizingNoise(noisyQubit, 0.3);
        mpo.ApplyDepolarizingNoise(noisyQubit, 0.3);

        // exact populations from the DensityMatrix reference
        const size_t nrBasisStates = dm.getNrBasisStates();
        std::vector<double> expected(nrBasisStates);
        for (size_t s = 0; s < nrBasisStates; ++s)
            expected[s] = dm.getBasisStateProbability(s);

        // sample the MPO state without collapsing it (the circuit is not re-run)
        std::vector<int> counts(nrBasisStates, 0);
        for (int m = 0; m < nrSamples; ++m)
        {
            const auto measured = mpo.MeasureNoCollapse();

            size_t state = 0;
            for (const auto &[qubit, val] : measured)
                if (val)
                    state |= (1ULL << qubit);

            ++counts[state];
        }

        for (size_t s = 0; s < nrBasisStates; ++s)
        {
            const double sampled = static_cast<double>(counts[s]) / nrSamples;
            if (std::abs(sampled - expected[s]) > 0.02)
            {
                std::cout << "MPO sampling mismatch for state " << s << " with " << nrQubits
                          << " qubits: " << expected[s] << " (DensityMatrix) vs " << sampled << " (MPO sampled)"
                          << std::endl;
                return false;
            }
        }

        // subset sampling: sample only a subset of the qubits and compare against the exact marginal
        {
            std::set<Eigen::Index> subset;
            for (int q = 0; q < nrQubits; q += 2) // qubits 0, 2, 4, ...
                subset.insert(static_cast<Eigen::Index>(q));

            // exact marginal populations over the subset (indexed by the packed subset outcome)
            const size_t subsetStates = 1ULL << subset.size();
            std::vector<double> expectedSubset(subsetStates, 0.);
            for (size_t s = 0; s < nrBasisStates; ++s)
            {
                size_t idx = 0;
                int bit = 0;
                for (const Eigen::Index q : subset)
                {
                    if (s & (1ULL << q))
                        idx |= (1ULL << bit);
                    ++bit;
                }
                expectedSubset[idx] += expected[s];
            }

            std::vector<int> subsetCounts(subsetStates, 0);
            for (int m = 0; m < nrSamples; ++m)
            {
                const auto measured = mpo.MeasureNoCollapse(subset);
                if (measured.size() != subset.size())
                {
                    std::cout << "MPO subset MeasureNoCollapse returned the wrong number of qubits for " << nrQubits
                              << " qubits" << std::endl;
                    return false;
                }

                size_t idx = 0;
                int bit = 0;
                for (const Eigen::Index q : subset)
                {
                    if (measured.at(q))
                        idx |= (1ULL << bit);
                    ++bit;
                }
                ++subsetCounts[idx];
            }

            for (size_t s = 0; s < subsetStates; ++s)
            {
                const double sampled = static_cast<double>(subsetCounts[s]) / nrSamples;
                if (std::abs(sampled - expectedSubset[s]) > 0.02)
                {
                    std::cout << "MPO subset sampling mismatch for outcome " << s << " with " << nrQubits
                              << " qubits: " << expectedSubset[s] << " (DensityMatrix) vs " << sampled
                              << " (MPO sampled)" << std::endl;
                    return false;
                }
            }
        }

        std::cout << "." << std::flush;
    }

    std::cout << "\nSuccess" << std::endl;

    return true;
}

// Locks the public API validation contract. Invalid calls must throw before changing either the
// represented logical state or the decorator's logical-to-physical qubit permutation.
static bool ValidationAndStateCompatibilityTestMPO()
{
    std::cout << "\nMPO simulator - validation and state compatibility" << std::endl;

    QC::TensorNetworks::MPOSimulator mpo(4);
    MPOSeedNext(mpo);
    QC::Gates::HadamardGate<> h;
    QC::Gates::CNOTGate<> cnot;
    mpo.ApplyGate(h, 0);
    mpo.ApplyGate(cnot, 3, 0); // also make the decorator map non-identity

    const Eigen::MatrixXcd before = mpo.getDensityMatrix();
    const auto beforeState = std::dynamic_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(mpo.getState());
    if (!beforeState)
    {
        std::cout << "MPO getState returned an unexpected state type" << std::endl;
        return false;
    }

    Eigen::MatrixXcd empty(0, 0);
    Eigen::MatrixXcd rectangular = Eigen::MatrixXcd::Zero(2, 1);
    Eigen::MatrixXcd three = Eigen::MatrixXcd::Identity(3, 3);
    Eigen::MatrixXcd eight = Eigen::MatrixXcd::Identity(8, 8);
    Eigen::MatrixXcd nonFinite = Eigen::MatrixXcd::Identity(2, 2);
    nonFinite(0, 0) = std::numeric_limits<double>::quiet_NaN();
    const Eigen::MatrixXcd i2 = Eigen::MatrixXcd::Identity(2, 2);
    const Eigen::MatrixXcd i4 = Eigen::MatrixXcd::Identity(4, 4);
    const MPOWrongDeclaredArityGate wrongDeclaredArity(i4);

    if (!MPO_ExpectInvalidArgument([&] { mpo.ApplyOperator(QC::Gates::AppliedGate<>(empty, 0)); },
                                   "Empty operator matrix") ||
        !MPO_ExpectInvalidArgument([&] { mpo.ApplyOperator(QC::Gates::AppliedGate<>(rectangular, 0)); },
                                   "Rectangular operator matrix") ||
        !MPO_ExpectInvalidArgument([&] { mpo.ApplyOperator(QC::Gates::AppliedGate<>(three, 0)); },
                                   "Non-power-of-two operator matrix") ||
        !MPO_ExpectInvalidArgument([&] { mpo.ApplyOperator(QC::Gates::AppliedGate<>(eight, 3, 0)); },
                                   "Unsupported three-qubit operator") ||
        !MPO_ExpectInvalidArgument([&] { mpo.ApplyOperator(QC::Gates::AppliedGate<>(nonFinite, 0)); },
                                   "Non-finite operator matrix") ||
        !MPO_ExpectInvalidArgument([&] { mpo.ApplyOperator(wrongDeclaredArity, 3, 0); },
                                   "Operator with mismatched declared arity") ||
        !MPO_ExpectInvalidArgument([&] { mpo.ApplyOperator(QC::Gates::TwoQubitsGate<>(i4), 0, 0); },
                                   "Duplicate operator qubits") ||
        !MPO_ExpectInvalidArgument([&] { mpo.ApplyKrausOperators({i2, i4}, 0); }, "Mismatched Kraus dimensions") ||
        !MPO_ExpectInvalidArgument([&] { mpo.ApplyKrausOperators({i2, nonFinite}, 0); }, "Non-finite Kraus operator") ||
        !MPO_ExpectInvalidArgument([&] { mpo.ApplyKrausOperators({i4}, 0, 0); }, "Duplicate Kraus qubits"))
        return false;

    using MPOIndex = QC::TensorNetworks::MPOSimulatorInterface::IndexType;
    if (!MPO_ExpectInvalidArgument([&] { mpo.MeasureQubits(std::set<MPOIndex>{-1}); }, "Negative measured qubit") ||
        !MPO_ExpectInvalidArgument([&] { mpo.MeasureQubits(std::set<MPOIndex>{0, 4}); },
                                   "Out-of-range measured qubit") ||
        !MPO_ExpectInvalidArgument([&] { mpo.MeasureNoCollapse(std::set<MPOIndex>{4}); },
                                   "Out-of-range sampled qubit") ||
        !MPO_ExpectInvalidArgument([&] { mpo.MoveAtBeginningOfChain(std::set<MPOIndex>{-1, 0}); },
                                   "Invalid moved qubit") ||
        !MPO_ExpectInvalidArgument([&] { mpo.setLimitBondDimension(0); }, "Zero bond dimension limit") ||
        !MPO_ExpectInvalidArgument([&] { mpo.setLimitBondDimension(-2); }, "Negative bond dimension limit") ||
        !MPO_ExpectInvalidArgument([&] { mpo.setLimitEntanglement(-1E-6); }, "Negative singular-value threshold") ||
        !MPO_ExpectInvalidArgument([&] { mpo.setLimitEntanglement(std::numeric_limits<double>::infinity()); },
                                   "Infinite singular-value threshold"))
        return false;

    if (!MPO_ExpectInvalidArgument([&] { mpo.ApplyBitFlipNoise(0, -0.1); }, "Negative bit-flip probability") ||
        !MPO_ExpectInvalidArgument([&] { mpo.ApplyDepolarizingNoise(0, 1.1); }, "Depolarizing probability above one") ||
        !MPO_ExpectInvalidArgument([&] { mpo.ApplyAmplitudeDamping(0, std::numeric_limits<double>::quiet_NaN()); },
                                   "NaN damping probability"))
        return false;

    const auto afterInvalidOperations =
        std::dynamic_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(mpo.getState());
    if (!afterInvalidOperations || beforeState->qubitsMap != afterInvalidOperations->qubitsMap ||
        beforeState->qubitsMapInv != afterInvalidOperations->qubitsMapInv ||
        (mpo.getDensityMatrix() - before).norm() > 1E-12)
    {
        std::cout << "An invalid MPO operation changed the state or qubit map" << std::endl;
        return false;
    }

    // States are implementation-specific: accepting a decorator state in the adjacent implementation
    // would silently discard its qubit map, while downcasting an implementation state is unsafe.
    QC::TensorNetworks::MPOSimulatorImpl adjacent(4);
    MPOSeedNext(adjacent);
    adjacent.ApplyGate(h, 0);
    const Eigen::MatrixXcd adjacentBeforeInvalidMeasurement = adjacent.getDensityMatrix();
    if (!MPO_ExpectInvalidArgument([&] { adjacent.MeasureQubits(std::set<MPOIndex>{0, 4}); },
                                   "Implementation subset with an invalid measured qubit") ||
        !MPO_ExpectInvalidArgument([&] { adjacent.MeasureNoCollapse(std::set<MPOIndex>{4}); },
                                   "Implementation subset with an invalid sampled qubit") ||
        !MPO_ExpectInvalidArgument([&] { adjacent.MoveAtBeginningOfChain(std::set<MPOIndex>{-1}); },
                                   "Implementation move with an invalid qubit"))
        return false;
    if ((adjacent.getDensityMatrix() - adjacentBeforeInvalidMeasurement).norm() > 1E-12)
    {
        std::cout << "An invalid implementation measurement partially collapsed the MPO" << std::endl;
        return false;
    }

    auto adjacentState = adjacent.getState();
    if (!MPO_ExpectInvalidArgument([&] { mpo.setState(adjacentState); },
                                   "Implementation state restored into decorator"))
        return false;

    auto decoratedState = mpo.getState();
    if (!MPO_ExpectInvalidArgument([&] { adjacent.setState(decoratedState); },
                                   "Decorator state restored into implementation"))
        return false;

    QC::TensorNetworks::MPOSimulator otherSize(3);
    MPOSeedNext(otherSize);
    auto otherSizeState = otherSize.getState();
    if (!MPO_ExpectInvalidArgument([&] { mpo.setState(otherSizeState); }, "Wrong-size MPO state"))
        return false;

    auto malformedState = std::dynamic_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(mpo.getState());
    malformedState->qubitsMap[0] = malformedState->qubitsMap[1];
    if (!MPO_ExpectInvalidArgument([&] { mpo.setState(malformedState); }, "Malformed MPO qubit map"))
        return false;

    if ((mpo.getDensityMatrix() - before).norm() > 1E-12)
    {
        std::cout << "Rejected state restoration changed the MPO" << std::endl;
        return false;
    }

    std::cout << "Success" << std::endl;
    return true;
}

// Positive mixture weights are scale-free and finite. Very small or very large common scales must
// therefore produce the same normalized state, while unusable mixtures must be rejected atomically.
static bool MixtureValidationAndScalingTestMPO()
{
    std::cout << "\nMPO simulator - mixture validation and stable normalization" << std::endl;

    for (const double scale : {1E-300, std::numeric_limits<double>::max() / 4.})
    {
        QC::TensorNetworks::MPOSimulator mpo(2);
        MPOSeedNext(mpo);
        mpo.setToMixtureOfBasisStates({std::pair<size_t, double>{0, scale}, std::pair<size_t, double>{1, 2. * scale}});
        if (!approxEqual(mpo.Trace(), std::complex<double>(1., 0.), 1E-12) ||
            !approxEqual(mpo.getBasisStateProbability(0), 1. / 3., 1E-12) ||
            !approxEqual(mpo.getBasisStateProbability(1), 2. / 3., 1E-12))
        {
            std::cout << "MPO mixture normalization is not scale invariant" << std::endl;
            return false;
        }
    }

    QC::TensorNetworks::MPOSimulator mpo(2);
    MPOSeedNext(mpo);
    mpo.setToBasisState(3);
    const Eigen::MatrixXcd before = mpo.getDensityMatrix();
    if (!MPO_ExpectInvalidArgument([&] { mpo.setToMixtureOfBasisStates(std::vector<std::pair<size_t, double>>{}); },
                                   "Empty MPO mixture") ||
        !MPO_ExpectInvalidArgument(
            [&] {
                mpo.setToMixtureOfBasisStates({std::pair<size_t, double>{0, std::numeric_limits<double>::infinity()}});
            },
            "Infinite MPO mixture weight") ||
        !MPO_ExpectInvalidArgument(
            [&] {
                mpo.setToMixtureOfBasisStates({std::pair<size_t, double>{7, 1.}, std::pair<size_t, double>{0, 0.}});
            },
            "MPO mixture without a valid positive term") ||
        !MPO_ExpectInvalidArgument(
            [&] {
                mpo.setToMixtureOfBasisStates(
                    std::vector<std::pair<std::vector<bool>, double>>{{std::vector<bool>{true, false, true}, 1.}});
            },
            "Oversized vector MPO mixture state"))
        return false;

    if ((mpo.getDensityMatrix() - before).norm() > 1E-12)
    {
        std::cout << "An invalid MPO mixture changed the state" << std::endl;
        return false;
    }

    // Invalid and non-positive entries are ignored when at least one usable term remains.
    mpo.setToMixtureOfBasisStates(
        {std::pair<size_t, double>{1, 1.}, std::pair<size_t, double>{7, 9.}, std::pair<size_t, double>{2, -4.}});
    if (!approxEqual(mpo.getBasisStateProbability(1), 1., 1E-12) ||
        !approxEqual(mpo.Trace(), std::complex<double>(1., 0.), 1E-12))
    {
        std::cout << "MPO did not ignore unusable mixture entries consistently" << std::endl;
        return false;
    }

    std::cout << "Success" << std::endl;
    return true;
}

// The size_t state overload remains useful for wide tensor networks. In particular it must not
// evaluate a width-sized shift when N equals the number of bits in size_t. The vector overload
// must be able to initialize qubits whose indices cannot be represented in a size_t bit mask.
static bool WideBasisInitializationTestMPO()
{
    std::cout << "\nMPO simulator - wide basis-state initialization" << std::endl;

    constexpr size_t digits = std::numeric_limits<size_t>::digits;
    constexpr size_t allBits = std::numeric_limits<size_t>::max();
    for (const size_t nrQubits : {digits, digits + 1})
    {
        QC::TensorNetworks::MPOSimulatorImpl mpo(nrQubits);
        MPOSeedNext(mpo);
        mpo.setToBasisState(allBits);

        if (!approxEqual(mpo.Trace(), std::complex<double>(1., 0.), 1E-12) ||
            !approxEqual(mpo.GetProbability(0, false), 1., 1E-12) ||
            !approxEqual(mpo.GetProbability(static_cast<Eigen::Index>(digits - 1), false), 1., 1E-12))
        {
            std::cout << "Wide MPO basis initialization lost a representable size_t bit" << std::endl;
            return false;
        }

        if (nrQubits > digits && !approxEqual(mpo.GetProbability(static_cast<Eigen::Index>(digits), true), 1., 1E-12))
        {
            std::cout << "Wide MPO basis initialization did not zero-extend the state" << std::endl;
            return false;
        }
    }

    const size_t vectorQubits = digits + 3;
    std::vector<bool> vectorStateBits(vectorQubits, false);
    vectorStateBits[0] = true;
    vectorStateBits[digits - 1] = true;
    vectorStateBits[digits] = true;
    vectorStateBits[vectorQubits - 1] = true;
    const std::vector<bool> vectorState = std::move(vectorStateBits);

    QC::TensorNetworks::MPOSimulator vectorMpo(vectorQubits);
    MPOSeedNext(vectorMpo);
    QC::TensorNetworks::MPOSimulatorInterface &vectorMpoApi = vectorMpo;
    vectorMpoApi.setToBasisState(vectorState);

    if (!approxEqual(vectorMpo.Trace(), std::complex<double>(1., 0.), 1E-12))
    {
        std::cout << "Vector-initialized wide MPO does not have unit trace" << std::endl;
        return false;
    }

    for (size_t q = 0; q < vectorQubits; ++q)
    {
        const double expectedOneProbability = vectorState[q] ? 1. : 0.;
        if (!approxEqual(vectorMpo.GetProbability(static_cast<Eigen::Index>(q), false), expectedOneProbability, 1E-12))
        {
            std::cout << "Vector MPO basis initialization set qubit " << q << " incorrectly" << std::endl;
            return false;
        }
    }

    const std::vector<bool> shortState{true, false, true};
    vectorMpoApi.setToBasisState(shortState);
    if (!approxEqual(vectorMpo.GetProbability(0, false), 1., 1E-12) ||
        !approxEqual(vectorMpo.GetProbability(1, false), 0., 1E-12) ||
        !approxEqual(vectorMpo.GetProbability(2, false), 1., 1E-12) ||
        !approxEqual(vectorMpo.GetProbability(static_cast<Eigen::Index>(vectorQubits - 1), false), 0., 1E-12))
    {
        std::cout << "Short MPO basis vector was not zero-extended" << std::endl;
        return false;
    }

    const std::vector<bool> emptyState;
    vectorMpoApi.setToBasisState(emptyState);
    if (!approxEqual(vectorMpo.GetProbability(0, false), 0., 1E-12) ||
        !approxEqual(vectorMpo.GetProbability(static_cast<Eigen::Index>(vectorQubits - 1), false), 0., 1E-12))
    {
        std::cout << "Empty MPO basis vector did not initialize the all-zero state" << std::endl;
        return false;
    }

    QC::TensorNetworks::MPOSimulator mappedMpo(3);
    MPOSeedNext(mappedMpo);
    mappedMpo.setToBasisState(std::vector<bool>{true, false, true});
    mappedMpo.MoveAtBeginningOfChain({2});
    const auto stateBeforeInvalidCall =
        std::dynamic_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(mappedMpo.getState());
    const std::vector<Eigen::Index> identityMap{0, 1, 2};
    if (!stateBeforeInvalidCall || stateBeforeInvalidCall->qubitsMap == identityMap)
    {
        std::cout << "MPO test setup did not create a non-identity logical qubit mapping" << std::endl;
        return false;
    }

    if (!MPO_ExpectInvalidArgument([&] { mappedMpo.setToBasisState(std::vector<bool>(4, false)); },
                                   "Oversized MPO basis vector"))
        return false;

    const auto stateAfterInvalidCall =
        std::dynamic_pointer_cast<QC::TensorNetworks::MPOSimulatorState>(mappedMpo.getState());
    if (!stateAfterInvalidCall || stateAfterInvalidCall->qubitsMap != stateBeforeInvalidCall->qubitsMap ||
        stateAfterInvalidCall->qubitsMapInv != stateBeforeInvalidCall->qubitsMapInv ||
        !approxEqual(mappedMpo.GetProbability(0, false), 1., 1E-12) ||
        !approxEqual(mappedMpo.GetProbability(1, false), 0., 1E-12) ||
        !approxEqual(mappedMpo.GetProbability(2, false), 1., 1E-12))
    {
        std::cout << "Rejected MPO basis initialization changed the state or logical qubit mapping" << std::endl;
        return false;
    }

    std::cout << "Success" << std::endl;
    return true;
}

// Kraus summation must not direct-sum every bond. With compression enabled the configured cap is a
// hard invariant, and a local channel on a product state should not create remote virtual bonds.
static bool KrausBondLimitAndLocalityTestMPO()
{
    std::cout << "\nMPO simulator - Kraus bond limits and locality" << std::endl;

    {
        QC::TensorNetworks::MPOSimulator product(5);
        MPOSeedNext(product);
        for (int i = 0; i < 4; ++i)
            product.ApplyDepolarizingNoise(2, 0.2 + 0.1 * i);

        for (const Eigen::Index bond : product.getBondDimensions())
            if (bond != 1)
            {
                std::cout << "A local channel grew a remote/product-state MPO bond to " << bond << std::endl;
                return false;
            }
    }

    QC::TensorNetworks::MPOSimulator mpo(4);
    MPOSeedNext(mpo);
    mpo.setLimitBondDimension(1);
    QC::Gates::HadamardGate<> h;
    QC::Gates::CNOTGate<> cnot;
    mpo.ApplyGate(h, 0);
    mpo.ApplyGate(cnot, 3, 0);

    const Eigen::MatrixXcd cnotMatrix = cnot.getRawOperatorMatrix();
    const Eigen::MatrixXcd k0 = std::sqrt(0.6) * Eigen::MatrixXcd::Identity(4, 4);
    const Eigen::MatrixXcd k1 = std::sqrt(0.4) * cnotMatrix;
    for (int i = 0; i < 3; ++i)
    {
        mpo.ApplyAmplitudeDamping(i, 0.25);
        mpo.ApplyDepolarizingNoise(3 - i, 0.3);
        mpo.ApplyKrausOperators({k0, k1}, 3, 0);

        for (const Eigen::Index bond : mpo.getBondDimensions())
            if (bond > 1)
            {
                std::cout << "Kraus application exceeded the configured MPO bond limit: " << bond << std::endl;
                return false;
            }
    }

    const Eigen::MatrixXcd rho = mpo.getUnnormalizedDensityMatrix();
    if (!rho.allFinite() || !std::isfinite(mpo.Trace().real()) || !std::isfinite(mpo.Trace().imag()))
    {
        std::cout << "Kraus evolution with a bond cap produced a non-finite MPO" << std::endl;
        return false;
    }

    std::cout << "Success" << std::endl;
    return true;
}

// Measurement probabilities are computed relative to the current trace, but a collapsed density
// matrix must itself be normalized. Impossible normalized operations must fail atomically.
static bool CollapseNormalizationAndAtomicFailureTestMPO()
{
    std::cout << "\nMPO simulator - collapse normalization and atomic failure" << std::endl;

    QC::TensorNetworks::MPOSimulator mpo(2);
    MPOSeedNext(mpo);
    QC::Gates::HadamardGate<> h;
    QC::Gates::CNOTGate<> cnot;
    mpo.ApplyGate(h, 0);
    mpo.ApplyGate(cnot, 1, 0);

    const double scale = 0.37;
    mpo.ApplyOperator(QC::Gates::SingleQubitGate<>(std::sqrt(scale) * Eigen::MatrixXcd::Identity(2, 2)), 0);
    if (!approxEqual(mpo.Trace(), std::complex<double>(scale, 0.), 1E-12))
    {
        std::cout << "Non-unitary setup did not produce the expected MPO trace" << std::endl;
        return false;
    }

    const bool outcome = mpo.MeasureQubit(0);
    const Eigen::MatrixXcd collapsed = mpo.getDensityMatrix();
    const size_t expectedState = outcome ? 3 : 0;
    if (!approxEqual(mpo.Trace(), std::complex<double>(1., 0.), 1E-10) ||
        !approxEqual(collapsed(static_cast<Eigen::Index>(expectedState), static_cast<Eigen::Index>(expectedState)),
                     std::complex<double>(1., 0.), 1E-10) ||
        (collapsed - collapsed.adjoint()).norm() > 1E-10)
    {
        std::cout << "MPO measurement did not produce the normalized projected state" << std::endl;
        return false;
    }

    QC::TensorNetworks::MPOSimulatorImpl impossible(1);
    MPOSeedNext(impossible);
    const Eigen::MatrixXcd before = impossible.getDensityMatrix();
    Eigen::MatrixXcd projectOne = Eigen::MatrixXcd::Zero(2, 2);
    projectOne(1, 1) = 1.;
    if (!MPO_ExpectRuntimeError(
            [&] { impossible.ApplyOperatorAndNormalize(QC::Gates::SingleQubitGate<>(projectOne), 0); },
            "Impossible normalized MPO operation"))
        return false;
    if ((impossible.getDensityMatrix() - before).norm() > 1E-12)
    {
        std::cout << "An impossible normalized MPO operation corrupted the original state" << std::endl;
        return false;
    }

    std::cout << "Success" << std::endl;
    return true;
}

static bool ReCanonicalizeDoesNotTruncateTestMPO()
{
    std::cout << "\nMPO simulator ReCanonicalize does not apply compression limits" << std::endl;

    QC::Gates::HadamardGate<> h;
    QC::Gates::CNOTGate<> cnot;

    QC::TensorNetworks::MPOSimulator mpo(4);
    MPOSeedNext(mpo);
    mpo.ApplyGate(h, 0);
    mpo.ApplyGate(cnot, 1, 0);
    mpo.ApplyGate(cnot, 2, 1);
    mpo.ApplyGate(cnot, 3, 2);

    const auto bondsBefore = mpo.getBondDimensions();
    const Eigen::MatrixXcd rhoBefore = mpo.getDensityMatrix();
    bool hasLargeBond = false;
    for (const auto dim : bondsBefore)
        if (dim > 1)
            hasLargeBond = true;
    if (!hasLargeBond)
    {
        std::cout << "MPO ReCanonicalize test setup did not produce a bond dimension above 1" << std::endl;
        return false;
    }

    mpo.setLimitBondDimension(1);
    mpo.setLimitEntanglement(0.5);
    mpo.ReCanonicalize();

    if (mpo.getBondDimensions() != bondsBefore)
    {
        std::cout << "ReCanonicalize truncated MPO bond dimensions after compression limits were set" << std::endl;
        return false;
    }

    if (!CompareDensityMatrices(rhoBefore, mpo.getDensityMatrix(), 4, 1E-10))
        return false;

    mpo.Trim();
    for (const auto dim : mpo.getBondDimensions())
    {
        if (dim > 1)
        {
            std::cout << "Trim did not apply the bond-dimension limit after ReCanonicalize" << std::endl;
            return false;
        }
    }

    std::cout << "Success" << std::endl;
    return true;
}

static bool KrausCompletenessCheckTestMPO()
{
    using KrausCompletenessCheck = QC::TensorNetworks::MPOSimulatorInterface::KrausCompletenessCheck;

    std::cout << "\nMPO simulator Kraus completeness check" << std::endl;

    QC::TensorNetworks::MPOSimulator mpo(1);
    MPOSeedNext(mpo);
    if (mpo.getKrausCompletenessCheck() != KrausCompletenessCheck::Ignore)
    {
        std::cout << "Default Kraus completeness check is not Ignore" << std::endl;
        return false;
    }

    const Eigen::MatrixXcd leaky = std::sqrt(0.5) * Eigen::MatrixXcd::Identity(2, 2);
    mpo.ApplyKrausOperators({leaky}, 0);
    if (!approxEqual(mpo.Trace(), std::complex<double>(0.5, 0.), 1E-12))
    {
        std::cout << "Ignore mode did not apply a leaky Kraus map" << std::endl;
        return false;
    }

    if (!mpo.setKrausCompletenessCheck(KrausCompletenessCheck::Warn))
    {
        std::cout << "Failed to set Warn Kraus completeness check" << std::endl;
        return false;
    }
    mpo.Clear();
    mpo.ApplyKrausOperators({leaky}, 0);
    if (!approxEqual(mpo.Trace(), std::complex<double>(0.5, 0.), 1E-12))
    {
        std::cout << "Warn mode did not apply a leaky Kraus map" << std::endl;
        return false;
    }

    if (!mpo.setKrausCompletenessCheck(KrausCompletenessCheck::Strict))
    {
        std::cout << "Failed to set Strict Kraus completeness check" << std::endl;
        return false;
    }
    if (!MPO_ExpectInvalidArgument([&] { mpo.ApplyKrausOperators({leaky}, 0); },
                                   "Incomplete Kraus operators in Strict mode"))
        return false;
    if (!approxEqual(mpo.Trace(), std::complex<double>(0.5, 0.), 1E-12))
    {
        std::cout << "A rejected Strict Kraus check changed the MPO" << std::endl;
        return false;
    }

    mpo.Clear();
    mpo.ApplyBitFlipNoise(0, 0.3);
    if (!approxEqual(mpo.Trace(), std::complex<double>(1., 0.), 1E-12))
    {
        std::cout << "A complete noise channel was rejected in Strict mode" << std::endl;
        return false;
    }

    std::cout << "Success" << std::endl;
    return true;
}

static bool UnnormalizedOperatorTestMPO()
{
    std::cout << "\nMPO simulator raw operator vs normalized state" << std::endl;

    constexpr double scale = 0.37;
    QC::TensorNetworks::MPOSimulator mpo(2);
    MPOSeedNext(mpo);
    QC::Gates::HadamardGate<> h;
    QC::Gates::CNOTGate<> cnot;
    mpo.ApplyGate(h, 0);
    mpo.ApplyGate(cnot, 1, 0);
    mpo.ApplyOperator(QC::Gates::SingleQubitGate<>(std::sqrt(scale) * Eigen::MatrixXcd::Identity(2, 2)), 0);

    const std::complex<double> trace = mpo.Trace();
    if (!approxEqual(trace, std::complex<double>(scale, 0.), 1E-12))
    {
        std::cout << "Non-unitary setup did not produce the expected MPO trace" << std::endl;
        return false;
    }

    const Eigen::MatrixXcd raw = mpo.getUnnormalizedDensityMatrix();
    if (!approxEqual(raw.trace(), trace, 1E-12))
    {
        std::cout << "Unnormalized density matrix trace does not match Trace()" << std::endl;
        return false;
    }

    const Eigen::MatrixXcd normalized = mpo.getDensityMatrix();
    if (!approxEqual(normalized.trace(), std::complex<double>(1., 0.), 1E-12))
    {
        std::cout << "Normalized density matrix trace is not 1" << std::endl;
        return false;
    }

    const std::complex<double> rawII = mpo.UnnormalizedExpectationValue(std::string("II"));
    const std::complex<double> bornII = mpo.ExpectationValue(std::string("II"));
    if (!approxEqual(rawII, trace, 1E-12) || !approxEqual(bornII, std::complex<double>(1., 0.), 1E-12))
    {
        std::cout << "Unnormalized vs Born Pauli expectations are inconsistent with the trace" << std::endl;
        return false;
    }

    QC::TensorNetworks::MPOSimulatorImpl negative(1);
    MPOSeedNext(negative);
    auto state = std::dynamic_pointer_cast<QC::TensorNetworks::MPOSimulatorBaseState>(negative.getState());
    if (!state)
    {
        std::cout << "Could not retrieve an MPO base state for the negative-trace case" << std::endl;
        return false;
    }
    auto &gamma = state->gammas[0];
    for (Eigen::Index i = 0; i < gamma.size(); ++i)
        gamma.data()[i] *= -1.;
    negative.setState(state);

    if (!approxEqual(negative.Trace(), std::complex<double>(-1., 0.), 1E-12))
    {
        std::cout << "Negated MPO site did not produce trace -1" << std::endl;
        return false;
    }

    const Eigen::MatrixXcd negativeRaw = negative.getUnnormalizedDensityMatrix();
    if (!approxEqual(negativeRaw(0, 0), std::complex<double>(-1., 0.), 1E-12))
    {
        std::cout << "Unnormalized density matrix did not preserve a negative trace" << std::endl;
        return false;
    }

    if (!MPO_ExpectRuntimeError([&] { negative.getDensityMatrix(); }, "Normalizing an MPO with negative trace"))
        return false;

    std::cout << "Success" << std::endl;
    return true;
}

// Originally a regression test for the Vidal pseudoinverse floor (it had to use max(Lambda), not Lambda[0]).
// The site tensors are now the B = Gamma * Lambda tensors and nothing divides by the lambdas, but a tiny,
// unsorted lambda used as the left environment of a two qubit gate must still not produce garbage.
static bool UnsortedLambdaPseudoinverseTestMPO()
{
    std::cout << "\nMPO simulator tiny unsorted Lambda as the left environment" << std::endl;

    QC::TensorNetworks::MPOSimulatorImpl mpo(3);
    MPOSeedNext(mpo);
    auto state = std::dynamic_pointer_cast<QC::TensorNetworks::MPOSimulatorBaseState>(mpo.getState());
    if (!state)
    {
        std::cout << "Could not retrieve an MPO base state for the unsorted-lambda case" << std::endl;
        return false;
    }

    QC::TensorNetworks::MPOSimulatorInterface::TensorType g0(1, 2, 2, 2);
    g0.setZero();
    g0(0, 0, 0, 0) = 1e-8;
    g0(0, 0, 0, 1) = 1.;

    QC::TensorNetworks::MPOSimulatorInterface::TensorType g1(2, 2, 2, 1);
    g1.setZero();
    g1(0, 0, 0, 0) = 1e-8;
    g1(1, 0, 0, 0) = 1.;

    QC::TensorNetworks::MPOSimulatorInterface::TensorType g2(1, 2, 2, 1);
    g2.setZero();
    g2(0, 0, 0, 0) = 1.;

    state->gammas[0] = std::move(g0);
    state->gammas[1] = std::move(g1);
    state->gammas[2] = std::move(g2);
    state->lambdas[0] = Eigen::VectorXd(2);
    state->lambdas[0] << 1e-15, 1.;
    state->lambdas[1] = Eigen::VectorXd::Ones(1);
    mpo.setState(state);

    QC::Gates::CNOTGate<> cnot;
    mpo.ApplyGate(cnot, 2, 1);

    const Eigen::MatrixXcd rho = mpo.getDensityMatrix();
    if (!rho.allFinite() || !approxEqual(rho(0, 0), std::complex<double>(1., 0.), 1E-8))
    {
        std::cout << "Unsorted tiny-then-large lambda amplified a null sector" << std::endl;
        return false;
    }

    std::cout << "Success" << std::endl;
    return true;
}

static void MPO_ApplyGHZPrep(QC::TensorNetworks::MPOSimulatorInterface &mpo)
{
    QC::Gates::HadamardGate<> h;
    QC::Gates::CNOTGate<> cnot;
    mpo.ApplyGate(h, 0);
    for (QC::TensorNetworks::MPOSimulatorInterface::IndexType q = 1;
         q < static_cast<QC::TensorNetworks::MPOSimulatorInterface::IndexType>(mpo.getNrQubits()); ++q)
        mpo.ApplyGate(cnot, q, q - 1);
}

static bool TraceRestoreAndHermitizeTestMPO()
{
    std::cout << "\nMPO simulator optional trace restore and hermitization" << std::endl;

    {
        QC::TensorNetworks::MPOSimulator defaults(2);
        MPOSeedNext(defaults);
        using KrausCompletenessCheck = QC::TensorNetworks::MPOSimulatorInterface::KrausCompletenessCheck;
        if (defaults.getKrausCompletenessCheck() != KrausCompletenessCheck::Ignore ||
            defaults.getRestoreTraceAfterTruncation() || defaults.getHermitizeAfterTruncation())
        {
            std::cout << "Optional MPO patches are not off by default" << std::endl;
            return false;
        }
    }

    QC::Gates::CNOTGate<> cnot;

    QC::TensorNetworks::MPOSimulator drifted(2);
    MPOSeedNext(drifted);
    drifted.setToMixtureOfBasisStates(std::vector<std::pair<size_t, double>>{{0, 0.1}, {1, 0.2}, {2, 0.3}, {3, 0.4}});
    drifted.setLimitBondDimension(1);
    drifted.Trim();
    if (!std::isfinite(drifted.Trace().real()) || !std::isfinite(drifted.Trace().imag()))
    {
        std::cout << "Truncation produced a non-finite trace" << std::endl;
        return false;
    }
    if (approxEqual(drifted.Trace(), std::complex<double>(1., 0.), 1E-10))
    {
        std::cout << "Truncation of a four-term mixture at chi=1 did not drift the trace" << std::endl;
        return false;
    }

    QC::TensorNetworks::MPOSimulator restored(2);
    MPOSeedNext(restored);
    restored.setToMixtureOfBasisStates(std::vector<std::pair<size_t, double>>{{0, 0.1}, {1, 0.2}, {2, 0.3}, {3, 0.4}});
    restored.setRestoreTraceAfterTruncation(true);
    restored.setLimitBondDimension(1);
    restored.Trim();
    if (!approxEqual(restored.Trace(), std::complex<double>(1., 0.), 1E-10))
    {
        std::cout << "Trace restore after Trim did not return Tr(rho) to 1: " << restored.Trace() << std::endl;
        return false;
    }

    QC::TensorNetworks::MPOSimulator restoredGate(2);
    MPOSeedNext(restoredGate);
    restoredGate.setToMixtureOfBasisStates(
        std::vector<std::pair<size_t, double>>{{0, 0.1}, {1, 0.2}, {2, 0.3}, {3, 0.4}});
    restoredGate.setRestoreTraceAfterTruncation(true);
    restoredGate.setLimitBondDimension(1);
    restoredGate.ApplyGate(cnot, 1, 0);
    if (!approxEqual(restoredGate.Trace(), std::complex<double>(1., 0.), 1E-10))
    {
        std::cout << "Trace restore after a truncating two-qubit gate did not return Tr(rho) to 1: "
                  << restoredGate.Trace() << std::endl;
        return false;
    }

    QC::TensorNetworks::MPOSimulatorImpl nonHermitian(2);
    MPOSeedNext(nonHermitian);
    auto state = std::dynamic_pointer_cast<QC::TensorNetworks::MPOSimulatorBaseState>(nonHermitian.getState());
    if (!state)
    {
        std::cout << "Could not retrieve an MPO base state for hermitization" << std::endl;
        return false;
    }
    state->gammas[0](0, 0, 1, 0) = 0.4;
    nonHermitian.setState(state);

    const Eigen::MatrixXcd before = nonHermitian.getUnnormalizedDensityMatrix();
    const Eigen::MatrixXcd expected = 0.5 * (before + before.adjoint());
    if (nonHermitian.HermiticityResidual() < 0.1 || nonHermitian.IsHermitian(1E-8))
    {
        std::cout << "Hermitization setup did not produce a non-Hermitian operator" << std::endl;
        return false;
    }

    nonHermitian.Hermitize();
    if (!nonHermitian.IsHermitian(1E-10))
    {
        std::cout << "Hermitize did not produce a Hermitian operator, residual " << nonHermitian.HermiticityResidual()
                  << std::endl;
        return false;
    }
    if (!CompareDensityMatrices(expected, nonHermitian.getUnnormalizedDensityMatrix(), 2, 1E-10))
    {
        std::cout << "Hermitize did not implement (rho + rho^dagger)/2" << std::endl;
        return false;
    }

    QC::TensorNetworks::MPOSimulatorImpl negative(1);
    MPOSeedNext(negative);
    auto negativeState = std::dynamic_pointer_cast<QC::TensorNetworks::MPOSimulatorBaseState>(negative.getState());
    if (!negativeState)
    {
        std::cout << "Could not retrieve an MPO base state for negative-trace restore" << std::endl;
        return false;
    }
    negativeState->gammas[0].data()[0] = -1.;
    negative.setState(negativeState);
    if (!MPO_ExpectRuntimeError([&] { negative.RestoreTrace(); }, "Restoring an MPO with negative trace") ||
        !MPO_ExpectRuntimeError([&] { negative.Purity(); }, "Purity of an MPO with negative trace"))
        return false;

    std::cout << "Success" << std::endl;
    return true;
}

static bool DiagnosticsTestMPO()
{
    std::cout << "\nMPO simulator diagnostics (trace, Tr(rho^2), Hermiticity)" << std::endl;

    QC::TensorNetworks::MPOSimulator pure(1);
    MPOSeedNext(pure);
    if (!approxEqual(pure.Trace(), std::complex<double>(1., 0.), 1E-12) ||
        !approxEqual(pure.TraceOfSquare(), std::complex<double>(1., 0.), 1E-12) ||
        !approxEqual(pure.Purity(), 1., 1E-12) || !pure.IsHermitian(1E-12))
    {
        std::cout << "Computational-basis projector failed the MPO diagnostics" << std::endl;
        return false;
    }

    QC::TensorNetworks::MPOSimulator mixed(1);
    MPOSeedNext(mixed);
    mixed.setToMixtureOfBasisStates(std::vector<std::pair<size_t, double>>{{0, 0.5}, {1, 0.5}});
    if (!approxEqual(mixed.TraceOfSquare(), std::complex<double>(0.5, 0.), 1E-12) ||
        !approxEqual(mixed.Purity(), 0.5, 1E-12))
    {
        std::cout << "Maximally mixed qubit failed Tr(rho^2) / purity diagnostics" << std::endl;
        return false;
    }

    QC::TensorNetworks::MPOSimulator bell(2);
    MPOSeedNext(bell);
    MPO_ApplyGHZPrep(bell);
    const Eigen::MatrixXcd rho = bell.getUnnormalizedDensityMatrix();
    if (!approxEqual(bell.TraceOfSquare(), (rho * rho).trace(), 1E-12) || !approxEqual(bell.Purity(), 1., 1E-12) ||
        bell.HermiticityResidual() > 1E-10)
    {
        std::cout << "Bell state failed MPO-MPO purity or Hermiticity residual" << std::endl;
        return false;
    }

    QC::TensorNetworks::MPOSimulator scaled(2);
    MPOSeedNext(scaled);
    MPO_ApplyGHZPrep(scaled);
    const double scale = 0.37;
    scaled.ApplyOperator(QC::Gates::SingleQubitGate<>(std::sqrt(scale) * Eigen::MatrixXcd::Identity(2, 2)), 0);
    if (!approxEqual(scaled.TraceOfSquare(), std::complex<double>(scale * scale, 0.), 1E-12))
    {
        std::cout << "Scaled pure state Tr(rho^2) is not scale^2" << std::endl;
        return false;
    }
    if (!approxEqual(scaled.Purity(), 1., 1E-12))
    {
        std::cout << "Normalized purity of a scaled pure state is not 1" << std::endl;
        return false;
    }

    QC::TensorNetworks::MPOSimulatorImpl mapped(3);
    MPOSeedNext(mapped);
    QC::TensorNetworks::MPOSimulator decorator(3);
    MPOSeedNext(decorator);
    decorator.SetInitialQubitsMap({2, 0, 1});
    MPO_ApplyGHZPrep(mapped);
    MPO_ApplyGHZPrep(decorator);
    if (!approxEqual(mapped.TraceOfSquare(), decorator.TraceOfSquare(), 1E-12) ||
        !approxEqual(mapped.Purity(), decorator.Purity(), 1E-12))
    {
        std::cout << "Decorator diagnostics disagree with the physical-chain implementation" << std::endl;
        return false;
    }

    std::cout << "Success" << std::endl;
    return true;
}

// Checks the operator space canonical form (the sites hold B = Gamma * Lambda, see MPOSimulatorBase):
// for each site with a left bond sum_p B_p B_p^dagger = I (right orthonormal) and for each site
// sum_p B_p^dagger Lambda_left^2 B_p = Lambda_right^2 (so the lambdas are the operator Schmidt values).
// The MPO lambdas are not normalized, their squared norm is the squared Hilbert-Schmidt norm of rho,
// which takes the place of 1 at the ends of the chain.
static bool CheckCanonicalFormMPO(const QC::TensorNetworks::MPOSimulatorImpl &mpo, double tolerance,
                                  double &maxDeviation)
{
    const auto state = std::static_pointer_cast<QC::TensorNetworks::MPOSimulatorBaseState>(mpo.getState());
    const auto &gammas = state->gammas;
    const auto &lambdas = state->lambdas;

    maxDeviation = 0;
    if (gammas.size() < 2)
        return true;

    const double norm2 = lambdas[0].squaredNorm();

    for (size_t q = 0; q < gammas.size(); ++q)
    {
        const auto &B = gammas[q];
        const Eigen::Index dimLeft = B.dimension(0);
        const Eigen::Index dimRight = B.dimension(3);

        const Eigen::VectorXd leftLambda2 =
            q == 0 ? Eigen::VectorXd::Ones(1) : Eigen::VectorXd(lambdas[q - 1].cwiseAbs2());
        const Eigen::VectorXd rightLambda2 =
            q + 1 == gammas.size() ? Eigen::VectorXd::Constant(1, norm2) : Eigen::VectorXd(lambdas[q].cwiseAbs2());

        Eigen::MatrixXcd rightCondition = Eigen::MatrixXcd::Zero(dimLeft, dimLeft);
        Eigen::MatrixXcd leftCondition = Eigen::MatrixXcd::Zero(dimRight, dimRight);

        for (int ket = 0; ket < 2; ++ket)
            for (int bra = 0; bra < 2; ++bra)
            {
                Eigen::MatrixXcd Bp(dimLeft, dimRight);
                for (Eigen::Index r = 0; r < dimRight; ++r)
                    for (Eigen::Index l = 0; l < dimLeft; ++l)
                        Bp(l, r) = B(l, ket, bra, r);

                rightCondition += Bp * Bp.adjoint();
                leftCondition += Bp.adjoint() * leftLambda2.asDiagonal() * Bp;
            }

        const Eigen::MatrixXcd expectedRight = q == 0 ? Eigen::MatrixXcd(Eigen::MatrixXcd::Constant(1, 1, norm2))
                                                      : Eigen::MatrixXcd(Eigen::MatrixXcd::Identity(dimLeft, dimLeft));
        const Eigen::MatrixXcd expectedLeft = rightLambda2.cast<std::complex<double>>().asDiagonal();
        maxDeviation = std::max({maxDeviation, (rightCondition - expectedRight).cwiseAbs().maxCoeff(),
                                 (leftCondition - expectedLeft).cwiseAbs().maxCoeff()});
    }

    return maxDeviation <= tolerance;
}

static bool CanonicalFormTestMPO()
{
    std::cout << "\nMPO simulator canonical form test (unitary evolution, ReCanonicalize after noise, measurement and "
                 "truncation)"
              << std::endl;

    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    constexpr double tolerance = 1E-10;
    std::uniform_int_distribution gateDistr(0, static_cast<int>(gates.size()) - 1);

    // Reproducible rank loss after a projection. The old weighted pair
    // sweep could preserve the density matrix and still lose isometry.
    for (unsigned seed : {4U, 34U, 95U})
    {
        std::mt19937 stream(seed);
        QC::TensorNetworks::MPOSimulatorImpl measured(4);
        measured.SetSeed(seed);
        for (int i = 0; i < 30; ++i)
        {
            const auto &gate = gates[stream() % gates.size()];
            if (gate->getQubitsNumber() == 1)
                measured.ApplyGate(*gate, stream() % 4);
            else
            {
                int a = stream() % 3, b = a + 1;
                if (stream() % 2)
                    std::swap(a, b);
                measured.ApplyGate(*gate, a, b);
            }
        }
        measured.MeasureQubit(stream() % 4);
        const auto before = measured.getUnnormalizedDensityMatrix();
        measured.ReCanonicalize();
        double deviation = 0.;
        if (!CheckCanonicalFormMPO(measured, tolerance, deviation) ||
            !(measured.getUnnormalizedDensityMatrix() - before).isZero(tolerance))
        {
            std::cout << "MPO gauge repair failed for projection seed " << seed << ", deviation " << deviation
                      << std::endl;
            return false;
        }
    }

    for (int nrQubits = 2; nrQubits < 6; ++nrQubits)
    {
        std::uniform_int_distribution qubitDistr(0, nrQubits - 1);
        std::uniform_int_distribution qubitDistr2(0, nrQubits - 2);

        auto applyRandomCircuit = [&](QC::TensorNetworks::MPOSimulatorImpl &mpo, int nrGates) {
            for (int i = 0; i < nrGates; ++i)
            {
                const int gate = gateDistr(gen);
                if (gates[gate]->getQubitsNumber() == 2)
                {
                    int qubit1 = qubitDistr2(gen);
                    int qubit2 = qubit1 + 1;
                    if (dist_bool(gen))
                        std::swap(qubit1, qubit2);
                    mpo.ApplyGate(*gates[gate], qubit1, qubit2);
                }
                else
                    mpo.ApplyGate(*gates[gate], qubitDistr(gen));
            }
        };

        for (int t = 0; t < 5; ++t)
        {
            double deviation = 0;

            // unitary evolution preserves the canonical form (the superoperator is unitary in the Hilbert-Schmidt
            // sense)
            QC::TensorNetworks::MPOSimulatorImpl mpo(nrQubits);
            MPOSeedNext(mpo);
            applyRandomCircuit(mpo, 30);
            if (!CheckCanonicalFormMPO(mpo, tolerance, deviation))
            {
                std::cout << "Canonical form broken by unitary evolution for " << nrQubits
                          << " qubits, deviation: " << deviation << std::endl;
                return false;
            }

            // noise, a measurement and truncation break it, ReCanonicalize must restore it without changing the
            // operator
            for (int variant = 0; variant < 3; ++variant)
            {
                QC::TensorNetworks::MPOSimulatorImpl broken(nrQubits);
                MPOSeedNext(broken);
                if (variant == 2)
                    broken.setLimitBondDimension(2);
                applyRandomCircuit(broken, 30);

                if (variant == 0)
                {
                    broken.ApplyDepolarizingNoise(qubitDistr(gen), 0.2);
                    broken.ApplyAmplitudeDamping(qubitDistr(gen), 0.3);
                }
                else if (variant == 1)
                    broken.MeasureQubit(qubitDistr(gen));

                const Eigen::MatrixXcd before = broken.getUnnormalizedDensityMatrix();
                broken.ReCanonicalize();

                if (!CheckCanonicalFormMPO(broken, tolerance, deviation))
                {
                    std::cout << "ReCanonicalize did not restore the canonical form (variant " << variant << ") for "
                              << nrQubits << " qubits, deviation: " << deviation << std::endl;
                    return false;
                }

                if (!CompareDensityMatrices(before, broken.getUnnormalizedDensityMatrix(), nrQubits, tolerance))
                {
                    std::cout << "ReCanonicalize changed the operator (variant " << variant << ") for " << nrQubits
                              << " qubits" << std::endl;
                    return false;
                }
            }
        }
    }

    std::cout << "Success" << std::endl;
    return true;
}

static bool MultithreadingSettingTestMPO()
{
    std::cout << "\nMPO simulator multithreading setting test" << std::endl;

    QC::TensorNetworks::MPOSimulatorImpl impl(2);
    MPOSeedNext(impl);
    QC::TensorNetworks::MPOSimulator mpo(2);
    MPOSeedNext(mpo);
    if (!impl.GetMultithreading() || !mpo.GetMultithreading())
    {
        std::cout << "Multithreading is not enabled by default" << std::endl;
        return false;
    }

    impl.SetMultithreading(false);
    mpo.SetMultithreading(false);
    if (impl.GetMultithreading() || mpo.GetMultithreading() || mpo.Clone()->GetMultithreading())
    {
        std::cout << "Disabling multithreading did not stick (or was not cloned)" << std::endl;
        return false;
    }

    // the same noisy circuit with and without multithreading, big enough for Eigen to parallelize the SVDs
    std::vector<std::shared_ptr<QC::Gates::QuantumGateWithOp<>>> gates;
    FillOneQubitGatesMPO(gates);
    FillTwoQubitGatesMPO(gates);

    constexpr int nrQubits = 6;
    std::uniform_int_distribution gateDistr(0, static_cast<int>(gates.size()) - 1);
    std::uniform_int_distribution qubitDistr(0, nrQubits - 1);
    std::uniform_int_distribution qubitDistr2(0, nrQubits - 2);

#ifdef _OPENMP
    const int threadsBefore = omp_get_max_threads();
#endif

    QC::TensorNetworks::MPOSimulator mpoMultithreaded(nrQubits);
    MPOSeedNext(mpoMultithreaded);
    QC::TensorNetworks::MPOSimulator mpoSingleThreaded(nrQubits);
    MPOSeedNext(mpoSingleThreaded);
    mpoSingleThreaded.SetMultithreading(false);

    for (int i = 0; i < 150; ++i)
    {
        const int gate = gateDistr(gen);
        const int qubit1 = qubitDistr(gen);
        const int qubit2 = (qubit1 + 1 + qubitDistr2(gen)) % nrQubits;

        mpoMultithreaded.ApplyGate(*gates[gate], qubit1, qubit2);
        mpoSingleThreaded.ApplyGate(*gates[gate], qubit1, qubit2);

        if (i % 10 == 0)
        {
            mpoMultithreaded.ApplyDepolarizingNoise(qubit1, 0.02);
            mpoSingleThreaded.ApplyDepolarizingNoise(qubit1, 0.02);
        }
    }

    const double purity1 = mpoMultithreaded.Purity();
    const double purity2 = mpoSingleThreaded.Purity();
    const std::complex<double> overlap1 = mpoMultithreaded.HilbertSchmidtOverlap(mpoSingleThreaded);
    const std::complex<double> overlap2 = mpoSingleThreaded.HilbertSchmidtOverlap(mpoMultithreaded);

#ifdef _OPENMP
    if (omp_get_max_threads() != threadsBefore)
    {
        std::cout << "The OpenMP number of threads was not restored after single threaded operations" << std::endl;
        return false;
    }
#endif

    if (!approxEqual(purity1, purity2, 1E-12) || !approxEqual(overlap1, overlap2, 1E-12))
    {
        std::cout << "Single threaded and multithreaded purity or overlap differ" << std::endl;
        return false;
    }

    if (!CompareDensityMatrices(mpoMultithreaded.getUnnormalizedDensityMatrix(),
                                mpoSingleThreaded.getUnnormalizedDensityMatrix(), nrQubits, 1E-12))
    {
        std::cout << "Single threaded and multithreaded simulations differ" << std::endl;
        return false;
    }

    std::cout << "Success" << std::endl;
    return true;
}

// A maximally mixed chain past ~1000 qubits. QR transport used to pile its 2^-n/2 norm into one
// tensor until Householder QR dropped underflowing columns: the trace became 2^-9 at 1030 qubits
// after ReCanonicalize and 0 at 2100. The power-of-two scale exponent keeps every update exact,
// and every copy of the state (snapshots, clones, public states) carries it.
static bool LongMixedChainScaleTestMPO()
{
    std::cout << "\nMPO simulator long maximally mixed chain (scale exponent)" << std::endl;

    constexpr int nrQubits = 1100;
    QC::TensorNetworks::MPOSimulator mpo(nrQubits);
    MPOSeedNext(mpo);
    Eigen::MatrixXcd i = Eigen::MatrixXcd::Identity(2, 2) * 0.5, x(2, 2), y(2, 2), z(2, 2);
    x << 0, 0.5, 0.5, 0;
    y << 0, std::complex<double>(0, -0.5), std::complex<double>(0, 0.5), 0;
    z << 0.5, 0, 0, -0.5;
    for (int q = 0; q < nrQubits; ++q)
        mpo.ApplyKrausOperators(std::vector<Eigen::MatrixXcd>{i, x, y, z}, q);

    const auto check = [&](const QC::TensorNetworks::MPOSimulatorInterface &sim, const char *step) {
        const std::complex<double> trace = sim.Trace();
        const double p0 = sim.GetProbability(0), pLast = sim.GetProbability(nrQubits - 1);
        if (std::abs(trace - 1.) > 1E-9 || std::abs(p0 - 0.5) > 1E-9 || std::abs(pLast - 0.5) > 1E-9)
        {
            std::cout << step << ": trace " << trace << ", P(q0 = 0) " << p0 << ", P(qlast = 0) " << pLast << std::endl;
            return false;
        }
        return true;
    };

    mpo.ReCanonicalize();
    if (!check(mpo, "ReCanonicalize"))
        return false;
    const auto state = mpo.getState();
    const auto baseState = std::dynamic_pointer_cast<QC::TensorNetworks::MPOSimulatorBaseState>(state);
    if (!baseState || baseState->scaleExponent == 0)
    {
        std::cout << "The long chain did not move its norm into the scale exponent" << std::endl;
        return false;
    }
    mpo.SaveState();
    const auto clone = mpo.Clone();

    QC::Gates::CNOTGate<> cnot;
    mpo.ApplyGate(cnot, nrQubits - 1, 0); // routed through the whole chain
    if (!check(mpo, "Routed CNOT"))
        return false;
    mpo.ApplyGate(QC::Gates::AppliedGate<>(QC::TensorNetworkRegression::Unitary(8, 315)), nrQubits - 1, nrQubits / 2,
                  0);
    if (!check(mpo, "Routed three-qubit gate with a scale exponent"))
        return false;
    const Eigen::MatrixXcd ends = mpo.PartialTrace({0, nrQubits - 1});
    for (int d = 0; d < 4; ++d)
        if (std::abs(ends(d, d) - 0.25) > 1E-9)
        {
            std::cout << "Reduced state of the chain ends is not maximally mixed" << std::endl;
            return false;
        }

    mpo.RestoreState();
    QC::TensorNetworks::MPOSimulator copy(nrQubits);
    copy.setState(state);
    if (!check(mpo, "RestoreState") || !check(*clone, "Clone") || !check(copy, "setState"))
        return false;
    // The clone's private snapshot carries the exponent too.
    clone->ApplyGate(cnot, 1, 0);
    clone->Clear();
    clone->RestoreState();
    if (!check(*clone, "Clone RestoreState"))
        return false;

    mpo.Hermitize();
    if (!check(mpo, "Hermitize") || !mpo.IsHermitian())
        return false;

    std::cout << "Success" << std::endl;
    return true;
}

static void BatchScalingAndCacheRegressionMPO()
{
    using namespace QC::TensorNetworkRegression;
    using Simulator = QC::TensorNetworks::MPOSimulator;
    Simulator simulator(6, 1);
    Prepare(simulator);
    simulator.ApplyOperator(Gate(.37 * Unitary(2, 512)), 2);
    const std::vector<std::string> paulis = {"IIIIII", "YIIIZI", "XXYYYY", "IIIZII", "xxYyYy", "IIIIII"};
    const Matrix density = simulator.getUnnormalizedDensityMatrix();
    const auto raw = simulator.ExpectationValues(paulis, false);
    const auto normalized = simulator.ExpectationValues(paulis);
    Require(raw.size() == paulis.size() && normalized.size() == paulis.size(), "MPO batch result size changed");
    for (size_t i = 0; i < paulis.size(); ++i)
    {
        const auto expected = DensePauliExpectation(density, paulis[i]);
        Close(raw[i], expected, "Raw MPO batch differs from dense reference");
        Close(normalized[i], expected / density.trace(), "Normalized MPO batch differs from dense reference");
    }
    Simulator longChain(1030, 1);
    longChain.SetMultithreading(false);
    const std::vector<Matrix> mixing = {Pauli('I') / std::sqrt(2.), Pauli('X') / std::sqrt(2.)};
    for (int q = 0; q < 1030; ++q)
        longChain.ApplyKrausOperators(mixing, q);
    longChain.ReCanonicalize();
    std::string identity(1030, 'I'), z = identity, y = identity;
    z[500] = 'Z';
    y[1029] = 'Y';
    for (const bool normalize : {false, true})
    {
        const auto values = longChain.ExpectationValues({identity, z, y}, normalize);
        Close(values[0], 1., "Long-chain batch lost its scale exponent");
        Close(values[1], 0., "Long-chain Z observable changed");
        Close(values[2], 0., "Long-chain Y observable changed");
    }
    // Prefix/suffix environments and their metadata exceed 4 MiB on this product-state chain.
    Simulator many(50000, 1);
    many.SetMultithreading(false);
    identity.assign(50000, 'I');
    z = identity;
    y = identity;
    z[21000] = 'Z';
    y[42000] = 'Y';
    for (const bool normalize : {false, true})
    {
        const auto values = many.ExpectationValues({identity, z, y, z}, normalize);
        Close(values[0], 1., "MPO cache fallback changed identity");
        Close(values[1], 1., "MPO cache fallback changed Z");
        Close(values[2], 0., "MPO cache fallback changed Y");
        Close(values[3], 1., "MPO cache fallback changed a duplicate result");
    }
    simulator.ApplyOperator(Gate(Matrix::Zero(2, 2)), 0);
    for (const auto value : simulator.ExpectationValues(paulis, false))
        Close(value, 0., "Zero-trace raw batch returned a nonzero observable");
    Throws<std::runtime_error>([&] { simulator.ExpectationValues(paulis); },
                               "Zero-trace normalized batch was accepted");
}

static void BondSummaryRollbackRegressionMPO()
{
    using namespace QC::TensorNetworkRegression;
    QC::TensorNetworks::MPOSimulator simulator(6, 1);
    Prepare(simulator);
    int calls = 0;
    simulator.SetBondDimensionSummaryCallback([&](auto) { ++calls; });
    const auto dimensions = simulator.getBondDimensions();
    const auto mapping = simulator.getQubitsMap();
    const Matrix density = simulator.getUnnormalizedDensityMatrix();
    Throws<std::runtime_error>([&] { simulator.ApplyOperatorAndNormalize(Gate(Matrix::Zero(4, 4)), 0, 5); },
                               "Zero-trace routed operation was accepted");
    Require(calls == 0 && simulator.getBondDimensions() == dimensions && simulator.getQubitsMap() == mapping,
            "Failed routed operation committed dimensions, mapping or a summary notification");
    Require(simulator.getMaxBondDimension() == MaximumBond(simulator), "Rollback retained tentative maximum bond");
    Close(simulator.getUnnormalizedDensityMatrix(), density, "Failed routed operation changed the state");
    simulator.Hermitize();
    Require(simulator.getMaxBondDimension() == MaximumBond(simulator), "Hermitization left a stale maximum bond");
}

static void FastAndConservativeArithmeticRegressionMPO()
{
    using namespace QC::TensorNetworkRegression;
    using Simulator = QC::TensorNetworks::MPOSimulator;
    Simulator prepared(6, 1);
    // Six sites can have at most 64 Schmidt coefficients. This cap selects
    // conservative arithmetic without changing the mathematical state.
    prepared.setLimitBondDimension(1 << 20);
    Prepare(prepared);
    const Matrix initial = prepared.getUnnormalizedDensityMatrix();
    const auto dimensions = prepared.getBondDimensions();
    Require(dimensions[1] * dimensions[2] >= 16 && dimensions[1] * dimensions[3] >= 16,
            "Channel fixture is too small to exercise aggregation");
    const std::vector<std::string> paulis = {"IIIIII", "YIIIZI", "XXYYYY", "IIIZII"};
    const auto embed = [](const Matrix &op, int target, int control) {
        Matrix full = Matrix::Zero(64, 64);
        for (int input = 0; input < 64; ++input)
        {
            const int column = ((input >> target) & 1) | (control < 0 ? 0 : (((input >> control) & 1) << 1));
            for (int row = 0; row < op.rows(); ++row)
            {
                int output = (input & ~(1 << target)) | ((row & 1) << target);
                if (control >= 0)
                    output = (output & ~(1 << control)) | (((row >> 1) & 1) << control);
                full(output, input) = op(row, column);
            }
        }
        return full;
    };
    const auto compare = [&](const std::vector<Matrix> &operators, int target, int control, bool channel) {
        auto fast = prepared.Clone();
        auto conservative = prepared.Clone();
        fast->dontLimitBondDimension();
        Matrix expected = Matrix::Zero(64, 64);
        for (const auto &op : operators)
        {
            const Matrix full = embed(op, target, control);
            expected.noalias() += full * initial * full.adjoint();
        }
        for (auto *simulator : {fast.get(), conservative.get()})
        {
            if (channel)
                simulator->ApplyKrausOperators(operators, target, control < 0 ? 0 : control);
            else
                simulator->ApplyOperator(Gate(operators.front()), target, control < 0 ? 0 : control);
            Close(simulator->getUnnormalizedDensityMatrix(), expected, "MPO arithmetic differs from dense evolution");
            Close(simulator->Trace(), expected.trace(), "MPO arithmetic changed raw trace");
            const auto raw = simulator->ExpectationValues(paulis, false);
            const auto normalized = simulator->ExpectationValues(paulis);
            for (size_t i = 0; i < paulis.size(); ++i)
            {
                const auto value = DensePauliExpectation(expected, paulis[i]);
                Close(raw[i], value, "MPO arithmetic changed a raw observable");
                Close(normalized[i], value / expected.trace(), "MPO arithmetic changed a normalized observable");
            }
        }
        Close(fast->getUnnormalizedDensityMatrix(), conservative->getUnnormalizedDensityMatrix(),
              "Fast and conservative MPO paths disagree");
    };
    compare({Unitary(2, 91)}, 2, -1, false);
    compare({.37 * Pauli('Z')}, 2, -1, false);
    compare({Unitary(4, 101)}, 3, 2, false);
    compare({Unitary(4, 101)}, 2, 3, false);
    // Four-operator depolarizing and dense two-operator channels aggregate;
    // the sparse two-operator amplitude-damping channel retains its fallback.
    const double probability = .24;
    compare({std::sqrt(1. - probability) * Pauli('I'), std::sqrt(probability / 3.) * Pauli('X'),
             std::sqrt(probability / 3.) * Pauli('Y'), std::sqrt(probability / 3.) * Pauli('Z')},
            2, -1, true);
    compare({Unitary(2, 91) / std::sqrt(2.), Unitary(2, 92) / std::sqrt(2.)}, 2, -1, true);
    Matrix k0 = Matrix::Zero(2, 2), k1 = k0;
    k0(0, 0) = 1.;
    k0(1, 1) = std::sqrt(1. - probability);
    k1(0, 1) = std::sqrt(probability);
    compare({k0, k1}, 2, -1, true);
    const std::vector<Matrix> twoQubit = {Unitary(4, 101) / std::sqrt(3.), Unitary(4, 102) / std::sqrt(3.),
                                          Unitary(4, 103) / std::sqrt(3.)};
    compare(twoQubit, 3, 2, true);
    compare(twoQubit, 2, 3, true);
}

static bool ObservableAndSummaryRegressionTestMPO()
{
    using namespace QC::TensorNetworkRegression;
    using Simulator = QC::TensorNetworks::MPOSimulator;
    std::cout << "\nMPO batch observables, cache budget, bond summaries and arithmetic paths" << std::endl;
    try
    {
        CheckObservableBatch<Simulator>(
            [](Simulator &simulator, const std::string &pauli) { return simulator.ExpectationValue(pauli); });
        CheckBondSummary<Simulator>();
        CheckSamplingBatch<Simulator>();
        BatchScalingAndCacheRegressionMPO();
        BondSummaryRollbackRegressionMPO();
        FastAndConservativeArithmeticRegressionMPO();
        std::cout << "Success" << std::endl;
        return true;
    }
    catch (const std::exception &error)
    {
        std::cout << "MPO observable/summary regression: " << error.what() << std::endl;
        return false;
    }
}

bool MPOSimulatorTests()
{
    std::cout << "\nMPO Simulator Tests" << std::endl;

    struct RestoreGenerator
    {
        std::mt19937 saved = gen;

        ~RestoreGenerator()
        {
            gen = saved;
        }
    } restoreGenerator;

    const char *configuredSeed = std::getenv("QCSIM_MPO_TEST_SEED");
    uint64_t seed = 0x4D504F26ULL;
    if (configuredSeed && !ParseMPOTestSeed(configuredSeed, seed))
    {
        std::cerr << "Invalid QCSIM_MPO_TEST_SEED: expected an unsigned 64-bit integer (decimal, octal or hexadecimal)"
                  << std::endl;
        return false;
    }
    const uint32_t circuitSeed = static_cast<uint32_t>(seed);
    gen.seed(circuitSeed);
    mpoNextSamplingSeed = seed;
    std::cout << "Circuit seed (32 bits): " << circuitSeed << "; starting sampling seed (64 bits): " << seed
              << " (override with QCSIM_MPO_TEST_SEED)" << std::endl;
    return QC::ThreeQubitTensorRegression::Run(true) && QC::ProductSwapRegression::Run(true) && MPOTestSeedParsing() &&
           ObservableAndSummaryRegressionTestMPO() && QC::MPORegression::Run() &&
           ValidationAndStateCompatibilityTestMPO() && InitialQubitsMapTestMPO() &&
           MixtureValidationAndScalingTestMPO() && WideBasisInitializationTestMPO() &&
           KrausBondLimitAndLocalityTestMPO() && CollapseNormalizationAndAtomicFailureTestMPO() &&
           OneAndTwoQubitGatesTestMPO() && NonAdjacentGatesTestMPO() && NumericalRankStabilityTestMPO() &&
           MeetingPositionCallbackTestMPO() && SwapRelabelTestMPO() && OptimalMeetingPositionTestMPO() &&
           BondDimensionCallbackTestMPO() && TraceAndProbabilitiesTestMPO() && MixtureOfBasisStatesTestMPO() &&
           MixtureEvolutionTestMPO() && KrausOperatorsTestMPO() && TwoQubitKrausOperatorsTestMPO() &&
           ApplyOperatorAndNormalizeTestMPO() && CompressionLosslessTestMPO() && CompressionTruncationTestMPO() &&
           TruncationModeTestMPO() && CloneTestMPO() && StateSaveRestoreTestMPO() && MeasurementsTestMPO() &&
           TrimTestMPO() && UnitaryCircuitVsDensityMatrixMPO() && SingleQubitKrausVsDensityMatrixMPO() &&
           NoiseChannelsVsDensityMatrixMPO() && TwoQubitKrausVsDensityMatrixMPO() &&
           MixtureEvolutionVsDensityMatrixMPO() && PauliExpectationVsDensityMatrixMPO() && InvariantsTestMPO() &&
           DecoratorVsImplTestMPO() && MeasurementVsDensityMatrixAndThrowsTestMPO() && SamplingNoCollapseTestMPO() &&
           ReCanonicalizeDoesNotTruncateTestMPO() && KrausCompletenessCheckTestMPO() && UnnormalizedOperatorTestMPO() &&
           UnsortedLambdaPseudoinverseTestMPO() && TraceRestoreAndHermitizeTestMPO() && DiagnosticsTestMPO() &&
           CanonicalFormTestMPO() && MultithreadingSettingTestMPO() && LongMixedChainScaleTestMPO();
}
