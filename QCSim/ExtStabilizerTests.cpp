#include "CompiledKrausTests.h"
#include "ExtendedStabilizer.h"
#include "NonCliffordTestGates.h"
#include "QubitRegister.h"
#include "Tests.h"

#include <algorithm>
#include <array>
#include <cstring>
#include <limits>
#include <unsupported/Eigen/KroneckerProduct>
#include <utility>

void ApplyTwoQubitsGate(QC::ExtendedStabilizer &simulator, int code, int qubit1, int qubit2)
{
    switch (code)
    {
    case 9:
        simulator.ApplyCX(qubit1, qubit2);
        break;
    case 10:
        simulator.ApplyCY(qubit1, qubit2);
        break;
    case 11:
        simulator.ApplyCZ(qubit1, qubit2);
        break;
    case 12:
        simulator.ApplySwap(qubit1, qubit2);
        break;
    case 13:
        simulator.ApplyISwap(qubit1, qubit2);
        break;
    case 14:
        simulator.ApplyISwapDag(qubit1, qubit2);
        break;
    }
}

void ApplyGate(QC::ExtendedStabilizer &simulator, int code, int qubit1, int qubit2, double angle = 0.0, int qubit3 = 0)
{
    const auto angles = DeriveGateAngles(angle);
    switch (code)
    {
    case 0:
        simulator.ApplyH(qubit1);
        break;
    case 1:
        simulator.ApplyS(qubit1);
        break;
    case 2:
        simulator.ApplySdg(qubit1);
        break;
    case 3:
        simulator.ApplyX(qubit1);
        break;
    case 4:
        simulator.ApplyY(qubit1);
        break;
    case 5:
        simulator.ApplyZ(qubit1);
        break;
    case 6:
        simulator.ApplySx(qubit1);
        break;
    case 7:
        simulator.ApplySxDag(qubit1);
        break;
    case 8:
        simulator.ApplyK(qubit1);
        break;
    case 15:
        simulator.ApplyRx(qubit1, angle);
        break;
    case 16:
        simulator.ApplyRy(qubit1, angle);
        break;
    case 17:
        simulator.ApplyRz(qubit1, angle);
        break;
    case CodeU:
        simulator.ApplyU(qubit1, angles.theta, angles.phi, angles.lambda);
        break;
    case CodeCU:
        simulator.ApplyCU(qubit1, qubit2, angles.theta, angles.phi, angles.lambda, angles.gamma);
        break;
    case CodeCRx:
        simulator.ApplyCRx(qubit1, qubit2, angle);
        break;
    case CodeCRy:
        simulator.ApplyCRy(qubit1, qubit2, angle);
        break;
    case CodeCRz:
        simulator.ApplyCRz(qubit1, qubit2, angle);
        break;
    case CodeCP:
        simulator.ApplyCP(qubit1, qubit2, angle);
        break;
    case CodeCS:
        simulator.ApplyCS(qubit1, qubit2);
        break;
    case CodeCSdg:
        simulator.ApplyCSdg(qubit1, qubit2);
        break;
    case CodeCSx:
        simulator.ApplyCSx(qubit1, qubit2);
        break;
    case CodeCSxDag:
        simulator.ApplyCSxDag(qubit1, qubit2);
        break;
    case CodeCH:
        simulator.ApplyCH(qubit1, qubit2);
        break;
    case CodeCCX:
        simulator.ApplyCCX(qubit1, qubit2, qubit3);
        break;
    case CodeCSwap:
        simulator.ApplyCSwap(qubit1, qubit2, qubit3);
        break;
    default:
        ApplyTwoQubitsGate(simulator, code, qubit1, qubit2);
        break;
    }
}

static void ApplyExtStabilizerTestGate(QC::QubitRegister<> &qubitRegister, QC::ExtendedStabilizer &simulator, int code,
                                       size_t qubit1, size_t qubit2 = 0, double angle = 0.0, size_t qubit3 = 0)
{
    ApplyStatevectorGate(qubitRegister, code, qubit1, qubit2, angle, qubit3);
    ApplyGate(simulator, code, static_cast<int>(qubit1), static_cast<int>(qubit2), angle, static_cast<int>(qubit3));
}

static bool SameApproximationPolicy(const QC::ExtendedStabilizerApproximationPolicy &left,
                                    const QC::ExtendedStabilizerApproximationPolicy &right)
{
    return left.mode == right.mode && left.amplitudeTolerance == right.amplitudeTolerance &&
           left.maxComponents == right.maxComponents;
}

static bool SameApproximationStatistics(const QC::ExtendedStabilizerApproximationStatistics &left,
                                        const QC::ExtendedStabilizerApproximationStatistics &right)
{
    return left.cumulativeDiscardedWeight == right.cumulativeDiscardedWeight &&
           left.traceDistanceErrorBound == right.traceDistanceErrorBound &&
           left.discardedComponents == right.discardedComponents && left.pruningEvents == right.pruningEvents;
}

static bool CheckExtStabilizerInvariants(const QC::ExtendedStabilizer &simulator, const std::string &context,
                                         double normalizationTolerance = 1E-10)
{
    const auto &frames = simulator.GetFrames();
    if (frames.size() != 1)
    {
        std::cout << "\n" << context << ": expected exactly one frame" << std::endl;
        return false;
    }

    const auto &frame = frames.front();
    const size_t nrComponents = frame.GetFrameSize();
    const size_t nrWords = frame.signs.GetNrWords();
    if (nrComponents == 0 || frame.signs.size() != nrComponents || frame.signs.GetNrBits() != simulator.GetNrQubits() ||
        !frame.cliffordBasis.IsConsistent())
    {
        std::cout << "\n" << context << ": inconsistent frame dimensions or Clifford basis" << std::endl;
        return false;
    }

    double amplitudeNorm = 0.0;
    for (const auto &amplitude : frame.amplitudes)
    {
        if (!std::isfinite(amplitude.real()) || !std::isfinite(amplitude.imag()) ||
            (amplitude.real() == 0.0 && amplitude.imag() == 0.0))
        {
            std::cout << "\n" << context << ": frame contains a zero or non-finite amplitude" << std::endl;
            return false;
        }
        amplitudeNorm = std::hypot(amplitudeNorm, std::abs(amplitude));
    }
    if (!std::isfinite(amplitudeNorm) || std::abs(amplitudeNorm - 1.0) > normalizationTolerance)
    {
        std::cout << "\n" << context << ": frame norm is " << amplitudeNorm << std::endl;
        return false;
    }

    if (nrWords != 0 && simulator.GetNrQubits() % 64 != 0)
    {
        const size_t usedBits = simulator.GetNrQubits() % 64;
        const uint64_t validMask = (uint64_t(1) << usedBits) - 1;
        for (size_t component = 0; component < nrComponents; ++component)
            if ((frame.signs.LabelWords(component)[nrWords - 1] & ~validMask) != 0)
            {
                std::cout << "\n" << context << ": a packed label has nonzero padding bits" << std::endl;
                return false;
            }
    }

    for (size_t left = 0; left < nrComponents; ++left)
        for (size_t right = left + 1; right < nrComponents; ++right)
            if (nrWords == 0 || std::memcmp(frame.signs.LabelWords(left), frame.signs.LabelWords(right),
                                            nrWords * sizeof(uint64_t)) == 0)
            {
                std::cout << "\n" << context << ": duplicate logical component labels" << std::endl;
                return false;
            }

    frame.EnsureComponentIndex(nrComponents);
    std::vector<uint64_t> zeroMask(nrWords, 0);
    for (size_t component = 0; component < nrComponents; ++component)
        if (frame.FindXorComponent(frame.signs.LabelWords(component), zeroMask.data()) != component)
        {
            std::cout << "\n" << context << ": component index cannot find a live label" << std::endl;
            return false;
        }

    const auto &policy = simulator.GetApproximationPolicy();
    if (policy.mode == QC::ExtendedStabilizerApproximationMode::Approximate && policy.maxComponents != 0 &&
        nrComponents > policy.maxComponents)
    {
        std::cout << "\n" << context << ": approximation cap was exceeded" << std::endl;
        return false;
    }

    const auto &statistics = simulator.GetApproximationStatistics();
    if (!std::isfinite(statistics.cumulativeDiscardedWeight) || statistics.cumulativeDiscardedWeight < 0.0 ||
        !std::isfinite(statistics.traceDistanceErrorBound) || statistics.traceDistanceErrorBound < 0.0 ||
        statistics.traceDistanceErrorBound > 1.0 || statistics.discardedComponents < statistics.pruningEvents ||
        (statistics.pruningEvents == 0 &&
         (statistics.discardedComponents != 0 || statistics.cumulativeDiscardedWeight != 0.0 ||
          statistics.traceDistanceErrorBound != 0.0)))
    {
        std::cout << "\n" << context << ": invalid approximation statistics" << std::endl;
        return false;
    }

    return true;
}

static bool ProjectStatevector(QC::QubitRegister<> &qubitRegister, size_t qubit, bool outcome,
                               const std::string &context)
{
    auto projectedState = qubitRegister.getRegisterStorage();
    double retainedNorm = 0.0;
    for (size_t basisState = 0; basisState < static_cast<size_t>(projectedState.size()); ++basisState)
    {
        if (static_cast<bool>((basisState >> qubit) & 1ULL) != outcome)
            projectedState(static_cast<Eigen::Index>(basisState)) = 0.0;
        else
            retainedNorm = std::hypot(retainedNorm, std::abs(projectedState(static_cast<Eigen::Index>(basisState))));
    }
    if (!(retainedNorm > 0.0) || !std::isfinite(retainedNorm))
    {
        std::cout << "\n" << context << ": simulator selected an impossible measurement outcome" << std::endl;
        return false;
    }
    qubitRegister.setRegisterStorage(projectedState);
    return true;
}

// Comparing every Pauli expectation completely characterizes a small pure state
// up to global phase, and catches relative-phase errors that probabilities miss.
static bool CheckExtStabilizerState(QC::QubitRegister<> &qubitRegister, const QC::ExtendedStabilizer &simulator,
                                    const std::string &context, double tolerance = 1E-8)
{
    static const QC::Gates::PauliXGate<> xGate;
    static const QC::Gates::PauliYGate<> yGate;
    static const QC::Gates::PauliZGate<> zGate;

    if (!CheckExtStabilizerInvariants(simulator, context))
        return false;

    const size_t nrQubits = simulator.GetNrQubits();
    for (size_t q = 0; q < nrQubits; ++q)
    {
        const double expected = qubitRegister.GetQubitProbability(q);
        const double actual = simulator.GetQubitProbability(q);
        if (!std::isfinite(expected) || !std::isfinite(actual) || !approxEqual(expected, actual, tolerance))
        {
            std::cout << "\n"
                      << context << ": probability mismatch for qubit " << q << ", statevector " << expected
                      << ", extended stabilizer " << actual << std::endl;
            return false;
        }
    }

    const size_t nrPauliStrings = 1ULL << (2 * nrQubits);
    for (size_t encoded = 0; encoded < nrPauliStrings; ++encoded)
    {
        std::string pauliString(nrQubits, 'I');
        std::vector<QC::Gates::AppliedGate<>> pauliGates;
        pauliGates.reserve(nrQubits);

        for (size_t q = 0; q < nrQubits; ++q)
        {
            const int pauli = static_cast<int>((encoded >> (2 * q)) & 3ULL);
            switch (pauli)
            {
            case 1:
                pauliString[q] = 'X';
                pauliGates.emplace_back(xGate.getRawOperatorMatrix(), q);
                break;
            case 2:
                pauliString[q] = 'Y';
                pauliGates.emplace_back(yGate.getRawOperatorMatrix(), q);
                break;
            case 3:
                pauliString[q] = 'Z';
                pauliGates.emplace_back(zGate.getRawOperatorMatrix(), q);
                break;
            default:
                break;
            }
        }

        const auto expectedComplex = qubitRegister.ExpectationValue(pauliGates);
        const double expected = expectedComplex.real();
        const double actual = simulator.ExpectationValue(pauliString);
        if (!std::isfinite(expectedComplex.real()) || !std::isfinite(expectedComplex.imag()) ||
            !std::isfinite(actual) || std::abs(expectedComplex.imag()) > tolerance ||
            !approxEqual(expected, actual, tolerance))
        {
            std::cout << "\n"
                      << context << ": expectation mismatch for Pauli string " << pauliString << ", statevector "
                      << expectedComplex << ", extended stabilizer " << actual << std::endl;
            return false;
        }
    }

    return true;
}

static std::complex<double> StatevectorPauliExpectation(QC::QubitRegister<> &qubitRegister,
                                                        const std::string &pauliString)
{
    static const QC::Gates::PauliXGate<> xGate;
    static const QC::Gates::PauliYGate<> yGate;
    static const QC::Gates::PauliZGate<> zGate;

    std::vector<QC::Gates::AppliedGate<>> pauliGates;
    pauliGates.reserve(pauliString.size());
    for (size_t q = 0; q < pauliString.size(); ++q)
        switch (pauliString[q])
        {
        case 'X':
            pauliGates.emplace_back(xGate.getRawOperatorMatrix(), q);
            break;
        case 'Y':
            pauliGates.emplace_back(yGate.getRawOperatorMatrix(), q);
            break;
        case 'Z':
            pauliGates.emplace_back(zGate.getRawOperatorMatrix(), q);
            break;
        default:
            break;
        }

    return qubitRegister.ExpectationValue(pauliGates);
}

static std::string DecodePauliString(size_t nrQubits, size_t encoded)
{
    static constexpr char paulis[] = {'I', 'X', 'Y', 'Z'};
    std::string result(nrQubits, 'I');
    for (size_t qubit = 0; qubit < nrQubits; ++qubit)
        result[qubit] = paulis[(encoded >> (2 * qubit)) & 3ULL];
    return result;
}

// For pure states, D(rho,sigma)^2 = sum_P(<P>rho-<P>sigma)^2 / 2^(n+1).
// This obtains the actual trace distance without needing simulator internals and
// checks both it and the induced Pauli-expectation error against the public bound.
static bool CheckApproximationBound(QC::QubitRegister<> &qubitRegister, const QC::ExtendedStabilizer &simulator,
                                    const std::string &context)
{
    if (!CheckExtStabilizerInvariants(simulator, context))
        return false;

    const size_t nrQubits = simulator.GetNrQubits();
    const size_t nrPaulis = 1ULL << (2 * nrQubits);
    double squaredDifferenceSum = 0.0;
    double maximumDifference = 0.0;
    for (size_t encoded = 0; encoded < nrPaulis; ++encoded)
    {
        const std::string pauli = DecodePauliString(nrQubits, encoded);
        const auto expected = StatevectorPauliExpectation(qubitRegister, pauli);
        const double actual = simulator.ExpectationValue(pauli);
        const double difference = std::abs(expected.real() - actual);
        if (!std::isfinite(expected.real()) || !std::isfinite(expected.imag()) || !std::isfinite(actual) ||
            std::abs(expected.imag()) > 1E-9)
        {
            std::cout << "\n" << context << ": non-finite or complex Pauli expectation" << std::endl;
            return false;
        }
        squaredDifferenceSum += difference * difference;
        maximumDifference = std::max(maximumDifference, difference);
    }

    const double traceDistance =
        std::sqrt(std::max(0.0, std::ldexp(squaredDifferenceSum, -static_cast<int>(nrQubits + 1))));
    const double errorBound = simulator.GetApproximationErrorBound();
    if (traceDistance > errorBound + 2E-9 || maximumDifference > 2.0 * errorBound + 2E-9)
    {
        std::cout << "\n"
                  << context << ": approximation bound violated; actual D=" << traceDistance << ", bound=" << errorBound
                  << ", max Pauli error=" << maximumDifference << std::endl;
        return false;
    }
    return true;
}

// Larger states cannot be checked by enumerating all 4^n Pauli strings. This
// deterministic sample includes every single-qubit Pauli, nearest-neighbour
// correlations, overlapping three-body strings, full-register strings, and a
// reproducible collection of Pauli strings of mixed weight.
static bool CheckExtStabilizerSampledState(QC::QubitRegister<> &qubitRegister, const QC::ExtendedStabilizer &simulator,
                                           const std::string &context, unsigned int sampleSeed, size_t nrRandomStrings,
                                           double tolerance = 1E-7)
{
    if (!CheckExtStabilizerInvariants(simulator, context))
        return false;

    const size_t nrQubits = simulator.GetNrQubits();
    for (size_t q = 0; q < nrQubits; ++q)
    {
        const double expected = qubitRegister.GetQubitProbability(q);
        const double actual = simulator.GetQubitProbability(q);
        if (!std::isfinite(expected) || !std::isfinite(actual) || !approxEqual(expected, actual, tolerance))
        {
            std::cout << "\n"
                      << context << ": probability mismatch for qubit " << q << ", statevector " << expected
                      << ", extended stabilizer " << actual << std::endl;
            return false;
        }
    }

    std::vector<std::string> pauliStrings;
    pauliStrings.reserve(7 * nrQubits + 3 + nrRandomStrings);
    static constexpr char axes[] = {'X', 'Y', 'Z'};

    for (size_t q = 0; q < nrQubits; ++q)
        for (const char axis : axes)
        {
            std::string pauli(nrQubits, 'I');
            pauli[q] = axis;
            pauliStrings.push_back(std::move(pauli));
        }

    for (size_t q = 0; q < nrQubits; ++q)
        for (const char axis : axes)
        {
            std::string pauli(nrQubits, 'I');
            pauli[q] = axis;
            pauli[(q + 1) % nrQubits] = axis;
            pauliStrings.push_back(std::move(pauli));
        }

    for (size_t q = 0; q < nrQubits; ++q)
    {
        std::string pauli(nrQubits, 'I');
        pauli[q] = 'X';
        pauli[(q + 1) % nrQubits] = 'Y';
        pauli[(q + 2) % nrQubits] = 'Z';
        pauliStrings.push_back(std::move(pauli));
    }

    for (size_t offset = 0; offset < 3; ++offset)
    {
        std::string pauli(nrQubits, 'I');
        for (size_t q = 0; q < nrQubits; ++q)
            pauli[q] = axes[(q + offset) % 3];
        pauliStrings.push_back(std::move(pauli));
    }

    std::mt19937 pauliGenerator(sampleSeed);
    std::uniform_int_distribution<int> pauliDistribution(0, 3);
    for (size_t sample = 0; sample < nrRandomStrings; ++sample)
    {
        std::string pauli(nrQubits, 'I');
        bool nonIdentity = false;
        for (size_t q = 0; q < nrQubits; ++q)
        {
            const int value = pauliDistribution(pauliGenerator);
            if (value != 0)
            {
                pauli[q] = axes[value - 1];
                nonIdentity = true;
            }
        }
        if (!nonIdentity)
            pauli[sample % nrQubits] = axes[sample % 3];
        pauliStrings.push_back(std::move(pauli));
    }

    for (const auto &pauliString : pauliStrings)
    {
        const auto expected = StatevectorPauliExpectation(qubitRegister, pauliString);
        const double actual = simulator.ExpectationValue(pauliString);
        if (!std::isfinite(expected.real()) || !std::isfinite(expected.imag()) || !std::isfinite(actual) ||
            std::abs(expected.imag()) > tolerance || !approxEqual(expected.real(), actual, tolerance))
        {
            std::cout << "\n"
                      << context << ": expectation mismatch for Pauli string " << pauliString << ", statevector "
                      << expected << ", extended stabilizer " << actual << std::endl;
            return false;
        }
    }

    return true;
}

static bool TestExtStabilizerLargerMixedCircuits()
{
    std::cout << "\nExtended Stabilizer larger mixed-circuit tests" << std::endl;

    struct CircuitConfiguration
    {
        size_t nrQubits;
        size_t nrGates;
        unsigned int seed;
    };

    const std::vector<CircuitConfiguration> configurations = {
        {5, 48, 0x51A7C001U}, {6, 56, 0x61A7C002U}, {7, 64, 0x71A7C003U}, {8, 72, 0x81A7C004U}};

    for (const auto &configuration : configurations)
    {
        std::mt19937 circuitGenerator(configuration.seed);
        std::uniform_int_distribution<int> qubitDistribution(0, static_cast<int>(configuration.nrQubits) - 1);
        std::uniform_int_distribution<int> singleCliffordDistribution(0, 8);
        std::uniform_int_distribution<int> twoQubitCliffordDistribution(9, 14);
        std::uniform_int_distribution<int> secondQubitOffsetDistribution(1,
                                                                         static_cast<int>(configuration.nrQubits) - 1);
        std::uniform_real_distribution<double> angleDistribution(-2.4, 2.4);

        QC::QubitRegister<> qubitRegister(configuration.nrQubits);
        QC::ExtendedStabilizer simulator(configuration.nrQubits);
        size_t nrNonClifford = 0;

        for (size_t gateIndex = 0; gateIndex < configuration.nrGates; ++gateIndex)
        {
            const size_t qubit1 = static_cast<size_t>(qubitDistribution(circuitGenerator));
            const size_t qubit2 = (qubit1 + static_cast<size_t>(secondQubitOffsetDistribution(circuitGenerator))) %
                                  configuration.nrQubits;

            int code;
            double angle = 0.0;
            if (gateIndex % 4 == 3)
            {
                // Every supported non-Clifford gate, with a reproducibly
                // generated angle.
                code = RandomNonCliffordCode(circuitGenerator, configuration.nrQubits);
                angle = angleDistribution(circuitGenerator);
                ++nrNonClifford;
            }
            else if (gateIndex % 3 == 1)
                code = twoQubitCliffordDistribution(circuitGenerator);
            else
                code = singleCliffordDistribution(circuitGenerator);

            ApplyExtStabilizerTestGate(qubitRegister, simulator, code, qubit1, qubit2, angle,
                                       ThirdQubit(configuration.nrQubits, qubit1, qubit2));

            if (gateIndex + 1 == configuration.nrGates / 2)
            {
                const std::string context =
                    "Large mixed circuit midpoint on " + std::to_string(configuration.nrQubits) + " qubits";
                if (!CheckExtStabilizerSampledState(qubitRegister, simulator, context, configuration.seed ^ 0x13579BDFU,
                                                    12))
                    return false;
            }
        }

        const std::string context = "Large mixed circuit final state on " + std::to_string(configuration.nrQubits) +
                                    " qubits after " + std::to_string(configuration.nrGates) + " gates and " +
                                    std::to_string(nrNonClifford) + " non-Clifford gates";
        if (!CheckExtStabilizerSampledState(qubitRegister, simulator, context, configuration.seed ^ 0x2468ACE0U, 24))
            return false;

        std::cout << '.';
    }

    std::cout << "\nSuccess" << std::endl;
    return true;
}

static bool TestExtStabilizerClone()
{
    std::cout << "\nExtended Stabilizer clone tests" << std::endl;

    QC::QubitRegister<> qubitRegister(3);
    QC::ExtendedStabilizer simulator(3);

    // Prepare an entangled, coherent state A and retain it as the saved snapshot.
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 0, 0);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 9, 1, 0);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 17, 0, 0, 0.37);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 16, 2, 0, -0.41);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 9, 2, 1);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 15, 1, 0, 0.23);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, CodeCCX, 2, 0, 0.0, 1);
    simulator.SaveState();
    auto savedStatevector = qubitRegister.Clone();

    // Evolve to state B, which must be the clone's current state.
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 17, 2, 0, -0.18);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 11, 0, 2);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 16, 0, 0, 0.31);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, CodeCP, 1, 2, 0.43);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 1, 1);
    auto clone = simulator.Clone();

    if (!CheckExtStabilizerState(qubitRegister, simulator, "Clone test original state B") ||
        !CheckExtStabilizerState(qubitRegister, *clone, "Clone test copied current state B"))
        return false;

    // Restoring the clone must use its independent copy of snapshot A and must
    // not change the original, which remains in state B.
    clone->RestoreState();
    if (!CheckExtStabilizerState(*savedStatevector, *clone, "Clone test copied saved state A") ||
        !CheckExtStabilizerState(qubitRegister, simulator, "Clone restore changed the original"))
        return false;

    // Mutate only the clone to state C, then restore only the original to A.
    auto cloneBranchStatevector = savedStatevector->Clone();
    ApplyExtStabilizerTestGate(*cloneBranchStatevector, *clone, 3, 2);
    ApplyExtStabilizerTestGate(*cloneBranchStatevector, *clone, 17, 1, 0, -0.27);
    ApplyExtStabilizerTestGate(*cloneBranchStatevector, *clone, 15, 0, 0, 0.19);
    ApplyExtStabilizerTestGate(*cloneBranchStatevector, *clone, CodeCSwap, 0, 1, 0.0, 2);
    ApplyExtStabilizerTestGate(*cloneBranchStatevector, *clone, CodeCU, 2, 1, 0.33);
    if (!CheckExtStabilizerState(*cloneBranchStatevector, *clone, "Clone test independently mutated state C") ||
        !CheckExtStabilizerState(qubitRegister, simulator, "Clone mutation changed the original"))
        return false;

    simulator.RestoreState();
    if (!CheckExtStabilizerState(*savedStatevector, simulator, "Clone test original saved state A") ||
        !CheckExtStabilizerState(*cloneBranchStatevector, *clone, "Original restore changed the clone"))
        return false;

    // A simulator clone also duplicates the random stream, so identical future
    // measurement sequences produce identical outcomes.
    QC::ExtendedStabilizer stochasticSimulator(32);
    stochasticSimulator.SetRandomSeed(0xC10AE55U);
    for (size_t qubit = 0; qubit < 32; ++qubit)
        stochasticSimulator.ApplyH(qubit);
    auto stochasticClone = stochasticSimulator.Clone();
    for (size_t qubit = 0; qubit < 32; ++qubit)
        if (stochasticSimulator.Measure(qubit) != stochasticClone->Measure(qubit))
        {
            std::cout << "\nClone did not preserve the measurement random stream" << std::endl;
            return false;
        }

    std::cout << "Success" << std::endl;
    return true;
}

static bool TestExtStabilizerCanonicalRotations()
{
    std::cout << "\nExtended Stabilizer Clifford-equivalent rotation tests" << std::endl;

    const double pi = std::acos(-1.0);
    const std::vector<long long> turns{-8, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 8};
    for (int axis = 0; axis < 3; ++axis)
        for (const long long quarterTurns : turns)
        {
            QC::QubitRegister<> qubitRegister(3);
            QC::ExtendedStabilizer simulator(3);
            ApplyExtStabilizerTestGate(qubitRegister, simulator, 0, 0);
            ApplyExtStabilizerTestGate(qubitRegister, simulator, 9, 1, 0);
            ApplyExtStabilizerTestGate(qubitRegister, simulator, 15, 2, 0, 0.37);
            ApplyExtStabilizerTestGate(qubitRegister, simulator, 17, 0, 0, -0.29);

            const size_t componentsBefore = simulator.GetFrames().front().GetFrameSize();
            const int gateCode = 15 + axis;
            const size_t qubit = static_cast<size_t>(axis);
            const double angle = static_cast<double>(quarterTurns) * pi / 2.0;
            ApplyExtStabilizerTestGate(qubitRegister, simulator, gateCode, qubit, 0, angle);

            const auto &frame = simulator.GetFrames().front();
            if (frame.GetFrameSize() != componentsBefore || !frame.cliffordBasis.IsConsistent() ||
                !CheckExtStabilizerState(qubitRegister, simulator, "Clifford-equivalent rotation"))
            {
                std::cout << "\nCanonical rotation failed for axis " << axis << " and " << quarterTurns
                          << " quarter turns" << std::endl;
                return false;
            }
        }

    // The moving basis uses C_P = exp(i*pi/4) R_P(pi/2), so the exact
    // canonical-rotation global phase is retained in the sole coefficient.
    for (const long long quarterTurns : turns)
    {
        QC::ExtendedStabilizer simulator(1);
        simulator.ApplyRx(0, static_cast<double>(quarterTurns) * pi / 2.0);
        const auto expected = std::polar(1.0, -static_cast<double>(quarterTurns) * pi / 4.0);
        const auto &frame = simulator.GetFrames().front();
        if (frame.GetFrameSize() != 1 || std::abs(frame.amplitudes.front() - expected) > 1E-12)
        {
            std::cout << "\nCanonical rotation global phase was not retained for " << quarterTurns << " quarter turns"
                      << std::endl;
            return false;
        }
    }

    // An angle merely close to pi/2 remains a genuine non-Clifford rotation.
    QC::ExtendedStabilizer nearbyRotation(1);
    nearbyRotation.ApplyRx(0, pi / 2.0 + 1E-10);
    if (nearbyRotation.GetFrames().front().GetFrameSize() != 2)
    {
        std::cout << "\nA non-canonical nearby angle was incorrectly snapped" << std::endl;
        return false;
    }

    // The immediately adjacent representable angles on either side of pi/2 are
    // noncanonical on every axis; this catches epsilon-based accidental snapping.
    for (int axis = 0; axis < 3; ++axis)
        for (const double direction :
             {-std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()})
        {
            const double angle = std::nextafter(pi / 2.0, direction);
            QC::QubitRegister<> qubitRegister(1);
            QC::ExtendedStabilizer simulator(1);
            if (axis == 2)
                ApplyExtStabilizerTestGate(qubitRegister, simulator, 0, 0);
            ApplyExtStabilizerTestGate(qubitRegister, simulator, 15 + axis, 0, 0, angle);
            if (simulator.GetFrames().front().GetFrameSize() != 2)
            {
                std::cout << "\nAdjacent angle was snapped on axis " << axis << " toward " << direction << std::endl;
                return false;
            }
            if (!CheckExtStabilizerState(qubitRegister, simulator, "Adjacent noncanonical rotation"))
                return false;
        }

    // Clifford-equivalent rotations bypass component pruning even when a cap is
    // active; they update only the moving Clifford basis and global coefficient.
    {
        QC::ExtendedStabilizer simulator(2, QC::ExtendedStabilizerApproximationPolicy::Approximate(0.0, 1));
        simulator.ApplyRx(0, pi / 2.0);
        simulator.ApplyRy(1, -pi);
        simulator.ApplyRz(0, 3.0 * pi / 2.0);
        if (simulator.GetFrames().front().GetFrameSize() != 1 ||
            simulator.GetApproximationStatistics().pruningEvents != 0 ||
            simulator.GetApproximationStatistics().discardedComponents != 0 ||
            !CheckExtStabilizerInvariants(simulator, "Canonical rotations under component cap"))
        {
            std::cout << "\nCanonical rotation unexpectedly triggered pruning" << std::endl;
            return false;
        }
    }

    std::cout << "Success" << std::endl;
    return true;
}

static bool TestExtStabilizerApproximationPolicy()
{
    std::cout << "\nExtended Stabilizer approximation-policy tests" << std::endl;

    auto frameNorm = [](const QC::ExtendedFrame &frame) {
        double norm = 0.0;
        for (const auto &amplitude : frame.amplitudes)
            norm += std::norm(amplitude);
        return norm;
    };

    // Exact is the default and must not silently remove a nonzero coefficient,
    // including one whose squared magnitude underflows to zero.
    {
        QC::ExtendedStabilizer simulator(1);
        simulator.ApplyRx(0, 1E-200);
        const auto &policy = simulator.GetApproximationPolicy();
        const auto &statistics = simulator.GetApproximationStatistics();
        if (policy.mode != QC::ExtendedStabilizerApproximationMode::Exact || policy.amplitudeTolerance != 0.0 ||
            policy.maxComponents != 0 || simulator.GetFrames().front().GetFrameSize() != 2 ||
            (simulator.GetFrames().front().amplitudes[1].real() == 0.0 &&
             simulator.GetFrames().front().amplitudes[1].imag() == 0.0) ||
            statistics.discardedComponents != 0 || statistics.cumulativeDiscardedWeight != 0.0 ||
            statistics.traceDistanceErrorBound != 0.0 ||
            !CheckExtStabilizerInvariants(simulator, "Exact squared-underflow amplitude policy test"))
        {
            std::cout << "\nExact mode silently approximated a tiny rotation" << std::endl;
            return false;
        }
    }

    // Tolerance is expressed in normalized amplitude units. Pruning records the
    // discarded squared norm, exposes its trace-distance contribution, and
    // leaves the retained state normalized.
    {
        const double angle = 1E-10;
        QC::ExtendedStabilizer simulator(1, QC::ExtendedStabilizerApproximationPolicy::Approximate(1E-3));
        simulator.ApplyRy(0, angle);
        const auto &frame = simulator.GetFrames().front();
        const auto &statistics = simulator.GetApproximationStatistics();
        const double expectedDiscardedWeight = std::pow(std::sin(angle / 2.0), 2);
        if (frame.GetFrameSize() != 1 || !approxEqual(frameNorm(frame), 1.0, 1E-12) ||
            !approxEqual(simulator.GetQubitProbability(0), 0.0, 1E-12) || statistics.discardedComponents != 1 ||
            statistics.pruningEvents != 1 ||
            !approxEqual(statistics.cumulativeDiscardedWeight, expectedDiscardedWeight, 1E-30) ||
            !approxEqual(statistics.traceDistanceErrorBound, std::sqrt(expectedDiscardedWeight), 1E-18) ||
            statistics.cumulativeDiscardedWeight <= 0.0 || statistics.traceDistanceErrorBound <= 0.0)
        {
            std::cout << "\nTolerance pruning or error accounting failed" << std::endl;
            return false;
        }
    }

    // The trace-distance statistic remains useful even when the discarded
    // squared weight itself is too small for a double.
    {
        const double angle = 1E-200;
        QC::ExtendedStabilizer simulator(1, QC::ExtendedStabilizerApproximationPolicy::Approximate(1E-199));
        simulator.ApplyRx(0, angle);
        const double expectedBound = std::abs(std::sin(angle / 2.0));
        if (simulator.GetFrames().front().GetFrameSize() != 1 || !(simulator.GetApproximationErrorBound() > 0.0) ||
            !approxEqual(simulator.GetApproximationErrorBound(), expectedBound, 1E-210))
        {
            std::cout << "\nTiny approximation error bound was lost" << std::endl;
            return false;
        }
    }

    // A hard cap keeps the largest components deterministically and remains
    // normalized. Projector-probability errors must fit the exposed bound.
    {
        QC::QubitRegister<> qubitRegister(2);
        QC::ExtendedStabilizer simulator(2, QC::ExtendedStabilizerApproximationPolicy::Approximate(0.0, 2));
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 15, 0, 0, 0.7);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 16, 1, 0, 0.9);
        const auto &frame = simulator.GetFrames().front();
        const auto &statistics = simulator.GetApproximationStatistics();
        if (frame.GetFrameSize() != 2 || !approxEqual(frameNorm(frame), 1.0, 1E-12) ||
            statistics.discardedComponents != 2 || statistics.pruningEvents != 1 ||
            statistics.traceDistanceErrorBound <= 0.0 ||
            std::abs(simulator.GetQubitProbability(0) - qubitRegister.GetQubitProbability(0)) >
                statistics.traceDistanceErrorBound + 1E-12 ||
            std::abs(simulator.GetQubitProbability(1) - qubitRegister.GetQubitProbability(1)) >
                statistics.traceDistanceErrorBound + 1E-12)
        {
            std::cout << "\nMaximum-component approximation failed" << std::endl;
            return false;
        }
    }

    // Even an intentionally extreme tolerance retains and normalizes the largest
    // component instead of deleting the state.
    {
        QC::ExtendedStabilizer simulator(1, QC::ExtendedStabilizerApproximationPolicy::Approximate(2.0));
        simulator.ApplyRx(0, 0.7);
        if (simulator.GetFrames().front().GetFrameSize() != 1 ||
            !approxEqual(frameNorm(simulator.GetFrames().front()), 1.0, 1E-12) ||
            simulator.GetApproximationStatistics().discardedComponents != 1)
        {
            std::cout << "\nApproximation removed the final component" << std::endl;
            return false;
        }
    }

    // A cap must retain the largest component, not merely the requested number.
    {
        QC::ExtendedStabilizer simulator(1, QC::ExtendedStabilizerApproximationPolicy::Approximate(0.0, 1));
        simulator.ApplyRy(0, 2.0);
        if (simulator.GetFrames().front().GetFrameSize() != 1 ||
            !approxEqual(simulator.GetQubitProbability(0), 1.0, 1E-12))
        {
            std::cout << "\nComponent cap did not retain the largest amplitude" << std::endl;
            return false;
        }
    }

    // Equal component magnitudes use the stable original-index tie break. With
    // this construction the cap keeps |00> and |01>, not |10>.
    {
        const double angle = 0.6;
        QC::ExtendedStabilizer simulator(2);
        simulator.ApplyRy(0, angle);
        simulator.ApplyRy(1, angle);
        simulator.SetApproximationPolicy(QC::ExtendedStabilizerApproximationPolicy::Approximate(0.0, 2));
        if (simulator.GetFrames().front().GetFrameSize() != 2 ||
            !approxEqual(simulator.GetQubitProbability(0), std::pow(std::sin(angle / 2.0), 2), 1E-12) ||
            !approxEqual(simulator.GetQubitProbability(1), 0.0, 1E-12))
        {
            std::cout << "\nEqual-weight component tie breaking changed" << std::endl;
            return false;
        }
    }

    // Values immediately below and above a live normalized amplitude bracket the
    // tolerance decision without relying on platform-specific equality rounding.
    {
        const double angle = 0.2;
        QC::ExtendedStabilizer exactSimulator(1);
        exactSimulator.ApplyRy(0, angle);
        const double smallerAmplitude = std::abs(exactSimulator.GetFrames().front().amplitudes[1]);
        auto below = exactSimulator.Clone();
        auto above = exactSimulator.Clone();
        below->SetApproximationPolicy(QC::ExtendedStabilizerApproximationPolicy::Approximate(0.9 * smallerAmplitude));
        above->SetApproximationPolicy(QC::ExtendedStabilizerApproximationPolicy::Approximate(1.1 * smallerAmplitude));
        if (below->GetFrames().front().GetFrameSize() != 2 || above->GetFrames().front().GetFrameSize() != 1)
        {
            std::cout << "\nNormalized-amplitude tolerance boundary failed" << std::endl;
            return false;
        }
    }

    // Policy changes prune the current state. Statistics belong to the saved
    // state, clones copy them, and Reset clears them while retaining the policy.
    {
        QC::ExtendedStabilizer simulator(3);
        simulator.ApplyRx(0, 0.61);
        simulator.ApplyRy(1, 0.73);
        simulator.SetApproximationPolicy(QC::ExtendedStabilizerApproximationPolicy::Approximate(0.0, 2));
        if (simulator.GetFrames().front().GetFrameSize() != 2)
            return false;
        simulator.SaveState();
        const auto savedPolicy = simulator.GetApproximationPolicy();
        const auto savedStatistics = simulator.GetApproximationStatistics();
        const auto savedAmplitudes = simulator.GetFrames().front().amplitudes;
        const auto savedSigns = simulator.GetFrames().front().signs;
        auto clone = simulator.Clone();
        if (!SameApproximationPolicy(clone->GetApproximationPolicy(), savedPolicy) ||
            !SameApproximationStatistics(clone->GetApproximationStatistics(), savedStatistics) ||
            clone->GetFrames().front().amplitudes != savedAmplitudes || clone->GetFrames().front().signs != savedSigns)
        {
            std::cout << "\nClone did not copy the complete approximation state" << std::endl;
            return false;
        }
        simulator.ApplyRx(2, 0.47);
        if (simulator.GetApproximationStatistics().pruningEvents <= savedStatistics.pruningEvents)
        {
            std::cout << "\nApproximation statistics did not accumulate" << std::endl;
            return false;
        }
        simulator.RestoreState();
        if (!SameApproximationPolicy(simulator.GetApproximationPolicy(), savedPolicy) ||
            !SameApproximationStatistics(simulator.GetApproximationStatistics(), savedStatistics) ||
            simulator.GetFrames().front().amplitudes != savedAmplitudes ||
            simulator.GetFrames().front().signs != savedSigns ||
            !SameApproximationStatistics(clone->GetApproximationStatistics(), savedStatistics))
        {
            std::cout << "\nSave, restore, or clone lost approximation statistics" << std::endl;
            return false;
        }
        simulator.Reset(2);
        const QC::ExtendedStabilizerApproximationStatistics zeroStatistics;
        if (simulator.GetApproximationPolicy().mode != QC::ExtendedStabilizerApproximationMode::Approximate ||
            simulator.GetApproximationPolicy().maxComponents != 2 ||
            !SameApproximationStatistics(simulator.GetApproximationStatistics(), zeroStatistics))
        {
            std::cout << "\nReset did not preserve policy and clear statistics" << std::endl;
            return false;
        }
    }

    // Exact mode stops future pruning but deliberately retains the history of an
    // already approximate state; it cannot reconstruct discarded components.
    {
        QC::ExtendedStabilizer simulator(2, QC::ExtendedStabilizerApproximationPolicy::Approximate(0.0, 2));
        simulator.ApplyRy(0, 0.6);
        simulator.ApplyRy(1, 0.6);
        const auto approximateStatistics = simulator.GetApproximationStatistics();
        if (simulator.GetFrames().front().GetFrameSize() != 2 || approximateStatistics.discardedComponents == 0)
            return false;
        simulator.SetApproximationPolicy(QC::ExtendedStabilizerApproximationPolicy::Exact());
        simulator.ApplyRx(1, 0.37);
        if (simulator.GetApproximationPolicy().mode != QC::ExtendedStabilizerApproximationMode::Exact ||
            simulator.GetFrames().front().GetFrameSize() <= 2 ||
            !SameApproximationStatistics(simulator.GetApproximationStatistics(), approximateStatistics))
        {
            std::cout << "\nApproximate-to-exact policy transition failed" << std::endl;
            return false;
        }
    }

    // A saved state owns its execution policy as well as its frame data. Changing
    // policy after SaveState must not make RestoreState violate that snapshot.
    {
        QC::ExtendedStabilizer simulator(2);
        simulator.ApplyRx(0, 0.61);
        simulator.ApplyRy(1, 0.73);
        simulator.SaveState();
        simulator.SetApproximationPolicy(QC::ExtendedStabilizerApproximationPolicy::Approximate(0.0, 2));
        if (simulator.GetFrames().front().GetFrameSize() != 2)
            return false;
        simulator.RestoreState();
        if (simulator.GetApproximationPolicy().mode != QC::ExtendedStabilizerApproximationMode::Exact ||
            simulator.GetFrames().front().GetFrameSize() != 4 ||
            simulator.GetApproximationStatistics().pruningEvents != 0)
        {
            std::cout << "\nRestore did not recover the saved approximation policy" << std::endl;
            return false;
        }
    }

    // Repeated off-diagonal measurements exercise the reusable collapse buffers.
    {
        QC::ExtendedStabilizer simulator(3, QC::ExtendedStabilizerApproximationPolicy::Approximate(1E-8, 3));
        simulator.SetRandomSeed(0xA440C001U);
        simulator.ApplyRx(0, 0.37);
        simulator.ApplyRy(1, -0.41);
        simulator.ApplyRx(2, 0.29);
        simulator.ApplyH(0);
        simulator.ApplyCX(1, 0);
        if (simulator.GetApproximationErrorBound() <= 0.0 || simulator.GetApproximationErrorBound() >= 1.0)
        {
            std::cout << "\nApproximation did not expose a useful pre-measurement bound" << std::endl;
            return false;
        }
        for (size_t qubit = 0; qubit < 3; ++qubit)
        {
            const double boundBeforeMeasurement = simulator.GetApproximationErrorBound();
            const bool outcome = simulator.Measure(qubit);
            const auto &frame = simulator.GetFrames().front();
            if (frame.GetFrameSize() > 3 || !approxEqual(frameNorm(frame), 1.0, 1E-12) ||
                !approxEqual(simulator.GetQubitProbability(qubit), outcome ? 1.0 : 0.0, 1E-12) ||
                simulator.GetApproximationErrorBound() < boundBeforeMeasurement ||
                simulator.GetApproximationErrorBound() > 1.0 || simulator.Measure(qubit) != outcome)
            {
                std::cout << "\nApproximate measurement collapse failed" << std::endl;
                return false;
            }
        }
    }

    // Invalid or meaningless policies are rejected.
    for (const auto &invalidPolicy :
         {QC::ExtendedStabilizerApproximationPolicy{QC::ExtendedStabilizerApproximationMode::Exact, 1E-3, 0},
          QC::ExtendedStabilizerApproximationPolicy::Approximate(0.0, 0),
          QC::ExtendedStabilizerApproximationPolicy::Approximate(-1.0, 1),
          QC::ExtendedStabilizerApproximationPolicy::Approximate(std::numeric_limits<double>::quiet_NaN(), 1),
          QC::ExtendedStabilizerApproximationPolicy::Approximate(std::numeric_limits<double>::infinity(), 1),
          QC::ExtendedStabilizerApproximationPolicy::Approximate(-std::numeric_limits<double>::infinity(), 1),
          QC::ExtendedStabilizerApproximationPolicy{static_cast<QC::ExtendedStabilizerApproximationMode>(0xff), 0.0,
                                                    1}})
    {
        bool rejected = false;
        try
        {
            QC::ExtendedStabilizer simulator(1, invalidPolicy);
        }
        catch (const std::invalid_argument &)
        {
            rejected = true;
        }
        if (!rejected)
        {
            std::cout << "\nAn invalid approximation policy was accepted" << std::endl;
            return false;
        }
    }

    // Failed policy changes provide the strong guarantee: the live policy,
    // statistics, amplitudes, and logical labels remain byte-for-byte unchanged.
    {
        QC::ExtendedStabilizer simulator(2);
        simulator.ApplyRx(0, 0.37);
        simulator.ApplyRy(1, -0.29);
        const auto policyBefore = simulator.GetApproximationPolicy();
        const auto statisticsBefore = simulator.GetApproximationStatistics();
        const auto amplitudesBefore = simulator.GetFrames().front().amplitudes;
        const auto signsBefore = simulator.GetFrames().front().signs;
        bool rejected = false;
        try
        {
            simulator.SetApproximationPolicy({static_cast<QC::ExtendedStabilizerApproximationMode>(0xfe), 0.0, 1});
        }
        catch (const std::invalid_argument &)
        {
            rejected = true;
        }
        if (!rejected || !SameApproximationPolicy(simulator.GetApproximationPolicy(), policyBefore) ||
            !SameApproximationStatistics(simulator.GetApproximationStatistics(), statisticsBefore) ||
            simulator.GetFrames().front().amplitudes != amplitudesBefore ||
            simulator.GetFrames().front().signs != signsBefore)
        {
            std::cout << "\nInvalid policy mutation changed simulator state" << std::endl;
            return false;
        }
    }

    std::cout << "Success" << std::endl;
    return true;
}

static bool TestExtStabilizerApproximationDifferential()
{
    std::cout << "\nExtended Stabilizer approximation differential tests" << std::endl;

    const std::vector<QC::ExtendedStabilizerApproximationPolicy> policies = {
        QC::ExtendedStabilizerApproximationPolicy::Approximate(0.08),
        QC::ExtendedStabilizerApproximationPolicy::Approximate(0.0, 3),
        QC::ExtendedStabilizerApproximationPolicy::Approximate(0.035, 4)};

    struct TestGate
    {
        int code;
        size_t qubit1;
        size_t qubit2;
        double angle;
        size_t qubit3 = 0;
    };

    const std::vector<TestGate> gates = {{16, 0, 0, 0.32},     {15, 1, 0, 0.18},          {0, 2, 0, 0.0},
                                         {9, 2, 0, 0.0},       {17, 2, 0, 0.27},          {16, 2, 0, -0.23},
                                         {0, 0, 0, 0.0},       {11, 1, 2, 0.0},           {15, 0, 0, 0.41},
                                         {1, 1, 0, 0.0},       {16, 1, 0, -0.35},         {9, 0, 2, 0.0},
                                         {17, 2, 0, 0.19},     {CodeCU, 1, 0, 0.44},      {CodeCCX, 2, 0, 0.0, 1},
                                         {CodeCP, 0, 2, 0.57}, {CodeCSwap, 0, 1, 0.0, 2}, {CodeCH, 1, 2, 0.0},
                                         {CodeU, 2, 0, 0.36},  {CodeCRy, 0, 1, -0.48},    {CodeCSx, 2, 1, 0.0}};

    for (size_t policyIndex = 0; policyIndex < policies.size(); ++policyIndex)
    {
        QC::QubitRegister<> qubitRegister(3);
        QC::ExtendedStabilizer simulator(3, policies[policyIndex]);
        auto previousStatistics = simulator.GetApproximationStatistics();
        for (size_t gateIndex = 0; gateIndex < gates.size(); ++gateIndex)
        {
            const auto &gate = gates[gateIndex];
            ApplyExtStabilizerTestGate(qubitRegister, simulator, gate.code, gate.qubit1, gate.qubit2, gate.angle,
                                       gate.qubit3);
            const std::string context =
                "Approximation policy " + std::to_string(policyIndex) + " after gate " + std::to_string(gateIndex);
            const auto &statistics = simulator.GetApproximationStatistics();
            if (statistics.cumulativeDiscardedWeight < previousStatistics.cumulativeDiscardedWeight ||
                statistics.traceDistanceErrorBound < previousStatistics.traceDistanceErrorBound ||
                statistics.discardedComponents < previousStatistics.discardedComponents ||
                statistics.pruningEvents < previousStatistics.pruningEvents ||
                !CheckExtStabilizerInvariants(simulator, context))
            {
                std::cout << "\n" << context << ": approximation statistics regressed" << std::endl;
                return false;
            }
            previousStatistics = statistics;
            if ((gateIndex + 1) % 4 == 0 && !CheckApproximationBound(qubitRegister, simulator, context))
                return false;
        }

        if (simulator.GetApproximationStatistics().pruningEvents == 0 ||
            simulator.GetApproximationStatistics().discardedComponents == 0 ||
            simulator.GetApproximationErrorBound() <= 0.0 ||
            !CheckApproximationBound(qubitRegister, simulator,
                                     "Approximation policy final state " + std::to_string(policyIndex)))
        {
            std::cout << "\nApproximation policy " << policyIndex << " did not exercise pruning" << std::endl;
            return false;
        }
        std::cout << '.';
    }

    std::cout << "\nSuccess" << std::endl;
    return true;
}

static bool TestExtStabilizerApproximateMeasurements()
{
    std::cout << "\nExtended Stabilizer approximate-measurement oracle tests" << std::endl;

    QC::QubitRegister<> preparedStatevector(2);
    QC::ExtendedStabilizer preparedSimulator(2, QC::ExtendedStabilizerApproximationPolicy::Approximate(0.0, 3));
    preparedSimulator.SetRandomSeed(0xA990A11DU);
    ApplyExtStabilizerTestGate(preparedStatevector, preparedSimulator, 16, 0, 0, 0.55);
    ApplyExtStabilizerTestGate(preparedStatevector, preparedSimulator, 16, 1, 0, 0.45);
    auto truncatedState = preparedStatevector.getRegisterStorage();
    truncatedState(3) = 0.0;
    preparedStatevector.setRegisterStorage(truncatedState);
    if (preparedSimulator.GetFrames().front().GetFrameSize() != 3 ||
        preparedSimulator.GetApproximationStatistics().discardedComponents != 1 ||
        !CheckExtStabilizerState(preparedStatevector, preparedSimulator, "Predictably truncated product state"))
        return false;

    // The computational-basis measurement uses the diagonal collapse path.
    {
        auto simulator = preparedSimulator.Clone();
        QC::QubitRegister<> statevector(2);
        statevector.setRegisterStorage(preparedStatevector.getRegisterStorage());
        const double expectedProbability = statevector.GetQubitProbability(1);
        if (!approxEqual(simulator->GetQubitProbability(1), expectedProbability, 1E-10))
            return false;
        const bool outcome = simulator->Measure(1);
        if (!ProjectStatevector(statevector, 1, outcome, "Approximate diagonal measurement") ||
            !CheckExtStabilizerState(statevector, *simulator, "Approximate diagonal conditioned state"))
            return false;
        simulator->SetApproximationPolicy(QC::ExtendedStabilizerApproximationPolicy::Exact());
        ApplyExtStabilizerTestGate(statevector, *simulator, 15, 0, 0, 0.31);
        ApplyExtStabilizerTestGate(statevector, *simulator, 11, 0, 1);
        ApplyExtStabilizerTestGate(statevector, *simulator, 16, 1, 0, -0.22);
        ApplyExtStabilizerTestGate(statevector, *simulator, CodeCRy, 1, 0, 0.44);
        ApplyExtStabilizerTestGate(statevector, *simulator, CodeCH, 0, 1);
        if (!CheckExtStabilizerState(statevector, *simulator, "Approximate diagonal post-measurement evolution"))
            return false;
    }

    // H makes physical Z off-diagonal in the moving logical basis. Because |11>
    // was pruned, this collapse contains both a complete Pauli pair and a missing
    // endpoint. Save/restore repeats it using the same reusable work buffers.
    {
        auto simulator = preparedSimulator.Clone();
        QC::QubitRegister<> statevector(2);
        statevector.setRegisterStorage(preparedStatevector.getRegisterStorage());
        ApplyExtStabilizerTestGate(statevector, *simulator, 0, 0);
        simulator->SaveState();
        const auto savedStorage = statevector.getRegisterStorage();
        for (size_t repetition = 0; repetition < 2; ++repetition)
        {
            if (repetition != 0)
            {
                simulator->RestoreState();
                statevector.setRegisterStorage(savedStorage);
            }
            const double expectedProbability = statevector.GetQubitProbability(0);
            if (!approxEqual(simulator->GetQubitProbability(0), expectedProbability, 1E-10) ||
                expectedProbability <= 0.01 || expectedProbability >= 0.99)
                return false;
            const bool outcome = simulator->Measure(0);
            const std::string context = "Approximate off-diagonal measurement " + std::to_string(repetition);
            if (!ProjectStatevector(statevector, 0, outcome, context) ||
                !CheckExtStabilizerState(statevector, *simulator, context) || simulator->Measure(0) != outcome)
                return false;
        }
        simulator->SetApproximationPolicy(QC::ExtendedStabilizerApproximationPolicy::Exact());
        ApplyExtStabilizerTestGate(statevector, *simulator, 17, 1, 0, 0.27);
        ApplyExtStabilizerTestGate(statevector, *simulator, 9, 1, 0);
        ApplyExtStabilizerTestGate(statevector, *simulator, 15, 0, 0, -0.19);
        ApplyExtStabilizerTestGate(statevector, *simulator, CodeCU, 0, 1, -0.37);
        ApplyExtStabilizerTestGate(statevector, *simulator, CodeCP, 1, 0, 0.61);
        if (!CheckExtStabilizerState(statevector, *simulator, "Approximate off-diagonal post-measurement evolution"))
            return false;
    }

    std::cout << "Success" << std::endl;
    return true;
}

static bool TestExtStabilizerPackedBoundaryOracle()
{
    std::cout << "\nExtended Stabilizer packed-boundary oracle tests" << std::endl;

    for (const size_t nrQubits : {size_t(65), size_t(129)})
    {
        const std::vector<size_t> physicalQubits =
            nrQubits == 65 ? std::vector<size_t>{0, 63, 64} : std::vector<size_t>{0, 64, 128};
        QC::QubitRegister<> statevector(3);
        QC::ExtendedStabilizer simulator(nrQubits);
        simulator.SetRandomSeed(static_cast<unsigned int>(0xB0A0D000U + nrQubits));

        auto applyMappedGate = [&](int code, size_t qubit1, size_t qubit2 = 0, double angle = 0.0, size_t qubit3 = 0) {
            ApplyStatevectorGate(statevector, code, qubit1, qubit2, angle, qubit3);
            ApplyGate(simulator, code, static_cast<int>(physicalQubits[qubit1]),
                      static_cast<int>(physicalQubits[qubit2]), angle, static_cast<int>(physicalQubits[qubit3]));
        };

        auto checkMappedState = [&](const std::string &context) {
            if (!CheckExtStabilizerInvariants(simulator, context))
                return false;
            for (size_t physical = 0; physical < nrQubits; ++physical)
                if (std::find(physicalQubits.begin(), physicalQubits.end(), physical) == physicalQubits.end() &&
                    !approxEqual(simulator.GetQubitProbability(physical), 0.0, 1E-10))
                {
                    std::cout << "\n" << context << ": inactive qubit " << physical << " was modified" << std::endl;
                    return false;
                }
            for (size_t encoded = 0; encoded < 64; ++encoded)
            {
                const std::string smallPauli = DecodePauliString(3, encoded);
                std::string widePauli(nrQubits, 'I');
                for (size_t logical = 0; logical < 3; ++logical)
                    widePauli[physicalQubits[logical]] = smallPauli[logical];
                const auto expected = StatevectorPauliExpectation(statevector, smallPauli);
                const double actual = simulator.ExpectationValue(widePauli);
                if (!std::isfinite(actual) || std::abs(expected.imag()) > 1E-9 ||
                    !approxEqual(expected.real(), actual, 1E-8))
                {
                    std::cout << "\n"
                              << context << ": mismatch for logical Pauli " << smallPauli << ", statevector "
                              << expected << ", extended stabilizer " << actual << std::endl;
                    return false;
                }
            }
            return true;
        };

        // Rotations put labels in every packed word; cross-word Clifford gates
        // then make the final physical-Z measurement off-diagonal in that basis.
        applyMappedGate(16, 0, 0, 0.37);
        applyMappedGate(15, 1, 0, -0.41);
        applyMappedGate(16, 2, 0, 0.29);
        applyMappedGate(9, 1, 0);
        applyMappedGate(11, 2, 1);
        applyMappedGate(17, 0, 0, 0.23);
        applyMappedGate(CodeCCX, 0, 1, 0.0, 2);
        applyMappedGate(CodeCU, 1, 2, 0.47);
        applyMappedGate(0, 2);
        if (simulator.GetFrames().front().GetFrameSize() <= 1 ||
            !checkMappedState("Wide state before measurement on " + std::to_string(nrQubits) + " qubits"))
            return false;

        const double expectedProbability = statevector.GetQubitProbability(2);
        if (!approxEqual(simulator.GetQubitProbability(physicalQubits[2]), expectedProbability, 1E-9) ||
            expectedProbability <= 0.01 || expectedProbability >= 0.99)
            return false;
        const bool outcome = simulator.Measure(physicalQubits[2]);
        if (!ProjectStatevector(statevector, 2, outcome, "Wide packed-boundary measurement") ||
            simulator.Measure(physicalQubits[2]) != outcome ||
            !checkMappedState("Wide conditioned state on " + std::to_string(nrQubits) + " qubits"))
            return false;

        applyMappedGate(15, 2, 0, 0.17);
        applyMappedGate(9, 0, 2);
        applyMappedGate(16, 1, 0, -0.33);
        applyMappedGate(12, 0, 1);
        applyMappedGate(17, 2, 0, 0.21);
        applyMappedGate(CodeCSwap, 1, 2, 0.0, 0);
        applyMappedGate(CodeCP, 0, 1, 0.53);
        applyMappedGate(CodeCRx, 2, 0, -0.38);
        if (!checkMappedState("Wide post-measurement state on " + std::to_string(nrQubits) + " qubits"))
            return false;
        std::cout << '.';
    }

    std::cout << "\nSuccess" << std::endl;
    return true;
}

static bool TestExtStabilizerPackedIndexReuse()
{
    std::cout << "\nExtended Stabilizer packed-index reuse tests" << std::endl;
    QC::PackedComponentLabels labels(9, 256);
    for (size_t component = 0; component < labels.size(); ++component)
        for (size_t bit = 0; bit < 9; ++bit)
            labels.Set(component, bit, ((component >> bit) & 1ULL) != 0);
    QC::PackedComponentIndex index;
    index.Build(labels);
    if (index.Capacity() < labels.size())
        return false;

    // Rebuilding after a sharp collapse drops only the logical slot count, then
    // later growth must still rehash every label correctly.
    labels.resize(1);
    index.Build(labels);
    if (index.Capacity() > 4)
        return false;
    labels.resize(64);
    for (size_t component = 0; component < labels.size(); ++component)
        for (size_t bit = 0; bit < 9; ++bit)
            labels.Set(component, bit, ((component >> bit) & 1ULL) != 0);
    index.Build(labels);
    const uint64_t zeroMask = 0;
    for (size_t component = 0; component < labels.size(); ++component)
        if (index.FindXor(labels, labels.LabelWords(component), &zeroMask) != component)
        {
            std::cout << "\nPacked index failed after collapse and regrowth" << std::endl;
            return false;
        }

    std::cout << "Success" << std::endl;
    return true;
}

static bool TestExtStabilizerInterleavedDifferential()
{
    std::cout << "\nExtended Stabilizer interleaved differential tests" << std::endl;
    std::mt19937 circuitGenerator(0xD1FF3E17U);
    std::uniform_int_distribution<int> singleCliffordDistribution(0, 8);
    std::uniform_int_distribution<int> twoQubitCliffordDistribution(9, 14);
    std::uniform_real_distribution<double> angleDistribution(-1.4, 1.4);

    for (size_t nrQubits = 1; nrQubits <= 4; ++nrQubits)
    {
        std::uniform_int_distribution<int> qubitDistribution(0, static_cast<int>(nrQubits) - 1);
        for (size_t circuit = 0; circuit < 3; ++circuit)
        {
            QC::QubitRegister<> statevector(nrQubits);
            QC::ExtendedStabilizer simulator(nrQubits);
            simulator.SetRandomSeed(static_cast<unsigned int>(0xD1FF0000U + 16 * nrQubits + circuit));
            auto savedStorage = statevector.getRegisterStorage();
            for (size_t step = 0; step < 28; ++step)
            {
                const std::string context = "Interleaved circuit " + std::to_string(circuit) + " on " +
                                            std::to_string(nrQubits) + " qubits at step " + std::to_string(step);
                if (step == 8)
                {
                    simulator.SaveState();
                    savedStorage = statevector.getRegisterStorage();
                }
                if (step == 15)
                {
                    simulator.RestoreState();
                    statevector.setRegisterStorage(savedStorage);
                    if (!CheckExtStabilizerState(statevector, simulator, context + " after restore"))
                        return false;
                    continue;
                }

                if ((step + 1) % 6 == 0)
                {
                    const size_t qubit = static_cast<size_t>(qubitDistribution(circuitGenerator));
                    const double expectedProbability = statevector.GetQubitProbability(qubit);
                    if (!approxEqual(simulator.GetQubitProbability(qubit), expectedProbability, 1E-9))
                        return false;
                    const bool outcome = simulator.Measure(qubit);
                    if (!ProjectStatevector(statevector, qubit, outcome, context) ||
                        simulator.Measure(qubit) != outcome ||
                        !CheckExtStabilizerState(statevector, simulator, context + " after measurement"))
                        return false;
                    continue;
                }

                const size_t qubit1 = static_cast<size_t>(qubitDistribution(circuitGenerator));
                size_t qubit2 = 0, qubit3 = 0;
                if (nrQubits > 1)
                {
                    qubit2 = (qubit1 + 1 + circuit) % nrQubits;
                    if (qubit2 == qubit1)
                        qubit2 = (qubit1 + 1) % nrQubits;
                }
                if (nrQubits > 2)
                    qubit3 = ThirdQubit(nrQubits, qubit1, qubit2);
                int code;
                double angle = 0.0;
                if (step % 3 == 0)
                {
                    code = RandomNonCliffordCode(circuitGenerator, nrQubits);
                    angle = angleDistribution(circuitGenerator);
                }
                else if (nrQubits > 1 && step % 4 == 2)
                    code = twoQubitCliffordDistribution(circuitGenerator);
                else
                    code = singleCliffordDistribution(circuitGenerator);
                ApplyExtStabilizerTestGate(statevector, simulator, code, qubit1, qubit2, angle, qubit3);
                if (!CheckExtStabilizerInvariants(simulator, context))
                    return false;
            }

            if (!CheckExtStabilizerState(statevector, simulator, "Interleaved differential final state"))
                return false;
        }
        std::cout << '.';
    }

    std::cout << "\nSuccess" << std::endl;
    return true;
}

static bool TestExtStabilizerLogicalBasisInvariance()
{
    std::cout << "\nExtended Stabilizer logical-basis invariance tests" << std::endl;

    QC::QubitRegister<> qubitRegister(4);
    QC::ExtendedStabilizer simulator(4);

    // Use every rotation axis, CU and CCX to create several coherent components
    // in a nontrivial Clifford basis. Component amplitudes and logical labels must
    // then remain exactly unchanged while later Clifford gates rotate that basis.
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 0, 2);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 9, 3, 2);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 1, 1);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 15, 0, 0, 0.37);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 16, 1, 0, -0.41);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, 17, 2, 0, 0.29);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, CodeCU, 3, 0, 0.52);
    ApplyExtStabilizerTestGate(qubitRegister, simulator, CodeCCX, 1, 2, 0.0, 3);

    const auto &preparedFrame = simulator.GetFrames().front();
    if (preparedFrame.GetFrameSize() <= 1)
    {
        std::cout << "\nLogical-basis invariance test did not create multiple components" << std::endl;
        return false;
    }

    const auto amplitudesBeforeCliffords = preparedFrame.amplitudes;
    const auto signsBeforeCliffords = preparedFrame.signs;

    struct CliffordGate
    {
        int code;
        size_t qubit1;
        size_t qubit2;
    };

    const std::vector<CliffordGate> cliffordGates = {{0, 3, 0},  // H
                                                     {1, 0, 0},  // S
                                                     {3, 1, 0},  // X
                                                     {4, 2, 0},  // Y
                                                     {5, 3, 0},  // Z
                                                     {9, 2, 0},  // CX
                                                     {11, 1, 3}, // CZ
                                                     {9, 0, 2},  {0, 1, 0}, {1, 2, 0}};

    for (size_t gateIndex = 0; gateIndex < cliffordGates.size(); ++gateIndex)
    {
        const auto &gate = cliffordGates[gateIndex];
        ApplyExtStabilizerTestGate(qubitRegister, simulator, gate.code, gate.qubit1, gate.qubit2);

        const auto &frame = simulator.GetFrames().front();
        if (frame.amplitudes != amplitudesBeforeCliffords || frame.signs != signsBeforeCliffords)
        {
            std::cout << "\nClifford gate " << gateIndex << " changed logical labels or amplitudes" << std::endl;
            return false;
        }
        if (!frame.cliffordBasis.IsConsistent())
        {
            std::cout << "\nClifford gate " << gateIndex << " corrupted the logical basis map" << std::endl;
            return false;
        }
    }

    if (!CheckExtStabilizerState(qubitRegister, simulator, "Logical-basis invariance final state"))
        return false;

    std::cout << "Success" << std::endl;
    return true;
}

static bool CheckExtStabilizerSingleQubitValues(const QC::ExtendedStabilizer &simulator, const std::string &context,
                                                double expectedProbability, double expectedX, double expectedY,
                                                double expectedZ)
{
    const double actualProbability = simulator.GetQubitProbability(0);
    const double actualX = simulator.ExpectationValue("X");
    const double actualY = simulator.ExpectationValue("Y");
    const double actualZ = simulator.ExpectationValue("Z");

    if (!approxEqual(expectedProbability, actualProbability, 1E-9) || !approxEqual(expectedX, actualX, 1E-9) ||
        !approxEqual(expectedY, actualY, 1E-9) || !approxEqual(expectedZ, actualZ, 1E-9))
    {
        std::cout << "\n"
                  << context << ": analytic rotation result mismatch"
                  << "\nExpected P(1), <X>, <Y>, <Z>: " << expectedProbability << ", " << expectedX << ", " << expectedY
                  << ", " << expectedZ << "\nActual P(1), <X>, <Y>, <Z>: " << actualProbability << ", " << actualX
                  << ", " << actualY << ", " << actualZ << std::endl;
        return false;
    }

    return true;
}

static bool CheckExtStabilizerMeasurement(QC::QubitRegister<> &qubitRegister, QC::ExtendedStabilizer &simulator,
                                          const std::string &context)
{
    simulator.SetRandomSeed(0x4D3A5EEDU);
    const double expectedProbability = qubitRegister.GetQubitProbability(0);
    if (!approxEqual(simulator.GetQubitProbability(0), expectedProbability, 1E-9))
    {
        std::cout << "\n"
                  << context << ": probability differs before measurement, statevector " << expectedProbability
                  << ", extended stabilizer " << simulator.GetQubitProbability(0) << std::endl;
        return false;
    }

    constexpr size_t nrShots = 3000;
    size_t countOne = 0;
    simulator.SaveState();
    for (size_t shot = 0; shot < nrShots; ++shot)
    {
        simulator.RestoreState();
        const bool first = simulator.Measure(0);
        const size_t collapsedComponents = simulator.GetFrames().front().GetFrameSize();
        const bool basisIsConsistent = simulator.GetFrames().front().cliffordBasis.IsConsistent();
        const bool second = simulator.Measure(0);
        if (first != second || collapsedComponents != 1 || !basisIsConsistent ||
            !approxEqual(simulator.GetQubitProbability(0), first ? 1.0 : 0.0, 1E-9))
        {
            std::cout << "\n"
                      << context << ": measurement did not collapse to one consistent logical component" << std::endl;
            return false;
        }
        if (first)
            ++countOne;
    }

    simulator.RestoreState();
    if (!approxEqual(simulator.GetQubitProbability(0), expectedProbability, 1E-9))
    {
        std::cout << "\n" << context << ": RestoreState did not restore the measurement probability" << std::endl;
        return false;
    }

    const double measuredProbability = static_cast<double>(countOne) / nrShots;
    if (std::abs(measuredProbability - expectedProbability) > 0.045)
    {
        std::cout << "\n"
                  << context << ": measurement frequency mismatch, statevector " << expectedProbability
                  << ", extended stabilizer " << measuredProbability << std::endl;
        return false;
    }

    return true;
}

static bool TestExtStabilizerNonCliffordRotations()
{
    std::cout << "\nExtended Stabilizer non-Clifford rotation tests" << std::endl;

    const double theta = M_PI / 3.0;
    const double sinTheta = std::sin(theta);
    const double cosTheta = std::cos(theta);
    const double probabilityOne = std::pow(std::sin(theta / 2.0), 2.0);

    // Rx(theta)|0>: the Y expectation checks the phase of the split components.
    {
        QC::QubitRegister<> qubitRegister(1);
        QC::ExtendedStabilizer simulator(1);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 15, 0, 0, theta);

        if (!CheckExtStabilizerSingleQubitValues(simulator, "Rx analytic test", probabilityOne, 0.0, -sinTheta,
                                                 cosTheta) ||
            !CheckExtStabilizerState(qubitRegister, simulator, "Rx statevector test"))
            return false;
    }

    // Ry(theta)|0> checks the real relative amplitudes.
    {
        QC::QubitRegister<> qubitRegister(1);
        QC::ExtendedStabilizer simulator(1);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 16, 0, 0, theta);

        if (!CheckExtStabilizerSingleQubitValues(simulator, "Ry analytic test", probabilityOne, sinTheta, 0.0,
                                                 cosTheta) ||
            !CheckExtStabilizerState(qubitRegister, simulator, "Ry statevector test"))
            return false;
    }

    // Rz(theta)|+> keeps computational-basis probabilities unchanged, so X and Y
    // expectations are needed to detect the relative phase and its sign.
    {
        QC::QubitRegister<> qubitRegister(1);
        QC::ExtendedStabilizer simulator(1);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 0, 0);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 17, 0, 0, theta);

        if (!CheckExtStabilizerSingleQubitValues(simulator, "Rz analytic test", 0.5, cosTheta, sinTheta, 0.0) ||
            !CheckExtStabilizerState(qubitRegister, simulator, "Rz statevector test"))
            return false;
    }

    // Repeated rotations around one axis must combine amplitudes belonging to the
    // same stabilizer components exactly as a single rotation by the summed angle.
    {
        constexpr double angle1 = 0.37;
        constexpr double angle2 = -0.82;
        const double totalAngle = angle1 + angle2;

        QC::QubitRegister<> qubitRegister(1);
        QC::ExtendedStabilizer simulator(1);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 15, 0, 0, angle1);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 15, 0, 0, angle2);

        if (!CheckExtStabilizerSingleQubitValues(simulator, "Rx composition test",
                                                 std::pow(std::sin(totalAngle / 2.0), 2.0), 0.0, -std::sin(totalAngle),
                                                 std::cos(totalAngle)) ||
            !CheckExtStabilizerState(qubitRegister, simulator, "Rx composition statevector test"))
            return false;
    }

    // Two canonical Rx(pi/2) gates compose to |1> up to global phase without
    // unnecessarily splitting the frame.
    {
        QC::QubitRegister<> qubitRegister(1);
        QC::ExtendedStabilizer simulator(1);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 15, 0, 0, M_PI / 2.0);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 15, 0, 0, M_PI / 2.0);

        if (!CheckExtStabilizerSingleQubitValues(simulator, "Rx exact cancellation test", 1.0, 0.0, 0.0, -1.0) ||
            !CheckExtStabilizerState(qubitRegister, simulator, "Rx exact cancellation statevector test"))
            return false;
    }

    // Clifford gates after a non-Clifford split rotate the shared basis while
    // preserving every component's logical label and relative coefficient.
    {
        QC::QubitRegister<> qubitRegister(1);
        QC::ExtendedStabilizer simulator(1);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 16, 0, 0, 0.41);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 1, 0);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 0, 0);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 17, 0, 0, -0.29);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 2, 0);

        if (!CheckExtStabilizerState(qubitRegister, simulator, "Rotation followed by Clifford gates test"))
            return false;
    }

    // This state is deliberately expressed in an X stabilizer basis while its Z
    // measurement probability is not 1/2; it exercises cross-component coherence.
    {
        const double coherenceAngle = M_PI / 6.0;
        QC::QubitRegister<> qubitRegister(1);
        QC::ExtendedStabilizer simulator(1);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 0, 0);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 16, 0, 0, coherenceAngle);

        if (!CheckExtStabilizerSingleQubitValues(simulator, "Coherent frame test",
                                                 0.5 * (1.0 + std::sin(coherenceAngle)), std::cos(coherenceAngle), 0.0,
                                                 -std::sin(coherenceAngle)) ||
            !CheckExtStabilizerState(qubitRegister, simulator, "Coherent frame statevector test"))
            return false;
    }

    // Entanglement plus rotations about all three axes exercises component signs
    // through subsequent two-qubit Clifford operations.
    {
        QC::QubitRegister<> qubitRegister(2);
        QC::ExtendedStabilizer simulator(2);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 0, 1);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 9, 0, 1);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 17, 0, 0, 0.37);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 16, 1, 0, -0.61);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 9, 1, 0);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 15, 0, 0, 0.23);

        if (!CheckExtStabilizerState(qubitRegister, simulator, "Entangled rotation test"))
            return false;
    }

    // Small reproducible mixed circuits provide broader coverage without enabling
    // non-Clifford gates in the much larger random Clifford regression below.
    std::mt19937 fixedGenerator(0xE57AB1E);
    std::uniform_int_distribution<int> singleCliffordDistribution(0, 8);
    std::uniform_int_distribution<int> twoQubitCliffordDistribution(9, 14);
    std::uniform_int_distribution<int> rotationDistribution(15, 17);
    std::uniform_real_distribution<double> angleDistribution(-M_PI, M_PI);

    for (size_t nrQubits = 1; nrQubits <= 4; ++nrQubits)
    {
        std::uniform_int_distribution<int> qubitDistribution(0, static_cast<int>(nrQubits) - 1);
        for (size_t circuitIndex = 0; circuitIndex < 6; ++circuitIndex)
        {
            QC::QubitRegister<> qubitRegister(nrQubits);
            QC::ExtendedStabilizer simulator(nrQubits);

            for (size_t gateIndex = 0; gateIndex < 12; ++gateIndex)
            {
                int code = 0;
                if (gateIndex % 2 == 0)
                    code = rotationDistribution(fixedGenerator);
                else if (nrQubits > 1 && gateIndex % 4 == 3)
                    code = twoQubitCliffordDistribution(fixedGenerator);
                else
                    code = singleCliffordDistribution(fixedGenerator);

                const size_t qubit1 = static_cast<size_t>(qubitDistribution(fixedGenerator));
                const size_t qubit2 = nrQubits > 1 ? (qubit1 + 1) % nrQubits : 0;
                const double angle = code >= 15 ? angleDistribution(fixedGenerator) : 0.0;
                ApplyExtStabilizerTestGate(qubitRegister, simulator, code, qubit1, qubit2, angle);
                const std::string gateContext = "Fixed mixed circuit " + std::to_string(circuitIndex) + " on " +
                                                std::to_string(nrQubits) + " qubits after gate " +
                                                std::to_string(gateIndex) + " (code " + std::to_string(code) + ")";
                if (!simulator.GetFrames().front().cliffordBasis.IsConsistent())
                {
                    std::cout << "\n" << gateContext << ": Clifford basis maps disagree" << std::endl;
                    return false;
                }
                if (!CheckExtStabilizerState(qubitRegister, simulator, gateContext))
                    return false;
            }

            const std::string context =
                "Fixed mixed circuit " + std::to_string(circuitIndex) + " on " + std::to_string(nrQubits) + " qubits";
            if (!CheckExtStabilizerState(qubitRegister, simulator, context))
                return false;
        }
    }

    // A stabilizer measurement updates the paired Clifford basis directly, so
    // coherent work can resume without synthesizing a preparation circuit.
    {
        QC::ExtendedStabilizer simulator(1);
        simulator.SetRandomSeed(0xE57A1001U);
        simulator.ApplyH(0);
        const bool outcome = simulator.Measure(0);
        if (!simulator.GetFrames().front().cliffordBasis.IsConsistent())
        {
            std::cout << "\nOne-qubit measurement corrupted the Clifford basis map" << std::endl;
            return false;
        }
        simulator.ApplyH(0);
        simulator.ApplyRz(0, theta);
        const double sign = outcome ? -1.0 : 1.0;

        if (!CheckExtStabilizerSingleQubitValues(simulator, "Measurement followed by rotation test", 0.5,
                                                 sign * cosTheta, sign * sinTheta, 0.0))
            return false;
    }

    // Exercise the same direct measurement-basis update on an entangled state.
    // Measuring either half of a Bell pair leaves |00> or |11>; the following
    // H/Rz sequence therefore has a simple outcome-conditioned oracle.
    {
        QC::ExtendedStabilizer simulator(2);
        simulator.SetRandomSeed(0xE57A1002U);
        simulator.ApplyH(0);
        simulator.ApplyCX(1, 0);
        const bool outcome = simulator.Measure(0);
        if (!simulator.GetFrames().front().cliffordBasis.IsConsistent())
        {
            std::cout << "\nEntangled measurement corrupted the Clifford basis map" << std::endl;
            return false;
        }
        simulator.ApplyH(1);
        simulator.ApplyRz(1, theta);
        const double sign = outcome ? -1.0 : 1.0;

        if (!approxEqual(simulator.GetQubitProbability(0), outcome ? 1.0 : 0.0, 1E-9) ||
            !approxEqual(simulator.GetQubitProbability(1), 0.5, 1E-9) ||
            !approxEqual(simulator.ExpectationValue("ZI"), sign, 1E-9) ||
            !approxEqual(simulator.ExpectationValue("IX"), sign * cosTheta, 1E-9) ||
            !approxEqual(simulator.ExpectationValue("IY"), sign * sinTheta, 1E-9))
        {
            std::cout << "\nEntangled measurement followed by rotation test failed" << std::endl;
            return false;
        }
    }

    // Exercise a less structured measurement rebase: condition the statevector
    // on the simulator's random outcome, then compare a four-qubit state after a
    // longer mixture of Clifford gates and rotations about every axis.
    {
        QC::QubitRegister<> qubitRegister(4);
        QC::ExtendedStabilizer simulator(4);
        simulator.SetRandomSeed(0xE57A1004U);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 0, 0);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 9, 1, 0);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 0, 2);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 9, 3, 2);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 11, 1, 2);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 1, 3);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 9, 2, 0);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 17, 1, 0, 0.37);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 16, 3, 0, -0.29);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 15, 0, 0, 0.41);

        const double expectedMeasurementProbability = qubitRegister.GetQubitProbability(1);
        if (!approxEqual(simulator.GetQubitProbability(1), expectedMeasurementProbability, 1E-9) ||
            expectedMeasurementProbability < 0.05 || expectedMeasurementProbability > 0.95)
        {
            std::cout << "\nFour-qubit rotated measurement test did not prepare a valid random measurement"
                      << std::endl;
            return false;
        }

        const bool outcome = simulator.Measure(1);
        auto projectedState = qubitRegister.getRegisterStorage();
        for (size_t basisState = 0; basisState < static_cast<size_t>(projectedState.size()); ++basisState)
            if (static_cast<bool>((basisState >> 1) & 1ULL) != outcome)
                projectedState(static_cast<Eigen::Index>(basisState)) = 0.0;
        qubitRegister.setRegisterStorage(projectedState);

        if (!simulator.GetFrames().front().cliffordBasis.IsConsistent() ||
            !CheckExtStabilizerState(qubitRegister, simulator, "Four-qubit state immediately after measurement"))
        {
            std::cout << "\nFour-qubit measurement rebase failed" << std::endl;
            return false;
        }

        struct PostMeasurementGate
        {
            int code;
            size_t qubit1;
            size_t qubit2;
            double angle;
        };

        const std::vector<PostMeasurementGate> postMeasurementGates = {
            {0, 3, 0, 0.0}, {9, 2, 1, 0.0},    {15, 0, 0, 0.31}, {16, 2, 0, -0.47}, {17, 3, 0, 0.28}, {11, 0, 3, 0.0},
            {6, 1, 0, 0.0}, {15, 1, 0, -0.19}, {16, 3, 0, 0.22}, {17, 0, 0, -0.41}, {12, 0, 2, 0.0}};

        for (size_t gateIndex = 0; gateIndex < postMeasurementGates.size(); ++gateIndex)
        {
            const auto &gate = postMeasurementGates[gateIndex];
            ApplyExtStabilizerTestGate(qubitRegister, simulator, gate.code, gate.qubit1, gate.qubit2, gate.angle);
            const std::string context = "Four-qubit post-measurement circuit after gate " + std::to_string(gateIndex);
            if (!simulator.GetFrames().front().cliffordBasis.IsConsistent() ||
                !CheckExtStabilizerState(qubitRegister, simulator, context))
                return false;
        }
    }

    // Measurement probabilities can contain interference between frame components.
    // Check their distribution, collapse, repeatability, and SaveState/RestoreState.
    {
        const double measurementAngle = M_PI / 6.0;
        QC::QubitRegister<> qubitRegister(1);
        QC::ExtendedStabilizer simulator(1);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 0, 0);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 16, 0, 0, measurementAngle);

        if (!approxEqual(qubitRegister.GetQubitProbability(0), 0.75, 1E-9) ||
            !CheckExtStabilizerMeasurement(qubitRegister, simulator, "Coherent non-Clifford measurement test"))
        {
            std::cout << "\nInvalid result in coherent non-Clifford measurement test" << std::endl;
            return false;
        }
    }

    // Also exercise the simpler biased measurement path produced directly by Rx.
    {
        QC::QubitRegister<> qubitRegister(1);
        QC::ExtendedStabilizer simulator(1);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 15, 0, 0, M_PI / 3.0);

        if (!approxEqual(qubitRegister.GetQubitProbability(0), 0.25, 1E-9) ||
            !CheckExtStabilizerMeasurement(qubitRegister, simulator, "Rx non-Clifford measurement test"))
        {
            std::cout << "\nInvalid result in Rx non-Clifford measurement test" << std::endl;
            return false;
        }
    }

    // RestoreState without a preceding SaveState is a no-op.
    {
        QC::ExtendedStabilizer simulator(1);
        simulator.ApplyH(0);
        simulator.RestoreState();
        if (!CheckExtStabilizerSingleQubitValues(simulator, "Restore without save test", 0.5, 1.0, 0.0, 0.0))
            return false;
    }

    // Reset starts a new register and must also discard an older snapshot.
    {
        QC::ExtendedStabilizer simulator(1);
        simulator.ApplyX(0);
        simulator.SaveState();
        simulator.Reset(2);
        simulator.RestoreState();
        if (simulator.GetNrQubits() != 2 || !approxEqual(simulator.GetQubitProbability(0), 0.0, 1E-12) ||
            !approxEqual(simulator.GetQubitProbability(1), 0.0, 1E-12))
        {
            std::cout << "\nReset did not invalidate an older saved state" << std::endl;
            return false;
        }
    }

    // Exercise packed-word boundaries, including a measurement at the highest
    // qubit and Clifford updates spanning two uint64_t words.
    for (const size_t nrQubits : {size_t(63), size_t(64), size_t(65)})
    {
        // Put a non-Clifford component label on the final bit as well, so the
        // packed Pauli view and component-key packing cross the word boundary.
        QC::ExtendedStabilizer rotatedSimulator(nrQubits);
        const size_t last = nrQubits - 1;
        rotatedSimulator.ApplyRx(last, theta);
        if (rotatedSimulator.GetFrames().front().GetFrameSize() != 2 ||
            !approxEqual(rotatedSimulator.GetQubitProbability(last), probabilityOne, 1E-12) ||
            !rotatedSimulator.GetFrames().front().cliffordBasis.IsConsistent())
        {
            std::cout << "\nPacked non-Clifford boundary test failed for " << nrQubits << " qubits" << std::endl;
            return false;
        }

        QC::ExtendedStabilizer simulator(nrQubits);
        simulator.SetRandomSeed(static_cast<unsigned int>(0xB00D0000U + nrQubits));
        const size_t middle = nrQubits / 2;
        simulator.ApplyH(last);
        simulator.Measure(last);
        simulator.ApplyH(0);
        simulator.ApplyCX(last, 0);
        simulator.ApplyS(last);
        simulator.ApplyCX(0, last);
        simulator.ApplyY(middle);
        simulator.ApplyCZ(last, middle);
        if (!simulator.GetFrames().front().cliffordBasis.IsConsistent())
        {
            std::cout << "\nPacked Clifford-map boundary test failed for " << nrQubits << " qubits" << std::endl;
            return false;
        }
    }

    // Every axis rejects every non-finite angle before mutating live state.
    {
        QC::ExtendedStabilizer simulator(1);
        simulator.ApplyRy(0, 0.37);
        const auto amplitudesBefore = simulator.GetFrames().front().amplitudes;
        const auto signsBefore = simulator.GetFrames().front().signs;
        const auto statisticsBefore = simulator.GetApproximationStatistics();
        for (int axis = 0; axis < 3; ++axis)
            for (const double invalidAngle :
                 {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(),
                  -std::numeric_limits<double>::infinity()})
            {
                bool rejected = false;
                try
                {
                    if (axis == 0)
                        simulator.ApplyRx(0, invalidAngle);
                    else if (axis == 1)
                        simulator.ApplyRy(0, invalidAngle);
                    else
                        simulator.ApplyRz(0, invalidAngle);
                }
                catch (const std::invalid_argument &)
                {
                    rejected = true;
                }
                if (!rejected || simulator.GetFrames().front().amplitudes != amplitudesBefore ||
                    simulator.GetFrames().front().signs != signsBefore ||
                    !SameApproximationStatistics(simulator.GetApproximationStatistics(), statisticsBefore))
                {
                    std::cout << "\nInvalid rotation angle handling test failed" << std::endl;
                    return false;
                }
            }
    }

    // Unlike the pi/2 case above, this reaches cancellation through the generic
    // non-Clifford component-merging path and therefore exercises exact zero
    // compaction directly.
    {
        QC::QubitRegister<> qubitRegister(1);
        QC::ExtendedStabilizer simulator(1);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 15, 0, 0, 0.37);
        ApplyExtStabilizerTestGate(qubitRegister, simulator, 15, 0, 0, -0.37);
        if (simulator.GetFrames().front().GetFrameSize() != 1 ||
            !CheckExtStabilizerState(qubitRegister, simulator, "Generic inverse-rotation cancellation"))
        {
            std::cout << "\nGeneric exact-zero component compaction failed" << std::endl;
            return false;
        }
    }

    // Invalid qubits, degenerate two-qubit gates, and malformed observables all
    // fail explicitly. A zero-qubit register remains a valid identity state.
    {
        QC::ExtendedStabilizer simulator(2);
        const auto amplitudesBefore = simulator.GetFrames().front().amplitudes;
        const auto signsBefore = simulator.GetFrames().front().signs;
        const auto statisticsBefore = simulator.GetApproximationStatistics();
        auto rejectsOutOfRange = [](auto &&operation) {
            try
            {
                operation();
            }
            catch (const std::out_of_range &)
            {
                return true;
            }
            return false;
        };
        auto rejectsInvalidArgument = [](auto &&operation) {
            try
            {
                operation();
            }
            catch (const std::invalid_argument &)
            {
                return true;
            }
            return false;
        };
        auto rejectsRuntimeError = [](auto &&operation) {
            try
            {
                operation();
            }
            catch (const std::runtime_error &)
            {
                return true;
            }
            return false;
        };
        if (!rejectsOutOfRange([&] { simulator.ApplyRx(2, 0.1); }) ||
            !rejectsInvalidArgument([&] { simulator.ApplyCX(0, 0); }) ||
            !rejectsOutOfRange([&] { simulator.ApplyCZ(2, 0); }) || !rejectsOutOfRange([&] { simulator.Measure(2); }) ||
            !rejectsOutOfRange([&] { simulator.GetQubitProbability(2); }) ||
            !rejectsInvalidArgument([&] { simulator.ExpectationValue("IIX"); }) ||
            !rejectsRuntimeError([&] { simulator.ExpectationValue("Q"); }) ||
            simulator.GetFrames().front().amplitudes != amplitudesBefore ||
            simulator.GetFrames().front().signs != signsBefore ||
            !SameApproximationStatistics(simulator.GetApproximationStatistics(), statisticsBefore))
        {
            std::cout << "\nInvalid simulator input was accepted" << std::endl;
            return false;
        }

        QC::ExtendedStabilizer emptySimulator(0);
        if (emptySimulator.GetNrQubits() != 0 || emptySimulator.ExpectationValue("") != 1.0 ||
            !CheckExtStabilizerInvariants(emptySimulator, "Zero-qubit identity state") ||
            !rejectsOutOfRange([&] { emptySimulator.Measure(0); }))
            return false;
    }

    std::cout << "Success" << std::endl;
    return true;
}

struct ExtStabilizerCircuit
{
    explicit ExtStabilizerCircuit(size_t nrGates)
        : gates(nrGates), qubits1(nrGates), qubits2(nrGates), qubits3(nrGates), angles(nrGates)
    {
    }

    std::vector<int> gates;
    std::vector<size_t> qubits1, qubits2, qubits3;
    std::vector<double> angles;
};

static void ExecuteCircuit(QC::QubitRegister<> &qubitRegister, QC::ExtendedStabilizer &extstabSim,
                           const ExtStabilizerCircuit &circuit)
{
    for (size_t j = 0; j < circuit.gates.size(); ++j)
        ApplyExtStabilizerTestGate(qubitRegister, extstabSim, circuit.gates[j], circuit.qubits1[j], circuit.qubits2[j],
                                   circuit.angles[j], circuit.qubits3[j]);
}

// Gates from gateDistribution, except that the given fraction are any supported
// non-Clifford gate that fits the register.
static void ConstructExtStabilizerCircuit(size_t nrQubits, ExtStabilizerCircuit &circuit,
                                          std::uniform_int_distribution<int> &gateDistribution,
                                          std::uniform_int_distribution<int> &qubitDistribution,
                                          std::mt19937 &generator, double nonCliffordFraction)
{
    std::bernoulli_distribution swapDistribution(0.5);
    std::bernoulli_distribution nonCliffordDistribution(nonCliffordFraction);
    std::uniform_real_distribution<double> angleDistribution(-1.5, 1.5);
    for (size_t gate = 0; gate < circuit.gates.size(); ++gate)
    {
        auto &qubit1 = circuit.qubits1[gate];
        auto &qubit2 = circuit.qubits2[gate];
        qubit1 = static_cast<size_t>(qubitDistribution(generator));
        qubit2 = static_cast<size_t>(qubitDistribution(generator));
        if (qubit2 == qubit1)
            qubit2 = (qubit1 + 1) % nrQubits;
        if (swapDistribution(generator))
            std::swap(qubit1, qubit2);
        if (nonCliffordDistribution(generator))
        {
            circuit.gates[gate] = RandomNonCliffordCode(generator, nrQubits);
            circuit.angles[gate] = angleDistribution(generator);
        }
        else
            circuit.gates[gate] = gateDistribution(generator);
        if (nrQubits > 2)
            circuit.qubits3[gate] = ThirdQubit(nrQubits, qubit1, qubit2);
    }
}

static bool TestExtStabilizerMeasurements()
{
    std::cout << "\nExtended Stabilizer measurement tests" << std::endl;

    // Exact probability and conditioned-state checks above carry the correctness
    // burden.  Keep this as a broad but inexpensive statistical smoke test.
    const size_t nrShots = 4000;
    const size_t nrTests = 3;
    const size_t maxQubits = 8;
    std::mt19937 circuitGenerator(0x5A6D1E55U);

    std::uniform_int_distribution gateDistr(0, 14);
    std::uniform_int_distribution nrGatesDistr(50, 100);

    for (size_t nrQubits = 2; nrQubits < maxQubits; ++nrQubits)
    {
        std::uniform_int_distribution qubitDistr(0, static_cast<int>(nrQubits) - 1);

        for (size_t t = 0; t < nrTests; ++t)
        {
            ExtStabilizerCircuit circuit(nrGatesDistr(circuitGenerator));
            ConstructExtStabilizerCircuit(nrQubits, circuit, gateDistr, qubitDistr, circuitGenerator, 0.125);

            // test 1: repeated measurement on the same qubit must be consistent
            {
                QC::ExtendedStabilizer sim(nrQubits);
                sim.SetRandomSeed(static_cast<unsigned int>(0x5A6D0000U + 32 * nrQubits + t));
                QC::QubitRegister<> reg(nrQubits);
                ExecuteCircuit(reg, sim, circuit);

                for (size_t q = 0; q < nrQubits; ++q)
                {
                    const bool res1 = sim.Measure(q);
                    const bool res2 = sim.Measure(q);
                    if (res1 != res2)
                    {
                        std::cout << std::endl
                                  << "Repeated measurement inconsistency for qubit " << q << " with " << nrQubits
                                  << " qubits" << std::endl;
                        return false;
                    }
                }
            }

            // test 2: sampling comparison against statevector
            {
                std::unordered_map<size_t, size_t> stabResults;
                QC::QubitRegister<> reg(nrQubits);
                QC::ExtendedStabilizer sim(nrQubits);
                sim.SetRandomSeed(static_cast<unsigned int>(0x5A6E0000U + 32 * nrQubits + t));

                ExecuteCircuit(reg, sim, circuit);

                sim.SaveState();
                for (size_t shot = 0; shot < nrShots; ++shot)
                {
                    size_t stabVal = 0;
                    for (size_t q = 0; q < nrQubits; ++q)
                        if (sim.Measure(q))
                            stabVal |= 1ULL << q;

                    ++stabResults[stabVal];

                    sim.RestoreState();
                }

                double totalVariationDistance = 0.0;
                for (size_t basisState = 0; basisState < (size_t(1) << nrQubits); ++basisState)
                {
                    const double expectedProbability = reg.getBasisStateProbability(basisState);
                    const double measuredProbability =
                        stabResults.count(basisState) ? static_cast<double>(stabResults[basisState]) / nrShots : 0.0;
                    if (expectedProbability <= 1E-14)
                    {
                        if (stabResults.count(basisState) != 0)
                        {
                            std::cout << "\nMeasurement produced impossible basis state " << basisState << " on "
                                      << nrQubits << " qubits" << std::endl;
                            return false;
                        }
                        continue;
                    }
                    // Non-Clifford circuits have rare supported states; require
                    // one only when missing it is overwhelmingly unlikely.
                    if (expectedProbability * nrShots >= 20.0 && stabResults.count(basisState) == 0)
                    {
                        std::cout << "\nMeasurement omitted supported basis state " << basisState << " on " << nrQubits
                                  << " qubits" << std::endl;
                        return false;
                    }
                    const double standardDeviation =
                        std::sqrt(expectedProbability * (1.0 - expectedProbability) / nrShots);
                    const double allowedError = 0.005 + 7.0 * standardDeviation;
                    if (std::abs(expectedProbability - measuredProbability) > allowedError)
                    {
                        std::cout << "\nMeasurement distribution mismatch for " << nrQubits << " qubits, state "
                                  << basisState << ": exact " << expectedProbability << ", sampled "
                                  << measuredProbability << std::endl;
                        return false;
                    }
                    totalVariationDistance += std::abs(expectedProbability - measuredProbability);
                }
                totalVariationDistance *= 0.5;
                if (totalVariationDistance > 0.15)
                {
                    std::cout << "\nMeasurement total-variation distance is " << totalVariationDistance << " on "
                              << nrQubits << " qubits" << std::endl;
                    return false;
                }
            }
        }
        std::cout << '.';
    }

    std::cout << "\nSuccess" << std::endl;
    return true;
}

static bool TestExtStabilizerNewFeatures();
static bool TestExtStabilizerSampling();
static bool TestExtStabilizerMultiQubitGates();
static bool TestExtStabilizerKraus();

bool TestExtStabilizer()
{
    std::cout << "\nExtended Stabilizer tests" << std::endl;

    if (!TestExtStabilizerNonCliffordRotations())
        return false;
    if (!TestExtStabilizerLargerMixedCircuits())
        return false;
    if (!TestExtStabilizerClone())
        return false;
    if (!TestExtStabilizerCanonicalRotations())
        return false;
    if (!TestExtStabilizerApproximationPolicy())
        return false;
    if (!TestExtStabilizerApproximationDifferential())
        return false;
    if (!TestExtStabilizerApproximateMeasurements())
        return false;
    if (!TestExtStabilizerPackedBoundaryOracle())
        return false;
    if (!TestExtStabilizerPackedIndexReuse())
        return false;
    if (!TestExtStabilizerInterleavedDifferential())
        return false;
    if (!TestExtStabilizerLogicalBasisInvariance())
        return false;

    std::cout << "\nExtended Stabilizer random Clifford-circuit tests" << std::endl;

    const size_t nrTests = 100;
    const size_t maxQubits = 20;

    std::uniform_int_distribution gateDistr(0, 14);
    std::uniform_int_distribution nrGatesDistr(50, 100);
    std::uniform_int_distribution<int> pauliDistribution(0, 3);
    std::mt19937 circuitGenerator(0xC11FF04DU);

    for (size_t nrQubits = 2; nrQubits < maxQubits; ++nrQubits)
    {
        std::uniform_int_distribution qubitDistr(0, static_cast<int>(nrQubits) - 1);

        for (size_t t = 0; t < nrTests; ++t)
        {
            // Generate a fixed-seed circuit so failures can always be reproduced.
            ExtStabilizerCircuit circuit(nrGatesDistr(circuitGenerator));
            ConstructExtStabilizerCircuit(nrQubits, circuit, gateDistr, qubitDistr, circuitGenerator, 0.0);

            QC::ExtendedStabilizer extstabSim(nrQubits);
            QC::QubitRegister qubitRegister(nrQubits);

            ExecuteCircuit(qubitRegister, extstabSim, circuit);
            if (!CheckExtStabilizerInvariants(extstabSim, "Fixed-seed random Clifford circuit"))
                return false;

            for (size_t q = 0; q < nrQubits; ++q)
            {
                double p1 = qubitRegister.GetQubitProbability(q);
                double p2 = extstabSim.GetQubitProbability(q);
                if (!approxEqual(p1, p2, 1E-5))
                {
                    std::cout << std::endl
                              << "Probabilities are not equal for statevector and stabilizer simulator for " << nrQubits
                              << " qubits, values: " << p1 << ", " << p2 << std::endl;
                    return false;
                }
            }

            static constexpr char paulis[] = {'I', 'X', 'Y', 'Z'};
            std::string pauliStr(nrQubits, 'I');
            bool nonIdentity = false;
            for (size_t qubit = 0; qubit < nrQubits; ++qubit)
            {
                const int pauli = pauliDistribution(circuitGenerator);
                pauliStr[qubit] = paulis[pauli];
                nonIdentity = nonIdentity || pauli != 0;
            }
            if (!nonIdentity)
                pauliStr[t % nrQubits] = 'X';

            const auto expectedComplex = StatevectorPauliExpectation(qubitRegister, pauliStr);
            const auto exp1 = expectedComplex.real();
            const auto exp2 = extstabSim.ExpectationValue(pauliStr);
            if (!std::isfinite(exp1) || !std::isfinite(exp2) || std::abs(expectedComplex.imag()) > 1E-8 ||
                !approxEqual(exp1, exp2, 1E-7))
            {
                std::cout << std::endl
                          << "Expectation values are not equal for statevector and stabilizer simulator for "
                          << nrQubits << " qubits, values: " << exp1 << ", " << exp2 << std::endl;

                std::cout << "Pauli string: " << pauliStr << std::endl;

                return false;
            }
        }
        std::cout << '.';
    }

    std::cout << "\nSuccess" << std::endl;

    if (!TestExtStabilizerMeasurements())
        return false;

    return TestExtStabilizerNewFeatures() && TestExtStabilizerSampling() && TestExtStabilizerMultiQubitGates() &&
           TestExtStabilizerKraus();
}

static bool TestExtStabilizerNewFeatures()
{
    std::cout << "\nExtended Stabilizer new features (SetMultithreading, setToBasisState, getBasisStateProbability)"
              << std::endl;

    QC::ExtendedStabilizer sim(3);
    if (!sim.GetMultithreading())
    {
        std::cout << "Default multithreading state should be true" << std::endl;
        return false;
    }
    sim.SetMultithreading(false);
    if (sim.GetMultithreading())
    {
        std::cout << "SetMultithreading(false) failed" << std::endl;
        return false;
    }
    sim.SetMultithreading(true);

    sim.setToBasisState(std::vector<bool>{true, false, true});
    if (!approxEqual(sim.getBasisStateProbability(5), 1.0, 1E-9) ||
        !approxEqual(sim.getBasisStateProbability(std::vector<bool>{true, false, true}), 1.0, 1E-9) ||
        !approxEqual(sim.getBasisStateProbability(0), 0.0, 1E-9))
    {
        std::cout << "setToBasisState or getBasisStateProbability failed for computational basis state" << std::endl;
        return false;
    }

    sim.Reset(3);
    sim.ApplyH(0);
    sim.ApplyCX(1, 0);
    sim.ApplyCX(2, 0);

    if (!approxEqual(sim.getBasisStateProbability(0), 0.5, 1E-9) ||
        !approxEqual(sim.getBasisStateProbability(7), 0.5, 1E-9) ||
        !approxEqual(sim.getBasisStateProbability(1), 0.0, 1E-9))
    {
        std::cout << "getBasisStateProbability failed for GHZ state" << std::endl;
        return false;
    }

    // Numeric states never alias: higher bits than the register are impossible,
    // and qubits from 64 up are zero rather than repeating the low bits.
    if (sim.getBasisStateProbability(8) != 0.0 || sim.getBasisStateProbability(15) != 0.0)
    {
        std::cout << "getBasisStateProbability accepted a state outside the register" << std::endl;
        return false;
    }
    bool rejected = false;
    try
    {
        sim.setToBasisState(size_t(8));
    }
    catch (const std::invalid_argument &)
    {
        rejected = true;
    }
    if (!rejected)
    {
        std::cout << "setToBasisState accepted a state outside the register" << std::endl;
        return false;
    }

    QC::ExtendedStabilizer wide(100);
    const size_t lowAndTop = (size_t(1) << 63) | 1U;
    wide.setToBasisState(lowAndTop);
    std::vector<bool> expected(100, false);
    expected[0] = expected[63] = true;
    if (wide.GetQubitProbability(0) != 1.0 || wide.GetQubitProbability(63) != 1.0 ||
        wide.GetQubitProbability(64) != 0.0 || wide.GetQubitProbability(99) != 0.0 ||
        wide.getBasisStateProbability(lowAndTop) != 1.0 || wide.getBasisStateProbability(expected) != 1.0 ||
        wide.getBasisStateProbability(size_t(1)) != 0.0)
    {
        std::cout << "Numeric basis states above 64 qubits alias lower qubits" << std::endl;
        return false;
    }

    std::cout << "Success" << std::endl;
    return true;
}

static bool SameFrames(const std::vector<QC::ExtendedFrame> &left, const std::vector<QC::ExtendedFrame> &right)
{
    if (left.size() != right.size())
        return false;
    for (size_t frame = 0; frame < left.size(); ++frame)
    {
        const auto &a = left[frame];
        const auto &b = right[frame];
        if (a.amplitudes != b.amplitudes || a.signs != b.signs || a.GetNrQubits() != b.GetNrQubits())
            return false;
        for (size_t qubit = 0; qubit < a.GetNrQubits(); ++qubit)
            if (!(a.cliffordBasis.ImageX(qubit) == b.cliffordBasis.ImageX(qubit)) ||
                !(a.cliffordBasis.ImageZ(qubit) == b.cliffordBasis.ImageZ(qubit)))
                return false;
    }
    return true;
}

// Product of conditional qubit probabilities on a measured copy; this is the
// general path, used as the reference for the single-component support.
static double SequentialBasisStateProbability(const QC::ExtendedStabilizer &simulator, const std::vector<bool> &state)
{
    auto copy = simulator.Clone();
    double probability = 1.0;
    for (size_t qubit = 0; qubit < state.size(); ++qubit)
    {
        const double one = copy->GetQubitProbability(qubit);
        const double target = state[qubit] ? one : 1.0 - one;
        if (target <= 1E-15)
            return 0.0;
        probability *= target;
        copy->MeasureConditioned(qubit, state[qubit]);
    }
    return probability;
}

// Sampling must preserve the live and saved states and draw exactly what the
// same shots of sequential measurements from a restored copy draw, both for
// single basis states (affine support) and for superpositions (prepared observables).
static bool TestExtStabilizerSampling()
{
    std::cout << "\nExtended Stabilizer sampling tests" << std::endl;

    std::mt19937_64 rng(0x5A3D1E5ULL);
    std::mt19937 sampleGenerator(0x5A3D1E6U);
    size_t comparisons = 0, superpositions = 0, wide = 0;
    for (size_t nrQubits : {1, 2, 5, 31, 64, 65, 130, 257})
        for (int circuit = 0; circuit < 16; ++circuit)
        {
            QC::ExtendedStabilizer simulator(nrQubits);
            if (circuit % 4 == 3)
                simulator.SetApproximationPolicy(QC::ExtendedStabilizerApproximationPolicy::Approximate(1E-10, 8));
            size_t rotations = 0;
            for (size_t gate = 0; gate < 8 * nrQubits + 8; ++gate)
            {
                const size_t a = rng() % nrQubits;
                const size_t b = (a + 1 + rng() % std::max<size_t>(nrQubits - 1, 1)) % nrQubits;
                switch (rng() % 7)
                {
                case 0:
                    simulator.ApplyH(a);
                    break;
                case 1:
                    simulator.ApplyS(a);
                    break;
                case 2:
                    simulator.ApplyY(a);
                    break;
                case 3:
                case 4:
                    if (nrQubits > 1)
                        simulator.ApplyCX(a, b);
                    break;
                case 5:
                    // Odd circuits become superpositions of a few basis states.
                    if (circuit % 2 && rotations < 4 && rng() % 3 == 0)
                    {
                        const int code = RandomNonCliffordCode(sampleGenerator, nrQubits);
                        ApplyGate(simulator, code, static_cast<int>(a), static_cast<int>(b), 0.4 + 0.1 * circuit,
                                  static_cast<int>(nrQubits > 2 ? ThirdQubit(nrQubits, a, b) : 0));
                        ++rotations;
                    }
                    else
                        simulator.ApplySx(a);
                    break;
                default:
                    if (rng() % 4 == 0)
                        simulator.Measure(a);
                    break;
                }
            }
            const auto savedFrames = simulator.GetFrames();
            simulator.SaveState();
            simulator.ApplyH(rng() % nrQubits);
            const auto liveFrames = simulator.GetFrames();
            if (simulator.GetFrames().front().GetFrameSize() > 1)
                ++superpositions;

            std::vector<size_t> qubits;
            // Long repeated requests exercise bounded preparation and the
            // normalization of a previously observed deterministic outcome.
            const size_t width =
                circuit == 15 && nrQubits <= 65 ? 3 * nrQubits + 1 : 1 + rng() % std::min<size_t>(nrQubits + 3, 70);
            for (size_t bit = 0; bit < width; ++bit)
                qubits.push_back(rng() % nrQubits);
            if (width > 32)
                ++wide;
            const size_t shots = circuit == 13 ? 1 : 1 + rng() % 40;

            auto reference = simulator.Clone();
            const uint64_t seed = rng();
            simulator.SetSeed(seed);
            reference->SetSeed(seed);
            std::unordered_map<std::vector<bool>, size_t> expected;
            std::unordered_map<size_t, size_t> expectedPacked;
            reference->SaveState();
            for (size_t pass = 0; pass < 2; ++pass)
                for (size_t shot = 0; shot < shots; ++shot)
                {
                    reference->RestoreState();
                    std::vector<bool> outcome(qubits.size());
                    size_t packed = 0;
                    for (size_t bit = 0; bit < qubits.size(); ++bit)
                    {
                        outcome[bit] = reference->Measure(qubits[bit]);
                        if (outcome[bit] && bit < 64)
                            packed |= size_t(1) << bit;
                    }
                    if (pass == 0)
                        ++expected[outcome];
                    else
                        ++expectedPacked[packed];
                }

            const auto actual = simulator.SampleCountsMany(qubits, shots);
            bool packedMatches = true;
            if (qubits.size() <= 64)
                packedMatches = simulator.SampleCounts(qubits, shots) == expectedPacked;
            else
            {
                // Advance like the reference's second pass to keep the RNGs aligned.
                simulator.SampleCountsMany(qubits, shots);
                bool rejected = false;
                try
                {
                    simulator.SampleCounts(qubits, shots);
                }
                catch (const std::invalid_argument &)
                {
                    rejected = true;
                }
                if (!rejected)
                {
                    std::cout << "SampleCounts accepted an outcome wider than size_t" << std::endl;
                    return false;
                }
            }
            if (actual != expected || !packedMatches)
            {
                std::cout << "Sampled counts differ from sequential measurements for " << nrQubits
                          << " qubits, circuit " << circuit << std::endl;
                return false;
            }

            // Same RNG state afterwards: measuring identical states agrees.
            auto continued = simulator.Clone();
            reference->RestoreState();
            for (size_t qubit = 0; qubit < nrQubits; ++qubit)
                if (continued->Measure(qubit) != reference->Measure(qubit))
                {
                    std::cout << "Sampling advanced the RNG differently from sequential measurements" << std::endl;
                    return false;
                }

            if (!SameFrames(simulator.GetFrames(), liveFrames))
            {
                std::cout << "Sampling changed the live state" << std::endl;
                return false;
            }
            simulator.RestoreState();
            if (!SameFrames(simulator.GetFrames(), savedFrames))
            {
                std::cout << "Sampling changed the saved state" << std::endl;
                return false;
            }
            ++comparisons;

            if (nrQubits <= 5 && simulator.GetFrames().front().GetFrameSize() == 1)
            {
                double total = 0.0;
                for (size_t state = 0; state < (size_t(1) << nrQubits); ++state)
                {
                    std::vector<bool> bits(nrQubits);
                    for (size_t qubit = 0; qubit < nrQubits; ++qubit)
                        bits[qubit] = (state >> qubit) & 1U;
                    const double probability = simulator.getBasisStateProbability(bits);
                    total += probability;
                    if (!approxEqual(probability, SequentialBasisStateProbability(simulator, bits), 1E-12))
                    {
                        std::cout << "Basis-state probability differs from sequential conditioning" << std::endl;
                        return false;
                    }
                }
                if (!approxEqual(total, 1.0, 1E-12))
                {
                    std::cout << "Basis-state probabilities do not sum to one" << std::endl;
                    return false;
                }
            }
        }

    QC::ExtendedStabilizer edgeCases(3);
    bool rejected = false;
    try
    {
        edgeCases.SampleCounts({3}, 1);
    }
    catch (const std::out_of_range &)
    {
        rejected = true;
    }
    if (!rejected || !edgeCases.SampleCounts({}, 5).empty() || !edgeCases.SampleCountsMany({0}, 0).empty())
    {
        std::cout << "Sampling edge cases failed" << std::endl;
        return false;
    }

    std::cout << comparisons << " sampled selections (" << superpositions << " superpositions, " << wide
              << " wider than 32 bits)" << std::endl;
    std::cout << "Success" << std::endl;
    return true;
}

// U, CU, CRx/CRy/CRz, CP, CS, CSx, CH, CCX and CSwap are each applied as one
// Pauli sum plus Clifford basis updates. Compare with the statevector after
// every gate, at random angles and at angles where the gate is a Clifford.
// Permutation gates on basis states and Clifford angles must not grow the
// frame, and nothing may leave rounding residue on basis states.
static bool TestExtStabilizerMultiQubitGates()
{
    std::cout << "\nExtended Stabilizer multi-qubit gate tests" << std::endl;

    const double pi = std::acos(-1.0);
    std::mt19937_64 rng(0xC0FFEEULL);
    const auto angle = [&]() {
        switch (rng() % 4)
        {
        case 0:
            return double(int(rng() % 9) - 4) * 0.5 * pi; // Clifford angles, including 0
        case 1:
            return double(int(rng() % 9) - 4) * 0.25 * pi;
        default:
            return -4.0 + 8.0 * double(rng() % 100000) / 100000.0;
        }
    };

    const QC::Gates::HadamardGate<> hadamard;
    const QC::Gates::SGate<> phase;
    const QC::Gates::CNOTGate<> cnot;
    const QC::Gates::ControlledHadamardGate<> controlledHadamard;
    const QC::Gates::ControlledSquareRootNOTGate<> controlledSx;
    const QC::Gates::ControlledSquareRootNOTDagGate<> controlledSxDag;
    const QC::Gates::ToffoliGate<> toffoli;
    const QC::Gates::FredkinGate<> fredkin;

    size_t checks = 0;
    for (size_t nrQubits : {3, 4, 5})
        for (int circuit = 0; circuit < (nrQubits == 5 ? 8 : 24); ++circuit)
        {
            QC::QubitRegister<> reg(nrQubits);
            QC::ExtendedStabilizer sim(nrQubits);
            for (int step = 0; step < 10; ++step)
            {
                const size_t a = rng() % nrQubits;
                const size_t b = (a + 1 + rng() % (nrQubits - 1)) % nrQubits;
                switch (rng() % 4)
                {
                case 0:
                    sim.ApplyH(a);
                    reg.ApplyGate(hadamard, a);
                    break;
                case 1:
                    sim.ApplyS(a);
                    reg.ApplyGate(phase, a);
                    break;
                case 2:
                    sim.ApplyCX(a, b);
                    reg.ApplyGate(cnot, a, b);
                    break;
                default: {
                    const double theta = 0.2 + 0.1 * step;
                    sim.ApplyRy(a, theta);
                    reg.ApplyGate(QC::Gates::RyGate<>(theta), a);
                    break;
                }
                }
            }

            for (int step = 0; step < 12; ++step)
            {
                size_t q[3];
                q[0] = rng() % nrQubits;
                do
                    q[1] = rng() % nrQubits;
                while (q[1] == q[0]);
                do
                    q[2] = rng() % nrQubits;
                while (q[2] == q[0] || q[2] == q[1]);
                const double theta = angle(), phi = angle(), lambda = angle(), gamma = angle();
                const int gate = int(rng() % 13);
                switch (gate)
                {
                case 0:
                    sim.ApplyU(q[0], theta, phi, lambda);
                    reg.ApplyGate(QC::Gates::UGate<>(theta, phi, lambda), q[0]);
                    break;
                case 1:
                    sim.ApplyCU(q[0], q[1], theta, phi, lambda, gamma);
                    reg.ApplyGate(QC::Gates::ControlledUGate<>(theta, phi, lambda, gamma), q[0], q[1]);
                    break;
                case 2:
                    sim.ApplyCRx(q[0], q[1], theta);
                    reg.ApplyGate(QC::Gates::ControlledRxGate<>(theta), q[0], q[1]);
                    break;
                case 3:
                    sim.ApplyCRy(q[0], q[1], theta);
                    reg.ApplyGate(QC::Gates::ControlledRyGate<>(theta), q[0], q[1]);
                    break;
                case 4:
                    sim.ApplyCRz(q[0], q[1], theta);
                    reg.ApplyGate(QC::Gates::ControlledRzGate<>(theta), q[0], q[1]);
                    break;
                case 5:
                    sim.ApplyCP(q[0], q[1], lambda);
                    reg.ApplyGate(QC::Gates::ControlledPhaseShiftGate<>(lambda), q[0], q[1]);
                    break;
                case 6:
                    sim.ApplyCS(q[0], q[1]);
                    reg.ApplyGate(QC::Gates::ControlledPhaseShiftGate<>(0.5 * pi), q[0], q[1]);
                    break;
                case 7:
                    sim.ApplyCSdg(q[0], q[1]);
                    reg.ApplyGate(QC::Gates::ControlledPhaseShiftGate<>(-0.5 * pi), q[0], q[1]);
                    break;
                case 8:
                    sim.ApplyCSx(q[0], q[1]);
                    reg.ApplyGate(controlledSx, q[0], q[1]);
                    break;
                case 9:
                    sim.ApplyCSxDag(q[0], q[1]);
                    reg.ApplyGate(controlledSxDag, q[0], q[1]);
                    break;
                case 10:
                    sim.ApplyCH(q[0], q[1]);
                    reg.ApplyGate(controlledHadamard, q[0], q[1]);
                    break;
                case 11:
                    sim.ApplyCCX(q[0], q[1], q[2]);
                    reg.ApplyGate(toffoli, q[0], q[1], q[2]);
                    break;
                default:
                    sim.ApplyCSwap(q[0], q[1], q[2]);
                    reg.ApplyGate(fredkin, q[0], q[1], q[2]);
                    break;
                }
                ++checks;
                if (!CheckExtStabilizerState(reg, sim,
                                             "multi-qubit gate " + std::to_string(gate) + " on " +
                                                 std::to_string(nrQubits) + " qubits, circuit " +
                                                 std::to_string(circuit) + ", step " + std::to_string(step)))
                    return false;
            }
        }

    // Permutation gates map basis states to basis states exactly.
    for (size_t basis = 0; basis < 8; ++basis)
    {
        QC::ExtendedStabilizer sim(3);
        QC::QubitRegister<> reg(3);
        for (size_t qubit = 0; qubit < 3; ++qubit)
            if ((basis >> qubit) & 1U)
            {
                sim.ApplyX(qubit);
                reg.ApplyGate(QC::Gates::PauliXGate<>(), qubit);
            }
        for (int repeat = 0; repeat < 5; ++repeat)
        {
            sim.ApplyCCX(2, 0, 1);
            reg.ApplyGate(toffoli, 2, 0, 1);
            sim.ApplyCSwap(0, 1, 2);
            reg.ApplyGate(fredkin, 0, 1, 2);
            sim.ApplyCSx(1, 0);
            sim.ApplyCSxDag(1, 0);
        }
        if (sim.GetFrames().front().GetFrameSize() != 1 ||
            !CheckExtStabilizerState(reg, sim, "basis-state permutations"))
        {
            std::cout << "Permutation gates left " << sim.GetFrames().front().GetFrameSize()
                      << " components on a basis state" << std::endl;
            return false;
        }
    }

    // At Clifford angles the gates only update the basis.
    {
        QC::ExtendedStabilizer sim(3);
        QC::QubitRegister<> reg(3);
        for (size_t qubit = 0; qubit < 3; ++qubit)
        {
            sim.ApplyH(qubit);
            reg.ApplyGate(hadamard, qubit);
        }
        sim.ApplyCX(1, 0);
        reg.ApplyGate(cnot, 1, 0);
        sim.ApplyCU(2, 1, pi, 0.0, pi);
        reg.ApplyGate(QC::Gates::ControlledUGate<>(pi, 0.0, pi), 2, 1);
        sim.ApplyCP(0, 2, pi);
        reg.ApplyGate(QC::Gates::ControlledPhaseShiftGate<>(pi), 0, 2);
        sim.ApplyCRz(1, 0, pi);
        reg.ApplyGate(QC::Gates::ControlledRzGate<>(pi), 1, 0);
        sim.ApplyCRx(2, 0, 3.0 * pi);
        reg.ApplyGate(QC::Gates::ControlledRxGate<>(3.0 * pi), 2, 0);
        sim.ApplyCRy(0, 1, 2.0 * pi);
        reg.ApplyGate(QC::Gates::ControlledRyGate<>(2.0 * pi), 0, 1);
        sim.ApplyU(1, 0.5 * pi, 0.0, pi);
        reg.ApplyGate(QC::Gates::UGate<>(0.5 * pi, 0.0, pi), 1);
        sim.ApplyCP(1, 2, 4.0 * pi);
        reg.ApplyGate(QC::Gates::ControlledPhaseShiftGate<>(4.0 * pi), 1, 2);
        if (sim.GetFrames().front().GetFrameSize() != 1 || !CheckExtStabilizerState(reg, sim, "Clifford angles"))
        {
            std::cout << "Clifford-angle gates grew the frame to " << sim.GetFrames().front().GetFrameSize()
                      << " components" << std::endl;
            return false;
        }
    }

    // Invalid input is rejected before anything changes.
    {
        QC::ExtendedStabilizer sim(3);
        const auto rejects = [](auto apply) {
            try
            {
                apply();
            }
            catch (const std::invalid_argument &)
            {
                return true;
            }
            catch (const std::out_of_range &)
            {
                return true;
            }
            return false;
        };
        if (!rejects([&] { sim.ApplyCCX(0, 0, 1); }) || !rejects([&] { sim.ApplyCSwap(0, 1, 1); }) ||
            !rejects([&] { sim.ApplyCCX(0, 1, 3); }) || !rejects([&] { sim.ApplyCP(0, 0, 0.3); }) ||
            !rejects([&] { sim.ApplyCU(0, 1, std::nan(""), 0.0, 0.0); }) ||
            !rejects([&] { sim.ApplyU(3, 0.1, 0.2, 0.3); }) || sim.GetFrames().front().GetFrameSize() != 1)
        {
            std::cout << "Invalid multi-qubit gate input was not rejected" << std::endl;
            return false;
        }
    }

    std::cout << checks << " gate applications checked against the statevector" << std::endl;
    std::cout << "Success" << std::endl;
    return true;
}

static bool TestKrausAgainstStatevector()
{
    std::cout << "\nExtended Stabilizer Kraus trajectories against the statevector" << std::endl;
    using Matrix = Eigen::MatrixXcd;
    QC::QubitRegister<> reg(4);
    QC::ExtendedStabilizer sim(4);

    // Qubit 1 stays outside every map but is entangled with qubit 3. The physical targets
    // have coherences in the computational basis as well as in the moving Clifford basis.
    ApplyExtStabilizerTestGate(reg, sim, 16, 3, 0, .71);  // Ry
    ApplyExtStabilizerTestGate(reg, sim, 9, 1, 3);        // CX
    ApplyExtStabilizerTestGate(reg, sim, 0, 3);           // H
    ApplyExtStabilizerTestGate(reg, sim, 1, 3);           // S
    ApplyExtStabilizerTestGate(reg, sim, 16, 0, 0, .48);  // Ry
    ApplyExtStabilizerTestGate(reg, sim, 15, 2, 0, -.78); // Rx
    ApplyExtStabilizerTestGate(reg, sim, 11, 3, 0);       // CZ
    reg.SaveState();
    sim.SaveState();

    const auto check = [&](auto... qubits) {
        // A Fourier transform with column phases followed by complementary diagonal
        // filters. Shifting the second output cyclically also exercises the wire order.
        constexpr unsigned d = 1U << sizeof...(qubits);
        std::vector<Matrix> kraus{Matrix(d, d), Matrix(d, d)};
        for (unsigned row = 0; row < d; ++row)
            for (unsigned col = 0; col < d; ++col)
            {
                const double angle = (2. * std::acos(-1.) * row / d + .41) * col;
                const auto entry = std::polar(1. / std::sqrt(double(d)), angle);
                const double p = .1 + .8 * row / (d - 1);
                kraus[0](row, col) = std::sqrt(p) * entry;
                kraus[1]((row + 1) % d, col) = std::sqrt(1. - p) * entry;
            }

        for (bool incomplete : {false, true})
        {
            if (incomplete)
                kraus[0] *= .4;
            // Read the two squared norms independently. Draw on either side of the
            // normalized boundary to test the relative weights as well as both outputs.
            reg.RestoreState();
            const double w0 = reg.ApplyLocalMapNorm(kraus[0], qubits...);
            reg.RestoreState();
            const double w1 = reg.ApplyLocalMapNorm(kraus[1], qubits...);
            const double boundary = w0 / (w0 + w1);
            for (double draw : {boundary - 1E-6, boundary + 1E-6})
            {
                reg.RestoreState();
                sim.RestoreState();
                const size_t expected = reg.ApplyKrausOperator(kraus, draw, qubits...);
                const size_t actual = sim.ApplyKrausOperator(kraus, draw, qubits...);
                const auto context = std::to_string(sizeof...(qubits)) +
                                     (incomplete ? "-qubit incomplete Kraus family" : "-qubit Kraus channel");
                if (expected != size_t(draw > boundary) || actual != expected)
                {
                    std::cout << context << " at draw " << draw << " chose " << actual << ", statevector chose "
                              << expected << std::endl;
                    return false;
                }
                if (!CheckExtStabilizerState(reg, sim, context))
                    return false;
            }
        }

        reg.RestoreState();
        sim.RestoreState();
        sim.SetSeed(0x413DULL);
        auto replay = sim.Clone();
        std::mt19937_64 engine(0x413DULL);
        std::uniform_real_distribution<double> uniform(0., 1.);
        for (int step = 0; step < 8; ++step)
        {
            const auto expected = reg.ApplyKrausOperator(kraus, uniform(engine), qubits...);
            if (sim.ApplyKrausOperatorSeeded(kraus, qubits...) != expected ||
                replay->ApplyKrausOperatorSeeded(kraus, qubits...) != expected ||
                !SameFrames(sim.GetFrames(), replay->GetFrames()) ||
                !CheckExtStabilizerState(reg, sim, "Seeded Kraus trajectory"))
            {
                std::cout << "Seeded Kraus trajectories diverged at step " << step << std::endl;
                return false;
            }
        }
        return true;
    };
    return check(3) && check(3, 0) && check(2, 0, 3);
}

static bool TestRandomKrausTrajectories()
{
    std::mt19937_64 rng(0x67C21A9ULL);
    std::uniform_real_distribution<double> uniform(0., 1.);
    for (unsigned trial = 0; trial < 12; ++trial)
    {
        QC::QubitRegister<> reg(4);
        QC::ExtendedStabilizer sim(4);
        std::array<size_t, 4> q{0, 1, 2, 3};
        // Start with a sparse or a full frame, then rotate its basis.
        const size_t active = 1 + trial % q.size();
        for (size_t wire = 0; wire < active; ++wire)
        {
            ApplyExtStabilizerTestGate(reg, sim, 16, wire, 0, 2. * uniform(rng));
            ApplyExtStabilizerTestGate(reg, sim, 17, wire, 0, 3. * uniform(rng));
        }
        for (int step = 0; step < 16; ++step)
        {
            std::shuffle(q.begin(), q.end(), rng);
            constexpr std::array gates{0, 1, 9, 10, 11, 13}; // H, S, CX, CY, CZ, iSWAP
            ApplyExtStabilizerTestGate(reg, sim, gates[rng() % gates.size()], q[0], q[1]);
        }

        // Continue the same trajectory after each draw. These incomplete families
        // have three dense complex branches, so target coherences affect the weights.
        auto compiledReg = reg.Clone();
        auto compiledSim = sim.Clone();
        const auto step = [&](auto... wires) {
            constexpr unsigned d = 1U << sizeof...(wires);
            std::vector<Eigen::MatrixXcd> ops(3);
            for (auto &op : ops)
            {
                op.resize(d, d);
                for (Eigen::Index i = 0; i < op.size(); ++i)
                    op(i) = std::complex<double>{uniform(rng) - .5, uniform(rng) - .5} / (2. * d);
            }
            const double draw = uniform(rng);
            const auto expected = reg.ApplyKrausOperator(ops, draw, wires...);
            const auto actual = sim.ApplyKrausOperator(ops, draw, wires...);
            const auto context =
                "Random Kraus trial " + std::to_string(trial) + ", arity " + std::to_string(sizeof...(wires));
            if (actual != expected)
            {
                std::cout << context << " chose " << actual << ", statevector chose " << expected << std::endl;
                return false;
            }
            const QC::CompiledKraus channel(ops);
            if (compiledReg->ApplyKrausOperator(channel, draw, wires...) != expected ||
                compiledSim->ApplyKrausOperator(channel, draw, wires...) != expected)
            {
                std::cout << context << " chose a different compiled branch" << std::endl;
                return false;
            }
            return CheckExtStabilizerState(reg, sim, context) &&
                   QC::CompiledKrausTests::SameVector(reg, *compiledReg, context, 1E-10) &&
                   CheckExtStabilizerState(reg, *compiledSim, context + " compiled");
        };
        if (!step(q[0]) || !step(q[3], q[0]) || !step(q[1], q[3], q[0]))
            return false;
    }
    return true;
}

static bool TestKrausNoiseChannels()
{
    using Matrix = Eigen::MatrixXcd;
    const Matrix id = Matrix::Identity(2, 2);
    const Matrix x = QC::Gates::PauliXGate<>().getRawOperatorMatrix();
    const Matrix y = QC::Gates::PauliYGate<>().getRawOperatorMatrix();
    const Matrix z = QC::Gates::PauliZGate<>().getRawOperatorMatrix();
    const Matrix p0 = (id + z) / 2., p1 = (id - z) / 2., jump = x * p1;
    const std::vector<Matrix> damping{p0 + .8 * p1, .6 * jump}, reset{p0, jump};
    const std::vector<Matrix> depolarizing{std::sqrt(.7) * id, std::sqrt(.1) * x, std::sqrt(.1) * y, std::sqrt(.1) * z};

    // Both occupied labels are entangled GHZ states. A jump on one wire
    // combines the pair exactly as a forced Z measurement followed by X.
    QC::QubitRegister<> reg(3);
    QC::ExtendedStabilizer sim(3);
    ApplyExtStabilizerTestGate(reg, sim, 0, 0);
    ApplyExtStabilizerTestGate(reg, sim, 9, 1, 0);
    ApplyExtStabilizerTestGate(reg, sim, 9, 2, 0);
    ApplyExtStabilizerTestGate(reg, sim, 17, 0, 0, .37);
    sim.SaveState();
    reg.SaveState();
    const auto check = [&](const std::vector<Matrix> &ops, const char *name, double draw, size_t expected,
                           size_t labels) {
        sim.RestoreState();
        reg.RestoreState();
        if (sim.ApplyKrausOperator(ops, draw, 0) != expected || reg.ApplyKrausOperator(ops, draw, 0) != expected ||
            sim.GetFrames().front().GetFrameSize() != labels || !CheckExtStabilizerState(reg, sim, name))
        {
            std::cout << name << " failed at draw " << draw << " with " << sim.GetFrames().front().GetFrameSize()
                      << " labels, expected " << labels << std::endl;
            return false;
        }
        return true;
    };
    for (size_t i = 0; i < 4; ++i)
        if (!check(depolarizing, "Depolarizing", i == 0 ? .35 : .65 + .1 * double(i), i, 2))
            return false;

    // The jump weight is .36 * .5. The reset branches have equal weights.
    if (!check(damping, "Amplitude damping", .819999, 0, 2) || !check(damping, "Amplitude damping", .820001, 1, 1))
        return false;
    sim.RestoreState();
    if (!sim.MeasureConditioned(0, true))
        return false;
    sim.ApplyX(0);
    if (!CheckExtStabilizerState(reg, sim, "Damping jump by projection") || !check(reset, "Reset to zero", .25, 0, 1) ||
        !check(reset, "Reset to zero", .75, 1, 1))
        return false;

    // Each jump removes one independent label bit in this moving basis.
    sim.Reset(12);
    for (size_t q = 0; q < 12; ++q)
    {
        sim.ApplyRy(q, .41 + .017 * double(q));
        sim.ApplyH(q);
    }
    for (size_t q = 0; q < 12; ++q)
        if (sim.ApplyKrausOperator(damping, .999, q) != 1 ||
            sim.GetFrames().front().GetFrameSize() != (size_t{1} << (11 - q)))
        {
            std::cout << "Damping jump did not compact the frame at wire " << q << std::endl;
            return false;
        }
    return true;
}

template <class... Wires> static bool TestCorrelatedKraus(Wires... wires)
{
    using Matrix = Eigen::MatrixXcd;
    using Family = std::vector<Matrix>;
    constexpr size_t d = size_t{1} << sizeof...(Wires);
    static_assert(d == 4 || d == 8);
    const auto products = [](const Family &factors) {
        Family result{Matrix::Identity(1, 1)};
        for (size_t q = 0; q < sizeof...(Wires); ++q)
        {
            Family next;
            for (const auto &high : factors)
                for (const auto &low : result)
                    next.push_back(Eigen::kroneckerProduct(high, low).eval());
            result.swap(next);
        }
        return result;
    };
    const Matrix id = Matrix::Identity(2, 2);
    auto noise =
        products({id, QC::Gates::PauliXGate<>().getRawOperatorMatrix(),
                  QC::Gates::PauliYGate<>().getRawOperatorMatrix(), QC::Gates::PauliZGate<>().getRawOperatorMatrix()});
    // The squared numerators sum to 64. Each value of the third Pauli
    // permutes the low two Paulis' weights, keeping every cut dyadic.
    const auto amplitude = [=](size_t k) {
        constexpr int numerators[] = {3, 2, 1, 1, 2, 3, 2, 1, 1, 2, 3, 2, 2, 2, 1, 2};
        return numerators[(k & 15) ^ (k >> 4)] / (2. * d);
    };
    for (size_t k = 0; k < noise.size(); ++k)
        noise[k] *= amplitude(k);

    // Both no-jump diagonals have minimum entry above 1/2, even .8^3.
    Matrix jump = Matrix::Zero(2, 2), stay = id;
    jump(0, 1) = .6;
    stay(1, 1) = .8;
    auto damping = products({stay, jump});
    Family correlated(d == 4 ? 3 : 2, Matrix::Zero(d, d));
    if constexpr (d == 4)
    {
        // A diagonal no-jump operator, a partial permutation and a single transition.
        correlated[0].diagonal() << 1., .8, std::complex<double>(0., .6), .5;
        correlated[1](0, 1) = .6;
        correlated[1](3, 2) = std::complex<double>(0., .8);
        correlated[2](1, 3) = std::sqrt(.75);
    }
    else
    {
        // Parity adds a Z0 Z1 Z2 term to the first effect. The linear part
        // distinguishes all three target positions in the Walsh transform.
        for (unsigned c = 0; c < d; ++c)
        {
            const bool odd = (c ^ (c >> 1) ^ (c >> 2)) & 1U;
            const double p = (odd ? .375 : .625) + c / 64.;
            correlated[0](c, c) = std::sqrt(p);
            correlated[1](c, c) = std::polar(std::sqrt(1. - p), .31 * c);
        }
    }

    for (bool diagonal : {true, false})
    {
        // Wire 3 is the low matrix bit. Wire 1 is always an entangled spectator.
        // H changes each target Z image from diagonal to flipping.
        QC::ExtendedStabilizer sim(4);
        QC::QubitRegister<> reg(4);
        ApplyExtStabilizerTestGate(reg, sim, 16, 3, 0, .97);
        ApplyExtStabilizerTestGate(reg, sim, 15, 0, 0, -.81);
        if constexpr (d == 8)
        {
            ApplyExtStabilizerTestGate(reg, sim, 16, 2, 0, .61);
            ApplyExtStabilizerTestGate(reg, sim, 16, 1, 0, .45);
            ApplyExtStabilizerTestGate(reg, sim, 17, 0, 0, .37);
        }
        ApplyExtStabilizerTestGate(reg, sim, 9, 2, 3);
        ApplyExtStabilizerTestGate(reg, sim, 9, 1, 0);
        if (!diagonal)
            (ApplyExtStabilizerTestGate(reg, sim, 0, wires), ...);
        sim.SaveState();
        reg.SaveState();
        const auto check = [&](const Family &ops, size_t k, double draw, double referenceDraw, const char *context) {
            sim.RestoreState();
            reg.RestoreState();
            if (sim.ApplyKrausOperator(ops, draw, wires...) != k ||
                reg.ApplyKrausOperator(ops, referenceDraw, wires...) != k ||
                !CheckExtStabilizerState(reg, sim, context))
            {
                std::cout << context << " failed at arity " << sizeof...(wires) << ", branch " << k << ", draw " << draw
                          << std::endl;
                return false;
            }
            return true;
        };
        // Exercise the fast path away from cuts. For pairs also check both
        // endpoints, using the midpoint for the reference to avoid norm roundoff.
        double cut = 0.;
        for (size_t k = 0; k < noise.size(); ++k)
        {
            const double next = cut + amplitude(k) * amplitude(k);
            const double middle = (cut + next) / 2.;
            if (!check(noise, k, middle, middle, "Pauli midpoint"))
                return false;
            if constexpr (d == 4)
                if (!check(noise, k, cut, middle, "Pauli lower cut") ||
                    !check(noise, k, std::nextafter(next, 0.), middle, "Pauli upper cut"))
                    return false;
            cut = next;
        }
        for (const auto *ops : {&damping, &correlated})
        {
            cut = 0.;
            for (size_t k = 0; k < ops->size(); ++k)
            {
                reg.RestoreState();
                const double next = cut + reg.ApplyLocalMapNorm((*ops)[k], wires...);
                for (double draw : {cut + 1E-7, next - 1E-7})
                    if (!check(*ops, k, draw, draw, ops == &damping ? "Product damping" : "Correlated filters"))
                        return false;
                cut = next;
            }
        }

        sim.RestoreState();
        reg.RestoreState();
        sim.SetSeed(7123);
        auto explicitDraw = sim.Clone();
        std::mt19937_64 engine(7123);
        std::uniform_real_distribution<double> uniform(0., 1.);
        for (int step = 0; step < 15; ++step)
        {
            const auto &ops = step % 3 == 0 ? damping : step % 3 == 1 ? correlated : noise;
            const double draw = uniform(engine);
            const size_t k = reg.ApplyKrausOperator(ops, draw, wires...);
            if (sim.ApplyKrausOperatorSeeded(ops, wires...) != k ||
                explicitDraw->ApplyKrausOperator(ops, draw, wires...) != k ||
                !SameFrames(sim.GetFrames(), explicitDraw->GetFrames()) ||
                !CheckExtStabilizerState(reg, sim, "Correlated seeded trajectory"))
                return false;
        }

        // Warm the cache, then invalidate an unselected matrix. Reshaping
        // preserves all bytes, so validating coefficients alone is insufficient.
        for (bool reshape : {true, false})
        {
            sim.ApplyKrausOperator(noise, .01, wires...);
            const auto before = sim.GetFrames();
            const Matrix last = noise.back();
            if (reshape)
                noise.back().resize(d / 2, d * 2);
            else
                noise.back()(d - 1, d - 1) = std::numeric_limits<double>::quiet_NaN();
            try
            {
                sim.ApplyKrausOperator(noise, .01, wires...);
                std::cout << "Cached Kraus family accepted a malformed final matrix" << std::endl;
                return false;
            }
            catch (const std::invalid_argument &)
            {
                if (!SameFrames(before, sim.GetFrames()))
                    return false;
            }
            noise.back() = last;
        }

        // Reuse the same matrices in place. Reducing the no-jump weight
        // moves draw .2 into the second branch for both input states.
        const auto noJump = correlated[0];
        correlated[0] *= .1;
        if (!check(correlated, 1, .2, .2, "Mutated filter family"))
            return false;
        correlated[0] = noJump;

        // At exactly 1/2 the draw lies inside a nonzero interval too small
        // to represent even as a double probability.
        const auto original = noise;
        for (auto &op : noise)
            op.setZero();
        noise[0].setIdentity();
        noise[1] = 1E-200 * original[9];
        noise[2].setIdentity();
        if (!check(noise, 1, .5, .5, "Mutated tiny Pauli interval"))
            return false;
        noise = original;
    }
    return true;
}

static bool TestKrausConditioning()
{
    using Matrix = Eigen::MatrixXcd;
    using Policy = QC::ExtendedStabilizerApproximationPolicy;
    QC::ExtendedStabilizer sim(2);
    sim.ApplyRy(0, .2);
    sim.SetApproximationPolicy(Policy::Approximate(0., 1));
    sim.SetApproximationPolicy(Policy::Exact()); // Keep the prior error, allow T to grow the frame.
    sim.ApplyH(1);
    sim.SaveState();
    const auto stats = sim.GetApproximationStatistics();
    const Matrix t = QC::Gates::TGate<>().getRawOperatorMatrix();
    Matrix filter = Matrix::Identity(2, 2);
    filter(1, 1) = .8;
    for (double scale : {.5, 1E-200, 1E200})
    {
        sim.RestoreState();
        sim.ApplyKrausOperator({scale * t}, .5, 1);
        if (!(stats.traceDistanceErrorBound > 0. && stats.traceDistanceErrorBound < 1.) ||
            !SameApproximationStatistics(stats, sim.GetApproximationStatistics()) ||
            !approxEqual(sim.ExpectationValue("IY"), std::sqrt(.5), 1E-12))
        {
            std::cout << "A scaled T changed the prior error bound or missed the relative phase" << std::endl;
            return false;
        }
        sim.ApplyKrausOperator({scale * filter}, .5, 1);
        if (sim.GetApproximationErrorBound() != 1.)
        {
            std::cout << "A state-dependent filter did not account for prior pruning" << std::endl;
            return false;
        }
    }

    // The q1=1 terms nearly cancel after conditioning on q0=0. Pruning at
    // that point would erase them before q1=1 is selected by the full map.
    QC::ExtendedStabilizer projected(3, Policy::Approximate(.05));
    projected.ApplyRy(0, 1.55);
    projected.ApplyRy(1, .9);
    projected.ApplyCZ(0, 1);
    projected.ApplyH(0);
    projected.ApplyH(2);
    Matrix jump = Matrix::Zero(8, 8);
    jump(5, 2) = 1.;
    projected.ApplyKrausOperator({jump}, .5, 0, 1, 2);
    if (projected.GetApproximationStatistics().pruningEvents != 0 ||
        projected.GetFrames().front().GetFrameSize() != 1 || projected.getBasisStateProbability(5) != 1.)
    {
        std::cout << "Three-wire Kraus projection pruned an intermediate state" << std::endl;
        return false;
    }
    return true;
}

static bool TestKrausBoundaries()
{
    using Matrix = Eigen::MatrixXcd;
    const Matrix id = Matrix::Identity(2, 2), zero = Matrix::Zero(2, 2);
    const Matrix x = QC::Gates::PauliXGate<>().getRawOperatorMatrix();
    Matrix p1 = zero;
    p1(1, 1) = 1.;
    const Matrix p0 = id - p1;

    // A strict cumulative comparison skips empty intervals, even when
    // the interval containing the draw is too small to add to its neighbor.
    const auto boundary = [](const std::vector<Matrix> &ops, double draw, size_t index) {
        QC::ExtendedStabilizer frame(1);
        QC::QubitRegister<> reference(1);
        return frame.ApplyKrausOperator(ops, draw, 0) == index && reference.ApplyKrausOperator(ops, draw, 0) == index &&
               CheckExtStabilizerState(reference, frame, "Kraus boundary");
    };
    Matrix extreme = zero;
    extreme(0, 0) = 1E-300;
    extreme(1, 1) = 1E300;
    if (!boundary({zero, id, x, zero}, 0., 1) || !boundary({zero, id, x, zero}, .5, 2) ||
        !boundary({id, 1E-200 * x, id}, .5, 1) || !boundary({extreme}, 0., 0) ||
        !boundary({1E300 * id, 1E300 * x}, std::nextafter(1., 0.), 1))
    {
        std::cout << "Kraus branch boundary or scaling failed" << std::endl;
        return false;
    }

    QC::ExtendedStabilizer tiny(1);
    tiny.ApplyRy(0, 2E-200);
    if (tiny.ApplyKrausOperator({p1, p0}, 0., 0) != 0 || tiny.GetQubitProbability(0) != 1.)
    {
        std::cout << "Lost a populated Kraus branch below the squared-norm range" << std::endl;
        return false;
    }

    // Removing |00> from |++> leaves labels proportional to (3,-1,-1,-1).
    // Their rounded sum must not create a selectable |00> at draw zero.
    QC::ExtendedStabilizer projected(2);
    projected.ApplyH(0);
    projected.ApplyH(1);
    Matrix ket00 = Matrix::Zero(4, 4);
    ket00(0, 0) = 1.;
    const Matrix complement = Matrix::Identity(4, 4) - ket00;
    projected.ApplyKrausOperator({complement}, 0., 0, 1);
    if (projected.ApplyKrausOperator({ket00, complement}, 0., 0, 1) != 1)
    {
        std::cout << "Repeated Kraus projection selected an eliminated outcome" << std::endl;
        return false;
    }

    // One matrix entry projects the Bell pair and maps |101> to |010>.
    QC::ExtendedStabilizer wide(130);
    wide.ApplyH(129);
    wide.ApplyCX(65, 129);
    Matrix jump = Matrix::Zero(8, 8);
    jump(2, 5) = std::complex<double>(0., .5);
    wide.ApplyKrausOperator({jump}, 0., 65, 2, 129);
    if (wide.GetQubitProbability(65) != 0. || wide.GetQubitProbability(129) != 0. ||
        wide.GetQubitProbability(2) != 1. || wide.GetFrames().front().GetFrameSize() != 1)
    {
        std::cout << "Wide three-qubit Kraus projection or wire order failed" << std::endl;
        return false;
    }

    // The same transition on four labels. Its weight underflows in double,
    // but draw zero picks it and leaves the entangled spectator on wire 70 set.
    wide.Reset(130);
    wide.ApplyRy(129, 2E-200);
    wide.ApplyCX(65, 129);
    wide.ApplyCX(70, 129);
    wide.ApplyH(2);
    wide.ApplyRz(2, .37);
    if (wide.GetFrames().front().GetFrameSize() != 4 ||
        wide.ApplyKrausOperator({jump, Matrix::Identity(8, 8)}, 0., 65, 2, 129) != 0 ||
        wide.GetFrames().front().GetFrameSize() != 1 || !approxEqual(wide.GetQubitProbability(70), 1., 1E-12) ||
        !approxEqual(wide.GetQubitProbability(65), 0., 1E-12) ||
        !approxEqual(wide.GetQubitProbability(129), 0., 1E-12) || !approxEqual(wide.GetQubitProbability(2), 1., 1E-12))
    {
        std::cout << "Lost a tiny three-wire jump or its entangled spectator" << std::endl;
        return false;
    }

    return true;
}

// Maestro supplies its own draws. Explicit trajectories must leave the native
// measurement stream exactly where it was, even for measurement-based jumps.
static bool TestExplicitKrausRandomStream()
{
    using Matrix = Eigen::MatrixXcd;
    QC::ExtendedStabilizer sim(1), control(1);
    // No configured seed: a clone gives us a control at the exact same
    // random position. A deterministic native step still draws once, and
    // an explicit step must neither draw nor replace the backend's seed.
    auto peer = sim.Clone();
    const Matrix identity = Matrix::Identity(2, 2);
    const std::vector<Matrix> bitFlip{identity, QC::Gates::PauliXGate<>().getRawOperatorMatrix()};
    sim.ApplyKrausOperator(bitFlip, .9, 0);
    sim.ApplyKrausOperatorSeeded({identity}, 0);
    peer->ApplyH(0);
    peer->Measure(0);
    for (unsigned i = 0; i < 16; ++i)
        if (sim.ApplyKrausOperatorSeeded(bitFlip, 0) != peer->ApplyKrausOperatorSeeded(bitFlip, 0))
        {
            std::cout << "Unseeded Kraus steps shifted the native random stream" << std::endl;
            return false;
        }

    for (uint64_t seed : {uint64_t(0), uint64_t(1) << 63})
    {
        sim.SetSeed(seed);
        control.SetSeed(seed);
        std::mt19937_64 expected(seed);
        std::uniform_real_distribution<double> uniform(0., 1.);
        const auto compareStream = [&] {
            sim.Reset(1);
            control.Reset(1);
            sim.ApplyH(0);
            control.ApplyH(0);
            sim.SaveState();
            control.SaveState();
            auto clone = sim.Clone();
            for (int shot = 0; shot < 16; ++shot)
            {
                sim.RestoreState();
                control.RestoreState();
                clone->RestoreState();
                const bool bit = uniform(expected) < .5;
                if (control.Measure(0) != bit || sim.Measure(0) != bit || clone->Measure(0) != bit)
                {
                    std::cout << "Native measurement stream diverged at seed " << seed << ", shot " << shot
                              << std::endl;
                    return false;
                }
            }
            return true;
        };
        const auto check = [&](auto... wires) {
            constexpr unsigned d = 1U << sizeof...(wires);
            const Matrix id = Matrix::Identity(d, d);
            Matrix jump = Matrix::Zero(d, d), projection = jump, x = jump, filter = id;
            jump(0, d - 1) = 1.;
            projection(0, 0) = 1.;
            for (unsigned col = 0; col < d; ++col)
                x(col ^ 1U, col) = 1.;
            filter(0, 0) = .6;
            sim.Reset(3);
            (sim.ApplyH(wires), ...);
            if (sim.ApplyKrausOperator({jump, id}, .05, wires...) != 0)
                return false;
            (sim.ApplyH(wires), ...);
            if (sim.ApplyKrausOperator({projection, id}, .05, wires...) != 0 ||
                sim.ApplyKrausOperator({id, x}, .8, wires...) != 1)
                return false;
            (sim.ApplyH(wires), ...);
            sim.ApplyKrausOperator({filter}, .25, wires...);
            return compareStream();
        };
        // Consume a known prefix before checking that each reset continues it.
        if (!compareStream() || !check(2) || !check(2, 0) || !check(2, 0, 1))
            return false;
    }
    return true;
}

static bool TestExtStabilizerKraus()
{
    if (!TestKrausAgainstStatevector() || !TestRandomKrausTrajectories() || !TestKrausNoiseChannels() ||
        !TestCorrelatedKraus(3, 0) || !TestCorrelatedKraus(3, 2, 0) || !TestKrausConditioning() ||
        !TestKrausBoundaries() || !TestExplicitKrausRandomStream() ||
        !QC::CompiledKrausTests::Run<QC::ExtendedStabilizer>(CheckExtStabilizerState))
        return false;
    using Matrix = Eigen::MatrixXcd;
    const Matrix id = Matrix::Identity(2, 2), zero = Matrix::Zero(2, 2);
    const Matrix x = QC::Gates::PauliXGate<>().getRawOperatorMatrix();
    Matrix p1 = zero;
    p1(1, 1) = 1.;
    const Matrix p0 = id - p1;
    QC::ExtendedStabilizer capped(2, QC::ExtendedStabilizerApproximationPolicy::Approximate(0., 1));
    Matrix scaledH(2, 2);
    scaledH << .5, .5, .5, -.5;
    capped.ApplyKrausOperator({scaledH, scaledH}, .4, 1);
    Matrix split = zero;
    split(0, 0) = 2.;
    split(1, 0) = 1.;
    // The full first weight is five. Pruning it in advance would move
    // the boundary from 5/6 to 4/5. Only the chosen image incurs a loss.
    if (capped.ApplyKrausOperator({split, id}, .82, 0) != 0 || capped.GetQubitProbability(1) != .5 ||
        capped.GetApproximationStatistics().pruningEvents != 1 ||
        !approxEqual(capped.GetApproximationErrorBound(), std::sqrt(.2), 1E-12))
    {
        std::cout << "Kraus pruning changed a weight or a scaled Clifford" << std::endl;
        return false;
    }
    const auto before = capped.GetFrames();
    const auto statistics = capped.GetApproximationStatistics();
    capped.SetSeed(3511);
    Matrix invalid = id;
    invalid(1, 0) = std::numeric_limits<double>::infinity();
    const auto rejects = [&](auto exception, auto call) {
        try
        {
            call();
        }
        catch (const decltype(exception) &)
        {
            return SameFrames(before, capped.GetFrames()) &&
                   SameApproximationStatistics(statistics, capped.GetApproximationStatistics());
        }
        return false;
    };
    const std::invalid_argument bad("");
    if (!rejects(bad, [&] { capped.ApplyKrausOperator({}, 0., 0); }) ||
        !rejects(bad, [&] { capped.ApplyKrausOperator({id, Matrix::Identity(4, 4)}, 0., 0); }) ||
        !rejects(bad, [&] { capped.ApplyKrausOperatorSeeded({id, invalid}, 0); }) ||
        !rejects(bad, [&] { capped.ApplyKrausOperator({id}, 1., 0); }) ||
        !rejects(bad, [&] { capped.ApplyKrausOperator({id}, std::numeric_limits<double>::quiet_NaN(), 0); }) ||
        !rejects(bad, [&] { capped.ApplyKrausOperatorSeeded({Matrix::Identity(8, 8)}, 0, 1, 0); }) ||
        !rejects(std::out_of_range(""), [&] { capped.ApplyKrausOperatorSeeded({id}, 2); }) ||
        !rejects(std::domain_error(""), [&] { capped.ApplyKrausOperatorSeeded({zero, p1}, 0); }))
    {
        std::cout << "Invalid or impossible Kraus operation changed the frame or statistics" << std::endl;
        return false;
    }
    capped.ApplyKrausOperator({.5 * id, p1}, 0., 0);
    if (!SameApproximationStatistics(statistics, capped.GetApproximationStatistics()))
        return false;
    std::mt19937_64 engine(3511);
    std::uniform_real_distribution<double> uniform(0., 1.);
    for (unsigned i = 0; i < 16; ++i)
        if (capped.ApplyKrausOperatorSeeded({id, x}, 0) != size_t(uniform(engine) >= .5))
        {
            std::cout << "Kraus calls consumed the wrong number of random draws" << std::endl;
            return false;
        }
    capped.ApplyKrausOperator({p0, p1}, .1, 0);
    if (capped.GetApproximationErrorBound() != 1.)
    {
        std::cout << "Kraus conditioning did not account for earlier pruning" << std::endl;
        return false;
    }
    std::cout << "Success" << std::endl;
    return true;
}
