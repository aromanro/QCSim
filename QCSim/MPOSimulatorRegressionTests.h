#pragma once

#include "MPOSimulator.h"
#include "QuantumGate.h"

#include <iostream>
#include <numeric>
#include <tuple>
#include <type_traits>
#include <vector>

namespace QC
{
namespace MPORegression
{

using Simulator = TensorNetworks::MPOSimulator;
using Implementation = TensorNetworks::MPOSimulatorImpl;
using Interface = TensorNetworks::MPOSimulatorInterface;
using Matrix = Interface::MatrixClass;
using Index = Interface::IndexType;

inline void Require(bool condition, const char *message)
{
    if (!condition)
        throw std::runtime_error(message);
}

inline void Close(const Matrix &actual, const Matrix &expected, const char *message)
{
    Require(actual.rows() == expected.rows() && actual.cols() == expected.cols() && actual.allFinite() &&
                (actual - expected).norm() < 1E-10,
            message);
}

inline void Close(std::complex<double> actual, std::complex<double> expected, const char *message)
{
    Require(std::isfinite(actual.real()) && std::isfinite(actual.imag()) && std::abs(actual - expected) < 1E-10,
            message);
}

template <class Exception, class Func> void Throws(Func &&operation, const char *message)
{
    try
    {
        operation();
    }
    catch (const Exception &)
    {
        return;
    }
    throw std::runtime_error(message);
}

template <class Sim> void CheckStaleEnvironments()
{
    Sim mpo(3);
    Gates::CNOTGate<> cnot;
    mpo.ApplyGate(Gates::RyGate<>(2. * std::asin(std::sqrt(0.1))), 0);
    mpo.ApplyGate(cnot, 1, 0);
    mpo.ApplyGate(cnot, 2, 1);
    const Matrix expected = mpo.getUnnormalizedDensityMatrix();
    Matrix first = Matrix::Identity(2, 2), second = first;
    first(1, 1) = std::sqrt(0.1);
    second(0, 0) = std::sqrt(0.1);
    // On sqrt(.9)|000> + sqrt(.1)|111>, each pair multiplies both
    // amplitudes by the same scalar. Conditional normalization cancels it.
    for (int i = 0; i < 40; ++i)
    {
        mpo.ApplyOperatorAndNormalize(Gates::SingleQubitGate<>(first), 1);
        mpo.ApplyOperatorAndNormalize(Gates::SingleQubitGate<>(second), 0);
    }
    Close(mpo.getUnnormalizedDensityMatrix(), expected, "Filter pairs changed the reference state");
    const auto snapshot = mpo.getState();
    mpo.ApplyGate(Gates::TwoQubitsGate<>(Matrix::Identity(4, 4)), 1, 2);
    Close(mpo.getUnnormalizedDensityMatrix(), expected, "Identity gate discarded a significant component");
    mpo.setState(snapshot);
    mpo.ReCanonicalize();
    Close(mpo.getUnnormalizedDensityMatrix(), expected, "Gauge repair discarded a significant component");
    mpo.setState(snapshot);
    mpo.ApplyKrausOperators(std::vector<Matrix>{Matrix::Identity(4, 4)}, 1, 2);
    Close(mpo.getUnnormalizedDensityMatrix(), expected, "Identity channel discarded a significant component");
    Close(mpo.Trace(), 1., "Exact evolution changed the trace");
}

inline void StaleEnvironments()
{
    CheckStaleEnvironments<Implementation>();
    CheckStaleEnvironments<Simulator>();
}

inline void WideSampling()
{
    Simulator mpo(80);
    mpo.SetSeed(0x4D504F01ULL);
    for (Index q = 0; q < 72; ++q)
        mpo.ApplyGate(Gates::HadamardGate<>(), q);
    mpo.ApplyGate(Gates::PauliXGate<>(), 78);
    int zeroCount = 0;
    for (int shot = 0; shot < 128; ++shot)
    {
        const auto sample = mpo.MeasureNoCollapse();
        Require(sample.size() == 80, "Full sampling returned an incomplete outcome");
        for (Index q = 72; q < 80; ++q)
            Require(sample.at(q) == (q == 78), "A deterministic tail bit was sampled incorrectly");
        zeroCount += !sample.at(60);
        const auto subset = mpo.MeasureNoCollapse({0, 60, 78, 79});
        Require(subset.size() == 4 && subset.at(78) && !subset.at(79), "Subset sampling biased the tail");
    }
    Require(zeroCount > 35 && zeroCount < 93, "High-index unbiased bit became deterministic");
    Close(mpo.GetProbability(60), 0.5, "Sampling collapsed the state");
    Close(mpo.Trace(), 1., "Sampling changed the trace");

    Simulator correlated(70);
    correlated.SetSeed(0x4D504F02ULL);
    for (Index q = 0; q < 62; ++q)
        correlated.ApplyGate(Gates::HadamardGate<>(), q);
    correlated.ApplyGate(Gates::CNOTGate<>(), 69, 0);
    for (int shot = 0; shot < 64; ++shot)
    {
        const auto sample = correlated.MeasureNoCollapse({0, 65, 69});
        Require(sample.at(0) == sample.at(69) && !sample.at(65), "Routed subset lost a long-range correlation");
    }

    Simulator scaled(2);
    scaled.ApplyOperator(Gates::SingleQubitGate<>(1E-100 * Matrix::Identity(2, 2)), 0);
    const auto sample = scaled.MeasureNoCollapse();
    Require(sample.size() == 2 && !sample.at(0) && !sample.at(1), "Sampling depends on the operator's overall scale");
    scaled.ApplyOperator(Gates::SingleQubitGate<>(Matrix::Zero(2, 2)), 0);
    Throws<std::runtime_error>([&] { scaled.MeasureNoCollapse(); }, "Zero operator was sampled without an error");
}

inline void SamplingExcursion()
{
    Simulator sim(2);
    Require(sim.getLastSamplingExcursion() == 0., "Unexpected initial sampling diagnostic");
    // At bond three ZZ drops out of this Bell mixture. Sampling in Z
    // alone misses the negative eigenvalue, exposed by undoing the Bell gates.
    sim.ApplyGate(Gates::HadamardGate<>(), 0);
    sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    const std::vector<Matrix> noise{
        std::sqrt(.86) * Matrix::Identity(2, 2), .3 * Gates::PauliXGate<>().getRawOperatorMatrix(),
        .2 * Gates::PauliYGate<>().getRawOperatorMatrix(), .1 * Gates::PauliZGate<>().getRawOperatorMatrix()};
    sim.ApplyKrausOperators(noise, 0);
    sim.setLimitBondDimension(3);
    sim.Trim();
    sim.dontLimitBondDimension();
    sim.SampleCounts({0, 1}, 32);
    Close(sim.getLastSamplingExcursion(), 0., "Valid conditional flagged as invalid");
    sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    sim.ApplyGate(Gates::HadamardGate<>(), 0);
    sim.SetSeed(3451);
    const auto sample = sim.SampleCounts({0, 1}, 512);
    Require(!sample.count(1) && sample.count(3), "Expected a clipped negative conditional");
    Close(sim.getLastSamplingExcursion(), 3.5, "Lost the conditional before clipping");
    sim.SampleCounts({0, 1}, 0);
    Throws<std::invalid_argument>([&] { sim.MeasureQubit(2); }, "Invalid measurement succeeded");
    Close(sim.getLastSamplingExcursion(), 3.5, "Empty or failed measurement overwrote the diagnostic");
    sim.MeasureNoCollapse({0});
    Close(sim.getLastSamplingExcursion(), 0., "A valid marginal retained an earlier excursion");

    Simulator projected(2);
    Matrix map = Matrix::Zero(4, 4);
    map(0, 0) = -.25;
    map(3, 0) = 1.25;
    projected.ApplySuperoperator(map, 0);
    map(0, 0) = 1.5;
    map(3, 0) = -.5;
    projected.ApplySuperoperator(map, 1);
    auto single = projected.Clone();
    Require(single->MeasureQubit(0), "Negative conditional selected an impossible outcome");
    Close(single->getLastSamplingExcursion(), .25, "Single-site measurement lost the excursion");
    const auto bits = projected.MeasureQubits({0, 1});
    Require(bits.at(0) && !bits.at(1), "Incorrect projection after clipping");
    Close(projected.getLastSamplingExcursion(), .5, "Joint measurement lost the maximum excursion");
}

inline void LogicalOverlaps()
{
    // Exercise the default external dispatch with a getter that must
    // never run, even on a register small enough to allow dense export.
    struct Unsupported : Simulator
    {
        using Simulator::Simulator;

        Matrix getDensityMatrix() const override
        {
            throw std::logic_error("Overlap requested a dense matrix");
        }

        std::complex<double> OverlapWithPhysicalChain(const Interface &chain) const override
        {
            return Interface::OverlapWithPhysicalChain(chain);
        }
    };

    Unsupported external(2);
    Implementation direct(2);
    Throws<std::invalid_argument>([&] { direct.HilbertSchmidtOverlap(external); },
                                  "An unsupported overlap silently used dense storage");

    Simulator a(3), b(3);
    a.setToBasisState(size_t{1});
    b.setToBasisState(size_t{1});
    a.MoveAtBeginningOfChain({2});
    Close(a.HilbertSchmidtOverlap(a), 1., "Reordered pure state has nonunit self-overlap");
    Close(a.HilbertSchmidtOverlap(b), 1., "Overlap ignored the caller's logical mapping");
    Close(b.HilbertSchmidtOverlap(a), 1., "Overlap ignored the other logical mapping");

    Simulator wide(24), other(24);
    Implementation physical(24);
    for (Interface *sim : std::vector<Interface *>{&wide, &other, &physical})
        sim->ApplyBitFlipNoise(0, 0.25);
    wide.MoveAtBeginningOfChain({23});
    wide.setLimitBondDimension(1);
    wide.setLimitEntanglement(0.9);
    const auto originalMap = wide.getQubitsMap();
    int callbacks = 0;
    wide.SetBondDimensionCallback([&](const auto &) { ++callbacks; });
    for (const Interface *sim : std::vector<const Interface *>{&wide, &other, &physical})
    {
        Close(wide.HilbertSchmidtOverlap(*sim), 0.625, "Large-register overlap used dense storage or truncation");
        Close(sim->HilbertSchmidtOverlap(wide), 0.625, "Reverse large-register overlap failed");
    }
    Require(callbacks == 0 && wide.getQubitsMap() == originalMap, "Overlap mutated routing or invoked callbacks");

    Simulator mixedA(4), mixedB(4);
    for (Index q = 0; q < 4; ++q)
    {
        mixedA.ApplyGate(Gates::RyGate<>(0.3 * (q + 1)), q);
        mixedB.ApplyGate(Gates::RxGate<>(0.2 * (q + 1)), q);
    }
    mixedA.ApplyGate(Gates::CNOTGate<>(), 3, 0);
    mixedB.ApplyGate(Gates::CNOTGate<>(), 0, 2);
    mixedA.ApplyAmplitudeDamping(0, 0.3);
    mixedB.ApplyDepolarizingNoise(2, 0.2);
    const Matrix rhoA = mixedA.getDensityMatrix(), rhoB = mixedB.getDensityMatrix();
    const auto expected = (rhoA.adjoint() * rhoB).trace();
    Close(mixedA.HilbertSchmidtOverlap(mixedB), expected, "Routed mixed-state overlap differs from dense reference");
    Close(mixedB.HilbertSchmidtOverlap(mixedA), std::conj(expected), "Overlap lost conjugate symmetry");
    Close(mixedA.getDensityMatrix(), rhoA, "Overlap changed its caller");
    Close(mixedB.getDensityMatrix(), rhoB, "Overlap changed its argument");

    Implementation complexA(1), complexB(1);
    auto state = std::dynamic_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(complexA.getState());
    state->gammas[0](0, 0, 1, 0) = {0., 0.25};
    complexA.setState(state);
    state->gammas[0](0, 0, 1, 0) = 0.5;
    complexB.setState(state);
    Close(complexA.HilbertSchmidtOverlap(complexB), {1., -0.125}, "Overlap conjugated the wrong operand");
}

inline void AtomicRoutingFailures()
{
    Simulator mpo(3);
    mpo.ApplyGate(Gates::HadamardGate<>(), 0);
    mpo.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    mpo.setLimitBondDimension(1);
    mpo.setKrausCompletenessCheck(Interface::KrausCompletenessCheck::Strict);
    const Matrix original = mpo.getUnnormalizedDensityMatrix();
    const auto originalMap = mpo.getQubitsMap();
    const auto originalBonds = mpo.getBondDimensions();
    auto unchanged = [&]() {
        Close(mpo.getUnnormalizedDensityMatrix(), original, "Rejected routed operation changed the operator");
        Require(mpo.getQubitsMap() == originalMap && mpo.getBondDimensions() == originalBonds,
                "Rejected routed operation changed mappings or bonds");
    };
    const Matrix incomplete = 0.5 * Matrix::Identity(4, 4);
    Throws<std::invalid_argument>([&] { mpo.ApplyKrausOperators(std::vector<Matrix>{incomplete}, 0, 2); },
                                  "Strict matrix Kraus channel was not rejected");
    unchanged();
    Throws<std::invalid_argument>(
        [&] { mpo.ApplyKrausOperators(std::vector<Gates::AppliedGate<>>{Gates::AppliedGate<>(incomplete, 0, 2)}); },
        "Strict applied Kraus channel was not rejected");
    unchanged();
    Throws<std::runtime_error>([&] { mpo.ApplyOperatorAndNormalize(Gates::TwoQubitsGate<>(Matrix::Zero(4, 4)), 0, 2); },
                               "Impossible normalized operator was not rejected");
    unchanged();
    Throws<std::runtime_error>([&] { mpo.ApplyOperatorAndNormalize(Gates::AppliedGate<>(Matrix::Zero(4, 4), 0, 2)); },
                               "Impossible normalized applied operator was not rejected");
    unchanged();
}

inline void InvalidBasisState()
{
    Simulator mpo(3);
    mpo.setToBasisState(size_t{1});
    mpo.MoveAtBeginningOfChain({2});
    const Matrix original = mpo.getDensityMatrix();
    const auto originalMap = mpo.getQubitsMap();
    Throws<std::invalid_argument>([&] { mpo.setToBasisState(size_t{8}); },
                                  "Out-of-range integer basis state was accepted");
    Close(mpo.getDensityMatrix(), original, "Invalid basis state changed the operator");
    Require(mpo.getQubitsMap() == originalMap, "Invalid basis state reset the mapping");
    Implementation physical(3);
    physical.setToBasisState(size_t{1});
    Throws<std::invalid_argument>([&] { physical.setToBasisState(size_t{8}); },
                                  "Implementation accepted invalid basis state");
    Close(physical.getBasisStateProbability(size_t{1}), 1.,
          "Implementation changed state after invalid initialization");
}

template <class Sim> void CheckDenseBounds()
{
    Sim mpo(64);
    std::vector<Index> all(64);
    std::iota(all.begin(), all.end(), Index{0});
    Throws<std::runtime_error>([&] { mpo.PartialTrace(all); }, "Dense partial trace accepted 64 retained qubits");
    Throws<std::invalid_argument>([&] { mpo.FidelityWithStatevector(Eigen::VectorXcd::Ones(1)); },
                                  "Wide register accepted an unrelated one-element statevector");
    all.resize(14);
    Throws<std::runtime_error>([&] { mpo.PartialTrace(all); }, "Partial trace exceeded the dense allocation limit");
    std::vector<bool> basis(64, false);
    basis[63] = true;
    mpo.setToBasisState(basis);
    Matrix expected = Matrix::Zero(4, 4);
    expected(1, 1) = 1.;
    Close(mpo.PartialTrace({63, 0}), expected, "Wide register's small partial trace has incorrect bit order");
}

inline void DenseBounds()
{
    CheckDenseBounds<Simulator>();
    CheckDenseBounds<Implementation>();
    Simulator shortRegister(3);
    shortRegister.setToBasisState(size_t{1});
    shortRegister.MoveAtBeginningOfChain({2});
    Eigen::VectorXcd psi = Eigen::VectorXcd::Zero(8);
    psi[1] = 1.;
    Close(shortRegister.FidelityWithStatevector(psi), 1., "Fidelity lost the logical bit mapping");
}

inline void ThresholdTrim()
{
    for (auto mode : {Interface::TruncationMode::RelativeToMax, Interface::TruncationMode::DiscardedWeight})
        for (bool cap : {false, true})
        {
            // A zero threshold must not factor a direct sum that already
            // fits the cap. A later cap violation must still be compressed.
            Simulator unchanged(2);
            unchanged.setToMixtureOfBasisStates(std::vector<std::pair<size_t, double>>{{0, .5}, {1, .2}, {3, .3}});
            unchanged.setTruncationMode(mode);
            unchanged.setLimitEntanglement(0.);
            if (cap)
                unchanged.setLimitBondDimension(3);
            int cuts = 0;
            unchanged.setCutObserver([&](const auto &) { ++cuts; });
            const auto before = unchanged.getUnnormalizedDensityMatrix();
            unchanged.Trim();
            Require(cuts == 0 && unchanged.getMaxBondDimension() == 3 &&
                        unchanged.getUnnormalizedDensityMatrix() == before,
                    "A zero MPO cutoff triggered an unnecessary sweep");
            unchanged.setLimitBondDimension(1);
            unchanged.Trim();
            Require(cuts == 1 && unchanged.getMaxBondDimension() == 1, "A zero MPO cutoff disabled the bond cap");

            Simulator mpo(2);
            mpo.ApplyGate(Gates::RyGate<>(0.2), 0);
            mpo.ApplyGate(Gates::CNOTGate<>(), 1, 0);
            mpo.setTruncationMode(mode);
            mpo.setLimitEntanglement(mode == Interface::TruncationMode::RelativeToMax ? 0.2 : 0.03);
            if (cap)
                mpo.setLimitBondDimension(100);
            mpo.Trim();
            Require(mpo.getBondDimensions()[0] == 1, "Trim ignored a threshold without an exceeded bond cap");
            Matrix expected = Matrix::Zero(4, 4);
            expected(0, 0) = std::pow(std::cos(0.1), 2);
            Close(mpo.getUnnormalizedDensityMatrix(), expected,
                  "Threshold Trim differs from the analytic rank-one approximation");
        }
}

inline Matrix DenseApply(const Matrix &rho, const Matrix &op, size_t target, size_t control = 0)
{
    Matrix lifted = Matrix::Zero(rho.rows(), rho.cols());
    const size_t mask = (size_t{1} << target) | (op.rows() == 4 ? size_t{1} << control : 0);
    for (size_t input = 0; input < static_cast<size_t>(rho.rows()); ++input)
    {
        const size_t local = ((input >> target) & 1) | (op.rows() == 4 ? ((input >> control) & 1) << 1 : 0);
        for (size_t output = 0; output < static_cast<size_t>(op.rows()); ++output)
        {
            const size_t row =
                (input & ~mask) | ((output & 1) << target) | (op.rows() == 4 ? (output >> 1) << control : 0);
            lifted(row, input) = op(output, local);
        }
    }
    return lifted * rho * lifted.adjoint();
}

inline Matrix DensePartial(const Matrix &rho, const std::vector<Index> &keep)
{
    const size_t dim = size_t{1} << keep.size();
    Matrix result = Matrix::Zero(dim, dim);
    size_t mask = 0;
    for (Index q : keep)
        mask |= size_t{1} << q;
    for (size_t row = 0; row < static_cast<size_t>(rho.rows()); ++row)
        for (size_t col = 0; col < static_cast<size_t>(rho.cols()); ++col)
        {
            if ((row & ~mask) != (col & ~mask))
                continue;
            size_t r = 0, c = 0;
            for (size_t i = 0; i < keep.size(); ++i)
            {
                r |= ((row >> keep[i]) & 1) << i;
                c |= ((col >> keep[i]) & 1) << i;
            }
            result(r, c) += rho(row, col);
        }
    return result / rho.trace();
}

template <class Sim> void CheckSingleQubitNormalization()
{
    for (int compression = 0; compression < 3; ++compression)
        for (bool scaled : {false, true})
        {
            Sim sim(4);
            sim.SetMultithreading(false);
            sim.ApplyGate(Gates::HadamardGate<>(), 1);
            sim.ApplyGate(Gates::CNOTGate<>(), 2, 1);
            sim.ApplyOperator(Gates::SingleQubitGate<>(0.5 * Matrix::Identity(2, 2)), 0);
            sim.ReCanonicalize();
            if constexpr (std::is_same_v<Sim, Simulator>)
                sim.MoveAtBeginningOfChain({3, 1});
            if (scaled)
            {
                auto state = sim.getState();
                auto base = std::dynamic_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(state);
                base->scaleExponent += 80;
                for (Index i = 0; i < base->gammas[0].size(); ++i)
                    base->gammas[0].data()[i] *= std::ldexp(1., -80);
                sim.setState(state);
            }
            if (compression == 1)
                sim.setLimitBondDimension(16);
            else if (compression == 2)
                sim.setLimitEntanglement(0.);

            Matrix expected = sim.getUnnormalizedDensityMatrix();
            const auto bonds = sim.getBondDimensions();
            // Zero and unresolved relative weights must leave both the
            // represented state and tensor storage unchanged.
            const auto before = std::dynamic_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(sim.getState());
            for (double factor : {0., 1E-9, 1E-200})
            {
                const Matrix bad = factor * Matrix::Identity(2, 2);
                Throws<std::runtime_error>([&] { sim.ApplyOperatorAndNormalize(Gates::SingleQubitGate<>(bad), 2); },
                                           "Invalid single-site normalization was accepted");
                Throws<std::runtime_error>([&] { sim.ApplyOperatorAndNormalize(Gates::AppliedGate<>(bad, 2)); },
                                           "Invalid applied single-site normalization was accepted");
                const auto after = std::dynamic_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(sim.getState());
                Require(after->scaleExponent == before->scaleExponent && sim.getBondDimensions() == bonds,
                        "Failed single-site normalization changed scale or bonds");
                for (size_t q = 0; q < before->gammas.size(); ++q)
                    Require(std::equal(before->gammas[q].data(), before->gammas[q].data() + before->gammas[q].size(),
                                       after->gammas[q].data()),
                            "Failed single-site normalization changed a tensor");
                for (size_t q = 0; q < before->lambdas.size(); ++q)
                    Require((before->lambdas[q].array() == after->lambdas[q].array()).all(),
                            "Failed single-site normalization changed Schmidt weights");
                Close(sim.getUnnormalizedDensityMatrix(), expected, "Failed single-site normalization changed rho");
            }

            Matrix filter(2, 2);
            filter << .7, std::complex<double>(.1, .2), std::complex<double>(-.2, .1), .4;
            Matrix projectOne = Matrix::Zero(2, 2);
            projectOne(1, 1) = 1.;
            const std::vector<Matrix> ops{Gates::HadamardGate<>().getRawOperatorMatrix(), filter, filter, projectOne};
            const std::vector<Index> targets{3, 2, 0, 2};
            for (size_t i = 0; i < ops.size(); ++i)
            {
                const auto previousBonds = sim.getBondDimensions();
                sim.MeasureNoCollapse(); // populate the sampling cache before changing a site
                expected = DenseApply(expected, ops[i], targets[i]);
                expected /= expected.trace();
                if (i % 2 == 0)
                    sim.ApplyOperatorAndNormalize(Gates::SingleQubitGate<>(ops[i]), targets[i]);
                else
                    sim.ApplyOperatorAndNormalize(Gates::AppliedGate<>(ops[i], targets[i]));
                Close(sim.Trace(), 1., "Single-site normalization lost the trace scale");
                Close(sim.getUnnormalizedDensityMatrix(), expected, "Single-site normalization differs from dense rho");
                Require(sim.getBondDimensions() == previousBonds, "Single-site normalization changed bond dimensions");
                if (i + 1 == ops.size())
                    Require(sim.MeasureNoCollapse().at(2), "Single-site normalization retained stale sampling data");

                // Exercise canonical weights after the unitary case, and QR
                // transport after filters, before testing another local update.
                sim.ApplyGate(Gates::CNOTGate<>(), 2, 1);
                expected = DenseApply(expected, Gates::CNOTGate<>().getRawOperatorMatrix(), 2, 1);
                Close(sim.getUnnormalizedDensityMatrix(), expected, "Single-site normalization damaged later gates");
            }
        }
}

inline void SingleQubitNormalization()
{
    CheckSingleQubitNormalization<Implementation>();
    CheckSingleQubitNormalization<Simulator>();
}

inline void LocalEnvironmentsAndQueries()
{
    Simulator sim(5);
    sim.SetMultithreading(false);
    Matrix rho = Matrix::Zero(32, 32);
    rho(0, 0) = 1.;
    const Matrix x = Gates::PauliXGate<>().getRawOperatorMatrix();
    const std::vector<Matrix> noise{std::sqrt(.93) * Matrix::Identity(2, 2), std::sqrt(.07) * x};
    for (int step = 0; step < 30; ++step)
    {
        const Index q = (step * 7 + 2) % 5, target = (q + 2) % 5;
        const Gates::RyGate<> rotation(.13 + .011 * step);
        sim.ApplyGate(rotation, q);
        rho = DenseApply(rho, rotation.getRawOperatorMatrix(), q);
        sim.ApplyKrausOperators(noise, q);
        rho = (DenseApply(rho, noise[0], q) + DenseApply(rho, noise[1], q)).eval();
        sim.ApplyGate(Gates::CNOTGate<>(), target, q);
        rho = DenseApply(rho, Gates::CNOTGate<>().getRawOperatorMatrix(), target, q);
        Close(sim.getUnnormalizedDensityMatrix(), rho, "Local QR environments changed noisy routed evolution");
        if (step % 5 == 0)
        {
            Eigen::VectorXcd psi(32);
            for (Index i = 0; i < 32; ++i)
                psi[i] = std::complex<double>(std::sin(.7 * i), std::cos(.3 * i));
            psi.normalize();
            Close(sim.FidelityWithStatevector(psi), (psi.dot(rho * psi) / rho.trace()).real(),
                  "Tensor fidelity differs from dense reference");
            for (const auto &keep :
                 {std::vector<Index>{}, std::vector<Index>{4, 0, 2}, std::vector<Index>{3, 0, 4, 1, 2}})
                Close(sim.PartialTrace(keep), DensePartial(rho, keep),
                      "Reduced density matrix ordering or traced gaps are incorrect");
            Close(sim.HermiticityResidual(), (rho - rho.adjoint()).norm(),
                  "Tensor Hermiticity residual differs from dense reference");
        }
    }
    // Compare local truncation against a fully repaired copy of exactly the same input.
    sim.setLimitBondDimension(3);
    for (int step = 0; step < 12; ++step)
    {
        sim.ApplyKrausOperators(noise, step % 5);
        auto repaired = sim.Clone();
        repaired->ReCanonicalize();
        const Index q = step % 4;
        sim.ApplyGate(Gates::CNOTGate<>(), q + 1, q);
        repaired->ApplyGate(Gates::CNOTGate<>(), q + 1, q);
        Require((sim.getUnnormalizedDensityMatrix() - repaired->getUnnormalizedDensityMatrix()).norm() < 1E-8,
                "Local truncated update differs from fully canonical reference");
    }
    Simulator wide(14);
    for (int q = 0; q < 14; ++q)
        wide.ApplyGate(Gates::HadamardGate<>(), q);
    Close(wide.FidelityWithStatevector(Eigen::VectorXcd::Ones(16384) / 128.), 1.,
          "Wide statevector fidelity is incorrect");
    Eigen::VectorXcd sparse = Eigen::VectorXcd::Zero(16384);
    sparse[8195] = 1.;
    Close(wide.FidelityWithStatevector(sparse), 1. / 16384., "Sparse statevector fidelity is incorrect");
    Simulator complexSim(6);
    Matrix complexRho = Matrix::Zero(64, 64);
    complexRho(0, 0) = 1.;
    for (Index q = 0; q < 6; ++q)
    {
        Matrix op = Gates::RyGate<>(.21 + .12 * q).getRawOperatorMatrix();
        op.row(1) *= std::exp(std::complex<double>(0., .19 + .13 * q));
        complexSim.ApplyGate(Gates::SingleQubitGate<>(op), q);
        complexRho = DenseApply(complexRho, op, q);
    }
    complexSim.ApplyGate(Gates::CNOTGate<>(), 5, 0);
    complexRho = DenseApply(complexRho, Gates::CNOTGate<>().getRawOperatorMatrix(), 5, 0);
    complexSim.ApplyKrausOperators(noise, 3);
    complexRho = (DenseApply(complexRho, noise[0], 3) + DenseApply(complexRho, noise[1], 3)).eval();
    Eigen::VectorXcd densePsi(64);
    for (Index i = 0; i < 64; ++i)
        densePsi[i] = std::complex<double>(std::sin(.37 * i), std::cos(.23 * i));
    densePsi.normalize();
    Close(complexSim.FidelityWithStatevector(densePsi), densePsi.dot(complexRho * densePsi).real(),
          "Dense complex statevector contraction lost conjugation or logical bit order");
}

inline void StableHermiticity()
{
    Implementation wide(64);
    for (double epsilon : {0., 1E-12, 3E-10, .1})
    {
        auto state = std::static_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(wide.getState());
        state->gammas[0](0, 0, 1, 0) = std::complex<double>(0., epsilon);
        wide.setState(state);
        Require(std::abs(wide.HermiticityResidual() - std::sqrt(2.) * epsilon) < 1E-13,
                "Hermiticity residual lost small raw anti-Hermitian components");
        Require(wide.IsHermitian() == (epsilon < 1E-10), "Default Hermiticity tolerance changed");
    }
    auto state = std::static_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(wide.getState());
    state->gammas[0](0, 0, 0, 0) = 0.;
    wide.setState(state);
    Close(wide.HermiticityResidual(), std::sqrt(.02), "Zero-trace raw Hermiticity query was normalized");
}

inline void AutomaticSampling()
{
    using Mode = Interface::SamplingMode;
    Simulator sim(32);
    Require(sim.getSamplingMode() == Mode::Automatic, "Automatic MPO sampling is not the default");
    Throws<std::invalid_argument>([&] { sim.setSamplingMode(static_cast<Mode>(-1)); },
                                  "Unknown MPO sampling mode accepted");
    std::vector<long long int> map(32);
    std::iota(map.rbegin(), map.rend(), 0);
    sim.SetInitialQubitsMap(map);
    for (int q = 0; q < 32; ++q)
        sim.ApplyGate(Gates::HadamardGate<>(), q);

    // Compare both the sampled bits and the subsequent RNG state. A
    // remapped subset with repeated positions must use the same policy
    // for scalar draws, packed batches, wide batches and clones.
    const auto check = [&](const std::vector<size_t> &qubits, bool sparse) {
        sim.SetSeed(412);
        auto reference = sim.CloneWithRandomState();
        Require(reference->getSamplingMode() == Mode::Automatic, "Clone lost automatic MPO sampling");
        reference->setSparseSampling(sparse);
        const auto mode = sparse ? Mode::Sparse : Mode::Dense;
        Require(reference->getSamplingMode() == mode && reference->Clone()->getSamplingMode() == mode,
                "Explicit MPO sampling mode did not survive cloning");
        const std::set<Index> sites(qubits.begin(), qubits.end());
        Require(sim.MeasureNoCollapse(sites) == reference->MeasureNoCollapse(sites),
                "Automatic MPO scalar sampling chose a different draw order");
        Require(sim.SampleCounts(qubits, 129) == reference->SampleCounts(qubits, 129),
                "Automatic MPO packed sampling chose a different draw order");
        std::vector<size_t> wide(83);
        for (size_t i = 0; i < wide.size(); ++i)
            wide[i] = qubits[i % qubits.size()];
        Require(sim.SampleCountsMany(wide, 129) == reference->SampleCountsMany(wide, 129) &&
                    sim.MeasureNoCollapse() == reference->MeasureNoCollapse(),
                "Automatic MPO wide sampling changed the RNG stream");
        reference->setSamplingMode(Mode::Automatic);
        Require(reference->getSamplingMode() == Mode::Automatic, "Could not restore automatic sampling");
    };
    check({0, 29, 11, 0}, true);
    check({24, 27, 30, 30}, false);
    check({31, 30, 29, 28, 27, 26, 25, 24, 0}, true);
    check({31, 30, 29, 28, 27, 26, 25, 24, 23, 15}, false);
}

inline void SparseSampling()
{
    Simulator sim(8), reduced(3);
    Require(!sim.getSparseSampling(), "Sparse sampling should not be forced by default");
    // Trace sites other than 1, 4 and 7 analytically. Unobserved sites carry
    // random bits correlated with the measured ones and with one another.
    std::vector<std::pair<size_t, double>> full, marginal;
    for (size_t value = 0; value < 16; ++value)
    {
        const size_t word = (value * 137 + 41) % 256;
        const size_t key = ((word >> 1) & 1) | ((word >> 3) & 2) | ((word >> 5) & 4);
        full.emplace_back(word, 1. + value);
        marginal.emplace_back(key, 1. + value);
    }
    sim.setToMixtureOfBasisStates(full);
    reduced.setToMixtureOfBasisStates(marginal);
    sim.SetInitialQubitsMap({7, 3, 1, 6, 0, 4, 2, 5});
    sim.ApplyGate(Gates::RyGate<>(.29), 1);
    sim.ApplyAmplitudeDamping(3, .17);
    const Matrix before = sim.PartialTrace({2, 5, 0});
    Close(before, reduced.getDensityMatrix(), "Sparse marginal fixture has the wrong ordering");

    // This short prefix still consumes draws for all physical sites through 7.
    auto legacy = sim.Clone();
    sim.SetSeed(412);
    legacy->SetSeed(412);
    const auto subset = sim.MeasureNoCollapse({0, 2, 5}), all = legacy->MeasureNoCollapse();
    for (Index q : {0, 2, 5})
        Require(subset.at(q) == all.at(q), "Default subset sampling changed its draw order");
    Require(sim.MeasureNoCollapse() == legacy->MeasureNoCollapse(), "Default subset changed the next draw");

    sim.setSparseSampling(true);
    auto copy = sim.Clone();
    Require(copy->getSparseSampling(), "Clone lost sparse sampling mode");
    sim.SetSeed(431);
    reduced.SetSeed(431);
    copy->SetSeed(431);
    Require(sim.SampleCounts({}, 17).empty() && sim.SampleCounts({1}, 0).empty(), "Empty sparse sample has counts");
    Throws<std::out_of_range>([&] { sim.SampleCounts({8}, 17); }, "Sparse sample accepted an invalid index");
    const auto counts = sim.SampleCounts({0, 2, 5, 2}, 2048);
    Require(counts == reduced.SampleCounts({2, 0, 1, 0}, 2048), "Sparse counts differ from the traced distribution");
    std::unordered_map<size_t, size_t> scalar;
    for (int shot = 0; shot < 2048; ++shot)
    {
        const auto bits = copy->MeasureNoCollapse({0, 2, 5});
        const size_t bit0 = bits.at(0), bit2 = bits.at(2), bit5 = bits.at(5);
        ++scalar[bit0 | (bit2 << 1) | (bit5 << 2) | (bit2 << 3)];
    }
    Require(scalar == counts && sim.MeasureNoCollapse() == copy->MeasureNoCollapse(),
            "Shared sparse prefixes changed the scalar draw stream");
    auto replay = sim.CloneWithRandomState();
    Require(sim.SampleCounts({5, 0, 2}, 127) == replay->SampleCounts({5, 0, 2}, 127) &&
                sim.MeasureNoCollapse() == replay->MeasureNoCollapse(),
            "MPO clone failed to resume the advanced measurement stream");
    Close(sim.PartialTrace({2, 5, 0}), before, "Sparse sampling changed the operator");

    // Imported gauges need scaling both before the first selected site and
    // within a gap. Repeating qubits in a wide key must consume no extra draws.
    Simulator wide(96);
    wide.setSparseSampling(true);
    wide.SetSeed(412);
    wide.ApplyGate(Gates::HadamardGate<>(), 9);
    wide.ApplyGate(Gates::PauliXGate<>(), 88);
    const auto state = wide.getState();
    auto raw = std::dynamic_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(state);
    for (size_t start : {1, 30})
        for (size_t i = 0; i < 4; ++i)
            raw->gammas[start + i].data()[0] = i < 2 ? 1E160 : 1E-160;
    wide.setState(state);
    std::vector<size_t> wires(80, 9);
    wires.back() = 88;
    const auto many = wide.SampleCountsMany(wires, 128);
    Require(many.size() == 2, "Sparse wide sample lost an outcome");
    for (const auto &entry : many)
    {
        const auto &bits = entry.first;
        Require(bits.size() == wires.size() && bits.back() &&
                    std::all_of(bits.begin(), bits.end() - 1, [&](bool bit) { return bit == bits.front(); }),
                "Sparse wide sample packed repeated bits incorrectly");
    }
    wide.ApplyGate(Gates::PauliXGate<>(), 88);
    Require(!wide.MeasureNoCollapse({9, 88}).at(88), "A local edit left a stale sparse sampling result");
    wide.ApplyOperator(Gates::SingleQubitGate<>(Matrix::Zero(2, 2)), 50);
    Throws<std::runtime_error>([&] { wide.SampleCounts({9, 88}, 1); }, "Sparse sampler accepted a zero operator");
}

inline void TraceBoundariesAndCollapse()
{
    // Copy assignment must discard the previous chain's refresh history too.
    struct Inspectable : Implementation
    {
        using Implementation::boundaries;
        using Implementation::Implementation;
    };

    Inspectable previous(4), replacement(3);
    previous.GetProbability(1);
    previous.ApplyGate(Gates::RyGate<>(.31), 2);
    Require(previous.boundaries.reuses > 0, "Test did not exercise trace reuse");
    replacement.setToBasisState(2);
    previous = replacement;
    const auto &cache = previous.boundaries;
    Require(cache.prefix.empty() && cache.suffix.empty() && !cache.leftEnd && !cache.rightBegin && !cache.reuses,
            "Copy assignment retained trace boundary history");
    Close(previous.GetProbability(1, false), 1., "Assigned MPO did not rebuild its boundaries");

    Simulator sim(6);
    for (Index q = 0; q < 6; ++q)
    {
        sim.ApplyGate(Gates::RyGate<>(.31 + .15 * q), q);
        if (q)
            sim.ApplyGate(Gates::CNOTGate<>(), q, q - 1);
    }
    const std::vector<std::string> strings{"IIIIII", "XIIZIY", "IYIIII", "IIXIII", "IIIIZZ"};
    const auto check = [&]() {
        auto cold = sim.Clone();
        const auto batch = sim.ExpectationValues(strings, false);
        for (size_t i = 0; i < batch.size(); ++i)
            Close(batch[i], cold->UnnormalizedExpectationValue(strings[i]), "Stale Pauli boundary");
        const auto density = cold->getDensityMatrix();
        for (Index q = 0; q < 6; ++q)
        {
            double p1 = 0.;
            for (int i = 0; i < 64; ++i)
                if ((i >> q) & 1)
                    p1 += density(i, i).real();
            Close(sim.GetProbability(q, false), p1, "Cached marginal differs from the dense diagonal");
        }
    };
    check();
    sim.SaveState();
    for (int i = 0; i < 300; ++i)
    {
        sim.ApplyGate(Gates::RyGate<>(.017), i % 6);
        if (i % 31 == 0)
            sim.ApplyAmplitudeDamping((i + 1) % 6, .02);
        if (i % 43 == 0)
            check();
    }
    check();
    Matrix filter = Matrix::Identity(2, 2);
    filter(1, 1) = .2;
    sim.ApplyKrausOperators(std::vector<Matrix>{filter}, 2); // Completeness checking is off.
    check();
    sim.ApplyOperatorAndNormalize(Gates::SingleQubitGate<>(filter), 4);
    check();
    sim.ApplySuperoperator(1.75 * Matrix::Identity(4, 4), 3);
    check();
    sim.RestoreState();
    sim.MoveAtBeginningOfChain({4, 1});
    check();
    auto scalar = sim.Clone();
    sim.SetSeed(7123);
    scalar->SetSeed(7123);
    const std::set<Index> all{0, 1, 2, 3, 4, 5};
    const auto bits = sim.MeasureQubits(all);
    const auto mapping = scalar->getQubitsMap();
    for (Index site = 0; site < 6; ++site)
    {
        const Index logical = std::find(mapping.begin(), mapping.end(), site) - mapping.begin();
        Require(scalar->MeasureQubit(logical) == bits.at(logical), "Full projection changed a seeded outcome");
    }
    Require(sim.getMaxBondDimension() == 1, "Full projection retained a virtual bond");
    Close(sim.getUnnormalizedDensityMatrix(), scalar->getUnnormalizedDensityMatrix(), "Full projection mismatch");
    for (auto *state : {&sim, scalar.get()})
        state->ApplyGate(Gates::HadamardGate<>(), 2);
    Require(sim.MeasureQubit(2) == scalar->MeasureQubit(2), "Full projection changed the next draw");
}

inline void JointSubsetCollapse()
{
    const std::set<Index> subset{0, 2, 5};
    for (int e : {-550, 0, 550})
    {
        Simulator sim(6);
        for (Index q = 0; q < 6; ++q)
        {
            sim.ApplyGate(Gates::RyGate<>(.61 + .15 * q), q);
            sim.ApplyGate(Gates::RxGate<>(.27 + .06 * q), q);
            if (q)
                sim.ApplyGate(Gates::CNOTGate<>(), q, q - 1);
        }
        sim.ApplyAmplitudeDamping(3, .15);
        sim.MoveAtBeginningOfChain({4, 1});
        Matrix expected = sim.getDensityMatrix();
        sim.ApplyOperator(Gates::SingleQubitGate<>(std::ldexp(1., e) * Matrix::Identity(2, 2)), 3);
        sim.SetSeed(7123);
        auto scalar = sim.CloneWithRandomState();
        const auto bits = sim.MeasureQubits(subset);
        const auto &mapping = scalar->getQubitsMap();
        for (Index site = 0; site < 6; ++site)
        {
            const Index q = std::find(mapping.begin(), mapping.end(), site) - mapping.begin();
            if (!subset.count(q))
                continue;
            Require(scalar->MeasureQubit(q) == bits.at(q), "Subset collapse changed the seeded outcome");
            for (Index i = 0; i < expected.rows(); ++i)
                if (bool((i >> q) & 1) != bits.at(q))
                {
                    expected.row(i).setZero();
                    expected.col(i).setZero();
                }
        }
        expected /= expected.trace();
        Close(sim.getUnnormalizedDensityMatrix(), expected, "Joint projection disagrees with dense conditioning");
        Close(scalar->getUnnormalizedDensityMatrix(), expected, "Scaled scalar collapse lost the conditional state");
        Require(sim.MeasureNoCollapse() == scalar->MeasureNoCollapse(), "Joint projection changed the next RNG draw");
    }

    // The joint weight of 1101 fair bits cannot be represented by a double.
    // Keep an unmeasured |+> in a gap and a Bell pair outside the interval.
    Simulator wide(1104);
    std::set<Index> selected;
    for (Index q = 0; q <= 1102; ++q)
    {
        wide.ApplyGate(Gates::HadamardGate<>(), q);
        if (q != 1 && q != 1102)
            selected.insert(q);
    }
    wide.ApplyGate(Gates::CNOTGate<>(), 1103, 1102);
    wide.SetSeed(413);
    const auto outcome = wide.MeasureQubits(selected);
    std::vector<bool> basis(1104);
    for (auto [q, bit] : outcome)
        basis[q] = bit;
    Require(outcome.size() == selected.size(), "Long subset collapse omitted a bit");
    Close(wide.Trace(), 1., "Rare joint projection lost its trace");
    Close(wide.getBasisStateProbability(basis), .25, "Rare joint projection selected the wrong state");
    Matrix spectator = Matrix::Zero(8, 8);
    for (int r : {0, 1, 6, 7})
        for (int c : {0, 1, 6, 7})
            spectator(r, c) = .25;
    Close(wide.PartialTrace({1, 1102, 1103}), spectator, "Projection damaged unmeasured coherence");
    wide.ApplyGate(Gates::HadamardGate<>(), 1);
    const auto next = wide.MeasureQubits({1, 1102});
    Require(!next.at(1) && wide.MeasureQubit(1103) == next.at(1102), "Repeated partial collapse lost correlations");
}

inline void CollapseRollback()
{
    struct Inspectable : Implementation
    {
        using Implementation::Implementation;
        using Implementation::rng;
    };

    // The first outcome has weight one for either bit. The next site's
    // trace transfer cancels, but its individual branch weights overflow.
    // An imported finite, nonphysical MPO can therefore fail mid-draw.
    Inspectable sim(3);
    sim.setToMixtureOfBasisStates(std::vector<std::pair<size_t, double>>{{0, .5}, {1, .5}});
    auto before = std::static_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(sim.getState());
    auto &a = before->gammas[0], &b = before->gammas[1];
    a.setZero();
    b.setZero();
    for (int bit = 0; bit < 2; ++bit)
    {
        a(0, bit, bit, 0) = 2.;
        a(0, bit, bit, 1) = 1.;
    }
    b(0, 0, 0, 0) = std::numeric_limits<double>::max();
    b(0, 1, 1, 0) = -b(0, 0, 0, 0);
    b(1, 0, 0, 0) = 1.;
    sim.setState(before);
    sim.SetSeed(555);
    const auto engine = sim.rng;
    for (const auto &qubits : {std::set<Index>{0, 1}, std::set<Index>{0, 1, 2}})
    {
        Close(sim.GetProbability(0), .5, "Rollback fixture must be measurable at its first site");
        Throws<std::runtime_error>([&] { sim.MeasureQubits(qubits); }, "Nonfinite late conditional accepted");
        Require(sim.rng == engine, "A failed subset collapse consumed random draws");
        const auto after = std::static_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(sim.getState());
        Require(after->scaleExponent == before->scaleExponent, "A failed projection changed the MPO scale");
        for (size_t q = 0; q < before->gammas.size(); ++q)
            Require(before->gammas[q].dimensions() == after->gammas[q].dimensions() &&
                        std::equal(before->gammas[q].data(), before->gammas[q].data() + before->gammas[q].size(),
                                   after->gammas[q].data()),
                    "A failed subset collapse changed a tensor");
    }
}

inline void SamplingCacheAndSavedStates()
{
    Simulator sim(6), fresh(6);
    sim.ApplyGate(Gates::HadamardGate<>(), 0);
    sim.ApplyGate(Gates::CNOTGate<>(), 5, 0);
    for (int variant = 0; variant < 14; ++variant)
    {
        if (variant == 1)
            sim.ApplyGate(Gates::PauliXGate<>(), 3);
        if (variant == 2)
            sim.setToBasisState(41);
        if (variant == 3)
            sim.InitOnesState();
        if (variant == 4)
            sim.Clear();
        if (variant == 5)
            sim.setToMixtureOfBasisStates(std::vector<std::pair<size_t, double>>{{3, .4}, {60, .6}});
        if (variant == 6)
        {
            sim.ApplyGate(Gates::HadamardGate<>(), 1);
            sim.MeasureQubit(1);
        }
        if (variant == 7)
        {
            auto state = fresh.getState();
            sim.setStateDestructive(state);
        }
        if (variant == 8)
            sim.ApplyKrausOperators(std::vector<Matrix>{std::sqrt(.3) * Matrix::Identity(2, 2),
                                                        std::sqrt(.7) * Gates::PauliXGate<>().getRawOperatorMatrix()},
                                    2);
        if (variant == 9)
        {
            Matrix filter = Matrix::Identity(2, 2);
            filter(1, 1) = .7;
            sim.ApplyOperatorAndNormalize(Gates::SingleQubitGate<>(filter), 4);
        }
        if (variant == 10)
            sim.MoveAtBeginningOfChain({4});
        if (variant == 11)
        {
            sim.setLimitBondDimension(1);
            sim.Trim();
        }
        if (variant == 12)
            sim.Hermitize();
        if (variant == 13)
        {
            sim.ReCanonicalize();
            sim.RestoreTrace();
        }
        sim.SetSeed(711 + variant);
        fresh.SetSeed(711 + variant);
        for (int shot = 0; shot < 32; ++shot)
        {
            fresh.setState(sim.getState()); // force a new suffix calculation in the reference
            Require(sim.MeasureNoCollapse() == fresh.MeasureNoCollapse(), "Sampling reused stale tensor environments");
        }
    }
    sim.setToBasisState(37);
    sim.SaveState();
    auto clone = sim.Clone();
    sim.setToBasisState(2);
    sim.SaveState();
    clone->setToBasisState(7);
    clone->RestoreState();
    Close(clone->getBasisStateProbability(37), 1., "Clone lost or aliased its saved state");
    clone->ApplyGate(Gates::CNOTGate<>(), 4, 0);
    clone->RestoreStateDestructive();
    Close(clone->getBasisStateProbability(37), 1., "Destructive restore lost saved canonical metadata");
    // Private snapshots remain valid even when copied through the C++ copy constructor.
    Simulator copied = sim;
    copied.setToBasisState(13);
    copied.RestoreStateDestructive();
    sim.RestoreState();
    Close(sim.getBasisStateProbability(2), 1., "Destructive restore mutated another simulator's saved snapshot");
    sim.dontLimitBondDimension();
    sim.ApplyGate(Gates::HadamardGate<>(), 0);
    sim.ApplyKrausOperators(std::vector<Matrix>{std::sqrt(.9) * Matrix::Identity(2, 2),
                                                std::sqrt(.1) * Gates::PauliXGate<>().getRawOperatorMatrix()},
                            1);
    sim.ApplyGate(Gates::CNOTGate<>(), 4, 1);
    sim.SaveState();
    const Matrix mixedSaved = sim.getDensityMatrix();
    clone = sim.Clone();
    clone->Clear();
    clone->RestoreState();
    clone->ApplyGate(Gates::CNOTGate<>(), 5, 2);
    Close(clone->getDensityMatrix(), DenseApply(mixedSaved, Gates::CNOTGate<>().getRawOperatorMatrix(), 5, 2),
          "Saved mixed canonical metadata damaged subsequent gates");
}

inline void TransactionalNotifications()
{
    Simulator sim(5);
    sim.ApplyGate(Gates::HadamardGate<>(), 0);
    sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    const Matrix before = sim.getDensityMatrix();
    int notifications = 0;
    sim.SetBondDimensionCallback([&](const auto &) { ++notifications; });
    Throws<std::runtime_error>([&] { sim.ApplyOperatorAndNormalize(Gates::TwoQubitsGate<>(Matrix::Zero(4, 4)), 4, 0); },
                               "Zero routed operator was accepted");
    Require(notifications == 0, "Failed transaction emitted bond notifications");
    Close(sim.getDensityMatrix(), before, "Failed routed operation changed the state");
    sim.ApplyOperatorAndNormalize(Gates::CNOTGate<>(), 4, 0);
    Require(notifications == 1, "Successful routed transaction did not emit one committed notification");
    const auto expected = DenseApply(before, Gates::CNOTGate<>().getRawOperatorMatrix(), 4, 0);
    Close(sim.getDensityMatrix(), expected, "Routing rollback damaged a later normalized operation");
}

inline void PatchExceptionRecovery()
{
    class ThrowingRepair : public Implementation
    {
      public:
        ThrowingRepair() : Implementation(2)
        {
        }

        bool fail = true;

        void ReCanonicalize() override
        {
            if (fail)
            {
                fail = false;
                throw std::runtime_error("injected repair failure");
            }
            Implementation::ReCanonicalize();
        }
    };

    ThrowingRepair sim;
    Throws<std::runtime_error>([&] { sim.Hermitize(); }, "Exception injection failed");
    sim.Clear();
    sim.setRestoreTraceAfterTruncation(true);
    sim.setLimitBondDimension(1);
    sim.ApplyGate(Gates::RyGate<>(.2), 0);
    sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    Close(sim.Trace(), 1., "Exception permanently disabled post-truncation patches");
    ThrowingRepair nested;
    nested.setLimitBondDimension(1);
    nested.setHermitizeAfterTruncation(true);
    nested.ApplyGate(Gates::RyGate<>(.2), 0);
    Throws<std::runtime_error>([&] { nested.ApplyGate(Gates::CNOTGate<>(), 1, 0); },
                               "Nested patch exception injection failed");
    nested.Clear();
    nested.setHermitizeAfterTruncation(false);
    nested.setRestoreTraceAfterTruncation(true);
    nested.ApplyGate(Gates::RyGate<>(.2), 0);
    nested.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    Close(nested.Trace(), 1., "Exception left the outer post-truncation guard enabled");
}

inline void NormalizationAndNoOpTrim()
{
    Implementation sim(3);
    sim.setToBasisState(5);
    const Matrix before = sim.getDensityMatrix();
    Throws<std::invalid_argument>([&] { sim.setToQubitState(3); },
                                  "Out-of-range single-qubit initialization was accepted");
    Close(sim.getDensityMatrix(), before, "Rejected initialization cleared the state");
    auto state = sim.getState();
    sim.setState(state); // deliberately unknown canonical form
    sim.setLimitBondDimension(10);
    sim.Trim();
    const auto after = std::static_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(sim.getState());
    const auto original = std::static_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(state);
    for (size_t q = 0; q < after->gammas.size(); ++q)
        Require(std::equal(after->gammas[q].data(), after->gammas[q].data() + after->gammas[q].size(),
                           original->gammas[q].data()),
                "No-op cap-only Trim changed tensor storage");
    sim.ApplyOperator(Gates::SingleQubitGate<>(Matrix::Zero(2, 2)), 0);
    Throws<std::runtime_error>([&] { sim.PartialTrace({0}); }, "Partial trace accepted zero trace");
    Throws<std::runtime_error>([&] { sim.HilbertSchmidtOverlap(sim); }, "Tensor overlap accepted zero trace");
    Throws<std::runtime_error>([&] { sim.FidelityWithStatevector(Eigen::VectorXcd::Ones(8)); },
                               "Fidelity accepted zero trace");
    Throws<std::runtime_error>([&] { sim.GetProbability(0); }, "Probability accepted zero trace");
    Throws<std::runtime_error>([&] { sim.ExpectationValue("III"); }, "Expectation accepted zero trace");
    Throws<std::runtime_error>([&] { sim.getBasisStateProbability(0); }, "Basis probability accepted zero trace");
    Close(sim.HermiticityResidual(), 0., "Raw zero operator residual failed");
}

template <class Sim> void CheckBasisProbabilityNormalization()
{
    for (int e : {-550, 550})
    {
        Sim scaled(3);
        scaled.ApplyGate(Gates::HadamardGate<>(), 0);
        scaled.ApplyGate(Gates::CNOTGate<>(), 1, 0);
        scaled.ApplyOperator(Gates::SingleQubitGate<>(std::ldexp(1., e) * Matrix::Identity(2, 2)), 2);
        Close(scaled.GetProbability(0), .5, "Raw global scale changed the marginal");
        Close(scaled.getBasisStateProbability(3), .5, "Raw global scale changed the integer basis probability");
        Close(scaled.getBasisStateProbability(std::vector<bool>{true, true}), .5,
              "Raw global scale changed the vector basis probability");
        const bool outcome = scaled.MeasureQubit(1);
        Close(scaled.Trace(), 1., "Scaled single-site projection lost its trace");
        Close(scaled.getBasisStateProbability(outcome ? 3 : 0), 1., "Scaled single-site collapse lost support");
    }

    Sim sim(1);
    auto state = std::static_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(sim.getState());
    for (const auto trace : {std::complex<double>{}, std::complex<double>{-1., 0.}, std::complex<double>{0., 1.},
                             std::complex<double>{std::numeric_limits<double>::epsilon(), 0.}})
    {
        state->gammas[0].setZero();
        state->gammas[0](0, 0, 0, 0) = trace;
        sim.setState(state);
        Throws<std::runtime_error>([&] { sim.getBasisStateProbability(size_t{0}); },
                                   "Integer basis probability accepted an unsafe trace");
        Throws<std::runtime_error>([&] { sim.getBasisStateProbability(std::vector<bool>{false}); },
                                   "Vector basis probability accepted an unsafe trace");
        Throws<std::runtime_error>([&] { sim.GetProbability(0); }, "Marginal accepted an unsafe trace");
        Throws<std::runtime_error>([&] { sim.MeasureQubit(0); }, "Scalar collapse accepted an unsafe trace");
        Throws<std::runtime_error>([&] { sim.MeasureQubits({0}); }, "Full collapse accepted an unsafe trace");
    }
    // A positive external exponent cannot recover digits lost in cancellation.
    state->gammas[0](0, 0, 0, 0) = 1.;
    state->gammas[0](0, 1, 1, 0) = -1. + std::numeric_limits<double>::epsilon();
    state->scaleExponent = 1100;
    sim.setState(state);
    Throws<std::runtime_error>([&] { sim.GetProbability(0); }, "Marginal accepted a cancellation residual");
    Throws<std::runtime_error>([&] { sim.getBasisStateProbability(0); }, "Basis read accepted a cancellation residual");
    Throws<std::runtime_error>([&] { sim.MeasureQubit(0); }, "Scalar collapse accepted a cancellation residual");
    Throws<std::runtime_error>([&] { sim.MeasureQubits({0}); }, "Full collapse accepted a cancellation residual");
    state->scaleExponent = 0;
    // Finite tensor entries can still overflow when contracted into a trace.
    state->gammas[0](0, 0, 0, 0) = std::numeric_limits<double>::max();
    state->gammas[0](0, 1, 1, 0) = std::numeric_limits<double>::max();
    sim.setState(state);
    Require(!std::isfinite(sim.Trace().real()), "Non-finite trace test did not overflow");
    Throws<std::runtime_error>([&] { sim.getBasisStateProbability(size_t{0}); },
                               "Integer basis probability accepted a non-finite trace");
    Throws<std::runtime_error>([&] { sim.getBasisStateProbability(std::vector<bool>{false}); },
                               "Vector basis probability accepted a non-finite trace");
    state->gammas[0](0, 0, 0, 0) = 3.;
    state->gammas[0](0, 1, 1, 0) = 1.;
    sim.setState(state);
    for (size_t basis = 0; basis < 2; ++basis)
    {
        const double expected = basis == 0 ? .75 : .25;
        Close(sim.getBasisStateProbability(basis), expected,
              "Integer basis probability did not normalize by the trace");
        Close(sim.getBasisStateProbability(std::vector<bool>{basis != 0}), expected,
              "Vector basis probability did not normalize by the trace");
    }
}

inline void BasisProbabilityNormalization()
{
    CheckBasisProbabilityNormalization<Implementation>();
    CheckBasisProbabilityNormalization<Simulator>();
}

inline void FidelityMappings()
{
    Simulator sim(6);
    for (Index q = 0; q < 6; ++q)
    {
        sim.ApplyGate(Gates::RyGate<>(.31 + .17 * q), q);
        sim.ApplyGate(Gates::RxGate<>(.27 + .11 * q), q);
    }
    sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    sim.ApplyGate(Gates::CNOTGate<>(), 4, 3);
    sim.ApplyAmplitudeDamping(2, .23);
    sim.ApplyOperator(Gates::SingleQubitGate<>(.7 * Matrix::Identity(2, 2)), 0);
    const Matrix expectedRho = sim.getDensityMatrix();
    for (int mapping = 0; mapping < 3; ++mapping)
    {
        if (mapping == 1)
            sim.MoveAtBeginningOfChain({5}); // a non-self-inverse permutation
        if (mapping == 2)
            for (Index q = 0; q < 6; ++q)
                sim.MoveAtBeginningOfChain({q}); // reversal equals its inverse
        const auto originalMap = sim.getQubitsMap();
        for (Index count : {0, 1, 2, 32, 33, 64})
        {
            Eigen::VectorXcd psi = Eigen::VectorXcd::Zero(64);
            for (Index i = 0; i < count; ++i)
                psi[(13 * i + 7) % 64] = std::complex<double>(std::sin(.37 * (i + 1)), std::cos(.23 * (i + 1)));
            if (count)
                psi.normalize();
            Close(sim.FidelityWithStatevector(psi), psi.dot(expectedRho * psi).real(),
                  "Fidelity lost sparse amplitudes, conjugation, normalization or logical mapping");
        }
        Throws<std::invalid_argument>([&] { sim.FidelityWithStatevector(Eigen::VectorXcd::Ones(63)); },
                                      "Fidelity mapping bypassed statevector dimension validation");
        Require(sim.getQubitsMap() == originalMap, "Fidelity changed the logical mapping");
        Close(sim.getDensityMatrix(), expectedRho, "Fidelity changed the density matrix");
    }
    sim.ApplyOperator(Gates::SingleQubitGate<>(Matrix::Zero(2, 2)), 0);
    Throws<std::runtime_error>([&] { sim.FidelityWithStatevector(Eigen::VectorXcd::Zero(64)); },
                               "Mapped sparse fidelity accepted a zero-trace operator");
}

inline void ComplexSliceContractions()
{
    auto makeState = [](const std::vector<Index> &bonds, double phase) {
        auto state = std::make_shared<TensorNetworks::MPOSimulatorBaseState>();
        for (size_t q = 0; q + 1 < bonds.size(); ++q)
        {
            Interface::TensorType gamma(bonds[q], 2, 2, bonds[q + 1]);
            for (Index i = 0; i < gamma.size(); ++i)
                gamma.data()[i] =
                    .03 * std::complex<double>(std::sin((i + 1.) * (q + 1.) + phase), std::cos(.7 * (i + 1.) + phase));
            gamma(0, 0, 0, 0) += 1.;
            gamma(0, 1, 1, 0) += 1.;
            state->gammas.push_back(std::move(gamma));
            if (q + 2 < bonds.size())
                state->lambdas.push_back(Interface::LambdaType::Ones(bonds[q + 1]));
        }
        return state;
    };
    Implementation a(4), b(4);
    a.setState(makeState({1, 2, 3, 2, 1}, .2));
    b.setState(makeState({1, 3, 2, 4, 1}, .8));
    const Matrix rawA = a.getUnnormalizedDensityMatrix(), rawB = b.getUnnormalizedDensityMatrix();
    const auto expectedOverlap = (rawA.adjoint() * rawB).trace() / (std::conj(rawA.trace()) * rawB.trace());
    for (bool multithreading : {false, true})
    {
        a.SetMultithreading(multithreading);
        b.SetMultithreading(multithreading);
        Close(a.TraceOfSquare(), (rawA * rawA).trace(), "Strided trace-of-square contraction changed ket/bra ordering");
        Close(b.TraceOfSquare(), (rawB * rawB).trace(), "Strided trace-of-square contraction lost complex values");
        Close(a.HilbertSchmidtOverlap(b), expectedOverlap, "Strided overlap lost conjugation or mismatched bond sizes");
        Close(b.HilbertSchmidtOverlap(a), std::conj(expectedOverlap), "Strided overlap lost conjugate symmetry");
    }
}

inline void SharedBasisMixtures()
{
    for (size_t count : {16, 32})
        for (int kind : {0, 1, 2})
        {
            std::vector<std::pair<size_t, double>> terms;
            Matrix expected = Matrix::Zero(128, 128);
            for (size_t i = 0; i < count; ++i)
            {
                const size_t key = kind == 0 ? i : kind == 1 ? i << 2 : (53 * i + 7) % 128;
                const double weight = i == 0 ? std::ldexp(1., -350) : double(i);
                terms.emplace_back(key, weight);
                terms.emplace_back(key, weight / 2.);
                expected(key, key) = weight * 1.5;
            }
            expected /= expected.trace();
            Simulator sim(7);
            sim.ApplyGate(Gates::HadamardGate<>(), 2);
            (void)sim.GetProbability(2);
            sim.setLimitBondDimension(1);
            sim.setToMixtureOfBasisStates(terms);
            Require(sim.getMaxBondDimension() <= 8, "Shared mixture retained a full bond per term");
            Close(sim.getUnnormalizedDensityMatrix(), expected, "Shared paths changed a diagonal mixture");
            const auto key = terms.front().first;
            Close(sim.getBasisStateMatrixElement(key, key) / expected(key, key), 1.,
                  "Prefix sharing lost a weak path or failed to merge a repeated mask");
            sim.dontLimitBondDimension();
            for (Index q : {3, 0, 5})
            {
                const Gates::RyGate<> rotation(.29);
                sim.ApplyGate(rotation, q);
                expected = DenseApply(expected, rotation.getRawOperatorMatrix(), q);
                sim.ApplyGate(Gates::CNOTGate<>(), q + 1, q);
                expected = DenseApply(expected, Gates::CNOTGate<>().getRawOperatorMatrix(), q + 1, q);
            }
            Close(sim.getUnnormalizedDensityMatrix(), expected, "Moving the mixture center changed subsequent gates");
        }

    // Bit vectors need no machine-word limit, even with repeated high bits.
    Simulator wide(72);
    std::vector<std::pair<std::vector<bool>, double>> states;
    for (unsigned i = 0; i < 64; ++i)
    {
        std::vector<bool> bits(72);
        for (unsigned bit = 0; bit < 6; ++bit)
            bits[66 + bit] = ((i >> bit) & 1) != 0;
        states.emplace_back(std::move(bits), i + 1.);
    }
    wide.setToMixtureOfBasisStates(states);
    Require(wide.getMaxBondDimension() <= 8, "Shared paths grew across an inactive prefix");
    for (const auto &[bits, weight] : states)
        Close(wide.getBasisStateProbability(bits), weight / 2080., "High bits collided in a shared mixture");
    Close(wide.Trace(), 1., "Shared mixture was not normalized");

    // Six independent bits, each repeated three times. Fixed padding
    // cannot change the optimal eight paths on either side of the center.
    for (int offset : {0, 24, 48})
    {
        Simulator padded(66);
        states.clear();
        for (int i = 0; i < 64; ++i)
        {
            std::vector<bool> bits(66);
            for (int j = 0; j < 18; ++j)
                bits[offset + j] = ((i >> (j / 3)) & 1) != 0;
            states.emplace_back(std::move(bits), i + 1.);
        }
        padded.setToMixtureOfBasisStates(states);
        Require(padded.getMaxBondDimension() == 8, "Fixed padding changed the mixture width");
        padded.ApplyGate(Gates::CNOTGate<>(), offset + 9, offset + 8);
        for (auto &[bits, weight] : states)
        {
            bits[offset + 9] = bits[offset + 9] != bits[offset + 8];
            Close(padded.getBasisStateProbability(bits), weight / 2080., "Padded mixture lost a path after CX");
        }
    }
}

inline void BalancedSuperoperators()
{
    for (int dim : {4, 16})
    {
        const Matrix id = Matrix::Identity(dim, dim);
        for (bool scalar : {false, true})
            for (int sign : {-1, 1})
            {
                Simulator sim(2);
                int site = 0, exponent = 0;
                for (int power : {60, -60, 1020, -1020})
                {
                    Matrix map = id;
                    const double gain = std::ldexp(1., sign * power);
                    if (scalar)
                        map *= gain;
                    else
                        map(0, 0) = gain;
                    sim.ApplySuperoperator(map, site, 1 - site);
                    exponent += sign * power;
                    Close(std::ldexp(sim.Trace().real(), -exponent), 1., "Direct map lost its raw scale");
                    Close(sim.GetProbability(site), 1., "Direct scale affected the probability");
                    site = 1 - site;
                }
                Close(sim.getUnnormalizedDensityMatrix()(0, 0), 1., "Opposite direct gains failed to cancel");
                sim.ApplySuperoperator(std::ldexp(1., -60) * id, 0, 1);
                Require(!sim.MeasureQubit(0), "Factored attenuation changed collapse");
            }

        const double huge = std::ldexp(1., 1020), tiny = 1. / huge;
        for (bool scalar : {false, true})
        {
            Simulator attenuated(2);
            Matrix op = id;
            if (scalar)
                op *= .75;
            else
                op(0, 0) = std::ldexp(1., -30);
            const int count = scalar ? 150 : 2;
            for (int i = 0; i < count; ++i)
                attenuated.ApplySuperoperator(op, 0, 1);
            Close(attenuated.Trace() / std::pow(op(0, 0).real(), count), 1., "Repeated direct gains lost their scale");
            Close(attenuated.GetProbability(0), 1., "Repeated attenuation changed probabilities");
            Require(!attenuated.MeasureQubit(0), "Repeated attenuation changed collapse");
        }
        const int last = dim - 1;
        Matrix map = Matrix::Zero(dim, dim);
        map(last, 0) = tiny;
        map(0, last) = huge;
        Simulator hidden(2);
        hidden.ApplySuperoperator(map, 1, 0);
        Close(hidden.Trace() / tiny, 1., "Unused map column hid the occupied column");
        Close(hidden.GetProbability(1), 0., "Extreme occupied column mapped to the wrong basis state");
        hidden.ApplySuperoperator(map, 1, 0);
        Close(hidden.Trace(), 1., "Inverting an extreme direct map lost the trace");

        map(0, 0) = huge;
        Simulator rejected(4);
        rejected.ApplyGate(Gates::HadamardGate<>(), 0);
        rejected.ApplyGate(Gates::CNOTGate<>(), 1, 0);
        rejected.setLimitBondDimension(1);
        const auto before = rejected.getUnnormalizedDensityMatrix();
        const auto bonds = rejected.getBondDimensions();
        int cuts = 0;
        rejected.setCutObserver([&](const auto &) { ++cuts; });
        Throws<std::runtime_error>([&] { rejected.ApplySuperoperator(map, 3, 0); },
                                   "Direct map silently discarded a live coefficient");
        Close(rejected.getUnnormalizedDensityMatrix(), before, "Refused map changed the operator");
        Require(rejected.getBondDimensions() == bonds && !cuts, "Refused map leaked routing cuts");

        Simulator cancelling(2);
        map(last, 0) = -std::nextafter(huge, 0.);
        cancelling.ApplySuperoperator(map, 0, 1);
        Throws<std::runtime_error>([&] { cancelling.MeasureQubit(0); },
                                   "Large direct scale disguised a cancellation residual");
        hidden.ApplySuperoperator(Matrix::Zero(dim, dim), 0, 1);
        Close(hidden.Trace(), 0., "Zero direct map was ignored");
        Throws<std::runtime_error>([&] { hidden.GetProbability(0); }, "Zero map allowed a probability");
    }
}

template <class Sim> void BalancedKrausChannels()
{
    for (int dim : {2, 4})
        for (Index q : {0, 1})
        {
            Sim sim(2);
            Matrix op = Matrix::Identity(dim, dim);
            op(dim - 1, dim - 1) = std::ldexp(1., 700);
            const Matrix initial = sim.getUnnormalizedDensityMatrix();
            sim.ApplyKrausOperators(std::vector<Matrix>{op}, q, 1 - q);
            sim.ApplyKrausOperators(std::vector<Matrix>{.6 * op, .8 * op}, q, 1 - q);
            Close(sim.getUnnormalizedDensityMatrix(), initial, "An empty Kraus column changed the density");
            Close(sim.Trace(), 1., "An empty Kraus column changed the trace");

            // Both members share an occupied column but have distinct
            // output bits and weights. Scale them together, in either order.
            for (int e : {-700, 700})
            {
                Sim mixed(2);
                Matrix a = Matrix::Zero(dim, dim), b = a;
                a(0, 0) = std::ldexp(.6, e);
                b(1, 0) = std::ldexp(.8, e);
                a(dim - 1, dim - 1) = std::ldexp(1., -e);
                mixed.ApplyKrausOperators(std::vector<Matrix>{a, b}, q, 1 - q);
                Close(mixed.GetProbability(q), .36, "A scaled Kraus family changed relative branch weights");
                mixed.ApplyOperator(Gates::SingleQubitGate<>(std::ldexp(1., -e) * Matrix::Identity(2, 2)), q);
                Matrix expected = Matrix::Zero(4, 4);
                expected(0, 0) = .36;
                const Index excited = Index{1} << q;
                expected(excited, excited) = .64;
                Close(mixed.getUnnormalizedDensityMatrix(), expected, "Kraus scaling lost the raw branch weights");
            }
            sim.setKrausCompletenessCheck(Interface::KrausCompletenessCheck::Strict);
            Throws<std::invalid_argument>([&] { sim.ApplyKrausOperators(std::vector<Matrix>{op}, q, 1 - q); },
                                          "Occupied-column scaling bypassed strict completeness");
            Close(sim.getUnnormalizedDensityMatrix(), initial, "A refused Kraus family changed the state");
        }

    for (int exponent : {10, 120, 300})
    {
        Sim sim(2);
        const auto initial = sim.getUnnormalizedDensityMatrix();
        for (int sign : {1, -1})
            for (int i = 0; i < (exponent == 10 ? 60 : 5); ++i)
                for (int q = 0; q < 2; ++q)
                {
                    Matrix a = Matrix::Zero(2, 2), b = a;
                    a(0, 0) = std::ldexp(1., (q ? -sign : sign) * exponent);
                    b(1, 1) = 1.;
                    sim.ApplyKrausOperators(std::vector<Matrix>{a, b}, q);
                    Close(std::ldexp(sim.Trace().real(), q ? 0 : -2 * sign * exponent), 1.,
                          "Opposite Kraus gains overflowed a local tensor");
                    if (q)
                        Close(sim.GetProbability(q), 1., "Kraus balancing left a stale probability");
                }
        Close(sim.getUnnormalizedDensityMatrix(), initial, "Repeated reciprocal Kraus gains changed the state");
    }
}

inline void ExactSpectators()
{
    // Both coefficients of the occupied input matter. If they cannot
    // share a double exponent, refuse before publishing routing changes.
    for (bool channel : {false, true})
    {
        Simulator sim(4);
        sim.ApplyGate(Gates::HadamardGate<>(), 0);
        sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
        sim.setLimitBondDimension(1);
        const auto initial = sim.getUnnormalizedDensityMatrix();
        const auto placement = sim.getQubitsMap();
        int cuts = 0;
        sim.setCutObserver([&](const auto &) { ++cuts; });
        Matrix op = Matrix::Zero(4, 4);
        op.row(0).setConstant(std::ldexp(1., 700));
        op.row(3).setConstant(std::ldexp(1., -700));
        Throws<std::runtime_error>(
            [&] {
                if (channel)
                    sim.ApplyKrausOperators(std::vector<Matrix>{.6 * op, .8 * op}, 3, 0);
                else
                    sim.ApplyOperator(Gates::TwoQubitsGate<>(op), 3, 0);
            },
            "A routed MPO channel discarded a live coefficient");
        Require(!cuts && sim.getQubitsMap() == placement, "A rejected channel published routing changes");
        Close(sim.getUnnormalizedDensityMatrix(), initial, "A rejected channel altered the density");
    }

    const Matrix x = Gates::PauliXGate<>().getRawOperatorMatrix();
    for (int bit : {0, 1})
    {
        Simulator sim(4);
        sim.ApplyGate(Gates::HadamardGate<>(), 0);
        sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
        sim.ApplyGate(Gates::HadamardGate<>(), 3);
        sim.setLimitBondDimension(1);
        const auto before = sim.getUnnormalizedDensityMatrix();
        const auto placement = sim.getQubitsMap();
        int cuts = 0, notified = 0;
        sim.setCutObserver([&](const auto &) { ++cuts; });
        sim.SetBondDimensionCallback([&](const auto &) { ++notified; });
        const Index first = bit ? 0 : 3, second = bit ? 3 : 0;
        Matrix p = Matrix::Zero(4, 4), flip = p;
        for (int i = 0; i < 4; ++i)
        {
            p(i, i) = (i >> bit) & 1;
            flip(i ^ (1 << bit), i) = 1.;
        }
        Matrix local = Matrix::Zero(2, 2);
        local(1, 1) = 1.;
        const Matrix projected = DenseApply(before, local, 3);
        sim.ApplyOperator(Gates::TwoQubitsGate<>(p), first, second);
        Close(sim.getUnnormalizedDensityMatrix(), projected, "A raw projector spent a spectator's bond");
        sim.ApplyOperatorAndNormalize(Gates::TwoQubitsGate<>(p), first, second);
        const Matrix selected = 2. * projected;
        Close(sim.getUnnormalizedDensityMatrix(), selected, "A normalized projector spent a spectator's bond");

        sim.setKrausCompletenessCheck(Interface::KrausCompletenessCheck::Strict);
        const Matrix id = Matrix::Identity(4, 4);
        sim.ApplyKrausOperators(
            std::vector<Gates::AppliedGate<>>{Gates::AppliedGate<>(Matrix(.6 * id), first, second),
                                              Gates::AppliedGate<>(Matrix(.8 * flip), first, second)});
        const Matrix mixed = .36 * selected + .64 * DenseApply(selected, x, 3);
        Close(sim.getUnnormalizedDensityMatrix(), mixed, "A common Kraus spectator was routed");
        Matrix map = Matrix::Zero(16, 16);
        for (int i = 0; i < 16; ++i)
            map(i ^ (5 << bit), i) = std::complex<double>(0., 1.);
        sim.ApplySuperoperator(map, first, second);
        Close(sim.getUnnormalizedDensityMatrix(), Matrix(std::complex<double>(0., 1.) * DenseApply(mixed, x, 3)),
              "A direct spectator changed the phase or ket/bra order");
        Require(cuts == 0 && notified == 4 && sim.getQubitsMap() == placement,
                "A spectator moved wires, emitted cuts or lost a notification");
    }

    Simulator mixed(2);
    Matrix x0 = Matrix::Zero(4, 4), x1 = x0;
    for (int i = 0; i < 4; ++i)
    {
        x0(i ^ 1, i) = 1.;
        x1(i ^ 2, i) = 1.;
    }
    mixed.ApplyKrausOperators(std::vector<Matrix>{.6 * x0, .8 * x1}, 0, 1);
    Close(mixed.getBasisStateMatrixElement(1, 1), .36, "Dropped a wire used by the first Kraus member");
    Close(mixed.getBasisStateMatrixElement(2, 2), .64, "Dropped a wire used by the second Kraus member");
    int cuts = 0;
    mixed.setCutObserver([&](const auto &) { ++cuts; });
    x0(3, 0) = std::ldexp(1., -100);
    mixed.ApplyGate(Gates::TwoQubitsGate<>(x0), 0, 1);
    Require(cuts == 1, "A nonzero spectator coupling was silently dropped");
}

inline void SeparatedNoiseChannels()
{
    // Choi rank two can still be a product. X on the low bit is common
    // to both Kraus members while the high bit is randomly flipped.
    {
        Simulator sim(6);
        const auto initial = sim.getQubitsMap();
        std::vector<Matrix> ops(2, Matrix::Zero(4, 4));
        for (int i = 0; i < 4; ++i)
        {
            ops[0](i ^ 1, i) = std::sqrt(.5);
            ops[1](i ^ 3, i) = std::sqrt(.5);
        }
        sim.ApplyKrausOperators(ops, 5, 0);
        Require(sim.getQubitsMap() == initial, "Two-member local channel was routed");
        Close(sim.getBasisStateMatrixElement(32, 32), .5, "Common X was lost");
        Close(sim.getBasisStateMatrixElement(33, 33), .5, "Independent flip was lost");
    }

    enum class Channel
    {
        Product,
        SharedFlip,
        UnequalProduct,
        ScaledProduct,
        SharedPhase,
        OppositePhase
    };
    for (auto channel : {Channel::Product, Channel::SharedFlip, Channel::UnequalProduct, Channel::ScaledProduct,
                         Channel::SharedPhase, Channel::OppositePhase})
        for (bool direct : {false, true})
            for (int first : {0, 5})
            {
                if (!direct && channel == Channel::ScaledProduct)
                    continue;
                const bool correlated = channel == Channel::SharedFlip || channel == Channel::SharedPhase ||
                                        channel == Channel::OppositePhase;
                Simulator sim(6);
                sim.setLimitBondDimension(correlated ? 8 : 4);
                for (int q : {0, 2, 4})
                {
                    sim.ApplyGate(Gates::HadamardGate<>(), q);
                    sim.ApplyGate(Gates::CNOTGate<>(), q + 1, q);
                }
                std::vector<Matrix> ops;
                Matrix map = Matrix::Zero(16, 16), expected = Matrix::Zero(64, 64);
                const auto add = [&](int mask, int phase, double c) {
                    auto &k = ops.emplace_back(Matrix::Zero(4, 4));
                    Eigen::VectorXcd v = Eigen::VectorXcd::Zero(64);
                    const int flip = ((mask & 1) << first) | ((mask >> 1) << (5 - first));
                    for (int i = 0; i < 4; ++i)
                    {
                        const int odd = phase & i;
                        const double sign = odd == 1 || odd == 2 ? -1. : 1.;
                        k(i ^ mask, i) = (mask & 1) ? std::complex<double>(0., sign * c) : sign * c;
                    }
                    for (int i = 0; i < 16; ++i)
                        map(i ^ (5 * mask), i) += k((i & 3) ^ mask, i & 3) * std::conj(k((i >> 2) ^ mask, i >> 2));
                    for (int x : {0, 3, 12, 15, 48, 51, 60, 63})
                    {
                        const int i = ((x >> first) & 1) | (((x >> (5 - first)) & 1) << 1);
                        v[x ^ flip] = k(i ^ mask, i);
                    }
                    expected += v * v.adjoint() / 8.;
                };
                if (channel == Channel::Product)
                    for (int mask : {0, 1, 2, 3})
                        add(mask, mask & 1, .5);
                else if (channel == Channel::SharedFlip)
                {
                    add(0, 0, .6);
                    add(3, 1, .8);
                }
                else if (channel == Channel::UnequalProduct || channel == Channel::ScaledProduct)
                {
                    // Independent flips with probabilities 1/8 and 7/32.
                    // Squared amplitudes sum exactly to (175,25,49,7)/256.
                    const int low = first ? 2 : 1;
                    const int flip = channel == Channel::ScaledProduct ? (3 ^ low) : 0;
                    for (int i : {13, 2, 1, 1})
                        add(flip, 0, i / 16.);
                    add(flip ^ low, 0, 5. / 16.);
                    add(flip ^ (3 ^ low), 0, 7. / 16.);
                    for (int i : {2, 1, 1, 1})
                        add(flip ^ 3, 0, i / 16.);
                }
                else if (channel == Channel::SharedPhase)
                {
                    for (int phase : {0, 0, 3, 3})
                        add(0, phase, .5);
                }
                else
                {
                    add(1, 1, .6);
                    add(1, 2, .8);
                }
                if (channel == Channel::ScaledProduct)
                {
                    map *= 8.;
                    expected *= 8.;
                }
                int cuts = 0;
                sim.setCutObserver([&](const auto &) { ++cuts; });
                const auto initial = sim.getQubitsMap();
                if (direct)
                    sim.ApplySuperoperator(map, first, 5 - first);
                else
                    sim.ApplyKrausOperators(ops, first, 5 - first);
                Require(!cuts && initial == sim.getQubitsMap(), "Unexpected routing of a separable or shared draw");
                Close(sim.getUnnormalizedDensityMatrix(), expected, "Wrong independent or correlated channel");
                sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
                expected = DenseApply(expected, Gates::CNOTGate<>().getRawOperatorMatrix(), 1, 0);
                Close(sim.getUnnormalizedDensityMatrix(), expected, "Incorrect gauge after channel");
            }
}

inline void LogicalWireOperations()
{
    // Three Bell pairs fit the original cap throughout a product channel.
    // An unnecessary routing swap would cross two independent bonds.
    for (bool direct : {false, true})
    {
        Simulator chain(6), reference(6);
        for (auto *s : {&chain, &reference})
        {
            s->setLimitBondDimension(4);
            for (int q : {0, 2, 4})
            {
                s->ApplyGate(Gates::HadamardGate<>(), q);
                s->ApplyGate(Gates::CNOTGate<>(), q + 1, q);
            }
        }
        int count = 0;
        chain.setCutObserver([&](const auto &) { ++count; });
        const auto placement = chain.getQubitsMap();
        Matrix product = Matrix::Zero(4, 4);
        for (int j = 0; j < 4; ++j)
            product(j ^ 1, j) = (j & 2) ? std::complex<double>(0., 1.) : 1.;
        if (direct)
        {
            Matrix channel = Matrix::Zero(16, 16);
            for (int j = 0; j < 16; ++j)
                channel(j ^ 5, j) = product((j & 3) ^ 1, j & 3) * std::conj(product((j >> 2) ^ 1, j >> 2));
            chain.ApplySuperoperator(channel, 5, 0);
        }
        else
            chain.ApplyKrausOperators(
                std::vector<Matrix>{Matrix::Zero(4, 4), .6 * product, std::complex<double>(0., -.8) * product}, 5, 0);
        Matrix local = Matrix::Identity(2, 2);
        local(1, 1) = std::complex<double>(0., 1.);
        reference.ApplyGate(Gates::SingleQubitGate<>(local), 0);
        reference.ApplyGate(Gates::PauliXGate<>(), 5);
        Close(chain.getUnnormalizedDensityMatrix(), reference.getUnnormalizedDensityMatrix(),
              "Incorrect local product channel");
        Require(!count && chain.getQubitsMap() == placement, "A product channel routed through a full bond");
    }

    Simulator sim(3);
    sim.SetInitialQubitsMap({2, 0, 1});
    sim.ApplyGate(Gates::HadamardGate<>(), 0);
    sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    sim.ApplyGate(Gates::RyGate<>(.29), 2);
    sim.setLimitBondDimension(1);
    Matrix expected = sim.getUnnormalizedDensityMatrix();
    int cuts = 0;
    sim.setCutObserver([&](const auto &) { ++cuts; });
    std::array<int, 3> order{0, 1, 2};
    do
    {
        Matrix permutation = Matrix::Zero(8, 8);
        for (int col = 0; col < 8; ++col)
            permutation(((col >> order[0]) & 1) | (((col >> order[1]) & 1) << 1) | (((col >> order[2]) & 1) << 2),
                        col) = 1.;
        const auto saved = sim.getQubitsMap();
        Throws<std::runtime_error>(
            [&] { sim.ApplyOperatorAndNormalize(Gates::ThreeQubitsGate<>(1E-8 * permutation), 0, 1, 2); },
            "A weak wire permutation passed postselection");
        Require(sim.getQubitsMap() == saved, "A refused wire permutation committed a relabeling");
        sim.ApplyOperator(Gates::ThreeQubitsGate<>(std::complex<double>(0., 2.) * permutation), 0, 1, 2);
        expected = (permutation * expected * permutation.adjoint()).eval();
        Close(sim.getUnnormalizedDensityMatrix(), Matrix(4. * expected), "A wire permutation lost its raw gain");
        sim.ApplyOperatorAndNormalize(Gates::ThreeQubitsGate<>(permutation), 0, 1, 2);
        expected = (permutation * expected * permutation.adjoint()).eval();
        Close(sim.getUnnormalizedDensityMatrix(), expected, "A normalized permutation changed wire order");
    } while (std::next_permutation(order.begin(), order.end()));

    for (int mask : {1, 2, 4, 3, 5, 6, 7})
    {
        Matrix product = Matrix::Zero(8, 8);
        for (int i = 0; i < 8; ++i)
            product(i ^ mask, i) = std::complex<double>(0., 1.);
        sim.ApplyGate(Gates::ThreeQubitsGate<>(product), 0, 1, 2);
        expected = (product * expected * product.adjoint()).eval();
        Close(sim.getUnnormalizedDensityMatrix(), expected, "A padded local product spent a spectator bond");
    }
    Matrix p = Matrix::Zero(8, 8);
    for (int i = 4; i < 8; ++i)
        p(i, i) = 1.;
    sim.ApplyOperatorAndNormalize(Gates::ThreeQubitsGate<>(p), 0, 1, 2);
    expected = (p * expected * p).eval();
    expected /= expected.trace();
    Close(sim.getUnnormalizedDensityMatrix(), expected, "A three-site projector lost spectator coherence");
    Require(cuts == 0 && sim.getMaxBondDimension() == 4, "A logical operation used a physical split");
}

inline void EquivalentIdentityChannels()
{
    const Matrix id = Matrix::Identity(4, 4), swap = Gates::SwapGate<>().getRawOperatorMatrix();
    const Matrix direct = Matrix::Identity(16, 16);
    Matrix exchange = Matrix::Zero(16, 16);
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            exchange.block<4, 4>(4 * i, 4 * j) = swap(i, j) * swap;
    for (int q : {1, 3})
    {
        Simulator sim(4);
        sim.ApplyGate(Gates::HadamardGate<>(), 0);
        sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
        const auto before = sim.getUnnormalizedDensityMatrix();
        const auto bonds = sim.getBondDimensions();
        const auto exchanged = DenseApply(before, swap, 0, q);
        sim.setLimitBondDimension(1);
        int notifications = 0, cuts = 0, routes = 0;
        sim.SetBondDimensionCallback([&](const auto &) { ++notifications; });
        sim.setCutObserver([&](const auto &) { ++cuts; });
        sim.SetMeetingPositionCallback([&](const auto &) {
            ++routes;
            return 0;
        });
        sim.ApplySuperoperator(direct, 0, q);
        sim.ApplyOperator(Gates::TwoQubitsGate<>(id), 0, q);
        sim.ApplyOperatorAndNormalize(Gates::AppliedGate<>(id, 0, q));
        const Gates::AppliedGate<> triple(Matrix(2. * Matrix::Identity(8, 8)), 0, q, 2);
        sim.ApplyOperator(triple);
        Close(sim.getUnnormalizedDensityMatrix(), Matrix(4. * before), "Three-site identity changed the density");
        sim.ApplyOperatorAndNormalize(triple);
        sim.setKrausCompletenessCheck(Interface::KrausCompletenessCheck::Strict);
        sim.ApplyKrausOperators(std::vector<Matrix>{.6 * id, .8 * id}, 0, q);
        Close(sim.getUnnormalizedDensityMatrix(), before, "Equivalent identity spent the lowered budget");
        Throws<std::invalid_argument>([&] { sim.ApplyKrausOperators(std::vector<Matrix>{.6 * swap, .7 * swap}, 0, q); },
                                      "Incomplete SWAP channel bypassed the strict check");
        Throws<std::runtime_error>([&] { sim.ApplyOperatorAndNormalize(Gates::TwoQubitsGate<>(1E-7 * swap), 0, q); },
                                   "Weak normalized SWAP bypassed the weight guard");
        Close(sim.getUnnormalizedDensityMatrix(), before, "A rejected SWAP committed a relabeling");
        sim.ApplyKrausOperators(std::vector<Matrix>{Matrix::Zero(4, 4), .6 * swap, .8 * swap}, q, 0);
        Close(sim.getUnnormalizedDensityMatrix(), exchanged, "SWAP channel changed the density");
        const std::complex<double> phase(0., 2.);
        sim.ApplySuperoperator(phase * exchange, 0, q);
        Close(sim.getUnnormalizedDensityMatrix(), Matrix(phase * before), "Direct SWAP lost its scalar phase");
        Throws<std::runtime_error>([&] { sim.ApplyOperatorAndNormalize(Gates::TwoQubitsGate<>(id), 0, q); },
                                   "Normalized identity accepted an imaginary trace");
        sim.ApplySuperoperator(direct / phase, q, 0);
        sim.ApplyOperator(Gates::TwoQubitsGate<>(phase * swap), 0, q);
        Close(sim.getUnnormalizedDensityMatrix(), Matrix(4. * exchanged), "Raw SWAP did not square its gain");
        sim.ApplyOperatorAndNormalize(Gates::TwoQubitsGate<>(phase * swap), q, 0);
        Close(sim.getUnnormalizedDensityMatrix(), before, "Normalized SWAP failed to restore unit trace");
        Require(notifications == 11 && !cuts && !routes && sim.getBondDimensions() == bonds,
                "Equivalent maps changed bonds, routed or misreported an update");
    }

    Simulator mixed(2);
    mixed.setToBasisState(size_t{1});
    mixed.ApplyKrausOperators(std::vector<Matrix>{.6 * id, .8 * swap}, 0, 1);
    Close(mixed.GetProbability(0), .64, "Different permutations were merged");
    for (int e : {650, -650})
        mixed.ApplyKrausOperators(std::vector<Matrix>{std::ldexp(.6, e) * id, std::ldexp(.8, e) * id}, 1, 0);
    Close(mixed.Trace(), 1., "Extreme multi-Kraus scale did not cancel");
}

inline void ScalarPermutationChannels()
{
    const Matrix id = Matrix::Identity(4, 4), swap = Gates::SwapGate<>().getRawOperatorMatrix();
    Simulator sim(4);
    sim.ApplyGate(Gates::HadamardGate<>(), 0);
    sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    const auto before = sim.getUnnormalizedDensityMatrix();
    const auto bonds = sim.getBondDimensions();
    sim.setLimitBondDimension(1);
    int cuts = 0, notifications = 0, routes = 0;
    sim.setCutObserver([&](const auto &) { ++cuts; });
    sim.SetBondDimensionCallback([&](const auto &) { ++notifications; });
    sim.SetMeetingPositionCallback([&](const auto &) {
        ++routes;
        return 0;
    });
    sim.setKrausCompletenessCheck(Interface::KrausCompletenessCheck::Strict);
    sim.ApplyKrausOperators(std::vector<Matrix>{id}, 0, 1);
    sim.ApplyKrausOperators(std::vector<Matrix>{std::complex<double>(0., 1.) * id}, 3, 0);
    Close(sim.getUnnormalizedDensityMatrix(), before, "Identity channel spent the lowered cap");
    Throws<std::invalid_argument>([&] { sim.ApplyKrausOperators(std::vector<Matrix>{.5 * swap}, 0, 3); },
                                  "Scalar SWAP bypassed strict completeness");
    sim.ApplyKrausOperators(std::vector<Gates::AppliedGate<>>{Gates::AppliedGate<>(swap, 3, 0)});
    Close(sim.getUnnormalizedDensityMatrix(), DenseApply(before, swap, 3, 0), "Remote Kraus SWAP lost the map");
    sim.setKrausCompletenessCheck(Interface::KrausCompletenessCheck::Ignore);
    sim.ApplyKrausOperators(std::vector<Matrix>{std::complex<double>(.3, .4) * swap}, 0, 3);
    Close(sim.getUnnormalizedDensityMatrix(), Matrix(.25 * before), "Scalar SWAP lost its raw gain");
    for (int e : {600, -600})
        sim.ApplyKrausOperators(std::vector<Matrix>{std::ldexp(1., e) * id}, 0, 1);
    Close(sim.getUnnormalizedDensityMatrix(), Matrix(.25 * before), "Extreme scalar channel lost its binary scale");
    Require(sim.getBondDimensions() == bonds && cuts == 0 && routes == 0 && notifications == 6,
            "Scalar permutation channels changed bonds, routed or misreported an update");
    sim.ApplyKrausOperators(std::vector<Matrix>{Matrix::Zero(4, 4)}, 0, 3);
    Close(sim.Trace(), 0., "Zero Kraus operator acted as identity");

    Implementation direct(2);
    direct.ApplyGate(Gates::HadamardGate<>(), 0);
    direct.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    const auto bell = direct.getUnnormalizedDensityMatrix();
    direct.setLimitBondDimension(1);
    direct.ApplyKrausOperators(std::vector<Matrix>{id}, 0, 1);
    Close(direct.getUnnormalizedDensityMatrix(), bell, "Physical identity channel spent the lowered cap");

    Simulator almostIdentity(2);
    Matrix perturbed = id;
    perturbed(3, 0) = 1E-5;
    const auto expected = DenseApply(almostIdentity.getUnnormalizedDensityMatrix(), perturbed, 0, 1);
    almostIdentity.ApplyKrausOperators(std::vector<Matrix>{perturbed}, 0, 1);
    Close(almostIdentity.getUnnormalizedDensityMatrix(), expected,
          "Almost-identity channel lost its off-diagonal entry");
}

inline void PhysicalSwaps()
{
    Implementation prepared(5);
    prepared.SetMultithreading(false);
    for (int layer = 0; layer < 3; ++layer)
    {
        for (Index q = 0; q < 5; ++q)
        {
            prepared.ApplyGate(Gates::RyGate<>(.31 + .17 * q + .23 * layer), q);
            prepared.ApplyGate(Gates::RxGate<>(.19 + .11 * q + .29 * layer), q);
        }
        for (Index q = 0; q < 4; ++q)
            prepared.ApplyGate(Gates::CNOTGate<>(), q + 1, q);
    }
    const Gates::SwapGate<> swap;
    const Matrix swapMatrix = swap.getRawOperatorMatrix();
    for (bool mixed : {false, true})
    {
        Implementation input = prepared;
        if (mixed)
        {
            input.ApplyAmplitudeDamping(1, .23);
            input.ApplyDepolarizingNoise(3, .17);
        }
        const Matrix original = input.getUnnormalizedDensityMatrix();
        // Cover end bonds and rectangular interior SVD matrices, both argument
        // orders, named gates and raw operators, with and without compression.
        for (bool conservative : {false, true})
            for (Index bond = 0; bond < 4; ++bond)
                for (bool reversed : {false, true})
                    for (int entry = 0; entry < 3; ++entry)
                    {
                        Implementation sim = input;
                        if (conservative)
                            sim.setLimitBondDimension(1024);
                        const Index target = bond + (reversed ? 0 : 1);
                        const Index control = bond + (reversed ? 1 : 0);
                        if (entry == 0)
                            sim.ApplyGate(swap, target, control);
                        else if (entry == 1)
                            sim.ApplyOperator(Gates::TwoQubitsGate<>(swapMatrix), target, control);
                        else
                            sim.ApplyOperator(Gates::AppliedGate<>(swapMatrix, target, control));
                        Close(sim.getUnnormalizedDensityMatrix(), DenseApply(original, swapMatrix, target, control),
                              "Physical SWAP differs from dense evolution");
                        Close(sim.Trace(), original.trace(), "Physical SWAP changed the trace");
                        sim.ApplyGate(swap, control, target);
                        Close(sim.getUnnormalizedDensityMatrix(), original, "Two physical SWAPs changed the state");
                    }

        // The single-Kraus channel retains the general tensor contraction path.
        // Compare actual cuts, both threshold modes, and post-truncation patches.
        for (int compression = 0; compression < 3; ++compression)
            for (bool patches : {false, true})
                for (bool reversed : {false, true})
                {
                    Implementation sim = input, reference = input;
                    for (auto *mpo : {&sim, &reference})
                    {
                        if (compression == 0)
                            mpo->setLimitBondDimension(3);
                        else
                        {
                            mpo->setTruncationMode(compression == 1 ? Interface::TruncationMode::RelativeToMax
                                                                    : Interface::TruncationMode::DiscardedWeight);
                            mpo->setLimitEntanglement(compression == 1 ? .2 : .03);
                        }
                        mpo->setHermitizeAfterTruncation(patches);
                        mpo->setRestoreTraceAfterTruncation(patches);
                    }
                    const Index target = reversed ? 1 : 2, control = reversed ? 2 : 1;
                    sim.ApplyGate(swap, target, control);
                    reference.ApplyKrausOperators(std::vector<Matrix>{swapMatrix}, target, control);
                    Close(sim.getUnnormalizedDensityMatrix(), reference.getUnnormalizedDensityMatrix(),
                          "Compressed physical SWAP differs from the general channel path");
                    Require(sim.getBondDimensions() == reference.getBondDimensions(),
                            "Physical SWAP changed truncation decisions");
                    Require((sim.getUnnormalizedDensityMatrix() - DenseApply(original, swapMatrix, target, control))
                                    .norm() > 1E-6,
                            "Physical SWAP fixture did not exercise truncation");
                    for (auto *mpo : {&sim, &reference})
                        mpo->ApplyGate(Gates::CNOTGate<>(), 4, 3);
                    Close(sim.getUnnormalizedDensityMatrix(), reference.getUnnormalizedDensityMatrix(),
                          "Physical SWAP damaged subsequent canonical updates");
                }
    }

    Matrix perturbed = swapMatrix;
    perturbed(0, 1) = {1E-5, -2E-5};
    for (const Matrix &op : {Matrix(.4 * swapMatrix), Matrix(Gates::iSwapGate<>().getRawOperatorMatrix()), perturbed})
    {
        Implementation sim = prepared;
        const Matrix expected = DenseApply(sim.getUnnormalizedDensityMatrix(), op, 2, 1);
        sim.ApplyOperator(Gates::TwoQubitsGate<>(op), 2, 1);
        Close(sim.getUnnormalizedDensityMatrix(), expected, "SWAP-like operator lost its coefficients");
    }

    Implementation normalized = prepared;
    normalized.ApplyOperator(Gates::SingleQubitGate<>(.4 * Matrix::Identity(2, 2)), 0);
    Matrix expected = DenseApply(normalized.getUnnormalizedDensityMatrix(), swapMatrix, 1, 2);
    expected /= expected.trace();
    normalized.ApplyOperatorAndNormalize(Gates::AppliedGate<>(swapMatrix, 1, 2));
    Close(normalized.getUnnormalizedDensityMatrix(), expected, "Normalized physical SWAP changed the state");

    Implementation cached(3);
    cached.setToBasisState(size_t{1});
    Require(cached.MeasureNoCollapse().at(0), "Physical SWAP sampling fixture is incorrect");
    cached.ApplyGate(swap, 1, 0);
    const auto sample = cached.MeasureNoCollapse();
    Require(!sample.at(0) && sample.at(1) && !sample.at(2), "Physical SWAP retained stale sampling data");
}

// A circuit followed by its inverse leaves every qubit in |0>, and what the tensors then hold of |1> is the
// rounding of the contractions. A normalization onto it was accepted whenever that rounding was above epsilon,
// and left an operator of trace one that was no state.
template <class Sim> void CheckRoundingWeights()
{
    constexpr Index n = 5;
    Sim sim(n);
    sim.SetSeed(0x4D504F03ULL);
    std::vector<std::tuple<Matrix, Index, Index>> applied;
    const Matrix cnot = Gates::CNOTGate<>().getRawOperatorMatrix();
    for (int layer = 0; layer < 12; ++layer)
    {
        for (Index q = 0; q < n; ++q)
        {
            applied.emplace_back(Gates::RyGate<>(.37 + .21 * q + .13 * layer).getRawOperatorMatrix(), q, -1);
            applied.emplace_back(Gates::RxGate<>(.53 + .17 * q - .11 * layer).getRawOperatorMatrix(), q, -1);
        }
        for (Index q = layer % 2; q + 1 < n; q += 2)
            applied.emplace_back(cnot, q + 1, q);
    }
    const auto apply = [&sim](const Matrix &matrix, Index qubit, Index control) {
        if (control < 0)
            sim.ApplyGate(Gates::SingleQubitGate<>(matrix), qubit);
        else
            sim.ApplyGate(Gates::TwoQubitsGate<>(matrix), qubit, control);
    };
    for (const auto &[matrix, qubit, control] : applied)
        apply(matrix, qubit, control);
    for (auto it = applied.rbegin(); it != applied.rend(); ++it)
        apply(Matrix(std::get<0>(*it).adjoint()), std::get<1>(*it), std::get<2>(*it));

    Matrix expected = Matrix::Zero(Index{1} << n, Index{1} << n);
    expected(0, 0) = 1.;
    Close(sim.getUnnormalizedDensityMatrix(), expected, "A circuit and its inverse did not return the first state");

    Matrix projectOne = Matrix::Zero(2, 2), projectOnes = Matrix::Zero(4, 4);
    projectOne(1, 1) = 1.;
    projectOnes(3, 3) = 1.;
    for (Index q = 0; q < n; ++q)
    {
        Throws<std::runtime_error>([&] { sim.ApplyOperatorAndNormalize(Gates::SingleQubitGate<>(projectOne), q); },
                                   "The rounding of a qubit in |0> was normalized into a state");
        if (q + 1 < n)
            Throws<std::runtime_error>(
                [&] { sim.ApplyOperatorAndNormalize(Gates::TwoQubitsGate<>(projectOnes), q + 1, q); },
                "The rounding of two qubits in |00> was normalized into a state");
    }
    if constexpr (std::is_same_v<Sim, Simulator>)
        Throws<std::runtime_error>([&] { sim.ApplyOperatorAndNormalize(Gates::TwoQubitsGate<>(projectOnes), 4, 0); },
                                   "The rounding of two distant qubits in |00> was normalized into a state");
    Close(sim.getUnnormalizedDensityMatrix(), expected, "A refused normalization changed the state");
    for (Index q = 0; q < n; ++q)
        Require(!sim.MeasureQubit(q), "A measurement took an outcome that has only rounding for a probability");
    Close(sim.getUnnormalizedDensityMatrix(), expected, "Measuring qubits in |0> changed the state");

    // a weight below zero is no branch either: dividing by it flips the sign of the operator
    Sim negative(1);
    auto state = std::static_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(negative.getState());
    state->gammas[0].setZero();
    state->gammas[0](0, 0, 0, 0) = 1.;
    state->gammas[0](0, 1, 1, 0) = -.1;
    negative.setState(state);
    const Matrix raw = negative.getUnnormalizedDensityMatrix();
    Throws<std::runtime_error>([&] { negative.ApplyOperatorAndNormalize(Gates::SingleQubitGate<>(projectOne), 0); },
                               "A branch of negative weight was normalized into a state");
    Close(negative.getUnnormalizedDensityMatrix(), raw, "A refused negative branch changed the operator");

    // a small weight that is resolved is a branch: sqrt(1 - w) |00> + sqrt(w) |11> with w = 1e-8
    Sim weak(2);
    weak.ApplyGate(Gates::RyGate<>(2. * std::asin(1E-4)), 0);
    weak.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    weak.ApplyOperatorAndNormalize(Gates::SingleQubitGate<>(projectOne), 1);
    Require(std::abs(weak.Trace() - 1.) < 1E-12 && std::abs(weak.getUnnormalizedDensityMatrix()(3, 3) - 1.) < 1E-6,
            "A branch of weight 1e-8 was not normalized");
}

inline void RoundingWeights()
{
    CheckRoundingWeights<Implementation>();
    CheckRoundingWeights<Simulator>();
}

// The thresholds of a normalization are relative to the trace the operator is applied to. On a Bell pair scaled
// to a trace of 3e-16 each outcome has a probability of one half and a trace of 1.5e-16, below epsilon.
template <class Sim> void CheckScaledOperatorOutcomes()
{
    Matrix projectOne = Matrix::Zero(2, 2), projectOnes = Matrix::Zero(4, 4);
    projectOne(1, 1) = 1.;
    projectOnes(3, 3) = 1.;
    for (int use = 0; use < 3; ++use)
    {
        Sim sim(2);
        sim.SetSeed(0x4D504F04ULL);
        sim.ApplyGate(Gates::HadamardGate<>(), 0);
        sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
        sim.ApplyOperator(Gates::SingleQubitGate<>(std::sqrt(3E-16) * Matrix::Identity(2, 2)), 0);
        Require(std::abs(sim.Trace() - 3E-16) < 1E-28, "The scaled Bell pair does not have the trace it was given");
        Close(sim.GetProbability(1), .5, "The probability of a scaled operator is not normalized by its trace");
        bool outcome = true;
        if (use == 0)
            outcome = sim.MeasureQubit(1);
        else if (use == 1)
            sim.ApplyOperatorAndNormalize(Gates::SingleQubitGate<>(projectOne), 1);
        else
            sim.ApplyOperatorAndNormalize(Gates::TwoQubitsGate<>(projectOnes), 1, 0);
        const Index collapsed = outcome ? 3 : 0;
        Close(sim.Trace(), 1., "An ordinary outcome of a scaled operator was not normalized");
        Close(sim.getUnnormalizedDensityMatrix()(collapsed, collapsed), 1.,
              "An ordinary outcome of a scaled operator left the wrong state");
    }
}

inline void ScaledOperatorOutcomes()
{
    CheckScaledOperatorOutcomes<Implementation>();
    CheckScaledOperatorOutcomes<Simulator>();
}

// Restoring the trace is a repair after a truncation. Hermitize() on its own keeps the trace of
// (rho + rho^dagger) / 2, so an operator that is deliberately not normalized stays as it is.
template <class Sim> void CheckHermitizeTrace()
{
    Sim sim(2);
    sim.setToMixtureOfBasisStates(std::vector<std::pair<size_t, double>>{{0, .1}, {1, .2}, {2, .3}, {3, .4}});
    sim.ApplyOperator(Gates::SingleQubitGate<>(.5 * Matrix::Identity(2, 2)), 0);
    sim.setRestoreTraceAfterTruncation(true);
    const Matrix before = sim.getUnnormalizedDensityMatrix();
    Close(sim.Trace(), .25, "The scaled mixture does not have the trace it was given");
    sim.Hermitize();
    Close(sim.Trace(), .25, "Hermitize restored the trace although nothing was truncated");
    Close(sim.getUnnormalizedDensityMatrix(), before, "Hermitize changed a Hermitian operator");
    sim.setLimitBondDimension(1);
    sim.Hermitize();
    Close(sim.Trace(), 1., "Hermitize did not restore the trace after its own truncation");
}

inline void HermitizeTrace()
{
    CheckHermitizeTrace<Implementation>();
    CheckHermitizeTrace<Simulator>();
}

// A normalized operator that truncates is judged on the trace it leaves, before the patches of the truncation
// run: with the trace restored first, the weight compared would be one whatever the operator left.
template <class Sim> void CheckWeightBeforePatches()
{
    const std::vector<std::pair<size_t, double>> mixture{{0, .1}, {1, .2}, {2, .3}, {3, .4}};
    // A genuine update must spend the new budget. A scalar identity skips the split.
    const Matrix op = Gates::CNOTGate<>().getRawOperatorMatrix();
    // An ordinary operator on an operator of large trace: applied, and equal to the gate followed by its patches.
    Sim large(2), gate(2);
    for (Sim *sim : {&large, &gate})
    {
        sim->setToMixtureOfBasisStates(mixture);
        sim->ApplyOperator(Gates::SingleQubitGate<>(1E7 * Matrix::Identity(2, 2)), 0);
        sim->setRestoreTraceAfterTruncation(true);
        sim->setLimitBondDimension(1);
    }
    Require(std::abs(large.Trace() - 1E14) < 1., "The scaled mixture does not have the trace it was given");
    large.ApplyOperatorAndNormalize(Gates::TwoQubitsGate<>(op), 1, 0);
    gate.ApplyGate(Gates::TwoQubitsGate<>(op), 1, 0);
    Require(large.getMaxBondDimension() == 1, "The normalization fixture did not truncate");
    Close(large.Trace(), 1., "A normalized operator that truncates did not leave a trace of one");
    Close(large.getUnnormalizedDensityMatrix(), gate.getUnnormalizedDensityMatrix(),
          "A normalized operator that truncates differs from the gate and its patches");
    // A weight within rounding is refused with the trace patch as without it.
    for (const bool restore : {false, true})
    {
        Sim weak(2);
        weak.setToMixtureOfBasisStates(mixture);
        weak.setRestoreTraceAfterTruncation(restore);
        weak.setLimitBondDimension(1);
        const Matrix before = weak.getUnnormalizedDensityMatrix();
        Throws<std::runtime_error>([&] { weak.ApplyOperatorAndNormalize(Gates::TwoQubitsGate<>(1E-7 * op), 1, 0); },
                                   "The restored trace hid a weight within rounding");
        Close(weak.getUnnormalizedDensityMatrix(), before,
              "A refused normalization that truncates changed the operator");
    }
}

inline void WeightBeforePatches()
{
    CheckWeightBeforePatches<Implementation>();
    CheckWeightBeforePatches<Simulator>();
}

// The partial trace is the same with the single-thread guard as without it (its matrix products run under it).
inline void GuardedPartialTrace()
{
    Implementation sim(6);
    for (Index q = 0; q < 6; ++q)
        sim.ApplyGate(Gates::RyGate<>(.41 + .19 * q), q);
    for (Index q = 0; q + 1 < 6; ++q)
        sim.ApplyGate(Gates::CNOTGate<>(), q + 1, q);
    sim.ApplyAmplitudeDamping(3, .2);
    const Matrix rho = sim.getDensityMatrix();
    Matrix expected = Matrix::Zero(4, 4);
    for (Index row = 0; row < 64; ++row)
        for (Index col = 0; col < 64; ++col)
            if ((row & ~Index{0b010010}) == (col & ~Index{0b010010}))
                expected(((row >> 1) & 1) | (((row >> 4) & 1) << 1), ((col >> 1) & 1) | (((col >> 4) & 1) << 1)) +=
                    rho(row, col);
    for (const bool multithreading : {true, false})
    {
        sim.SetMultithreading(multithreading);
        Close(sim.PartialTrace({1, 4}), expected, "Partial trace of two separated qubits differs from the dense one");
        Close(sim.PartialTrace({}), Matrix::Ones(1, 1), "Partial trace over every qubit is not one");
    }
}

inline void WeakOperatorDirections()
{
    // The target rotation spreads the control's tiny diagonal across a
    // dense row. The filter equalizes the two branches for every angle.
    for (double angle : {.1, .4, .75})
        for (Index control : {0, 1})
        {
            const double a = 2E-8;
            Simulator sim(2);
            sim.ApplyGate(Gates::RyGate<>(2. * std::atan(a)), control);
            sim.ApplyGate(Gates::RyGate<>(angle), 1 - control);
            sim.ApplyGate(Gates::CNOTGate<>(), 1 - control, control);
            Require(sim.getMaxBondDimension() == 4, "Rotated weak projector lost an independent direction");
            Matrix filter = Matrix::Identity(2, 2);
            filter(0, 0) = a;
            sim.ApplyOperator(Gates::SingleQubitGate<>(filter), control);
            Close(sim.Trace() / (2 * a * a / (1. + a * a)), 1., "Rotated postselection lost trace");
            Close(sim.GetProbability(control, false), .5, "Rotated postselection lost population");
            Close(sim.Purity(), 1., "Rotated postselection lost purity");
        }
    Matrix dependent(2, 2);
    dependent << 1., 1., 1E-18, 1E-18 * (1. + 1E-13);
    Eigen::VectorXd tail(2);
    tail << std::sqrt(2.), 1E-31;
    Require(TensorNetworks::SupportedRank(dependent, tail, 1) == 1, "Balancing restored a dependent noise row");
    Matrix mixed = Matrix::Zero(4, 4);
    mixed.topLeftCorner(2, 2).setOnes();
    mixed(1, 1) += std::ldexp(1., -50);
    mixed(2, 2) = 1E-20;
    Eigen::VectorXd spectrum(4);
    spectrum << 2., std::ldexp(1., -51), 1E-20, 0.;
    Require(TensorNetworks::SupportedRank(mixed, spectrum, 1) == 3,
            "A cancellation direction displaced the weaker independent block");
    {
        Simulator sim(2);
        sim.ApplyGate(Gates::HadamardGate<>(), 0);
        sim.setLimitBondDimension(1);
        std::vector<TensorNetworks::TensorCut> cuts;
        sim.setCutObserver([&](const auto &cut) { cuts.push_back(cut); });
        sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
        Require(cuts.size() == 1 && cuts[0].bond == 0 && cuts[0].numericalRank == 4 && cuts[0].retainedRank == 1,
                "Missing MPO split diagnostics");
        Close(cuts[0].discardedWeight, .75, "MPO cut weight");
        Close(cuts[0].firstOmitted, 1., "MPO first omitted direction");
        Close(cuts[0].gap, 0., "MPO tied spectrum");
    }
    for (bool keep : {false, true})
        for (double a : {2E-8, 3E-8})
        {
            Simulator sim(2);
            Require(!sim.getKeepNonzeroSingularValues(), "Changed default MPO rank policy");
            sim.setKeepNonzeroSingularValues(keep);
            sim.ApplyGate(Gates::RyGate<>(2. * std::atan(a)), 0);
            sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
            Require(sim.getMaxBondDimension() == 4, "Weak projector diagonal was dropped");
            auto copy = sim.Clone();
            Require(copy->getKeepNonzeroSingularValues() == keep, "Clone lost the rank policy");
            copy->setLimitBondDimension(3);
            copy->Trim();
            Require(copy->getMaxBondDimension() == 3, "Nonzero rank policy disabled explicit compression");

            Matrix filter = Matrix::Identity(2, 2);
            filter(0, 0) = a;
            sim.ApplyOperator(Gates::SingleQubitGate<>(filter), 0);
            // Divide out the exact weight before testing. An absolute tolerance
            // would accept even a missing diagonal element here.
            const Matrix rho = sim.getUnnormalizedDensityMatrix();
            const double entry = a * a / (1. + a * a);
            for (Index row : {0, 3})
                for (Index col : {0, 3})
                    Close(rho(row, col) / entry, 1., "Weak postselection corrupted a raw entry");
            Close(sim.GetProbability(0, false), .5, "Postselection lost a Bell outcome");
            Close(sim.Purity(), 1., "Postselection changed Bell purity");
        }
}

inline void GaugeOnlyRank()
{
    for (bool keep : {false, true})
    {
        // (I + t ZZ)/4 has a resolved correlation but no small row or
        // column. Numerical rank treats the second direction as rounding.
        const double t = 2. * std::numeric_limits<double>::epsilon();
        Simulator sim(2);
        sim.setToMixtureOfBasisStates(
            std::vector<std::pair<size_t, double>>{{0, 1. + t}, {1, 1. - t}, {2, 1. - t}, {3, 1. + t}});
        sim.setKeepNonzeroSingularValues(keep);
        sim.setLimitBondDimension(1);
        sim.setLimitEntanglement(.1);
        int cuts = 0;
        sim.setCutObserver([&](const auto &) { ++cuts; });
        sim.ReCanonicalize();
        const Matrix rho = sim.getUnnormalizedDensityMatrix();
        const auto zz = (rho(0, 0) - rho(1, 1)) + (rho(3, 3) - rho(2, 2));
        Require(zz.real() > .25 * t && sim.getMaxBondDimension() >= 2 && cuts == 0,
                "Gauge repair removed a weak MPO correlation or reported a cut");
        sim.Trim();
        Require(sim.getMaxBondDimension() == 1 && cuts == 1, "Gauge repair disabled explicit MPO compression");

        Simulator product(6);
        product.setKeepNonzeroSingularValues(keep);
        for (int q = 0; q < 6; ++q)
            product.ApplyGate(Gates::RyGate<>(.31 + q), q);
        product.ReCanonicalize();
        Require(product.getMaxBondDimension() == 1, "A gauge sweep introduced spurious bond growth");
    }
}

inline void RepeatedNormalizedFilters()
{
    Matrix filter = Matrix::Identity(2, 2);
    filter(0, 0) = 1E-4;
    for (Index q : {0, 1})
        for (bool mapped : {false, true})
        {
            Simulator sim(2);
            if (mapped)
            {
                sim.SetInitialQubitsMap({1, 0});
                sim.setLimitBondDimension(4);
            }
            for (int step = 0; step < 100; ++step)
            {
                sim.ApplyOperatorAndNormalize(Gates::SingleQubitGate<>(filter), q);
                Close(sim.Trace(), 1., "A normalized local filter lost the trace");
                Close(sim.GetProbability(q), 1., "A normalized local filter changed a definite outcome");
                Close(sim.Purity(), 1., "Repeated conditioning overflowed the double-layer contraction");
            }
            sim.ReCanonicalize();
            Close(sim.getBasisStateMatrixElement(0, 0), 1., "Rebalancing a conditioned chain changed its state");
        }
}

inline void ProjectedSupport()
{
    for (bool keep : {false, true})
    {
        Simulator sim(3);
        sim.setKeepNonzeroSingularValues(keep);
        sim.SetSeed(42);
        for (int round : {0, 1})
        {
            for (int i = 0; i < 3; ++i)
                sim.ApplyGate(Gates::RyGate<>(.731 + .173 * i + .657 * round), i);
            sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
            sim.ApplyGate(Gates::CNOTGate<>(), 2, 1);
        }
        const bool outcome = sim.MeasureQubit(1);
        auto check = [&]() {
            const Matrix rho = sim.getUnnormalizedDensityMatrix();
            for (Index row = 0; row < 8; ++row)
                for (Index col = 0; col < 8; ++col)
                    if (((row & 2) != 0) != outcome || ((col & 2) != 0) != outcome)
                        Require(rho(row, col) == std::complex<double>{}, "A projected-out slice was repopulated");
            Close(sim.Trace(), 1., "Projection changed trace");
        };
        check();
        sim.ReCanonicalize();
        check();
        for (int order : {1, 2})
        {
            sim.setThreeQubitCutOrder(order);
            Matrix phase = Matrix::Identity(8, 8);
            phase(7, 7) = -1.;
            sim.ApplyGate(Gates::AppliedGate<>(phase, 0, 1, 2));
            check();
        }
        sim.ApplyGate(Gates::CNOTGate<>(), 2, 0);
        check();
    }
}

template <class Sim> void ControlledFilterSupport()
{
    using Complex = std::complex<double>;
    const double weak = std::ldexp(1., -60);
    Matrix filter = Matrix::Identity(2, 2);
    filter(0, 0) = weak;
    for (bool mapped : {false, true})
    {
        Sim sim(4);
        if constexpr (std::is_same_v<Sim, Simulator>)
            if (mapped)
                sim.SetInitialQubitsMap({2, 3, 0, 1});
        sim.ApplyGate(Gates::HadamardGate<>(), 0);
        sim.ApplyMultiControlledGate(filter, 3, {0, 1, 2}, 0);
        const auto rho = sim.getUnnormalizedDensityMatrix();
        Close(rho(0, 0) / (weak * weak), .5, "A weak enabled control lost its population");
        Close(rho(0, 1) / weak, .5, "A weak enabled control lost its coherence");
        Close(rho(1, 1), .5, "A weak filter changed the disabled branch");
    }

    Sim fixed(4);
    fixed.ApplyGate(Gates::PauliXGate<>(), 2);
    for (int e : {-550, 550})
    {
        filter(0, 0) = std::ldexp(1., e);
        fixed.ApplyMultiControlledGate(filter, 3, {2, 1, 0}, 1);
    }
    Close(fixed.Trace(), 1., "Fixed controls lost the common exponent");

    Sim disabled(4);
    disabled.ApplyGate(Gates::HadamardGate<>(), 0);
    disabled.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    const auto before = disabled.getUnnormalizedDensityMatrix();
    const auto bonds = disabled.getBondDimensions();
    disabled.setLimitBondDimension(1);
    disabled.ApplyMultiControlledGate(filter, 3, {0, 1, 2}, 4);
    Require(disabled.getBondDimensions() == bonds, "Disabled filter recut a bond");
    Close(disabled.getUnnormalizedDensityMatrix(), before, "Disabled filter changed the input");

    // At either end and between controls, compare both legs with a dense
    // complex reference. The target need not be diagonal or a fixed bit.
    filter << .3, Complex(.1, -.4), Complex(.2, .5), -.6;
    for (size_t target : {0, 2, 4})
    {
        Sim sim(5);
        std::vector<size_t> controls;
        size_t mask = 0, selected = 0;
        for (size_t q = 0; q < 5; ++q)
        {
            sim.ApplyGate(Gates::HadamardGate<>(), q);
            if (q != target && q != 1)
            {
                if (controls.size() != 1)
                    selected |= size_t{1} << q;
                mask |= size_t{1} << q;
                controls.push_back(q);
            }
        }
        sim.ApplyMultiControlledGate(filter, target, controls, 5);
        Eigen::VectorXcd psi = Eigen::VectorXcd::Constant(32, 1. / std::sqrt(32.));
        for (size_t index = 0; index < 32; ++index)
            if ((index & mask) == selected)
                psi[index] *= filter.row((index >> target) & 1).sum();
        Close(sim.getUnnormalizedDensityMatrix(), Matrix(psi * psi.adjoint()),
              "Controlled filter lost a matched or unmatched sector");
    }
}

template <class Sim> void WideDiagonalSupport()
{
    using Complex = std::complex<double>;
    std::vector<size_t> qubits(10);
    std::iota(qubits.begin(), qubits.end(), 0);
    std::vector<Complex> table(1024);
    for (size_t i = 0; i < table.size(); ++i)
        table[i] = (i >> 5) == (i & 31) ? .5 : .25;

    // The full middle unfolding has rank 32. On |0...0> only entry zero applies.
    Sim sim(10);
    sim.ApplyDiagonalGate(table, qubits);
    Close(sim.Trace(), .25, "A rank-32 filter on a basis state lost its scalar weight");
    for (bool weak : {false, true})
    {
        Sim full(10);
        for (Index q = 1; q < 10; ++q)
            full.ApplyGate(Gates::HadamardGate<>(), q);
        // Even when the population rounds to zero, nonzero coherences rule out a fixed bit.
        full.ApplyGate(Gates::RyGate<>(weak ? 2E-200 : .5), 0);
        const auto before = full.PartialTrace({0, 1});
        if (weak)
            for (auto &value : table)
                value *= std::ldexp(1., -600);
        Throws<std::invalid_argument>([&] { full.ApplyDiagonalGate(table, qubits); },
                                      "Full support bypassed the MPO table rank limit");
        Close(full.Trace(), 1., "Rejected wide filter changed the scale");
        Close(full.PartialTrace({0, 1}), before, "Rejected wide filter changed the state");
    }
    table[0] = 0.;
    sim.ApplyDiagonalGate(table, qubits);
    Close(sim.Trace(), 0., "Zero on occupied support did not annihilate the operator");

    // Argument order, logical qubits and physical sites are distinct. Remove
    // unreachable large coefficients before scaling the two active inputs.
    sim.Clear();
    if constexpr (std::is_same_v<Sim, Simulator>)
        sim.SetInitialQubitsMap({6, 3, 7, 9, 1, 4, 0, 5, 8, 2});
    qubits = {7, 1, 6, 0, 9, 2, 4, 8, 3, 5};
    sim.ApplyGate(Gates::PauliXGate<>(), qubits[1]);
    sim.ApplyGate(Gates::PauliXGate<>(), qubits[8]);
    sim.ApplyGate(Gates::HadamardGate<>(), qubits[4]);
    sim.ApplyGate(Gates::HadamardGate<>(), qubits[7]);
    const double gain = std::ldexp(1., 600);
    sim.ApplyOperator(Gates::SingleQubitGate<>(gain * Matrix::Identity(2, 2)), qubits[0]);
    std::fill(table.begin(), table.end(), gain);
    Eigen::Vector4cd expected;
    expected << .5, Complex(0., .5), 0., Complex(-.25, .125);
    for (size_t i = 0; i < 4; ++i)
        table[(1 << 1) | (1 << 8) | ((i & 1) << 4) | ((i >> 1) << 7)] = 2. * expected[i] / gain;
    sim.ApplyDiagonalGate(table, qubits);
    Close(sim.Trace(), expected.squaredNorm(), "Restricted wide diagonal lost the common scale");
    Close(sim.PartialTrace({9, 8}), Matrix(expected * expected.adjoint() / expected.squaredNorm()),
          "Restricted wide diagonal lost its bit order or relative phases");
}

inline void RepeatedRawFilters()
{
    using Complex = std::complex<double>;
    for (bool compress : {false, true})
        for (int first : {-10, 10})
            for (int kind = 0; kind < 4; ++kind)
            {
                Simulator sim(3);
                sim.ApplyGate(Gates::HadamardGate<>(), 0);
                sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
                sim.ApplyGate(Gates::PauliXGate<>(), 2);
                if (compress)
                    sim.setLimitBondDimension(4);
                const Matrix before = sim.getUnnormalizedDensityMatrix();
                const int target = kind == 1 ? 2 : 0;
                (void)sim.GetProbability(target);
                for (int e : {first, -first})
                {
                    // Scalar on a Bell pair, exact eigenstate with an entangled
                    // spectator, and two nonscalar maps on coherent support.
                    const double gain = std::ldexp(1., e);
                    Matrix op = gain * Matrix::Identity(2, 2);
                    if (kind == 1)
                        op(0, 0) = 1.;
                    if (kind == 2)
                        op(0, 0) = Complex(0., e == first ? gain : -gain);
                    if (kind == 3)
                        op = gain * Gates::PauliXGate<>().getRawOperatorMatrix();
                    const Gates::SingleQubitGate<> filter(op);
                    for (int i = 0; i < 60; ++i)
                        sim.ApplyOperator(filter, target);
                    if (e == first)
                    {
                        const auto trace = sim.Trace();
                        Require(e < 0 ? trace.real() == 0. : std::isinf(trace.real()),
                                "Raw gain did not take the trace outside double range");
                    }
                }
                Close(sim.Trace(), 1., "Repeated reciprocal gains lost the trace");
                Close(sim.getUnnormalizedDensityMatrix(), before, "Repeated reciprocal gains changed coherence");
                Close(sim.GetProbability(target), target == 2 ? 0. : .5, "Raw gains left a stale trace boundary");
            }
}

template <class Sim> void ScaledPostselection()
{
    for (int e : {-550, -520, -200, 0, 550})
        for (int dim : {2, 4, 8})
        {
            Sim sim(3);
            sim.ApplyGate(Gates::HadamardGate<>(), 0);
            sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
            const Matrix before = sim.getUnnormalizedDensityMatrix();
            const Gates::SingleQubitGate<> gain(std::ldexp(1., e) * Matrix::Identity(2, 2));
            const auto select = [&](const Matrix &op) {
                sim.ApplyOperatorAndNormalize(Gates::AppliedGate<>(op, 0, 1, 2));
            };
            const Matrix identity = Matrix::Identity(dim, dim);
            sim.ApplyOperator(gain, 2);
            Throws<std::runtime_error>([&] { select(Matrix::Zero(dim, dim)); }, "Scaled zero branch accepted");
            Throws<std::runtime_error>([&] { select(1E-7 * identity); }, "Scaled unresolved branch accepted");
            select(identity);
            Close(sim.Trace(), 1., "The normalized identity retained an extreme input scale");
            Close(sim.getUnnormalizedDensityMatrix(), before, "Scaled postselection lost the input coherence");
            // The input trace and the relative gain can independently exceed
            // double range. Neither scale belongs in the conditioned state.
            sim.ApplyOperator(gain, 2);
            select(1E200 * identity);
            Close(sim.Trace(), 1., "A large relative gain survived normalization");
            Close(sim.getUnnormalizedDensityMatrix(), before, "A large relative gain changed coherence");
            sim.ApplyOperator(gain, 2);
            Matrix one = Matrix::Zero(dim, dim);
            for (int j = 1; j < dim; j += 2)
                one(j, j) = 1.;
            const auto prior = sim.getState();
            for (double factor : {1., 1E200})
            {
                if (factor != 1.)
                    sim.setState(prior);
                select(factor * one);
                Close(sim.Trace(), 1., "Scaled projection did not normalize");
                Close(sim.getBasisStateMatrixElement(3, 3), 1., "Scaled projection selected the wrong state");
            }
            if (e == 0)
            {
                const Matrix inactive = 1E200 * (identity - one);
                Throws<std::runtime_error>([&] { select(inactive); }, "An unsupported large filter was accepted");
                Close(sim.getBasisStateMatrixElement(3, 3), 1., "Refused large filter changed the state");
                sim.ApplyOperator(Gates::AppliedGate<>(Matrix(1E200 * identity), 0, 1, 2));
                Require(std::isinf(sim.Trace().real()), "Raw gain was normalized");
                sim.ApplyOperator(Gates::AppliedGate<>(Matrix(1E-200 * identity), 0, 1, 2));
                Close(sim.getBasisStateMatrixElement(3, 3), 1., "Raw reciprocal gain was lost");
            }
        }

    // A cap-one cut changes the trace. The weight test must precede
    // either optional repair, and a failed trial must undo its cut.
    for (int e : {-550, 550})
        for (int dim : {4, 8})
            for (int flags = 0; flags < 4; ++flags)
            {
                Sim sim(3);
                sim.setToMixtureOfBasisStates(std::vector<std::pair<size_t, double>>{{0, .75}, {3, .25}});
                sim.ApplyOperator(Gates::SingleQubitGate<>(std::ldexp(1., e) * Matrix::Identity(2, 2)), 2);
                sim.setLimitBondDimension(1);
                sim.setHermitizeAfterTruncation(flags & 1);
                sim.setRestoreTraceAfterTruncation(flags & 2);
                const auto bonds = sim.getBondDimensions();
                const auto saved = std::dynamic_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(sim.getState());
                Matrix filter = Matrix::Identity(dim, dim);
                filter(3, 3) = .5;
                const Gates::AppliedGate<> weak(Matrix(1E-7 * filter), 0, 1, 2);
                Throws<std::runtime_error>([&] { sim.ApplyOperatorAndNormalize(weak); },
                                           "A repair hid a weak postselection on a scaled state");
                const auto after = std::dynamic_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(sim.getState());
                Require(after->scaleExponent == saved->scaleExponent && sim.getBondDimensions() == bonds,
                        "A failed scaled cut changed the original scale or bonds");
                sim.ApplyOperatorAndNormalize(Gates::AppliedGate<>(filter, 0, 1, 2));
                Close(sim.Trace(), 1., "Scaled cut and repairs lost normalization");
                Close(sim.getBasisStateMatrixElement(0, 0), 1., "Scaled cut retained the wrong branch");
            }
}

template <class Sim> void BalancedFilterProducts()
{
    // Keep a known common attenuation separate from a cancelled trace.
    // The operator, Kraus and direct representations agree even below epsilon.
    const double factor = std::ldexp(1., -27);
    Matrix attenuation = Matrix::Identity(2, 2);
    attenuation(0, 0) = factor;
    for (int mode = 0; mode < 4; ++mode)
    {
        Sim sim(2);
        if (mode == 0)
        {
            Matrix map = Matrix::Identity(4, 4);
            map(0, 0) = factor * factor;
            map(1, 1) = map(2, 2) = factor;
            sim.ApplySuperoperator(map, 0);
        }
        else if (mode == 1)
            sim.ApplyOperator(Gates::AppliedGate<>(attenuation, 0));
        else if (mode == 2)
            sim.ApplyKrausOperators(std::vector<Matrix>{attenuation}, 0);
        else
            sim.ApplyKrausOperators(std::vector<Matrix>{.6 * attenuation, .8 * attenuation}, 0);
        Close(std::ldexp(sim.Trace().real(), 54), 1., "Attenuation changed the raw trace");
        Close(sim.GetProbability(0), 1., "Attenuation changed the probability");
        Require(!sim.MeasureQubit(0), "Attenuation changed the measurement outcome");
        Close(sim.Trace(), 1., "Attenuated projection did not normalize");
    }

    // The total map is identity. During the second update the two
    // occupied columns differ by 2^(2e), but both final populations
    // are representable after including the input powers.
    for (int dim : {2, 4, 8})
        for (Index q = 0; q < (dim == 8 ? 3 : 2); ++q)
            for (double a : {std::ldexp(1.1, -268), std::ldexp(1., -300)})
                for (int mode = 0; mode < 5; ++mode)
                {
                    if (dim == 8 && mode != 1 && mode != 4)
                        continue;
                    Sim sim(dim == 8 ? 3 : 2);
                    sim.ApplyGate(Gates::HadamardGate<>(), q);
                    sim.ApplyGate(Gates::SGate<>(), q);
                    const auto initial = sim.getUnnormalizedDensityMatrix();
                    for (int step = 0; step < 3; ++step)
                    {
                        Matrix k = Matrix::Identity(dim, dim);
                        k(0, 0) = step == 0 ? 1. : step == 1 ? a : 1. / a;
                        k(1, 1) = step == 0 ? a : step == 1 ? 1. / a : 1.;
                        if (dim == 8)
                        {
                            const Gates::AppliedGate<> filter(k, q, (q + 1) % 3, (q + 2) % 3);
                            if (mode == 1)
                                sim.ApplyOperator(filter);
                            else
                                sim.ApplyOperatorAndNormalize(filter);
                        }
                        else if (mode == 0)
                        {
                            Matrix map = Matrix::Zero(dim * dim, dim * dim);
                            for (int i = 0; i < dim * dim; ++i)
                                map(i, i) = k(i % dim, i % dim) * std::conj(k(i / dim, i / dim));
                            sim.ApplySuperoperator(map, q, 1 - q);
                        }
                        else if (mode == 1)
                            sim.ApplyOperator(Gates::AppliedGate<>(k, q, 1 - q));
                        else if (mode == 2)
                            sim.ApplyKrausOperators(std::vector<Matrix>{k}, q, 1 - q);
                        else if (mode == 3)
                            sim.ApplyKrausOperators(std::vector<Matrix>{.6 * k, .8 * k}, q, 1 - q);
                        else
                            sim.ApplyOperatorAndNormalize(Gates::AppliedGate<>(k, q, 1 - q));
                        Close(sim.Trace(), mode == 4 || step == 2 ? 1. : .5, "Incorrect balanced filter trace");
                    }
                    Close(sim.getUnnormalizedDensityMatrix(), initial, "Balanced filter lost an occupied product");
                }
}

inline void CorrelatedTriplePhases()
{
    using Complex = std::complex<double>;
    std::vector<Complex> phases;
    for (int i = 0; i < 8; ++i)
        phases.push_back(std::polar(1., .07 * i * i));
    const auto prepare = [](Simulator &sim) {
        sim.ApplyGate(Gates::HadamardGate<>(), 0);
        for (Index q = 1; q < 5; ++q)
            sim.ApplyGate(Gates::CNOTGate<>(), q, q - 1);
    };
    for (bool keep : {false, true})
    {
        // The flipped cat occupies words 001 and 110 in the gate's bit order.
        // None of the three individual sites has a fixed value.
        Simulator sim(5);
        sim.SetInitialQubitsMap({4, 3, 2, 1, 0});
        sim.setKeepNonzeroSingularValues(keep);
        sim.setLimitBondDimension(4);
        prepare(sim);
        sim.ApplyGate(Gates::PauliXGate<>(), 2);
        const auto map = sim.getQubitsMap(), bonds = sim.getBondDimensions();
        sim.ApplyDiagonalGate(phases, {2, 4, 0});
        sim.ApplyMCZ(0, {2, 4}, 2);
        Require(sim.getQubitsMap() == map && sim.getBondDimensions() == bonds, "Correlated phase recut the cat");
        Matrix expected = Matrix::Zero(32, 32);
        expected(4, 4) = expected(27, 27) = .5;
        expected(4, 27) = -.5 * phases[1] * std::conj(phases[6]);
        expected(27, 4) = std::conj(expected(4, 27));
        Close(sim.getUnnormalizedDensityMatrix(), expected, "Wrong mapped phase or open control");

        // Add a third word on just one density leg. A phase chosen from the
        // opposite leg alone would incorrectly treat this as a two-word cat.
        for (int leg : {1, 2})
        {
            Simulator weak(5);
            weak.setKeepNonzeroSingularValues(keep);
            prepare(weak);
            Matrix transfer = Matrix::Identity(4, 4);
            transfer(leg, 0) = 1E-10;
            weak.ApplySuperoperator(transfer, 2);
            weak.ApplyDiagonalGate(phases, {2, 4, 0});
            const Matrix rho = weak.getUnnormalizedDensityMatrix();
            const auto value = leg == 1 ? rho(4, 0) : rho(0, 4);
            Require(std::abs(value - 5E-11 * (leg == 1 ? phases[1] : std::conj(phases[1]))) < 1E-14,
                    "Correlated phase ignored weak ket or bra support");
        }
    }

    for (int mode = 0; mode < 4; ++mode)
    {
        Simulator sim(5);
        prepare(sim);
        const auto map = sim.getQubitsMap();
        int cuts = 0;
        if (mode == 0)
            sim.setCutObserver([&](const auto &) { ++cuts; });
        else if (mode == 1)
            sim.setThreeQubitCutOrder(1);
        else if (mode == 2)
            sim.setLimitEntanglement(.8);
        else
            sim.setLimitBondDimension(1);
        sim.ApplyDiagonalGate(phases, {2, 4, 0});
        Require(sim.getQubitsMap() != map && (mode != 0 || cuts >= 2) && (mode < 2 || sim.getMaxBondDimension() == 1),
                "Correlated phase bypassed requested cuts");
    }
}

inline void WeakFilterDirections()
{
    // A cached trace cannot certify the range of a Kraus contribution.
    Simulator channel(1);
    (void)channel.GetProbability(0);
    Matrix weak = Matrix::Identity(2, 2);
    weak(1, 0) = std::ldexp(1.1, -550);
    Throws<std::runtime_error>([&] { channel.ApplyKrausOperators(std::vector<Matrix>{.6 * weak, .8 * weak}, 0); },
                               "A cached trace hid an unrepresentable population");
    Close(channel.GetProbability(0), 1., "Rejected Kraus family changed the state");
    // The off-diagonals now cancel in K* K. Both diagonal corrections
    // underflow, so the computed Gram matrix is exactly the identity.
    weak(0, 1) = -weak(1, 0);
    const auto original = channel.getUnnormalizedDensityMatrix();
    Throws<std::runtime_error>([&] { channel.ApplyOperator(Gates::AppliedGate<>(weak, 0)); },
                               "A rounded identity Gram hid an unrepresentable filter population");
    Close(channel.getUnnormalizedDensityMatrix(), original, "Rejected rotation filter changed the state");

    // The tiny population t^2 is independent of the two coherences. A
    // reciprocal filter makes any missing direction visible at unit scale.
    for (int n : {1, 2, 3})
        for (bool keep : {false, true})
            for (int order = 0; order <= (n == 3 ? 1 : 0); ++order)
            {
                Simulator sim(n);
                sim.setKeepNonzeroSingularValues(keep);
                sim.setThreeQubitCutOrder(order);
                const int d = 1 << n;
                const std::complex<double> phase = keep ? std::complex<double>(0., 1.) : 1.;
                const int first = keep ? n - 1 : 0, last = n - 1 - first;
                const auto apply = [&](const Matrix &k) {
                    if (n == 3)
                        sim.ApplyOperator(Gates::AppliedGate<>(k, first, 1, last));
                    else if (n == 2)
                        sim.ApplyOperator(Gates::AppliedGate<>(k, first, last));
                    else
                        sim.ApplyOperator(Gates::AppliedGate<>(k, 0));
                };
                Matrix k = Matrix::Identity(d, d);
                k(d - 1, 0) = std::ldexp(1.1, -550);
                const auto initial = sim.getUnnormalizedDensityMatrix();
                Throws<std::runtime_error>([&] { apply(k); }, "Unrepresentable population was silently dropped");
                Close(sim.getUnnormalizedDensityMatrix(), initial, "Rejected filter changed the state");
                const double t = std::ldexp(1.1, -300);
                k(d - 1, 0) = phase * t;
                apply(k);
                k(d - 1, 0) = 0.;
                k(d - 1, d - 1) = 1. / t;
                apply(k);
                Matrix expected = Matrix::Zero(d, d);
                expected(0, 0) = expected(d - 1, d - 1) = 1.;
                expected(0, d - 1) = std::conj(phase);
                expected(d - 1, 0) = phase;
                Close(sim.getUnnormalizedDensityMatrix(), expected, "Filter lost a supported weak direction");
            }
}

inline void CappedWeakTail()
{
    // Copying a partially dephased bit produces four independent Schmidt
    // directions with relative sizes near 1, 2^-46, 2^-46 and 2^-52. Only
    // counting the last direction puts the rank-one loss above this budget.
    constexpr double budget = 0x1p-91 + 0x1p-105;
    Matrix copy = Matrix::Zero(8, 8);
    for (int i = 0; i < 8; ++i)
        copy(i & 1 ? i ^ 6 : i, i) = 1.;
    for (int n : {2, 3})
        for (bool observe : {false, true})
            for (double cutoff : {0., budget})
            {
                Simulator sim(n);
                sim.ApplyGate(Gates::RyGate<>(0x1p-25), 0);
                sim.ApplyPhaseFlipNoise(0, .5 - 0x1p-21);
                sim.setLimitBondDimension(2);
                sim.setLimitEntanglement(cutoff);
                sim.setThreeQubitCutOrder(1);
                std::vector<TensorNetworks::TensorCut> cuts;
                if (observe)
                    sim.setCutObserver([&](const auto &cut) { cuts.push_back(cut); });
                if (n == 2)
                    sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
                else
                    sim.ApplyGate(Gates::AppliedGate<>(copy, 0, 1, 2));
                Require(sim.getBondDimensions()[0] == 2, "MPO discarded a supported weight before applying the cap");
                if (observe)
                    Require(cuts.size() == size_t(n - 1) && cuts[0].numericalRank == 4 && cuts[0].retainedRank == 2 &&
                                cuts[0].discardedWeight < budget,
                            "MPO cap changed the supported rank or discarded weight");
            }
}

inline void NumericalTailBudget()
{
    // Prepare a density matrix whose coherence block in the operator
    // Schmidt matrix has singular values a and b. Every row is resolved,
    // so only positive retention keeps b as a candidate direction.
    constexpr double a = 0x1p-44, b = 0x1p-52;
    constexpr double budget = 2 * a * a + .5 * b * b;
    Matrix rho = a * Matrix::Identity(4, 4);
    rho(0, 0) = 1.;
    rho(0, 3) = rho(3, 0) = (a + b) * .5;
    rho(1, 2) = rho(2, 1) = (a - b) * .5;
    Matrix tie = Matrix::Zero(4, 4);
    tie(0, 0) = 1.;
    tie(3, 3) = .5;
    for (bool positive : {false, true})
        for (int cap : {2, 3, 4})
        {
            const auto check = [&](const Matrix &state, double cutoff, int rank, int retained) {
                Simulator sim(2);
                sim.setKeepNonzeroSingularValues(positive);
                sim.setLimitBondDimension(cap);
                sim.setLimitEntanglement(cutoff);
                std::vector<TensorNetworks::TensorCut> cuts;
                sim.setCutObserver([&](const auto &cut) { cuts.push_back(cut); });
                Matrix reset = Matrix::Zero(16, 16);
                for (int i = 0; i < 4; ++i)
                    reset.col(5 * i) = Eigen::Map<const Eigen::VectorXcd>(state.data(), 16) / state.trace();
                sim.ApplySuperoperator(reset, 0, 1);
                Require(cuts.size() == 1 && cuts[0].numericalRank == rank && cuts[0].retainedRank == retained &&
                            sim.getBondDimensions()[0] == retained,
                        "MPO numerical tail changed the discarded-weight decision");
            };
            const int rank = positive ? 4 : 3;
            check(rho, budget, rank, 2);
            check(rho, .5 * b * b, rank, std::min(rank, cap));
            check(tie, .2, 2, 2);
            check(tie, std::nextafter(.2, 1.), 2, 1);
        }
}

inline void WeakCoherences()
{
    // A trace check alone misses errors between two distinct weak
    // components. Amplify the first returned density independently.
    const double t = std::ldexp(1.1, -100);
    for (int n : {2, 3})
        for (int cap : {2, 4, 128})
            for (bool keep : {false, true})
            {
                Simulator sim(n);
                sim.setLimitBondDimension(cap);
                sim.setKeepNonzeroSingularValues(keep);
                sim.setThreeQubitCutOrder(keep ? 2 : 1);
                int cuts = 0;
                sim.setCutObserver([&](const auto &) { ++cuts; });
                const int d = 1 << n;
                Eigen::VectorXcd v = Eigen::VectorXcd::Zero(d);
                v[0] = v[d - 1] = 1.;
                v[1] = .5;
                v[d - 2] = std::complex<double>(0., .75);
                Matrix k = Matrix::Identity(d, d), gain = k;
                for (int i = 1; i < d; ++i)
                    if (v[i] != std::complex<double>{})
                    {
                        k(i, 0) = t * v[i];
                        gain(i, i) = 1. / t;
                    }
                sim.ApplyOperator(Gates::AppliedGate<>(k, 0, 1, 2));
                Require(cuts == n - 1 && sim.getMaxBondDimension() == std::min(cap, 4),
                        "Weak coherence update did not respect cuts and cap");
                if (cap < 4)
                    continue;
                Matrix expected = v * v.adjoint();
                Close(Matrix(gain * sim.getUnnormalizedDensityMatrix() * gain), expected,
                      "Mixed coherences lost at first split");
                const Gates::AppliedGate<> inverse(gain, 0, 1, 2);
                if (cap == 128)
                {
                    sim.ApplyOperatorAndNormalize(inverse);
                    expected /= 2.8125;
                }
                else
                    sim.ApplyOperator(inverse);
                Close(sim.getUnnormalizedDensityMatrix(), expected, "Mixed coherences lost after inverse gain");
                sim.ReCanonicalize();
                Close(sim.getUnnormalizedDensityMatrix(), expected, "Mixed coherences lost after transport");
            }

    // The last target shares a Bell pair with a spectator. Exactly
    // nine coordinates are independent across the second updated bond.
    Simulator spectator(4);
    spectator.setLimitBondDimension(16);
    spectator.ApplyGate(Gates::HadamardGate<>(), 2);
    spectator.ApplyGate(Gates::CNOTGate<>(), 3, 2);
    Matrix k = Matrix::Identity(8, 8), gain = k;
    k(1, 0) = .5 * t;
    k(6, 0) = std::complex<double>(0., .75 * t);
    k(7, 0) = t;
    gain(1, 1) = gain(6, 6) = gain(7, 7) = 1. / t;
    spectator.ApplyOperator(Gates::AppliedGate<>(k, 0, 1, 2));
    Require(spectator.getMaxBondDimension() >= 9 && spectator.getMaxBondDimension() <= 16,
            "Lost independent coordinates on a nontrivial exterior");
    spectator.ApplyOperator(Gates::AppliedGate<>(gain, 0, 1, 2));
    Eigen::VectorXcd v = Eigen::VectorXcd::Zero(16);
    v[0] = v[7] = v[12] = 1.;
    v[1] = .5;
    v[6] = std::complex<double>(0., .75);
    Close(spectator.getUnnormalizedDensityMatrix(), Matrix(.5 * v * v.adjoint()),
          "Weak coherence with an exterior Bell pair");
}

inline void ScaledOperatorRange()
{
    // Do not materialize the intermediate trace: its exponent can lie outside
    // double even though the operator after the second filter is ordinary.
    // Unused columns of size one must not set the common scale.
    for (int order = 0; order <= 3; ++order)
        for (int exponent : {-550, 550})
            for (bool coherent : {false, true})
            {
                Simulator block(3);
                block.setLimitBondDimension(128);
                block.setKeepNonzeroSingularValues(true);
                block.setThreeQubitCutOrder(order);
                if (coherent)
                    block.ApplyGate(Gates::HadamardGate<>(), 2);
                for (int e : {exponent, -exponent})
                {
                    Matrix diagonal = Matrix::Identity(8, 8);
                    diagonal(0, 0) = std::ldexp(1., e);
                    if (coherent)
                        diagonal(1, 1) = e == exponent ? std::complex<double>(0., std::ldexp(1., e)) : diagonal(0, 0);
                    block.ApplyOperator(Gates::AppliedGate<>(diagonal, 2, 0, 1));
                }
                Matrix expected = Matrix::Zero(8, 8);
                expected(0, 0) = coherent ? .5 : 1.;
                if (coherent)
                {
                    expected(4, 4) = .5;
                    expected(4, 0) = std::complex<double>(0., .5);
                    expected(0, 4) = std::conj(expected(4, 0));
                }
                Close(block.Trace(), 1., "Reciprocal three-site filters lost the raw trace");
                Close(block.getUnnormalizedDensityMatrix(), expected, "Three-site scaling lost coherence");
            }

    for (bool compress : {false, true})
        for (int arity : {1, 2})
            for (int target : {0, 1})
            {
                Simulator sim(3);
                if (compress)
                    sim.setLimitBondDimension(4);
                const Matrix gain = std::ldexp(1., 500) * Matrix::Identity(8, 8);
                sim.ApplyOperator(Gates::AppliedGate<>(gain, 0, 1, 2));
                // The input occupies column zero. An unused large column must
                // not affect the scale of that column or its square.
                const Index dim = Index{1} << arity;
                Matrix attenuate = std::ldexp(1., 550) * Matrix::Identity(dim, dim);
                attenuate(0, 0) = std::ldexp(1., -550);
                sim.ApplyOperator(Gates::AppliedGate<>(attenuate, target, 1 - target));
                Close(sim.Trace() / std::ldexp(1., -100), 1., "Compensated raw filter lost local scale");
            }

    Simulator sim(4);
    for (int e : {550, -550})
        sim.ApplyDiagonalGate(std::vector<std::complex<double>>(16, std::ldexp(1., e)), {0, 1, 2, 3});
    Close(sim.Trace(), 1., "Constant wide diagonal lost scale after removing idle arguments");
    for (int q : {0, 2, 1, 3})
        sim.ApplySuperoperator((q < 2 ? 1E160 : 1E-160) * Matrix::Identity(4, 4), q);
    Close(sim.PartialTrace({0, 1, 2, 3})(0, 0), 1., "Compensated partial trace overflowed");
    // Imported gauges may have extreme site scales even after native updates
    // have started balancing them.
    sim.Clear();
    auto state = sim.getState();
    auto raw = std::dynamic_pointer_cast<TensorNetworks::MPOSimulatorBaseState>(state);
    for (size_t q = 0; q < 4; ++q)
        raw->gammas[q].data()[0] = q < 2 ? 1E160 : 1E-160;
    sim.setState(state);
    Close(sim.PartialTrace({3, 0, 1, 2})(0, 0), 1., "Partial trace overflowed an imported prefix");

    Simulator large(1);
    large.ApplyOperator(Gates::SingleQubitGate<>(1E80 * Matrix::Identity(2, 2)), 0);
    Close(large.Trace() / 1E160, 1., "Raw operator magnitude changed");
    Close(large.Purity(), 1., "Purity overflowed before dividing by the squared trace");
    Close(large.HilbertSchmidtOverlap(large), 1., "Normalized overlap overflowed");
}

// Two disjoint cuts need the updated environment of the first cut.
inline void DisjointCuts()
{
    for (int first : {0, 2})
        for (int flags = 0; flags < 4; ++flags)
        {
            Simulator sim(5);
            sim.setLimitBondDimension(16);
            auto cx = [&](int i) { sim.ApplyGate(Gates::CNOTGate<>(), i + 1, i); };
            sim.ApplyGate(Gates::RyGate<>(2. * std::asin(std::sqrt(.4))), 0);
            cx(0);
            cx(1);
            cx(2);
            sim.ApplyGate(Gates::PauliXGate<>(), 1);
            sim.ApplyGate(Gates::ControlledRyGate<>(2. * std::asin(std::sqrt(.45))), 2, 1);
            sim.ApplyGate(Gates::PauliXGate<>(), 1);
            cx(2);
            cx(3);
            cx(2);
            sim.setLimitBondDimension(1);
            sim.setRestoreTraceAfterTruncation(flags & 2);
            sim.setHermitizeAfterTruncation(flags & 1);
            for (int i : {first, 2 - first})
                sim.ApplyGate(Gates::ControlledZGate<>(), i + 1, i);
            Matrix expected = Matrix::Zero(32, 32);
            const Index k = first ? 15 : 0;
            expected(k, k) = (flags & 2) ? 1. : (first ? .40 : .33);
            Close(sim.getUnnormalizedDensityMatrix(), expected, "Disjoint MPO cuts used a stale exterior");
        }
}

inline void ThreeSiteCutOrders()
{
    // At cap one, the pair (.33, .27) survives one sweep's first cut
    // but only .33 survives both. The other sweep can retain .40.
    Matrix op = .5 * Matrix::Identity(8, 8);
    op(7, 7) = -.5; // Exercise the split while leaving the diagonal mixture unchanged apart from scale.
    const Gates::AppliedGate<> filter(op, 0, 1, 2);
    // If both sweeps retain .40 they produce different basis states. Prefer
    // the right cut first whenever the retained weights agree.
    const std::pair<size_t, bool> cases[] = {{6, false}, {3, false}, {6, true}};
    for (const auto &[middle, tie] : cases)
        for (int order = tie ? 3 : 0; order < 4; ++order)
        {
            Simulator sim(3);
            sim.setToMixtureOfBasisStates(
                std::vector<std::pair<size_t, double>>{{0, tie ? .40 : .33}, {middle, tie ? .20 : .27}, {5, .40}});
            sim.setLimitBondDimension(1);
            Require(sim.getThreeQubitCutOrder() == 0 && sim.setThreeQubitCutOrder(order) &&
                        !sim.setThreeQubitCutOrder(-1) && sim.getThreeQubitCutOrder() == order &&
                        sim.Clone()->getThreeQubitCutOrder() == order,
                    "Three-site order validation or cloning failed");
            std::vector<TensorNetworks::TensorCut> cuts;
            sim.setCutObserver([&](const auto &cut) { cuts.push_back(cut); });
            if (tie)
            {
                const auto before = sim.getUnnormalizedDensityMatrix();
                const Gates::AppliedGate<> tiny(Matrix(1E-12 * op), 0, 1, 2);
                Throws<std::runtime_error>([&]() { sim.ApplyOperatorAndNormalize(tiny); },
                                           "Unresolved three-site branch was accepted");
                Require(cuts.empty(), "Failed three-site postselection reported trial cuts");
                Close(sim.getUnnormalizedDensityMatrix(), before, "Failed cut search changed the input");
            }
            sim.ApplyOperator(filter);
            const bool rightFirst = order == 3 ? middle == 6 : order != 1;
            const bool better = rightFirst == (middle == 6);
            Require(cuts.size() == 2 && cuts[0].bond == Index(rightFirst) && cuts[1].bond == Index(!rightFirst) &&
                        cuts[0].retainedRank == 1 && cuts[1].retainedRank == 1 && cuts[0].discardedWeight > 0. &&
                        cuts[1].discardedWeight > 0.,
                    "Three-site diagnostics must report only the selected sweep");
            Matrix expected = Matrix::Zero(8, 8);
            const Index state = better ? 5 : 0;
            expected(state, state) = .25 * (better ? .40 : .33);
            Close(sim.getUnnormalizedDensityMatrix(), expected, "Three-site retained mass changed");
            sim.ReCanonicalize();
            Close(sim.getUnnormalizedDensityMatrix(), expected, "Transport changed three-site retained mass");
            sim.setOptimizeThreeQubitCuts(true);
            Require(sim.getOptimizeThreeQubitCuts() && sim.getThreeQubitCutOrder() == 3, "Cut search not selected");
            sim.setOptimizeThreeQubitCuts(false);
            Require(sim.getThreeQubitCutOrder() == 0, "Failed to restore default cut order");
        }
}

inline void CheckMeetingPolicy()
{
    Simulator sim(6);
    sim.ApplyGate(Gates::HadamardGate<>(), 4);
    sim.ApplyGate(Gates::CNOTGate<>(), 5, 4);
    Require(!sim.GetUseBondCostRouting(), "The MPO default routing policy changed");
    Require(sim.GetPairRoutingMode() == 0 && sim.SetPairRoutingMode(2) && !sim.SetPairRoutingMode(-1) &&
                !sim.SetPairRoutingMode(3) && sim.Clone()->GetPairRoutingMode() == 2,
            "The MPO cap-aware routing policy was not preserved");
    {
        Simulator chain(6);
        for (int q = 0; q < 6; ++q)
            chain.ApplyGate(Gates::RyGate<>(.75 + .119 * q), q);
        for (int q = 0; q < 5; ++q)
            chain.ApplyGate(Gates::CNOTGate<>(), q + 1, q);
        Require(chain.SetPairRoutingMode(2) && chain.SetPairRoutingLookahead(0, 4) &&
                    !chain.SetPairRoutingLookahead(1, 1) && !chain.SetPairRoutingLookahead(-1, 0) &&
                    !chain.SetPairRoutingLookahead(0, 6),
                "Invalid MPO lookahead was accepted");
        auto planned = chain.Clone();
        Require(chain.SetPairRoutingLookahead(-1, -1), "Could not clear the MPO lookahead");
        auto batch = chain.Clone();
        using Gate = Gates::AppliedGate<>;
        batch->ApplyGates(
            {Gate(Gates::CNOTGate<>(), 0, 5), Gate(Gates::RyGate<>(0.), 2), Gate(Gates::CNOTGate<>(), 0, 4)});
        planned->ApplyGate(Gates::CNOTGate<>(), 0, 5);
        chain.ApplyGate(Gates::CNOTGate<>(), 0, 5);
        Require(planned->getQubitsMap()[0] == 4 && planned->getQubitsMap()[4] == 3 && chain.getQubitsMap()[0] == 0,
                "MPO routing did not place the following pair together");
        planned->SetPairRoutingLookahead(-1, -1);
        planned->ApplyGate(Gates::CNOTGate<>(), 0, 4);
        chain.ApplyGate(Gates::CNOTGate<>(), 0, 4);
        Require(batch->getQubitsMap() == planned->getQubitsMap(), "Batch missed the next MPO pair");
        Close(batch->getUnnormalizedDensityMatrix(), planned->getUnnormalizedDensityMatrix(),
              "Batch changed the planned MPO state");
        Close(planned->getUnnormalizedDensityMatrix(), chain.getUnnormalizedDensityMatrix(),
              "Lookahead changed an exact MPO state");
    }
    // The usual minimum-cost choice meets at 2. At 3 all swaps and
    // the final gate provably fit, using only the two exterior ranks.
    const int ranks[] = {4, 16, 4, 1, 1, 4, 1};
    const auto bond = [&](int i) -> double { return i < 0 || i >= 7 ? 1 : ranks[i]; };
    Require(TensorNetworks::detail::EstimateMeetingPosition(bond, 2, 7, 4, 16) == 3 &&
                TensorNetworks::detail::EstimateMeetingPosition(bond, 2, 7, 4, 4) == 2,
            "The MPO cost policy failed to prefer a route that fits or fall back when none fits");
    sim.SetUseBondCostRouting(false);
    auto smallest = sim.Clone();
    Require(!smallest->GetUseBondCostRouting(), "A MPO clone lost the routing policy");
    smallest->ApplyGate(Gates::CNOTGate<>(), 0, 5);
    Require(smallest->getQubitsMap()[5] == 1, "The leftmost minimum bond was skipped");
    sim.SetMeetingPositionCallback([](const auto &) { return 2; });
    sim.ApplyGate(Gates::CNOTGate<>(), 0, 5);
    Require(sim.getQubitsMap()[5] == 3, "The MPO routing policy overrode the callback");

    Close(smallest->getUnnormalizedDensityMatrix(), sim.getUnnormalizedDensityMatrix(),
          "Changing the MPO route altered the exact logical state");
}

inline void ScaledProductPostselection()
{
    for (int dim : {4, 8})
    {
        // X on every operand has no identity spectator. Both sizes take the
        // local-product shortcut, including the separated pair on sites 0 and 2.
        const Matrix flips = Matrix::Identity(dim, dim).rowwise().reverse();
        for (int exponent : {0, -550, 550})
        {
            Simulator sim(3);
            const auto select = [&](double gain) {
                sim.ApplyOperatorAndNormalize(Gates::AppliedGate<>(Matrix(gain * flips), 0, 2, 1));
            };
            const auto scale = [&](int e) {
                sim.ApplyOperator(Gates::SingleQubitGate<>(std::ldexp(1., e) * Matrix::Identity(2, 2)), 1);
            };
            const auto before = sim.getUnnormalizedDensityMatrix();
            const auto placement = sim.getQubitsMap();
            int cuts = 0;
            sim.setCutObserver([&](const auto &) { ++cuts; });
            scale(exponent);
            Throws<std::runtime_error>([&] { select(std::ldexp(1., -24)); },
                                       "Scaled product ignored the original trace");
            scale(-exponent);
            Close(sim.getUnnormalizedDensityMatrix(), before, "Refused product changed the state or its scale");

            scale(exponent);
            select(std::ldexp(1., -19));
            Close(sim.Trace(), 1., "Resolved product did not normalize");
            Close(sim.getBasisStateMatrixElement(dim == 4 ? 5 : 7, dim == 4 ? 5 : 7), 1.,
                  "Resolved product applied the wrong local factors");
            Require(cuts == 0 && sim.getQubitsMap() == placement, "Scaled product routed or split the chain");
        }
    }
}

template <class Sim> void PostselectionCutRollback()
{
    Sim sim(2);
    sim.ApplyGate(Gates::HadamardGate<>(), 0);
    const Matrix before = sim.getUnnormalizedDensityMatrix();
    const Matrix cnot = Gates::CNOTGate<>().getRawOperatorMatrix();
    std::vector<Index> bonds;
    sim.setCutObserver([&](const auto &cut) { bonds.push_back(cut.bond); });
    const Gates::TwoQubitsGate<> weak(std::ldexp(1., -24) * cnot);
    Throws<std::runtime_error>([&] { sim.ApplyOperatorAndNormalize(weak, 1, 0); },
                               "Accepted an unresolved adjacent pair");
    Close(sim.getUnnormalizedDensityMatrix(), before, "Rejected pair changed the operator");
    Require(bonds.empty(), "Rejected adjacent pair published a tentative cut");

    sim.ApplyOperatorAndNormalize(Gates::CNOTGate<>(), 1, 0);
    Require(bonds == std::vector<Index>{0}, "Committed adjacent pair lost or duplicated its cut");
    Close(sim.getBasisStateMatrixElement(0, 3), .5, "Rollback damaged subsequent postselection");
}

inline bool Run()
{
    std::cout << "\nMPO regression tests (sampling seeds 0x4D504F01 to 0x4D504F04)" << std::endl;
    const std::pair<const char *, void (*)()> tests[] = {
        {"weak operator directions", WeakOperatorDirections},
        {"shared basis mixtures", SharedBasisMixtures},
        {"balanced direct maps", BalancedSuperoperators},
        {"balanced Kraus channels", BalancedKrausChannels<Simulator>},
        {"direct balanced Kraus channels", BalancedKrausChannels<Implementation>},
        {"exact spectators", ExactSpectators},
        {"separated noise channels", SeparatedNoiseChannels},
        {"logical wire operations", LogicalWireOperations},
        {"equivalent identity channels", EquivalentIdentityChannels},
        {"scalar permutation channels", ScalarPermutationChannels},
        {"gauge-only rank preservation", GaugeOnlyRank},
        {"three-site cut orders", ThreeSiteCutOrders},
        {"meeting-position policy", CheckMeetingPolicy},
        {"repeated normalized filters", RepeatedNormalizedFilters},
        {"exact projected support", ProjectedSupport},
        {"controlled filters on fixed input bits", ControlledFilterSupport<Simulator>},
        {"direct controlled filters on fixed input bits", ControlledFilterSupport<Implementation>},
        {"wide diagonal on fixed input bits", WideDiagonalSupport<Simulator>},
        {"direct wide diagonal on fixed input bits", WideDiagonalSupport<Implementation>},
        {"balanced filter products", BalancedFilterProducts<Simulator>},
        {"correlated triple phases", CorrelatedTriplePhases},
        {"weak filter directions", WeakFilterDirections},
        {"capped weak tail", CappedWeakTail},
        {"numerical tail budget", NumericalTailBudget},
        {"mixed weak coherences", WeakCoherences},
        {"direct balanced filter products", BalancedFilterProducts<Implementation>},
        {"scaled operator range", ScaledOperatorRange},
        {"repeated raw filters", RepeatedRawFilters},
        {"scaled normalized filters", ScaledPostselection<Simulator>},
        {"direct scaled normalized filters", ScaledPostselection<Implementation>},
        {"scaled product postselection", ScaledProductPostselection},
        {"adjacent postselection cut rollback", PostselectionCutRollback<Simulator>},
        {"direct adjacent postselection cut rollback", PostselectionCutRollback<Implementation>},
        {"disjoint compression order", DisjointCuts},
        {"stale canonical environments", StaleEnvironments},
        {"wide and scaled sampling", WideSampling},
        {"conditional probability excursions", SamplingExcursion},
        {"logical and large-register overlaps", LogicalOverlaps},
        {"atomic routed failures", AtomicRoutingFailures},
        {"invalid basis initialization", InvalidBasisState},
        {"dense-query bounds", DenseBounds},
        {"threshold-only trimming", ThresholdTrim},
        {"single-qubit normalization transactions", SingleQubitNormalization},
        {"local environments and tensor queries", LocalEnvironmentsAndQueries},
        {"stable raw Hermiticity", StableHermiticity},
        {"sampling cache and saved-state cloning", SamplingCacheAndSavedStates},
        {"sparse noncollapsing sampling", SparseSampling},
        {"automatic subset sampling", AutomaticSampling},
        {"scaled trace boundaries and mapped collapse", TraceBoundariesAndCollapse},
        {"joint subset collapse", JointSubsetCollapse},
        {"subset collapse rollback", CollapseRollback},
        {"transactional routing notifications", TransactionalNotifications},
        {"patch exception recovery", PatchExceptionRecovery},
        {"normalization and no-op trimming", NormalizationAndNoOpTrim},
        {"basis probability normalization", BasisProbabilityNormalization},
        {"sparse and dense fidelity mappings", FidelityMappings},
        {"complex strided slice contractions", ComplexSliceContractions},
        {"physical SWAP evolution and compression", PhysicalSwaps},
        {"weights within rounding are not normalized", RoundingWeights},
        {"ordinary outcomes of a scaled operator", ScaledOperatorOutcomes},
        {"Hermitize keeps the trace without a truncation", HermitizeTrace},
        {"weight judged before the truncation patches", WeightBeforePatches},
        {"partial trace under the single-thread guard", GuardedPartialTrace}};
    bool passed = true;
    for (const auto &test : tests)
    {
        try
        {
            test.second();
            std::cout << "PASS: " << test.first << std::endl;
        }
        catch (const std::exception &error)
        {
            std::cout << "FAIL: " << test.first << ": " << error.what() << std::endl;
            passed = false;
        }
    }
    return passed;
}

} // namespace MPORegression
} // namespace QC
