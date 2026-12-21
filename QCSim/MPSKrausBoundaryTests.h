#pragma once

#include "MPSSimulator.h"
#include "QubitRegister.h"
#include "TensorNetworkRegressionTests.h"

#include <iostream>
#include <limits>

namespace QC
{
namespace MPSKrausBoundary
{
inline void SampleRotatedWeakBond()
{
    using namespace TensorNetworkRegression;
    // Choose the first-site uniform in shot 1382 using this library's
    // distribution. This seed puts the draw near 4.57e-9.
    constexpr size_t seed = 15252, skip = 1382;
    std::mt19937_64 engine(seed);
    std::uniform_real_distribution<double> uniform(0., 1.);
    for (size_t i = 0; i < 2 * skip; ++i)
        uniform(engine);
    const double draw = 1. - uniform(engine);
    for (const double delta : {-1E-17, 1E-17})
    {
        TensorNetworks::MPSSimulator sim(2);
        sim.ApplyGate(Gates::HadamardGate<>(), 0);
        sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
        sim.ApplyGate(Gates::HadamardGate<>(), 0);
        sim.ApplyGate(Gates::HadamardGate<>(), 1);
        Matrix filter = Matrix::Identity(2, 2);
        const double probability = draw + delta;
        filter(0, 0) = std::sqrt(probability / (1. - probability));
        sim.ApplyKrausOperator({filter}, .5, 1);
        const Matrix state = sim.getRegisterStorage();
        const double p0 = (std::norm(state(0, 0)) + std::norm(state(2, 0))) / state.squaredNorm();
        Require((p0 > draw) == (delta > 0.), "Stored weak Bell sector did not bracket the draw");
        sim.SetSeed(seed);
        auto counts = sim.SampleCounts({0, 1}, skip + 1);
        sim.SetSeed(seed);
        const auto previous = sim.SampleCounts({0, 1}, skip);
        const size_t earlier = previous.count(0) ? previous.at(0) : 0;
        Require(counts[0] == earlier + size_t(draw < p0) && sim.MeasureNoCollapse().at(0) == (draw >= p0),
                "MPS sampling lost the rotated weak Bell sector");
        Close(sim.getRegisterStorage(), state, "Sampling changed the rotated Bell pair");
        sim.SetSeed(seed);
        sim.SampleCounts({0, 1}, skip);
        const auto bits = sim.MeasureQubits({0, 1});
        Require(bits.at(0) == (draw >= p0) && bits.at(1) == bits.at(0),
                "Full MPS measurement lost the rotated weak Bell sector");
    }
}

inline void SampleRareOne()
{
    using namespace TensorNetworkRegression;
    // The small tail can be resolved even when subtracting it from one
    // puts both sides of the draw at the same floating-point value.
    constexpr size_t seed = 19819;
    std::mt19937_64 engine(seed);
    const double draw = 1. - std::uniform_real_distribution<double>(0., 1.)(engine);
    for (double delta : {-2E-16, -4E-17, 4E-17, 2E-16})
    {
        TensorNetworks::MPSSimulator sim(2);
        sim.ApplyGate(Gates::HadamardGate<>(), 0);
        sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
        sim.ApplyGate(Gates::HadamardGate<>(), 0);
        sim.ApplyGate(Gates::HadamardGate<>(), 1);
        Matrix filter = Matrix::Identity(2, 2);
        const double probability = (1. - draw) + delta;
        filter(1, 1) = std::sqrt(probability / (1. - probability));
        sim.ApplyKrausOperator({filter}, .5, 1);
        const Matrix state = sim.getRegisterStorage();
        const double p1 = (std::norm(state(1, 0)) + std::norm(state(3, 0))) / state.squaredNorm();
        const bool expected = p1 >= 1. - draw;
        Require(expected == (delta > 0.), "Stored rare-one population did not bracket the draw");
        sim.SetSeed(seed);
        const auto first = sim.MeasureNoCollapse();
        const auto second = sim.MeasureNoCollapse();
        Require(first.at(0) == expected && first.at(1) == expected, "Rare-one sample rounded away the smaller tail");
        sim.SetSeed(seed);
        auto counts = sim.SampleCounts({0, 1}, 2);
        Require(counts[3] == size_t(expected) + size_t(second.at(0)), "Shared-prefix draw changed near the boundary");
        Close(sim.getRegisterStorage(), state, "Near-boundary draw changed the state");
        sim.SetSeed(seed);
        auto scalar = sim.CloneWithRandomState();
        Require(scalar->MeasureQubit(0) == expected, "Scalar collapse lost a rare-one draw");
        const auto measured = sim.MeasureQubits({0, 1});
        Require(measured == first, "Full collapse and sampling differ near a rare-one draw");
    }
}

inline void SamplePackedOutcomes()
{
    using namespace TensorNetworkRegression;
    TensorNetworks::MPSSimulator sim(12);
    for (int q = 0; q < 12; ++q)
        sim.ApplyGate(Gates::HadamardGate<>(), q);
    sim.ApplyGate(Gates::SwapGate<>(), 2, 10);
    // Both sides of the bounded histogram threshold, with repeated
    // logical indices and a subsequent draw to check the RNG stream.
    const std::vector<size_t> qubits{11, 3, 10, 4, 5, 6, 2, 7, 9, 8, 1, 2};
    for (size_t shots : {1023, 1024})
    {
        sim.SetSeed(316);
        auto counts = sim.SampleCounts(qubits, shots);
        const auto next = sim.MeasureNoCollapse();
        sim.SetSeed(316);
        std::unordered_map<size_t, size_t> reference;
        for (size_t i = 0; i < shots; ++i)
        {
            const auto bits = sim.MeasureNoCollapse();
            size_t key = 0;
            for (size_t j = 0; j < qubits.size(); ++j)
                key |= size_t(bits.at(qubits[j])) << j;
            ++reference[key];
        }
        Require(counts == reference && next == sim.MeasureNoCollapse(), "Packed sampling changed outcomes or draws");
    }
}

inline void RecoverFilteredPair()
{
    using namespace TensorNetworkRegression;
    for (bool positive : {false, true})
        for (bool spectator : {false, true})
            for (int site : {1, 2})
                for (int exponent : {16, 52, 80})
                {
                    TensorNetworks::MPSSimulator sim(4);
                    sim.setKeepNonzeroSingularValues(positive);
                    if (spectator)
                    {
                        sim.ApplyGate(Gates::HadamardGate<>(), 0);
                        sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
                        sim.ApplyGate(Gates::iSwapGate<>(), 1, 2);
                        sim.ApplyGate(Gates::iSwapGate<>(), 2, 3);
                    }
                    sim.ApplyGate(Gates::HadamardGate<>(), 1);
                    sim.ApplyGate(Gates::CNOTGate<>(), 2, 1);
                    const Matrix before = sim.getRegisterStorage();
                    sim.ApplyGate(Gates::HadamardGate<>(), 1);
                    sim.ApplyGate(Gates::HadamardGate<>(), 2);
                    const double eta = std::ldexp(1., -exponent);
                    Matrix filter = Matrix::Identity(2, 2);
                    filter(1, 1) = eta;
                    sim.ApplyKrausOperator({filter}, .5, site);
                    const auto attenuated = sim.getRegisterStorage();
                    Matrix zero = Matrix::Zero(2, 2);
                    Throws<std::domain_error>([&] { sim.ApplyKrausOperator({zero}, .5, 3 - site); },
                                              "A zero filter on a weak bond was accepted");
                    Close(sim.getRegisterStorage(), attenuated, "Failed filter changed the attenuated state");
                    auto projected = sim.CloneWithRandomState();
                    Matrix one = Matrix::Zero(2, 2);
                    one(1, 1) = 1.;
                    projected->ApplyKrausOperator({one}, .5, 3 - site);
                    Matrix supported = before;
                    for (int j = 0; j < 16; ++j)
                        if (!(j & 2))
                            supported(j, 0) = 0.;
                    supported /= supported.norm();
                    Close(projected->getRegisterStorage(), supported,
                          "Projection on the weak component lost support or phase");
                    filter(0, 0) = eta;
                    filter(1, 1) = 1.;
                    sim.ApplyKrausOperator({filter}, .5, 3 - site);
                    Close(sim.SquaredNorm(), 1., "A strong complementary filter lost the norm");
                    Close(sim.GetProbability(1), .5, "A strong complementary filter changed the first marginal");
                    Close(sim.GetProbability(2), .5, "A strong complementary filter changed the second marginal");
                    Close(sim.getRegisterStorage(), before, "A strong complementary filter changed the Bell pair");
                    sim.ApplyGate(Gates::CNOTGate<>(), 2, 1);
                    Matrix after(16, 1);
                    for (int j = 0; j < 16; ++j)
                        after(j, 0) = before(j ^ ((j & 2) << 1), 0);
                    Close(sim.getRegisterStorage(), after, "Gate after complementary filters lost the Bell pair");
                }
}

inline void RecoverWeakBond()
{
    using namespace TensorNetworkRegression;
    // H on each side of a Bell pair cancels. The two diagonal filters
    // attenuate opposite components by the same factor, recovering the pair.
    Matrix bell = Matrix::Zero(8, 1);
    bell(0, 0) = bell(6, 0) = std::sqrt(.5);
    Matrix gate(4, 4); // CX(1,0) followed by H on both qubits
    gate << 1., 1., 1., 1., 1., -1., -1., 1., 1., 1., -1., -1., 1., -1., 1., -1.;
    gate *= .5;
    Matrix expected(8, 1);
    expected.topRows(4) = gate * bell.topRows(4);
    expected.bottomRows(4) = gate * bell.bottomRows(4);
    for (bool keep : {false, true})
        for (int exponent : {30, 48, 52, 55})
            for (int a : {1, 2})
            {
                const int b = 3 - a;
                TensorNetworks::MPSSimulator sim(3);
                sim.setKeepNonzeroSingularValues(keep);
                sim.setLimitBondDimension(128);
                sim.setLimitEntanglement(0.);
                sim.ApplyGate(Gates::HadamardGate<>(), a);
                sim.ApplyGate(Gates::CNOTGate<>(), b, a);
                sim.ApplyGate(Gates::HadamardGate<>(), a);
                Matrix filter = Matrix::Identity(2, 2);
                filter(1, 1) = std::ldexp(1., -exponent);
                sim.ApplyKrausOperator({filter}, .5, a);
                sim.ApplyGate(Gates::HadamardGate<>(), b);
                filter(1, 1) = 1.;
                for (int remaining = exponent; remaining > 0; remaining -= 4)
                {
                    filter(0, 0) = std::ldexp(1., -std::min(remaining, 4));
                    sim.ApplyKrausOperator({filter}, .5, b);
                }
                Close(sim.getRegisterStorage(), bell, "Opposite filters did not recover the Bell pair");
                sim.ApplyGate(Gate(gate, 0, 1));
                Close(sim.getRegisterStorage(), expected, "The next split lost a recovered MPS direction");
            }
}

inline void ScaledChannels()
{
    using namespace TensorNetworkRegression;
    using Simulator = TensorNetworks::MPSSimulator;
    using Mode = Simulator::TruncationMode;

    for (double t : {1e-200, 1e-310, std::ldexp(.75, -537)})
        for (int low : {0, 1})
            for (int dim : {2, 4})
                for (double draw : {0., .2})
                    for (int family : {1, 2, 3})
                    {
                        Matrix rare = Matrix::Zero(dim, dim), other = rare;
                        rare(1, 1) = Complex(0., 1.);
                        other(0, 0) = family == 3 ? -t : 1.;
                        if (family == 3)
                            other(0, 1) = 1.; // exact cancellation, even at a lifted scale
                        std::vector<Matrix> ops{rare};
                        if (family > 1)
                            ops.push_back(other);
                        Simulator sim(3);
                        sim.ApplyGate(Gates::RyGate<>(2. * t), low);
                        const auto selected = dim == 2 ? sim.ApplyKrausOperator(ops, draw, low)
                                                       : sim.ApplyKrausOperator(ops, draw, low, 1 - low);
                        Require(selected == size_t(family == 2 && draw > 0.), "Wrong weak Kraus selection");
                        Matrix expected = Matrix::Zero(8, 1);
                        expected(selected ? 0 : 1 << low, 0) = selected ? Complex(1.) : Complex(0., 1.);
                        Close(sim.getRegisterStorage(), expected, "Weak Kraus selection lost its phase");
                        Close(sim.SquaredNorm(), 1., "Weak Kraus selection lost normalization");
                    }

    // The selected amplitude is weak. Its subnormal coefficient would
    // disappear before normalization if unused unit columns set the scale.
    for (int order = 0; order <= 3; ++order)
    {
        Simulator sim(3);
        sim.setThreeQubitCutOrder(order);
        sim.ApplyGate(Gates::RyGate<>(2E-8), 2);
        Matrix op = Matrix::Identity(8, 8);
        op(0, 0) = 0.;
        op(1, 1) = Complex(0., std::numeric_limits<double>::denorm_min());
        sim.ApplyGate(Gate(op, 2, 0, 1));
        Matrix expected = Matrix::Zero(8, 1);
        expected(4, 0) = Complex(0., 1.);
        Close(sim.getRegisterStorage(), expected, "Weak three-site filter lost its supported column");
    }

    // The logical low bit is occupied. Column zero is unreachable, even
    // when it is larger than every occupied coefficient by 600 decades.
    for (double scale : {std::numeric_limits<double>::denorm_min(), 0x1p-650, 0x1p600})
        for (int dim : {2, 4})
            for (int low : {0, 4})
            {
                const int high = 4 - low;
                Matrix op = Matrix::Zero(dim, dim);
                op(0, 0) = 1E300;
                op(dim == 2 ? 0 : 2, 1) = Complex(3. * scale, 4. * scale);
                Simulator sim(5);
                sim.ApplyGate(Gates::PauliXGate<>(), low);
                sim.ApplyGate(Gate(op), low, high);
                Matrix expected = Matrix::Zero(32, 1);
                expected(dim == 2 ? 0 : 1 << high, 0) = Complex(.6, .8);
                Close(sim.getRegisterStorage(), expected, "Scaled filter changed the state or its phase");

                // One common scale across operators gives a first interval
                // of length 9/25. Scaling each operator separately would not.
                Matrix a = Matrix::Zero(dim, dim), b = a;
                a(0, 0) = 3. * scale;
                b(1, 0) = Complex(0., 4. * scale);
                for (double draw : {.359, .361})
                {
                    Simulator channel(5);
                    const auto chosen = dim == 2 ? channel.ApplyKrausOperator({a, b}, draw, low)
                                                 : channel.ApplyKrausOperator({a, b}, draw, low, high);
                    Require(chosen == (draw > .36 ? 1u : 0u), "Extreme Kraus scaling changed relative weights");
                    expected.setZero();
                    expected(chosen ? 1 << low : 0, 0) = chosen ? Complex(0., 1.) : Complex(1.);
                    Close(channel.getRegisterStorage(), expected, "Scaled trajectory lost its phase");
                }
            }

    // A common scale across all columns must leave the relative phases
    // and weights intact, including on either side of the scaling guard.
    for (int dim : {2, 4})
        for (bool plus : {false, true})
            for (double scale : {0x1p-650, 0x1p-448, 0x1p-240, 0x1p240, 0x1p448, 0x1p600})
            {
                Simulator sim(dim == 2 ? 1 : 2);
                if (plus)
                    for (int q = 0; q < (dim == 2 ? 1 : 2); ++q)
                        sim.ApplyGate(Gates::HadamardGate<>(), q);
                Matrix op = (.5 * scale) * Matrix::Identity(dim, dim);
                op(0, 0) = Complex(0., scale);
                sim.ApplyGate(Gate(op), 0, dim == 2 ? 0 : 1);
                const double factor = plus ? 1. / std::sqrt(dim + 3.) : .5;
                Matrix expected = Matrix::Constant(dim, 1, plus ? factor : 0.);
                expected(0, 0) = Complex(0., 2. * factor);
                Close(sim.getRegisterStorage(), expected, "Common scaling changed a full-rank filter");
            }

    for (double scale : {0x1p-650, 0x1p600})
    {
        // The small difference across |+> must clear the same relative
        // amplitude bound at both scales. A refusal must undo routing.
        for (int dim : {2, 4})
            for (double units : {8., 512.})
            {
                Simulator sim(5);
                sim.ApplyGate(Gates::HadamardGate<>(), 0);
                const auto before = sim.getRegisterStorage();
                const auto map = sim.getQubitsMap();
                Matrix op = Matrix::Zero(dim, dim);
                op(0, 0) = Complex(0., scale);
                op(0, 1) = Complex(0., scale * (units * std::numeric_limits<double>::epsilon() - 1.));
                const auto apply = [&] { sim.ApplyGate(Gate(op), 0, 4); };
                if (units < 64.)
                {
                    Throws<std::domain_error>(apply, "Scaled filter accepted unresolved cancellation");
                    Require(sim.getQubitsMap() == map, "Failed scaled filter changed routing");
                    Close(sim.getRegisterStorage(), before, "Failed scaled filter changed the input");
                }
                else
                {
                    apply();
                    Close(sim.getRegisterStorage()[0], Complex(0., 1.), "Scaled filter lost resolved cancellation");
                }
            }

        Matrix op = Matrix::Zero(4, 4);
        op(0, 0) = 3. * scale;
        op(3, 0) = Complex(0., 4. * scale);
        for (Mode mode : {Mode::DiscardedWeight, Mode::RelativeToMax})
            for (double offset : {-.001, .001})
            {
                Simulator sim(2);
                sim.setTruncationMode(mode);
                sim.setLimitEntanglement((mode == Mode::DiscardedWeight ? .36 : .75) + offset);
                sim.ApplyGate(Gate(op), 0, 1);
                Matrix expected = Matrix::Zero(4, 1);
                expected(0, 0) = offset < 0. ? .6 : 0.;
                expected(3, 0) = Complex(0., offset < 0. ? .8 : 1.);
                Close(sim.getRegisterStorage(), expected, "Scaled filter changed the Schmidt cutoff");
            }
    }
}

inline void CompiledTruncation()
{
    using namespace TensorNetworkRegression;
    constexpr unsigned n = 12;
    const std::vector<Matrix> family{.8 * Pauli('I'), .6 * Pauli('X')};
    const CompiledKraus channel(family);
    Matrix stay = Pauli('I'), jump = Matrix::Zero(2, 2);
    stay(1, 1) = .8;
    jump(0, 1) = .6;
    const std::vector<Matrix> damping{stay, jump};
    const CompiledKraus damp(damping);
    const auto check = [&](unsigned cap, unsigned seed, bool mixed = false) {
        TensorNetworks::MPSSimulator raw(n), compiled(n), control(n);
        for (auto *sim : {&raw, &compiled, &control})
            if (cap)
            {
                sim->setLimitBondDimension(cap);
                sim->SetPairRoutingMode(mixed ? 2 : 1);
            }
            else
                sim->setLimitEntanglement(1E-3);

        // A null direction can change the next meeting point before it
        // affects the state. Check the route as well as the final vector.
        std::mt19937 pairs(seed);
        for (unsigned step = 0; step < 20; ++step)
        {
            const unsigned q = pairs() % n;
            unsigned other = pairs() % (n - 1);
            if (other >= q)
                ++other;
            const Gate gate(Unitary(4, 100 * seed + step), q, other);
            for (auto *sim : {&raw, &compiled, &control})
                sim->ApplyGate(gate);
            const double draw = step % 2 ? .2 : .8;
            const size_t selected = draw < .64 ? 0 : 1;
            // A singleton at the lower boundary always uses the density
            // calculation, independent of both constant-draw shortcuts.
            control.ApplyKrausOperator({family[selected]}, 0., q);
            Require(raw.ApplyKrausOperator(family, draw, q) == selected &&
                        compiled.ApplyKrausOperator(channel, draw, q) == selected,
                    "Local noise changed the selected branch under truncation");
            if (mixed && step % 5 == 4)
            {
                constexpr double draws[]{.94, .18, .79, .51};
                const double u = draws[step / 5];
                const auto expected = control.ApplyKrausOperator(damping, u, other);
                Require(raw.ApplyKrausOperator(damping, u, other) == expected &&
                            compiled.ApplyKrausOperator(damp, u, other) == expected,
                        "Damping changed the selected branch after a unitary draw");
            }
            for (auto *sim : {&raw, &compiled})
                Require(sim->getBondDimensions() == control.getBondDimensions() &&
                            sim->getQubitsMap() == control.getQubitsMap(),
                        "Local noise changed MPS bond dimensions or routing under truncation");
        }
        for (auto *sim : {&raw, &compiled})
            Close(sim->getRegisterStorage(), control.getRegisterStorage(),
                  "Local noise changed the truncated MPS trajectory");
    };
    check(2, 5);
    check(4, 41);
    check(0, 2);
    // The first jump follows a newly saturated cap-two split. Its
    // rounding can affect a much later rank and routing decision.
    check(2, 1, true);
}

inline void NoiseAfterGates()
{
    using namespace TensorNetworkRegression;
    constexpr unsigned n = 8;
    const Matrix id = Pauli('I');
    const std::vector<Matrix> paulis{std::sqrt(.85) * id, std::sqrt(.05) * Pauli('X'), std::sqrt(.05) * Pauli('Y'),
                                     std::sqrt(.05) * Pauli('Z')};
    Matrix stay = id, jump = Matrix::Zero(2, 2);
    stay(1, 1) = .8;
    jump(0, 1) = .6;
    const std::vector<Matrix> damping{stay, jump};
    const CompiledKraus depolarize(paulis), damp(damping);
    for (bool bounded : {false, true})
    {
        TensorNetworks::MPSSimulator raw(n), compiled(n), control(n);
        for (auto *sim : {&raw, &compiled, &control})
        {
            sim->setLimitBondDimension(4);
            if (bounded)
                sim->SetEnvironmentCacheBytes(0);
            for (unsigned layer = 0; layer < 8; ++layer)
                for (unsigned q = layer % 2; q + 1 < n; q += 2)
                    sim->ApplyGate(Gate(Unitary(4, n * layer + q), q, q + 1));
        }

        QubitRegister<> ref(n);
        for (unsigned step = 0; step < 24; ++step)
        {
            const unsigned left = (5 * step) % (n - 1), right = left + 1;
            const Gate gate(Unitary(4, 731 + step), left, right);
            for (auto *sim : {&raw, &compiled, &control})
                sim->ApplyGate(gate);
            // Compare the noise itself at the retained state of the
            // split. A separate MPS checks the effect on later cuts.
            ref.setRegisterStorage(raw.getRegisterStorage());
            const unsigned target = step % 2 ? right : left;
            const bool decay = step >= 12;
            const auto &ops = decay ? damping : paulis;
            const auto &channel = decay ? damp : depolarize;
            const double draws[]{.2, .88, .92, .99};
            const double draw = draws[step % 4];
            const auto branch = ref.ApplyKrausOperator(ops, draw, target);
            // Disable only the local shortcut for the control draw.
            control.setLimitEntanglement(0.);
            const auto expected = control.ApplyKrausOperator(ops, draw, target);
            control.dontLimitEntanglement();
            Require(branch == expected && raw.ApplyKrausOperator(ops, draw, target) == expected &&
                        compiled.ApplyKrausOperator(channel, draw, target) == expected,
                    "Noise selected the wrong branch after a pair split");
            for (auto *sim : {&raw, &compiled})
            {
                Require(sim->getBondDimensions() == control.getBondDimensions() &&
                            sim->getQubitsMap() == control.getQubitsMap(),
                        "Noise changed a subsequent split or route");
                Close(sim->getRegisterStorage(), ref.getRegisterStorage(), "Noise changed the retained amplitudes");
                Close(sim->getRegisterStorage(), control.getRegisterStorage(),
                      "Post-gate noise changed the trajectory");
            }
        }
    }
}

inline void RepairAfterJump()
{
    using namespace TensorNetworkRegression;
    using namespace TensorNetworks;
    constexpr unsigned n = 10;
    Matrix stay = Pauli('I'), jump = Matrix::Zero(2, 2);
    stay(1, 1) = .8;
    jump(0, 1) = .6;
    const std::vector<Matrix> damping{stay, jump};
    const CompiledKraus channel(damping);
    for (bool bounded : {false, true})
        for (bool remote : {false, true})
        {
            MPSSimulator raw(n), compiled(n), control(n);
            std::vector<TensorCut> cuts[3];
            MPSSimulator *sims[]{&raw, &compiled, &control};
            for (unsigned i = 0; i < 3; ++i)
            {
                auto &sim = *sims[i];
                sim.setLimitBondDimension(8);
                sim.SetPairRoutingMode(2);
                if (bounded)
                    sim.SetEnvironmentCacheBytes(0);
                for (unsigned layer = 0; layer < 12; ++layer)
                    for (unsigned q = layer % 2; q + 1 < n; q += 2)
                        sim.ApplyGate(Gate(Unitary(4, n * layer + q), q, q + 1));
                sim.setCutObserver([&, i](const auto &cut) { cuts[i].push_back(cut); });
            }
            QubitRegister<> ref(n);
            ref.setRegisterStorage(raw.getRegisterStorage());
            const auto noise = [&](unsigned q, double draw) {
                const auto k = control.ApplyKrausOperator(damping, draw, q);
                Require(raw.ApplyKrausOperator(damping, draw, q) == k &&
                            compiled.ApplyKrausOperator(channel, draw, q) == k,
                        "Branch changed after a jump");
                return k;
            };
            // Projecting the last site leaves too few suffix rows for
            // bond 6. A second jump at the first site also shortens the
            // opposite end, outside the interval of the right repair.
            for (unsigned q : {n - 1, 0U})
            {
                if (q == 0 && !remote)
                    continue;
                constexpr double draw = .999999;
                Require(noise(q, draw) == 1 && ref.ApplyKrausOperator(damping, draw, q) == 1,
                        "Failed to prepare a projected boundary");
            }

            // A zero threshold disables the local retry but retains all
            // positive singular values up to the same cap.
            control.setLimitEntanglement(0.);
            const Gate gate(Unitary(4, 873), 5, 6);
            ref.ApplyGate(gate);
            for (auto *sim : sims)
                sim->ApplyGate(gate);
            control.dontLimitEntanglement();
            for (auto *sim : {&raw, &compiled})
            {
                const auto state = std::static_pointer_cast<MPSSimulatorState>(sim->getState());
                Require(state->filteredGauge == !remote, "Unexpected repair path for a projected suffix");
                Close(sim->getRegisterStorage(), ref.getRegisterStorage(), "Repair changed the retained state");
            }
            Require(cuts[2].size() == 1, "Gauge repair reported an extra truncation");
            for (unsigned step = 0; step < 4; ++step)
            {
                noise(step % 2 ? 6 : 5, .15);
                for (auto *sim : {&raw, &compiled})
                {
                    Require(sim->getQubitsMap() == control.getQubitsMap() &&
                                sim->getBondDimensions() == control.getBondDimensions(),
                            "Repair changed a subsequent rank or route");
                    Close(sim->getRegisterStorage(), control.getRegisterStorage(), "Stale environment after repair");
                }
                if (step < 3)
                    for (auto *sim : sims)
                        sim->ApplyGate(Gate(Unitary(4, 215 + step), step, n - 1 - step));
            }
            for (unsigned i : {0U, 1U})
            {
                Require(cuts[i].size() == cuts[2].size(), "Repair changed the number of cuts");
                for (size_t j = 0; j < cuts[i].size(); ++j)
                {
                    const auto &a = cuts[i][j], &b = cuts[2][j];
                    Require(a.bond == b.bond && a.retainedRank == b.retainedRank, "Repair changed a cut");
                    Close(a.discardedWeight, b.discardedWeight, "Repair changed the discarded weight");
                }
            }
        }
}

inline void SplitPopulationBoundary()
{
    using namespace TensorNetworkRegression;
    // A small common scale drift must cancel in the draw. Recovering a
    // small population as 1 minus the large one can reverse this choice.
    const Matrix id = Pauli('I');
    Matrix rotate = Matrix::Identity(4, 4);
    rotate(0, 0) = rotate(3, 3) = std::sqrt(.002);
    rotate(3, 0) = std::sqrt(.998);
    rotate(0, 3) = -rotate(3, 0);
    Matrix zero = Matrix::Zero(2, 2), one = zero;
    zero(0, 0) = 1.;
    one(1, 1) = std::sqrt(.002 / .998);
    const std::vector<Matrix> ops{zero, one};
    for (bool prepared : {false, true})
    {
        TensorNetworks::MPSSimulatorImpl sim(2);
        sim.setLimitBondDimension(2);
        sim.ApplyKrausOperator({id}, 0., 0);
        sim.ApplyGate(Gate(rotate), 0, 1);
        const Gate almostIdentity((1. + 0x1p-49) * id);
        for (int i = 0; i < 4096; ++i)
            sim.ApplyGate(almostIdentity, 0);
        constexpr double draw = .5 - 1E-9;
        const auto chosen =
            prepared ? sim.ApplyKrausOperator(CompiledKraus(ops), draw, 0) : sim.ApplyKrausOperator(ops, draw, 0);
        Require(chosen == 0, "A complementary population changed an incomplete-channel draw");
        Close(sim.SquaredNorm(), 1., "Postselection after a split lost normalization");
    }
}

inline void SaturatedTrajectory()
{
    using namespace TensorNetworkRegression;
    constexpr unsigned n = 8;
    TensorNetworks::MPSSimulator raw(n), compiled(n);
    for (auto *sim : {&raw, &compiled})
    {
        sim->setLimitBondDimension(4);
        sim->SetEnvironmentCacheBytes(0);
        for (unsigned layer = 0; layer < 8; ++layer)
            for (unsigned q = layer % 2; q + 1 < n; q += 2)
                sim->ApplyGate(Gate(Unitary(4, n * layer + q), q, q + 1));
    }
    const auto bonds = raw.getBondDimensions();
    Require(bonds == decltype(bonds){2, 4, 4, 4, 4, 4, 2}, "Test chain did not fill its bond limit");
    // Start the exact reference after the intentional truncations. The
    // local noise that follows should incur no further fidelity loss.
    QubitRegister<> ref(n);
    ref.setRegisterStorage(raw.getRegisterStorage());
    const Matrix id = Pauli('I'), x = Pauli('X'), y = Pauli('Y'), z = Pauli('Z');
    std::vector<Matrix> ops(17, Matrix::Zero(2, 2));
    ops[1] = .5 * id;
    ops[4] = Complex(0., .5) * x;
    ops[9] = .5 * y;
    ops[16] = .5 * z;
    const CompiledKraus channel(ops);
    constexpr unsigned seed = 193;
    raw.SetSeed(seed);
    compiled.SetSeed(seed);
    std::mt19937_64 engine(seed);
    std::uniform_real_distribution<double> uniform(0., 1.);
    for (unsigned j = 0; j < 32; ++j)
    {
        const unsigned q = (j * 5) % n;
        const bool seeded = j % 2;
        const double draw = seeded ? uniform(engine) : (j % 8 + 1.) / 8.;
        const auto chosen = ref.ApplyKrausOperator(ops, draw, q);
        const auto a = seeded ? raw.ApplyKrausOperatorSeeded(ops, q) : raw.ApplyKrausOperator(ops, draw, q);
        const auto b =
            seeded ? compiled.ApplyKrausOperatorSeeded(channel, q) : compiled.ApplyKrausOperator(channel, draw, q);
        Require(a == chosen && b == chosen, "Capped Pauli noise changed the draw or RNG stream");
    }
    for (auto *sim : {&raw, &compiled})
        Close(sim->getRegisterStorage(), ref.getRegisterStorage(), "Capped draws lost normalization or phase");
    // A snapshot imports actual tensors. Stored bond dimensions alone
    // cannot certify their norm, even in a previously unitary trajectory.
    for (auto *sim : {&raw, &compiled})
    {
        auto state = std::static_pointer_cast<TensorNetworks::MPSSimulatorState>(sim->getState());
        auto &gamma = state->gammas[3];
        for (Eigen::Index i = 0; i < gamma.size(); ++i)
            gamma.data()[i] *= 2.;
        sim->setState(state);
    }
    raw.ApplyKrausOperator(ops, .125, 3);
    compiled.ApplyKrausOperator(channel, .125, 3);
    for (auto *sim : {&raw, &compiled})
        Close(sim->getRegisterStorage(), ref.getRegisterStorage(), "Capped draws trusted the scale of a snapshot");

    Matrix stay = id, jump = Matrix::Zero(2, 2);
    stay(1, 1) = .8;
    jump(0, 1) = .6;
    const std::vector<Matrix> damping{stay, jump};
    const auto branch = ref.ApplyKrausOperator(damping, .05, 3);
    Require(raw.ApplyKrausOperator(damping, .05, 3) == branch &&
                compiled.ApplyKrausOperator(CompiledKraus(damping), .05, 3) == branch,
            "Damping used a stale environment after repeated capped noise");
    for (auto *sim : {&raw, &compiled})
    {
        Require(sim->getBondDimensions() == bonds, "Local noise changed the saturated bond dimensions");
        Close(sim->getRegisterStorage(), ref.getRegisterStorage(), "Capped noise lost amplitude or phase");
    }

    // Both an attenuation and a jump can leave full-sized bonds with
    // stale spectra. Clones and saved checkpoints must remember this.
    const auto filtered = [](const auto &sim) {
        return std::static_pointer_cast<TensorNetworks::MPSSimulatorState>(sim.getState())->filteredGauge;
    };
    Require(filtered(raw) && filtered(compiled), "Damping left remote spectra trusted");
    raw.ApplyKrausOperator({jump}, .5, 3);
    raw.SaveState();
    auto clone = raw.Clone();
    Require(filtered(*clone), "Clone lost the projection guard");
    clone->ReCanonicalize();
    Require(!filtered(*clone), "A canonical sweep kept the projection guard");
    clone->RestoreState();
    Require(filtered(*clone), "Restoring a projected checkpoint lost its guard");
    raw.ApplyKrausOperator(ops, .4, 2);
    clone->ApplyKrausOperator(channel, .4, 2);
    Close(raw.getRegisterStorage(), clone->getRegisterStorage(), "Noise changed after a projected checkpoint");
}

inline void CorrelatedNoise()
{
    using namespace TensorNetworkRegression;
    const Matrix id = Matrix::Identity(4, 4);
    Matrix yz = Matrix::Zero(4, 4);
    yz.topRightCorner(2, 2) = Complex(0., -1.) * Pauli('Z');
    yz.bottomLeftCorner(2, 2) = Complex(0., 1.) * Pauli('Z');
    // CZ agrees with a Pauli on its first three columns only.
    Matrix cz = id;
    cz(3, 3) = -1.;
    TensorNetworks::MPSSimulator raw(2), compiled(2);
    QubitRegister<> ref(2);
    raw.setLimitBondDimension(2);
    compiled.setLimitBondDimension(2);
    for (int q = 0; q < 2; ++q)
    {
        const Gates::HadamardGate<> h;
        ref.ApplyGate(h, q);
        raw.ApplyGate(h, q);
        compiled.ApplyGate(h, q);
    }
    for (const auto &op : {yz, cz})
    {
        const std::vector<Matrix> ops{id, op};
        const auto chosen = ref.ApplyKrausOperator(ops, .75, 1, 0);
        Require(chosen == 1 && raw.ApplyKrausOperator(ops, .75, 1, 0) == chosen &&
                    compiled.ApplyKrausOperator(CompiledKraus(ops), .75, 1, 0) == chosen,
                "Correlated noise selected the wrong operator");
        Close(raw.getRegisterStorage(), ref.getRegisterStorage(), "Incorrect raw Pauli pair classification");
        Close(compiled.getRegisterStorage(), ref.getRegisterStorage(), "Incorrect compiled pair classification");
    }

    // Only |11> damps. Neither wire is a spectator.
    Matrix stay = id, jump = Matrix::Zero(4, 4);
    stay(3, 3) = .8;
    jump(0, 3) = .6;
    const std::vector<Matrix> damping{stay, jump};
    const CompiledKraus channel(damping);
    for (double draw : {.1, .99999})
    {
        const Gate gate(Unitary(4, 849), 0, 1);
        ref.ApplyGate(gate);
        raw.ApplyGate(gate);
        compiled.ApplyGate(gate);
        const auto expected = ref.ApplyKrausOperator(damping, draw, 0, 1);
        Require(raw.ApplyKrausOperator(damping, draw, 0, 1) == expected &&
                    compiled.ApplyKrausOperator(channel, draw, 0, 1) == expected,
                "Correlated damping selected the wrong operator");
        Close(raw.getRegisterStorage(), ref.getRegisterStorage(), "Incorrect raw correlated damping");
        Close(compiled.getRegisterStorage(), ref.getRegisterStorage(), "Incorrect compiled correlated damping");
    }
}

inline bool Run()
{
    using namespace TensorNetworkRegression;
    using Impl = TensorNetworks::MPSSimulatorImpl;
    try
    {
        ScaledChannels();
        CompiledTruncation();
        NoiseAfterGates();
        RepairAfterJump();
        SplitPopulationBoundary();
        SaturatedTrajectory();
        CorrelatedNoise();
        RecoverWeakBond();
        SampleRotatedWeakBond();
        SampleRareOne();
        SamplePackedOutcomes();
        RecoverFilteredPair();
        const Matrix id = Matrix::Identity(2, 2), pairId = Matrix::Identity(4, 4);
        Impl pair(2);
        Throws<std::domain_error>([&] { pair.ApplyKrausOperator({Matrix::Zero(4, 4)}, .5, 0, 1); },
                                  "MPS accepted an empty Kraus branch");
        Require(!pair.InGaugeMode(), "Refused adjacent Kraus operator started an MPS trajectory");

        TensorNetworks::MPSSimulator routed(6);
        const auto map = routed.getQubitsMap();
        int meetings = 0;
        routed.SetMeetingPositionCallback([&](const auto &) {
            ++meetings;
            return 2;
        });
        for (const double draw :
             {-0.1, 1., 1.1, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()})
        {
            Throws<std::invalid_argument>([&] { pair.ApplyKrausOperator({id}, draw, 0); },
                                          "Invalid one-site Kraus draw accepted");
            Throws<std::invalid_argument>([&] { pair.ApplyKrausOperator({pairId}, draw, 1, 0); },
                                          "Invalid two-site Kraus draw accepted");
            Throws<std::invalid_argument>([&] { routed.ApplyKrausOperator({pairId}, draw, 0, 5); },
                                          "Invalid routed Kraus draw accepted");
        }
        Require(meetings == 0 && routed.getQubitsMap() == map && !pair.InGaugeMode(),
                "MPS started routing or applying a channel before validating its draw");
        Require(pair.ApplyKrausOperator({id, id}, 0., 0) == 0 &&
                    pair.ApplyKrausOperator({pairId, pairId}, std::nextafter(1., 0.), 0, 1) == 1,
                "Valid Kraus draws near the endpoints chose the wrong operators");

        // Qubit zero is in |+>. A projection onto |-> forces the cancellation recheck,
        // which can change the entire virtual basis before finding zero support.
        const Matrix minus = .5 * (id - Pauli('X'));
        Matrix pairMinus = Matrix::Zero(4, 4);
        pairMinus.topLeftCorner<2, 2>() = pairMinus.bottomRightCorner<2, 2>() = minus;
        for (const bool read : {false, true})
            for (const bool persistent : {false, true})
            {
                Impl chain(6);
                chain.ApplyGate(Gates::HadamardGate<>(), 0);
                for (int q = 1; q < 5; ++q)
                    chain.ApplyGate(Gate(Unitary(4, 70 + q), q, q + 1));
                chain.setLimitBondDimension(1);
                chain.ApplyGate(Gate(Unitary(4, 83), 2, 3));
                if (read)
                    (void)chain.GetProbability(4);
                if (persistent)
                    chain.ApplyKrausOperator({id}, .3, 5);
                Impl twin = chain;
                Throws<std::domain_error>([&] { chain.ApplyKrausOperator({Matrix::Zero(2, 2)}, .4, 2); },
                                          "MPS accepted a zero operator after truncation");
                Throws<std::domain_error>([&] { chain.ApplyKrausOperator({minus}, .4, 0); },
                                          "MPS accepted a cancelling one-site projection");
                Throws<std::domain_error>([&] { chain.ApplyKrausOperator({pairMinus}, .4, 0, 1); },
                                          "MPS accepted a cancelling two-site projection");
                Require(chain.InGaugeMode() == twin.InGaugeMode() &&
                            chain.getBondDimensions() == twin.getBondDimensions() &&
                            (chain.getRegisterStorage() - twin.getRegisterStorage()).norm() == 0.,
                        "A refused Kraus draw changed the MPS tensors or environments");
                const Gate gate(Unitary(4, 89), 3, 4);
                chain.ApplyGate(gate);
                twin.ApplyGate(gate);
                Require(chain.InGaugeMode() == twin.InGaugeMode() &&
                            (chain.getRegisterStorage() - twin.getRegisterStorage()).norm() < 1E-12,
                        "A refused Kraus draw changed the next truncated gate");
            }
    }
    catch (const std::exception &error)
    {
        std::cout << "MPS Kraus regression: " << error.what() << std::endl;
        return false;
    }
    return true;
}
} // namespace MPSKrausBoundary
} // namespace QC
