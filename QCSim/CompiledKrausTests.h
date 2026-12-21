#pragma once

#include "CompiledKraus.h"
#include "QubitRegister.h"

#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace QC::TensorNetworks
{
class MPSSimulator;
}

namespace QC::CompiledKrausTests
{
using Matrix = Eigen::MatrixXcd;
using Family = std::vector<Matrix>;

inline void Require(bool condition, const char *message)
{
    if (!condition)
        throw std::runtime_error(message);
}

template <class Error = std::invalid_argument, class Call> void Reject(Call call)
{
    try
    {
        call();
    }
    catch (const Error &)
    {
        return;
    }
    throw std::runtime_error("Compiled Kraus operation accepted invalid input or an impossible outcome");
}

inline Matrix Pair(const Matrix &high, const Matrix &low)
{
    Matrix op(4, 4);
    for (int r = 0; r < 2; ++r)
        for (int c = 0; c < 2; ++c)
            op.block<2, 2>(2 * r, 2 * c) = high(r, c) * low;
    return op;
}

// Each fixture owns a raw reference and one compiled object shared by the
// statevector, extended stabilizer and MPS tests, even across translation units.
struct Channel
{
    explicit Channel(Family ops) : raw(std::move(ops)), compiled(raw)
    {
    }

    Family raw;
    CompiledKraus compiled;
};

inline const Channel &Damping()
{
    static const Channel channel([] {
        Matrix stay = Matrix::Identity(2, 2), jump = Matrix::Zero(2, 2);
        stay(1, 1) = .8;
        jump(0, 1) = .6;
        return Family{stay, jump};
    }());
    return channel;
}

inline const Channel &CorrelatedPaulis()
{
    const Matrix x = Gates::PauliXGate<>().getRawOperatorMatrix();
    const Matrix y = Gates::PauliYGate<>().getRawOperatorMatrix();
    const Matrix z = Gates::PauliZGate<>().getRawOperatorMatrix();
    static const Channel channel({.5 * Matrix::Identity(4, 4), .5 * Pair(x, y), .5 * Pair(y, z), .5 * Pair(z, x)});
    return channel;
}

inline const Channel &PairDamping()
{
    const auto &k = Damping().raw;
    static const Channel channel({Pair(k[0], k[0]), Pair(k[0], k[1]), Pair(k[1], k[0]), Pair(k[1], k[1])});
    return channel;
}

// Incomplete family with a dense complex filter and a scaled identity.
inline Channel Mixed(int d)
{
    Matrix filter(d, d);
    for (int row = 0; row < d; ++row)
        for (int col = 0; col < d; ++col)
            filter(row, col) = std::polar(.8 / d, .41 * col + 2. * std::acos(-1.) * row * col / d) / (1. + row);
    return Channel({filter, .3 * Matrix::Identity(d, d)});
}

inline void ValidateConstruction()
{
    const Matrix id = Matrix::Identity(2, 2);
    Matrix bad = id;
    bad(1, 0) = std::numeric_limits<double>::quiet_NaN();
    for (const Family &ops : {Family{}, Family{Matrix::Zero(2, 3)}, Family{Matrix::Identity(3, 3)},
                              Family{Matrix::Identity(16, 16)}, Family{id, Matrix::Identity(4, 4)}, Family{id, bad}})
        Reject([&] { (void)CompiledKraus(ops); });

    auto source = Damping().raw;
    const CompiledKraus compiled(source);
    source[0].setZero();
    source[1].resize(4, 4);
    source.emplace_back(id);
    Require(compiled.size() == 2 && compiled.GetNrQubits() == 1 && compiled.Operators() == Damping().raw,
            "Caller mutations changed a compiled channel");

    // The branch weights are 9 + .64 * 16 and .36 * 16. The threshold
    // must use their sum of 25, and both selected states must leave normalized.
    for (double draw : {.75, .79})
    {
        QubitRegister<> reg(1);
        Eigen::VectorXcd input(2);
        input << 3., std::complex<double>(0., 4.);
        reg.setRegisterStorageFastNoNormalize(input);
        const auto selected = reg.ApplyKrausOperator(compiled, draw, 0);
        Require(selected == size_t(draw > .7696) && std::abs(reg.getRegisterStorage().norm() - 1.) < 1E-12 &&
                    std::abs(reg.GetQubitProbability(0) - (selected ? 0. : 10.24 / 19.24)) < 1E-12,
                "Compiled damping mishandled an unnormalized statevector");
    }

    // The total is normal but the first branch has subnormal weight.
    // Dividing by its rounded square root loses several digits.
    QubitRegister<> reg(1);
    Eigen::VectorXcd sparse(2);
    sparse << 0x1p-500, 1.;
    reg.setRegisterStorageFastNoNormalize(sparse);
    Matrix rare = Matrix::Zero(2, 2), common = Matrix::Zero(2, 2);
    rare(0, 0) = 1.1 * 0x1p-29;
    common(1, 0) = 0x1p-10;
    Require(reg.ApplyKrausOperator(CompiledKraus({rare, common}), 2e-12, 0) == 0 &&
                std::abs(reg.getRegisterStorage()(0) - 1.) < 1E-12,
            "Subnormal branch was not normalized");
}

inline void RefusedStatevectorFilter()
{
    // Every pair is annihilated exactly. Its density entries round in the subnormal range,
    // but their sums are normal and can give the filter an apparent positive weight.
    QubitRegister<> reg(19);
    const double x = std::ldexp(131072.875, -537);
    Eigen::VectorXcd input(reg.getNrBasisStates());
    for (Eigen::Index i = 0; i < input.size(); i += 2)
    {
        input[i] = x;
        input[i + 1] = 1.5 * x;
    }
    reg.setRegisterStorageFastNoNormalize(input);
    const auto before = reg.getRegisterStorage();
    Matrix filter(2, 2);
    filter << 1.5, -1., 0., 0.;
    filter *= 0x1p500;
    reg.ComputeStart();
    Reject<std::domain_error>([&] { reg.ApplyKrausOperator({filter}, .5, 0); });
    reg.ComputeEnd();
    Require(reg.getRegisterStorage() == before, "Rejected Kraus filter changed the statevector");
    reg.Compute();
    Require(reg.getRegisterStorage() == before, "Rejected Kraus filter was recorded");
}

template <class Sim> void LongSparseFamily()
{
    // Each small interval is lost if added directly to 1. Together they
    // move this draw past 6144 of them. The next interval must survive.
    Matrix projector = Matrix::Zero(4, 4);
    projector(0, 0) = 1.;
    Family ops(8194, 0x1p-27 * projector);
    ops.front() = projector;
    ops.back().setZero();
    ops.back()(1, 0) = 1.;
    Sim sim(2);
    Require(sim.ApplyKrausOperator(CompiledKraus(std::move(ops)), .5 + 0x1p-44, 0, 1) == 6145,
            "Long sparse family lost a small interval");
}

template <class Sim> void Prepare(Sim &sim)
{
    sim.ApplyGate(Gates::RyGate<>(.89), 3);
    sim.ApplyGate(Gates::RxGate<>(-.74), 0);
    sim.ApplyGate(Gates::CNOTGate<>(), 2, 3);
    sim.ApplyGate(Gates::CNOTGate<>(), 1, 0);
    sim.ApplyGate(Gates::HadamardGate<>(), 0);
    sim.ApplyGate(Gates::SGate<>(), 3);
}

template <class Sim> bool SameVector(QubitRegister<> &ref, const Sim &sim, const std::string &, double tolerance)
{
    const auto &expected = ref.getRegisterStorage();
    const auto &actual = sim.getRegisterStorage();
    if constexpr (std::is_same_v<Sim, QubitRegister<>>)
        return std::abs(actual.norm() - 1.) < tolerance && (actual - expected).norm() < tolerance;
    return std::abs(actual.norm() - 1.) < tolerance && (actual - expected.dot(actual) * expected).norm() < tolerance;
}

inline void ParallelStatevectors()
{
    const auto dense = Mixed(8);
    std::mt19937_64 signs(30275);
    for (size_t n : {18U, 19U})
    {
        // Random phases entangle the spectators. The highest and lowest
        // wires have independent populations .8 and .2 respectively.
        const size_t high = n - 1, count = size_t{1} << n;
        Eigen::VectorXcd input(count);
        for (size_t i = 0; i < count; ++i)
        {
            const double a = (i >> high ? 2. : 1.) * (i & 1 ? .5 : 1.);
            const auto bits = signs();
            input(i) = std::complex<double>(bits & 1 ? a : -a, bits & 2 ? a : -a);
        }
        input *= (n == 18 ? 1. : 5.) / input.norm();
        QubitRegister<> raw(n), compiled(n);
        raw.SetMultithreading(false);
        compiled.SetMultithreading(true);
        const auto check = [&](const Channel &channel, double draw, size_t expected, auto... wires) {
            Eigen::VectorXcd copy = input;
            raw.setRegisterStorageFastNoNormalize(copy);
            copy = input;
            compiled.setRegisterStorageFastNoNormalize(copy);
            Require(raw.ApplyKrausOperator(channel.raw, draw, wires...) == expected &&
                        compiled.ApplyKrausOperator(channel.compiled, draw, wires...) == expected,
                    "Wrong Kraus branch on a large statevector");
            Require(SameVector(raw, compiled, "", 1E-10), "Large compiled statevector lost normalization or parity");
        };
        check(Damping(), .8, 1, high);
        // A draw of .8 selects a jump on the high wire in either order.
        check(PairDamping(), .8, 1, high, 0);
        check(PairDamping(), .8, 2, 0, high);
        check(CorrelatedPaulis(), .625, 2, high, 0);
        check(dense, .01, 0, high, 0, n / 2);
        check(dense, .01, 0, 0, n / 2, high);
    }
}

template <class Sim> using CheckState = bool (*)(QubitRegister<> &, const Sim &, const std::string &, double);

template <class Sim, class... Wires> void Trajectory(CheckState<Sim> check, const Channel &channel, Wires... wires)
{
    const auto &op = channel.compiled;
    Require(op.GetNrQubits() == sizeof...(wires) && op.size() == channel.raw.size(), "Wrong compiled channel metadata");
    QubitRegister<> reference(4);
    Sim control(4), compiled(4);
    Prepare(reference);
    Prepare(control);
    Prepare(compiled);
    constexpr uint64_t seed = 0x80403210A0ULL;
    std::mt19937_64 engine(seed);
    std::uniform_real_distribution<double> uniform(0., 1.);
    control.SetSeed(seed);
    compiled.SetSeed(seed);
    for (int step = 0; step < 12; ++step)
    {
        // Explicit calls consume no native randomness. Each successful
        // seeded call must consume exactly one draw, including after a jump.
        const bool seeded = step % 3 != 0;
        const double draw = seeded ? uniform(engine) : step == 3 ? .98 : .02;
        const auto k = reference.ApplyKrausOperator(channel.raw, draw, wires...);
        const auto selected =
            seeded ? compiled.ApplyKrausOperatorSeeded(op, wires...) : compiled.ApplyKrausOperator(op, draw, wires...);
        // The reference already exercises the raw statevector. Check its
        // sampling alias here and the raw backend for the other simulators.
        size_t other;
        if constexpr (std::is_same_v<Sim, QubitRegister<>>)
            other = seeded ? control.SampleKrausOperator(op, wires...) : control.ApplyKrausOperator(op, draw, wires...);
        else
            other = control.ApplyKrausOperator(channel.raw, draw, wires...);
        Require(k == selected && k == other, "Raw and compiled branches or random streams diverged");
        constexpr double tolerance = std::is_same_v<Sim, QubitRegister<>> ? 1E-10 : 1E-8;
        Require(check(reference, compiled, "Compiled Kraus output", tolerance) &&
                    check(reference, control, "Kraus control output", tolerance),
                "Raw and compiled trajectories reached different states");
    }
}

template <class Sim> void CheckBoundaries(CheckState<Sim> check)
{
    // Zero entries retain their indices. A draw exactly on a cut belongs
    // to the next nonempty interval, including on the MPS SWAP shortcut.
    Matrix swap = Matrix::Identity(4, 4);
    swap.row(1).swap(swap.row(2));
    const Matrix id = Matrix::Identity(4, 4);
    const Channel mixed({Matrix::Zero(4, 4), id, Matrix::Zero(4, 4), std::complex<double>(0., 1.) * swap});
    Sim sim(4);
    QubitRegister<> ref(4);
    sim.ApplyGate(Gates::PauliXGate<>(), 0);
    ref.ApplyGate(Gates::PauliXGate<>(), 0);
    for (double draw : {0., .5, std::nextafter(1., 0.)})
    {
        const auto selected = sim.ApplyKrausOperator(mixed.compiled, draw, 0, 3);
        Require(selected == (draw < .5 ? 1U : 3U) && selected == ref.ApplyKrausOperator(mixed.raw, draw, 0, 3) &&
                    check(ref, sim, "Compiled SWAP boundary", 1E-9),
                "Wrong branch or action at a compiled cut");
    }
    const Matrix x = Gates::PauliXGate<>().getRawOperatorMatrix();
    const Matrix eye = Matrix::Identity(2, 2);
    for (const int exponent : {-900, 900})
    {
        const double scale = std::ldexp(1., exponent);
        const Channel scaled({scale * eye, scale * x});
        Require(sim.ApplyKrausOperator(scaled.compiled, .75, 2) == 1 &&
                    ref.ApplyKrausOperator(scaled.raw, .75, 2) == 1 && check(ref, sim, "Extreme compiled scale", 1E-9),
                "Compiled channel lost its common scale");
    }
}

template <class Sim> void ValidateCalls()
{
    Sim sim(4);
    const auto &one = Damping().compiled;
    const auto &two = CorrelatedPaulis().compiled;
    const CompiledKraus zero(Family{Matrix::Zero(2, 2)});
    sim.SetSeed(9987);
    Reject([&] { sim.ApplyKrausOperator(one, .2, 3, 0); });
    Reject([&] { sim.ApplyKrausOperator(two, .2, 3); });
    Reject([&] { sim.ApplyKrausOperatorSeeded(two, 0); });
    for (double draw : {-.1, 1., std::numeric_limits<double>::quiet_NaN()})
        Reject([&] { sim.ApplyKrausOperator(two, draw, 3, 0); });
    Reject<std::domain_error>([&] { sim.ApplyKrausOperatorSeeded(zero, 1); });
    if constexpr (std::is_same_v<Sim, QubitRegister<>>)
        Reject<std::domain_error>([&] { sim.SampleKrausOperator(zero, 1); });
    std::mt19937_64 engine(9987);
    std::uniform_real_distribution<double> uniform(0., 1.);
    for (int i = 0; i < 10; ++i)
        Require(sim.ApplyKrausOperatorSeeded(two, 3, 0) == size_t(4 * uniform(engine)),
                "Failed compiled calls advanced the stream");
}

template <class Sim> void RoutedMPS()
{
    Sim sim(4);
    QubitRegister<> reference(4);
    Prepare(sim);
    Prepare(reference);
    const auto map = sim.getQubitsMap();
    const auto &damping = Damping().raw;
    const Matrix id = Matrix::Identity(2, 2);
    const CompiledKraus spectator(Family{Pair(id, damping[0]), Pair(id, damping[1])});
    Require(sim.ApplyKrausOperator(spectator, .98, 3, 0) == reference.ApplyKrausOperator(damping, .98, 3) &&
                sim.getQubitsMap() == map && SameVector(reference, sim, "", 1E-9),
            "A common identity spectator changed routing or the selected branch");
    Reject([&] { sim.ApplyKrausOperator(Mixed(8).compiled, .5, 3, 0); });

    // Wire 3 was reset by the jump. This non-product filter accepts only
    // inputs with wire 3 set, so a tentative route must be rolled back.
    Matrix impossible = Matrix::Zero(4, 4);
    impossible(0, 1) = 1.;
    impossible(3, 3) = std::complex<double>(0., 1.);
    const CompiledKraus refused(Family{impossible});
    const auto bonds = sim.getBondDimensions();
    Reject<std::domain_error>([&] { sim.ApplyKrausOperatorSeeded(refused, 3, 0); });
    Require(sim.getQubitsMap() == map && sim.getBondDimensions() == bonds && SameVector(reference, sim, "", 1E-9),
            "Rejected compiled MPS filter changed placement, bonds or state");
}

template <class Sim> bool Run(CheckState<Sim> check = SameVector<Sim>)
{
    std::cout << "\nCompiled Kraus trajectories against the statevector" << std::endl;
    try
    {
        ValidateCalls<Sim>();
        CheckBoundaries(check);
        const Matrix x = Gates::PauliXGate<>().getRawOperatorMatrix();
        Trajectory(check, Channel({.6 * Matrix::Identity(2, 2), std::complex<double>(0., .8) * x}), 2);
        Trajectory(check, Damping(), 3);
        Trajectory(check, CorrelatedPaulis(), 3, 0);
        Trajectory(check, PairDamping(), 3, 0);
        Trajectory(check, Mixed(4), 3, 0);
        if constexpr (std::is_same_v<Sim, TensorNetworks::MPSSimulator>)
            RoutedMPS<Sim>();
        else
        {
            if constexpr (std::is_same_v<Sim, QubitRegister<>>)
            {
                ValidateConstruction();
                RefusedStatevectorFilter();
                ParallelStatevectors();
            }
            else
                LongSparseFamily<Sim>();
            Trajectory(check, Mixed(8), 3, 2, 0);
        }
        return true;
    }
    catch (const std::exception &error)
    {
        std::cout << "Compiled Kraus regression failed: " << error.what() << std::endl;
        return false;
    }
}
} // namespace QC::CompiledKrausTests
