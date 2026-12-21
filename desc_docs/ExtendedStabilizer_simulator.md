# QCSim's extended stabilizer simulator

This guide covers stabilizer frames, coherent operations, Kraus trajectories and
approximation.

Numbered source links refer to the baseline [QCSim `c4a9c6a6`]. The new Kraus
methods link directly to the files in this checkout.

The [stabilizer simulator](../QCSim/Clifford.h) describes a state as
$U|0^n\rangle$ for a Clifford $U$. The extension keeps the same inverse tableau
and allows **many logical inputs with complex amplitudes**,

$$
|\psi\rangle=U\sum_{b\in L}a_b|b\rangle .
$$

Together the shared basis, the occupied labels $L$ and their coefficients form a
**stabilizer frame**. A Clifford can update the shared basis once for all
components. A more general gate can populate new labels, combine amplitudes
arriving at the same label or cancel a label altogether. The cost depends
strongly on how many labels are occupied.

This guide assumes the
[Pauli and inverse tableau conventions](../QCSim/CliffordTableau.h) described in
the companion guide `Stabilizer_simulator.md`. QCSim uses a **single frame**.
The vector returned by `GetFrames()` leaves room for more, but the current
implementation does not split a state into independently evolving frames or
coalesce them later [Extended 78–109].

## Reading paths

| If you are working on… | Start here |
|---|---|
| A first non-Clifford circuit | [1. Worked circuit](#chapter-1-changing-one-angle) · [2. Frame storage](#chapter-2-one-frame-and-many-labels) · [3. Pauli action](#chapter-3-how-a-pauli-moves-a-component) |
| The evolution kernels | [4. Rotations and sums](#chapter-4-rotations-and-pauli-sums) · [5. Controlled gates](#chapter-5-controls-and-interactions) · [6. Matrices and inverses](#chapter-6-generic-matrices-and-inverse-gates) |
| Noise or readout | [7. Filters and trajectories](#chapter-7-filters-and-kraus-branches) · [8. Expectations](#chapter-8-observables-and-basis-probabilities) · [9. Projection](#chapter-9-projection-and-measurement) · [10. Sampling](#chapter-10-sampling-without-collapse) |
| Accuracy or integration | [11. Approximation](#chapter-11-approximation-and-error-bounds) · [12. Snapshots and tests](#chapter-12-snapshots-performance-and-verification) |

Use a Markdown viewer with LaTeX math support. Local links open the checkout.
Numbered links such as [Extended 98–136] open the reviewed revision.

### Source files and link labels

| Link label | Local source and responsibility |
|---|---|
| Extended | [ExtendedStabilizer.h](../QCSim/ExtendedStabilizer.h) defines `QC::ExtendedStabilizer`, its policy, gate kernels, Kraus interface, projection, readout and snapshots. |
| Kraus | [FrameKraus.h](../QCSim/FrameKraus.h) evaluates local images and [KrausDraw.h](../QCSim/KrausDraw.h) selects one from the weights. |
| Frames | [Frame.h](../QCSim/Frame.h) defines `PackedComponentLabels`, `PackedComponentIndex`, `CliffordBasisMap`, `FrameComponents` and `ExtendedFrame`. |
| Tableau, Distribution | [CliffordTableau.h](../QCSim/CliffordTableau.h) and [CliffordProbability.h](../QCSim/CliffordProbability.h) provide the inverse map and affine distributions shared with the ordinary simulator. |
| Pauli, Local | [LocalPauli.h](../QCSim/LocalPauli.h) implements the small Pauli algebra. [LocalPauliSum.h](../QCSim/LocalPauliSum.h) builds a `LocalGate` with a separate Clifford part. |
| Extensions, Recognize, Angles | [LocalGateExtensions.h](../QCSim/LocalGateExtensions.h) supplies the matrix expansion and cache utilities. [LocalCliffordRecognition.h](../QCSim/LocalCliffordRecognition.h) and [GateAngles.h](../QCSim/GateAngles.h) recognize canonical Cliffords and quarter turns. |
| Gate objects | [QuantumGate.h](../QCSim/QuantumGate.h), [SimpleGates.h](../QCSim/SimpleGates.h), [StructuredGate.h](../QCSim/StructuredGate.h) and [UnitaryGate.h](../QCSim/UnitaryGate.h) provide matrices, compact operations and unitary descriptors. |
| FrameTests, Main | [ExtStabilizerTests.cpp](../QCSim/ExtStabilizerTests.cpp) checks the frame and compares it with a statevector. [Tests.cpp](../QCSim/Tests.cpp) selects the suites. |
| UnitaryTests, Precision, Coverage | [ExtendedUnitaryRegressionTests.h](../QCSim/ExtendedUnitaryRegressionTests.h), [PauliGatePrecisionRegressionTests.h](../QCSim/PauliGatePrecisionRegressionTests.h) and [GateCoverageRegressionTests.h](../QCSim/GateCoverageRegressionTests.h) test generic matrices, controls, filters and inverses. |

## [Chapter 1] Changing one angle

### 1.1 The same histogram with different coherence

Take the three-qubit circuit in the stabilizer guide. Replace S on qubit 2 by
$R_Z(\theta)$ with $\theta=\pi/4$. As before, the middle qubit is a marker. In
printed order $|q_2q_1q_0\rangle$,

$$
|\psi_\theta\rangle=
\frac{e^{-i\theta/2}|010\rangle+e^{i\theta/2}|111\rangle}{\sqrt2}.
$$

The relative phase is now $e^{i\pi/4}$. Both endpoints are individually random
and agree on every Z measurement, just as at $\theta=\pi/2$. The observables
that reveal the change are

$$
\langle X_0X_2\rangle=\cos\theta,\qquad
\langle X_0Y_2\rangle=\sin\theta,\qquad
\langle Z_0Z_2\rangle=1.
$$

At $\pi/4$ the first two are both $1/\sqrt2$. Neither is a possible Pauli
expectation for a single stabilizer state. Undo the CNOT and Hadamard and the
phase becomes a population. With $c=\cos(\theta/2)$ and $s=\sin(\theta/2)$ the
result is $c|010\rangle-is|011\rangle$. Now $p(q_0=1)=s^2=(2-\sqrt2)/4$.

### 1.2 Calls and expected values

```cpp
#include <cmath>
#include <iostream>
#include "ExtendedStabilizer.h"

int main() {
    QC::ExtendedStabilizer sim(3);
    sim.SetSeed(42);
    sim.ApplyH(0);
    sim.ApplyCX(2, 0);
    sim.ApplyRz(2, std::acos(-1.0) / 4);
    sim.ApplyX(1);
    sim.SaveState();

    const auto &frame = sim.GetFrames().front();
    std::cout << sim.GetFrames().size() << ' ' << frame.GetFrameSize() << '\n';
    for (size_t j = 0; j < frame.GetFrameSize(); ++j) {
        for (size_t q = sim.GetNrQubits(); q-- > 0; )
            std::cout << frame.signs.Get(j, q);
        std::cout << ' ' << frame.amplitudes[j] << '\n';
    }
    std::cout << sim.ExpectationValue("XIX") << ' '
              << sim.ExpectationValue("XIY") << ' '
              << sim.ExpectationValue("ZIZ") << '\n';
    for (const auto &[key, count] : sim.SampleCounts({2, 1, 0, 2}, 1000))
        std::cout << key << ' ' << count << '\n';

    sim.ApplyCX(2, 0);
    sim.ApplyH(0);
    std::cout << sim.GetQubitProbability(0) << '\n';
    sim.RestoreState();
    const bool b = sim.Measure(0);
    std::cout << b << ' ' << sim.GetQubitProbability(2) << '\n';
}
```

The first line reads `1 2`. There is one frame with two occupied labels. Look
for `000` with amplitude about `(0.92388,0)` and `001` with amplitude about
`(0,-0.382683)`. The expectations are approximately `0.707107 0.707107 1`. The
count keys are 2 and 15, with about half the shots each. After undoing the two
gates expect `0.146447`. After restore and measurement, the final two values
agree.

### 1.3 Why the labels say 000 and 001

Let $U_0=\mathrm{CX}_{0\to2}H_0$. Just before the rotation the only label is
zero. The pulled-back axis is $U_0^\dagger Z_2 U_0=X_0Z_2$. Therefore

$$
R_{Z_2}(\theta)U_0|000\rangle
=U_0(cI-isX_0Z_2)|000\rangle
=U_0(c|000\rangle-is|001\rangle).
$$

The last X on qubit 1 changes the basis to $U=X_1U_0$ and leaves both
coefficients alone. The following table expands the two columns of that basis.

| Logical label | Physical ket $U\vert b\rangle$ | Coefficient |
|---|---|---|
| 000 | $(\vert 010\rangle+\vert 111\rangle)/\sqrt2$ | $c$ |
| 001 | $(\vert 010\rangle-\vert 111\rangle)/\sqrt2$ | $-is$ |

Adding the two contributions to each physical ket recovers the predicted phases.
Neither logical label is even a possible physical sample in this example.
Drawing an index with probabilities $|a_b|^2$ would also lose the interference
term in $\langle X_0Y_2\rangle$.

**Breakpoints.** Follow `ApplyRz` to `ApplyAxisRotation` [Extended 3426–3446].
Inspect the image of the nonidentity term in `ApplyPauliSum`
[Extended 2952–2986] and the appended label near [Extended 3302–3323]. Then
follow `ApplyX` at [Extended 290–296]. Only the basis changes. Restore and step
through `MeasureOffDiagonalFrame` at [Extended 1216–1320] to see the two
coefficients combine into one.

## [Chapter 2] One frame and many labels

### 2.1 Stabilizer signs as coordinates

Let $g_j=UZ_jU^\dagger$ be the common generator axes and $d_j=UX_jU^\dagger$
their partners. Each column $|\phi_b\rangle=U|b\rangle$ is a stabilizer state,

$$
g_j|\phi_b\rangle=(-1)^{b_j}|\phi_b\rangle,\qquad
d_j|\phi_b\rangle=|\phi_{b\oplus e_j}\rangle.
$$

The signed generators stabilizing that column are $(-1)^{b_j}g_j$. This is where
the field name `signs` comes from. Two different labels disagree on at least one
eigenvalue and hence are orthogonal. Since $U$ is unitary,

$$
\langle\phi_b|\phi_{b'}\rangle=\delta_{bb'},\qquad
\|\psi\|^2=\sum_{b\in L}|a_b|^2.
$$

The signs alone specify a ray for each column. To add such columns coherently we
need their **relative phase convention** too. The common $U$ supplies it through
the partners $d_j$. For example, $U=I$ and $U=Z$ give the same Z generator, but
their second columns differ by a minus sign. Keeping the same coefficients
$(1,1)/\sqrt2$ in these two bases would give $|+\rangle$ and $|-\rangle$. The
inverse X images distinguish the two maps.

The
[stabilizer frames formalism of García and Markov](https://arxiv.org/abs/1712.03554)
describes stabilizer superpositions with common generator structure. In QCSim,
signs are coordinates in one moving orthonormal basis. There is no overlap
matrix to invert and no search for a smaller set of unrelated stabilizer states.
The frame size $K=|L|$ is a property of the chosen representation. It need not
equal the smallest possible stabilizer decomposition of the ket.

### 2.2 What the objects own

| Quantity | Code | Interpretation |
|---|---|---|
| $U$ up to common phase | `frame.cliffordBasis` | A `CliffordBasisMap` containing inverse X and Z images, with two workspace rows [Frames 261–320], [Frames 497–531]. |
| $b$ | `frame.signs` | One packed label per component, with $W=\lceil n/64\rceil$ words per label. `Get(j,q)` reads logical bit $q$ of component $j$ [Frames 21–132]. |
| $a_b$ | `frame.amplitudes[j]` | A `std::complex<double>` for label $j$. |
| $K$ | `frame.GetFrameSize()` | The number of stored coefficients. `GetFrames().size()` counts frames [Frames 540–631]. |
| Partner of a label | `FindXorComponent` | A lazy hash index looks for $b\oplus x$ in the packed labels [Frames 154–205], [Frames 578–600]. |

A `PackedComponentIndex` slot stores an index, so a change of buffer address
alone does not break the index. `FindXor` hashes the XOR without constructing a
label, probes linearly and checks all the words for equality. An empty slot
means the partner has amplitude zero. New labels, a compaction or a relabeling
can invalidate the lookup. Changing amplitudes alone preserves it.
`FrameComponents` also owns reusable output buffers, measurement pairs and
pruning workspace.

`GetFrames()` gives a const reference for inspection. Read it again after
changing the simulator, especially after reset or restore. Never assume a fixed
iteration order identifies a physical ket. Tests should compare labels with
their coefficients or compare observables.

### 2.3 Initialization, bit order and the one-component case

`ExtendedStabilizer(n)` starts in exact mode with the identity map, one zero
label and coefficient one. A second constructor takes a policy. `Reset(n)` can
change the width. `setToBasisState` makes a fresh identity frame and writes the
input into its single label. These two operations clear the saved state and
accumulated approximation statistics, retaining the current policy
[Extended 98–179].

* A `size_t` uses qubit 0 as its low bit. High register bits beyond the integer
  are zero. A set bit outside the register raises `std::invalid_argument` on
  preparation and gives zero on a probability query.
* `setToBasisState(vector<bool>)` accepts a shorter vector and pads the high
  bits with zeros. `getBasisStateProbability(vector<bool>)` requires exactly $n$
  entries.
* `GetNrQubits()` reports the physical width. Use `Measure(q)` for a live Z
  measurement. The ordinary simulator spells these `getNrQubits()` and
  `MeasureQubit(q)`.

Two different ways to prepare $|1\rangle$ illustrate the distinction.
`setToBasisState(1)` has $U=I,b=1$. Applying X to the initial zero state has
$U=X,b=0$. Both yield the same physical probabilities. The helper
`IsStabilizerState` simply checks for a single frame with one component
[Extended 805–825]. A state that happens to be stabilizer but is stored as
several components still takes the general path.

## [Chapter 3] How a Pauli moves a component

### 3.1 Two masks and a phase

For a physical Pauli $P$ let

$$
Q=U^\dagger P U=(-1)^r i^{w(x,z)}X^x Z^z,\qquad
h(b)=(-1)^{r+z\cdot b}i^{w(x,z)}.
$$

Here $w(x,z)$ counts the Y positions. From the ordered Pauli product,

$$
Q|b\rangle=h(b)|b\oplus x\rangle .
$$

Thus every Pauli is a permutation of labels with a phase on each transition. The
X mask selects a destination. The Z mask reads the **source** label. For a
Hermitian Pauli, $Q^2=I$, so $h(b\oplus x)=h(b)^*$. This last relation is a
useful check on rotation and measurement code. For $Y$, $h(0)=i$ and $h(1)=-i$.
Reading the phase from the wrong end of a pair reverses an interference term.

`CliffordBasisMap::MultiplyImage` accumulates a physical string in packed
workspace using the same $Y=iXZ$ convention as before [Frames 407–437],
[Tableau 632–641]. `CompilePauliAction` points `flipMask` and `phaseMask` at the
image's X and Z planes and sets `basePhase` from its sign and Y count.
`PauliPhase` supplies the remaining parity [Extended 1070–1136]. The compiled
action borrows these masks. The image must remain valid while the action is
used.

### 3.2 Which gates can leave every coefficient alone

For a Clifford $G$,

$$
G|\psi\rangle=(GU)\sum_b a_b|b\rangle.
$$

The native H, S, S-dagger, X, Y, Z, square roots of X, K, CX, CY, CZ, SWAP and
iSWAP variants call through `CliffordBasisMap` to the shared `InverseMap`
[Extended 269–372], [Frames 321–405]. DCX and ECR call short native sequences
[Extended 617–631]. Chapters 4 and 5 of the stabilizer guide give the row rules.
For these operations the same update suffices whether the frame has one
component or a million. [FrameTests 1439–1507] checks label and amplitude
invariance.

There are two distinct uses of a Pauli here. `ApplyX(q)` can absorb the entire X
into $U$. The X term of $cI-isX_q$ must instead be combined with the identity
term in **one common basis**. Moving just one term into $U$ would also rotate
the other. The next chapter follows that sum.

## [Chapter 4] Rotations and Pauli sums

### 4.1 Changing a phase or creating a partner

`ApplyRx`, `ApplyRy` and `ApplyRz` validate the wire and pass the angle in
radians to `ApplyAxisRotation` [Extended 374–390], [Extended 3426–3446]. For a
general angle the operator in frame coordinates is $cI-isQ$, where
$c=\cos(\theta/2)$ and $s=\sin(\theta/2)$.

If $x=0$, $Q$ is diagonal. The update is $a'_b=(c-is h(b))a_b$ with $h(b)=\pm1$.
The modulus is one and no new label appears. Thus an arbitrary Z rotation of a
computational-basis state is cheap.

If $x\ne0$, set $t=b\oplus x$. The amplitudes must be updated together,

$$
\begin{pmatrix}a'_b\\a'_t\end{pmatrix}
=
\begin{pmatrix}
c & -is h(t)\\
-is h(b)&c
\end{pmatrix}
\begin{pmatrix}a_b\\a_t\end{pmatrix}.
$$

An absent partner has coefficient zero. With $a_b=1$ the result is $c$ at $b$
and $-is h(b)$ at $t$. If both are already present, the two paths into either
output interfere. Since $h(t)=h(b)^*$, the block is unitary. A rotation about
the same axis through $-\theta$ reverses it in exact arithmetic.

This explains two very different costs for `ApplyRz`. Before H on an initially
zero wire it multiplies one amplitude by a phase. After H the same physical Z
has logical image X and can double the number of labels. It is the image in the
**current basis** that decides.

### 4.2 Exactly encoded quarter turns

For a finite angle equal to the double encoding of $k\pi/2$, $|k|\le 2^{20}$,
`TryGetQuarterTurns` returns the integer $k$ [Angles 10–36].
`ApplyCliffordRotation` updates the map according to $k\bmod4$ and multiplies
each coefficient by a common $e^{-ik\pi/4}$ using $k\bmod8$ [Extended 951–999].
In this convention the basis representative of a positive quarter turn is
$e^{i\pi/4}R_P(\pi/2)$. A full $2\pi$ spin rotation leaves the map fixed and
negates every amplitude.

This path preserves the label count and bypasses pruning, but still visits the
coefficients. A neighboring representable angle follows the ordinary sine and
cosine path. The exact zero angle returns early and a nonfinite angle raises
`std::invalid_argument`. [FrameTests 651–748] checks all three axes, both
neighbors of $\pi/2$ and the coefficient phase.

The common phase rule above is specific to the direct axis routines. Other
compiled gates may omit an overall phase. For example $T$ and $R_Z(\pi/4)$ agree
on all physical observables but can give coefficient arrays differing by a
common phase. Relative phases **within** the frame or between the two sectors of
a controlled operation must always survive.

### 4.3 More than one flip mask

A local gate can have many Pauli terms,

$$
S=\sum_{j=1}^B c_j P_j,\qquad
U^\dagger P_j U|b\rangle
=\eta_j(-1)^{z_j\cdot b}|b\oplus x_j\rangle .
$$

Here $\eta_j$ contains the image's Hermitian sign and Y phase. Let
$d_j=c_j\eta_j$. A direct implementation could generate $B$ contributions per
input, group them by destination and add. `ApplyPauliSum` instead finds small
sets of labels that can talk to one another and processes each such set once.

Take the binary span $H$ of all the $x_j$ and let $m$ be its rank. From any
label $\ell$, every reachable label belongs to the **coset** $\ell\oplus H$.
This is a translated copy of the $2^m$ offsets in $H$. Two cosets are identical
or disjoint. Since an operator on $k$ physical qubits is generated by their $k$
X and $k$ Z images, $m\le\min(n,2k)$. Here $k\le3$, giving at most six
generators and 64 offsets regardless of register width [Extended 2880–2914].

**Example.** Suppose three terms flip masks 001, 110 and 111. The last is the
XOR of the first two. The four offsets are 000, 001, 110 and 111. Starting from
010 gives the set $\{010,011,100,101\}$. If 011 already has an amplitude it must
be gathered along with 010. Treating 011 as a new independent starting point
after updating 010 would use partially updated data.

### 4.4 Reading the kernel

1. **Transform.** For every local Pauli, multiply the corresponding physical
   images into a packed row and fold $\eta_j$ into the coefficient
   [Extended 2952–2986]. The local axis may be supported on one wire yet the
   logical row can span the register.
2. **Reduce.** Eliminate the X masks over $\mathbb F_2$. Keep a list of
   independent original masks and record how the reduced rows combine them. An
   offset index $u$ selects an XOR $h_u$ of these generators. Each term gets an
   index $f_j$ with $x_j=h_{f_j}$. Precompute $z_j\cdot h_u$ in `offsetParity`
   [Extended 2987–3051].
3. **Gather.** Start at an unvisited occupied label $\ell$. Look up each
   $\ell\oplus h_u$ with `FindXorComponent`, read its old amplitude or zero and
   mark present members visited. Copy $\ell$ before appending anything, since a
   reallocation could invalidate a pointer into `signs`.
4. **Combine.** To write offset $v$, term $j$ reads offset $u_j=v\oplus f_j$.
   Its sign comes from the source,

   $$
   \mathrm{out}[v]=\sum_j d_j
   (-1)^{z_j\cdot\ell\, +\, z_j\cdot h_{u_j}}\,
   \mathrm{in}[u_j].
   $$

5. **Scatter.** Update existing entries and append previously absent labels only
   for nonzero results. The loop is bounded by the original component count. New
   labels belong to already processed cosets. If anything was appended,
   invalidate the index. The native path calls `PruneComponents` here, while the
   matrix caller first normalizes [Extended 3248–3323].

Rank zero reduces to a diagonal factor per component [Extended 3052–3127]. Rank
one gives pairs like those in Section 4.1. The matrix implementation has a
special two-offset loop [Extended 3185–3247]. The general algorithm uses offset
arrays and signed coefficients, so it need not store a dense operator on the
full frame.

For a flat sum with $B$ nonzero terms and $K$ incoming labels, the support
before optional approximation satisfies

$$
K'\le \min(2^n, BK, 2^m K).
$$

This is an upper bound. Many sources can share a coset and many contributions
can cancel. A temporary list can still include old entries whose amplitudes have
just become zero. A cap on retained components does not bound peak workspace.

### 4.5 Exact mode and finite precision

`Exact()` turns off deliberate truncation. `PruneComponents` then tests the real
and imaginary parts for exact zero. Testing `std::norm(a)==0` instead would
erase a representable amplitude such as $10^{-200}$ when its square underflows
[Extended 1322–1351].

There is an earlier numerical decision when contributions cancel. The native sum
compares the result's complex L1 magnitude $|\Re a|+|\Im a|$ with
$8(B+1)\epsilon$ times a sum of contribution bounds. A single tiny term can pass
because its bound is tiny too. Two large opposing terms can leave a residual
small enough to clear [Extended 3049–3056], [Extended 3281–3300].

The generic matrix variant estimates the rounding of the real and imaginary
parts separately. For a sum of $B$ products it uses a scale based on
$(B+1)\epsilon/2$ and the magnitudes of the real products entering each part. A
small imaginary part can survive even if the real part cancels. Diagonal factors
have their own addition-only test. See [Extended 2142–2253],
[Extended 2929–2952] and [UnitaryTests 795–850]. These decisions address local
floating-point cancellation. They give no guarantee of exact arithmetic over a
long sequence. The
[approximation statistics](#chapter-11-approximation-and-error-bounds) count
policy-driven discards separately.

## [Chapter 5] Controls and interactions

### 5.1 Compiling one local operation

The named composite gates use `detail::LocalGate`. It represents the operation
accumulated so far as $CS$, where $S$ is a small Pauli sum acting first and $C$
is a local Clifford circuit. If an operator $A$ is appended in time order,

$$
A C S=C(C^\dagger A C)S .
$$

If $A$ is Clifford, simply extend $C$. Otherwise conjugate the new terms through
the accumulated $C$ and multiply them into $S$. A local inverse tableau supplies
the conjugated signs. `LocalGate::Rotate` recognizes quarter turns while
building the operation. `Multiply` handles an arbitrary small sum [Local 14–23],
[Local 88–167].

`LocalPauli` packs three X bits and three Z bits into a six-bit key.
`LocalPauliSum` has room for 64 coefficients and a 64-bit nonzero mask. Adding
equal Pauli keys combines their coefficients, and multiplication XORs masks with
the Pauli product phase [Pauli 17–116]. This is local work even if the physical
register has thousands of qubits.

`ApplyLocalGate` sends a nonscalar $S$ through the frame kernel once, then
`ReplayCliffords` updates the common basis. A scalar remainder in this unitary
construction contributes at most an irrelevant overall phase and is skipped
[Extended 1546–1567]. The decomposition therefore affects both cost and the
points where an approximate run can discard components. Manually expanding the
gate into several public rotations can introduce additional pruning steps.

### 5.2 One-qubit U and its controlled version

`ApplyU(q,theta,phi,lambda)` appends Z by $\lambda$, Y by $\theta$ and Z by
$\phi$ [Extended 399–408], [Extended 1465–1468]. The conventional matrix is

$$
U_3(\theta,\phi,\lambda)=
\begin{pmatrix}
\cos(\theta/2)&-e^{i\lambda}\sin(\theta/2)\\
e^{i\phi}\sin(\theta/2)&e^{i(\phi+\lambda)}\cos(\theta/2)
\end{pmatrix}
=e^{i(\phi+\lambda)/2}R_Z(\phi)R_Y(\theta)R_Z(\lambda).
$$

The prefactor disappears from a standalone physical prediction. With a control
it multiplies only the active block. `ApplyCU(t,c,theta,phi,lambda,gamma)`
implements $e^{i\gamma}U_3$ on target $t$ when control $c$ is one. The two
CNOTs, control phases and target rotations in [Extended 410–421] preserve that
distinction.

A simple test sets $\theta=\phi=\lambda=0$ and $\gamma=\pi$. Both target blocks
look like identity if considered up to phase separately. The actual operation is
Z on the control. Prepare that control in $|+\rangle$ and read X to see the sign
change.

### 5.3 Controlled operations as coherent projectors

Let $D_v(c)=(I+(-1)^v Z_c)/2$ project a control onto bit $v$. Then

$$
\mathrm{C}_c(V_t)=D_0(c)I+D_1(c)V_t .
$$

The two terms are added **as amplitudes**. There is no random choice or
collapse. A superposed control can become entangled with the target and can
later interfere.

| Public call | How the local gate is assembled |
|---|---|
| `ApplyCRx(t,c,angle)`, `ApplyCRy`, `ApplyCRz` | Two CX gates with opposite half-angle rotations. X uses H to change axes [Extended 423–449]. |
| `ApplyCH(t,c)` | Target $R_Y(-\pi/4)$, CZ, then $R_Y(\pi/4)$ [Extended 451–459]. |
| `ApplyCP(t,c,lambda)` | Phase only on $11$. A recognized odd multiple of $\pi$ becomes CZ and a multiple of $2\pi$ returns. `ApplyCS` and `ApplyCSdg` supply $\pm\pi/2$ [Extended 461–499]. |
| `ApplyCSx(t,c)`, `ApplyCSxDag` | Control the full $(1+i)I/2+(1-i)X/2$ or its adjoint [Extended 1471–1484]. |
| `ApplyCCX(t,c1,c2)` | Nest two controlled projectors around X. |
| `ApplyCSwap(t1,t2,c)` | Control $\mathrm{SWAP}=(II+XX+YY+ZZ)/2$ [Extended 511–534]. |

For Toffoli the equivalent expression $I+D_1(c_1)D_1(c_2)(X_t-I)$ makes it clear
why a Clifford target by itself tells us little about the controlled gate. With
both controls in $|+\rangle$ and the target in zero, only the $11$ sector flips.
In order $|c_2c_1t\rangle$ the result is
$(|000\rangle+|010\rangle+|100\rangle+|111\rangle)/2$. The Z probability on the
target is $1/4$. Undoing the same gate must restore the two positive X
expectations on the controls.

**Argument order.** The public calls above use target first. Internally
`ApplyLocalGate(gate,target,control)` builds the array `{control,target}`
because this particular compiler numbered its control 0. CCX uses
`{control1,control2,target}` and controlled SWAP uses
`{control,target1,target2}`. This private mapping does not change the
low-bit-first matrix API. The extended simulator validates distinct wires even
for `ApplySwap(a,a)` [Extended 1011–1042], [Extended 1493–1518].

### 5.4 Pauli interactions on two wires

The pair methods `ApplyRXX`, `ApplyRYY`, `ApplyRZZ`, `ApplyRZX` and `ApplyRXY`
take $(a,b,\theta)$ with axes in argument order. `AppendPairRotation` changes X
or Y axes to Z, computes parity onto local bit 1, rotates that Z, uncomputes and
restores the axes [Extensions 200–218]. Conjugating the central Z through those
Clifford factors turns it into the desired product. For example the non-Clifford
part of RZX is a sum of identity and $Z_aX_b$ with coefficients $\cos(\theta/2)$
and $-i\sin(\theta/2)$.

`ApplyXXPlusYY` and `ApplyXXMinusYY` compile two commuting pair rotations with
angles $\theta/2$ and $\pm\theta/2$. Phase rotations by $\beta$ on $a$ for plus
or $-\beta$ on $b$ for minus surround the pair with their inverses
[Extended 1520–1544]. The active two-state blocks are the same as in the
ordinary simulator. Here general finite angles are accepted. At recognized
Clifford factors the local compiler can leave the coefficients untouched.

## [Chapter 6] Generic matrices and inverse gates

### 6.1 From a gate object to a compiled action

The named operations of Chapter 5 expose analytic structure. The generic API
also accepts matrix-backed gates [Extended 535–581].

| Call | Local ordering |
|---|---|
| `ApplyGate(gate,q0,q1,q2)` | Use the first $k$ wires, low matrix bit first. |
| `ApplyGate(applied)` | Use the embedded indices. |
| `ApplyControlledGate(gate,t,c)` | Target first, then control. |
| `ApplyDoublyControlledGate(gate,t,c1,c2)` | Target first, then $c_1,c_2$. |

The two controlled calls build the controlled gate from a one-qubit source.
For a compact operation `ApplyGate(applied)` expands the matrix locally, with
the target followed by controls or a diagonal's table bits.

The supported local matrices are finite and square on one, two or three distinct
wires. Wider compact operations are refused before a large dense matrix is
constructed. For a raw Eigen matrix `M` on one wire, use
`sim.ApplyGate(QC::Gates::AppliedGate<>(M,q))`. The matrix and qubit indices
have separate jobs. The same compiled action can serve many placements.

For an ordinary cache lookup `MatrixKey` records the dimension and the real and
imaginary parts of the entries. It treats signed zeros identically
[Extensions 14–74]. `CompileMatrixAction` also compares the gate descriptor. The
cache is thread-local and holds shared owners of compiled actions
[Extended 1610–1622], [Extended 1653–1678]. A descriptor from a typed
constructor can certify a unitary only after verification against the actual
matrix. Mutating a gate object can invalidate its original description.

First try [canonical Clifford recognition](../QCSim/LocalCliffordRecognition.h).
An accepted matrix can replay a Clifford circuit on the basis. Here an
unrecognized matrix can still act through its genuine Pauli expansion. This
matters for a tiny perturbation of a Clifford, a controlled non-Clifford gate
and a nonunitary filter.

### 6.2 Pauli expansion and visible controls

For a $k$-wire matrix $M$ put
$\sigma=\max_{ij} \max(|\Re M_{ij}|,|\Im M_{ij}|)$. A zero scale is rejected. A
positive common scale will cancel on normalization. Write $A=M/\sigma$.
Orthogonality under the trace gives

$$
A=\sum_{P\in\{I,X,Y,Z\}^{\otimes k}}\alpha_P P,\qquad
\alpha_P=2^{-k}\operatorname{Tr}(P A).
$$

`MatrixPauliSum` evaluates this trace with one matrix entry per column per
Pauli, using XOR to select the other index [Extensions 178–198]. No magnitude
cutoff is used to select the local Pauli coefficients. Without visible controls
the matrix version of `ApplyPauliSum` then handles these terms.

There is a useful exact simplification before expansion. Suppose control value
$v$ selects the block $V$, value $1-v$ selects the identity block and the
off-block couplings vanish. `FindVisibleControl` checks zeros and ones on the
**original** matrix, allowing controls on zero as well as one. The compiler
extracts up to two such selectors and expands just the remaining block $V$,
keeping the original scale [Extended 1624–1651], [Extended 1678–1752].

Let $a$ be the vector of logical coefficients, $B_c=U^\dagger Z_c U$, and define
its selected part

$$
b=\prod_{(c,v)}\frac{I+(-1)^v B_c}{2}\,a.
$$

Before normalization the logical output is

$$
a'=\frac{a-b}{\sigma}+U^\dagger\left(\frac{V}{\sigma}\right)U b,
$$

where $V$ acts on the remaining target wires. The first term passes the inactive
part through. The second acts on the selected part. If the control images are
diagonal, selection can keep or drop a whole label. Otherwise the projectors
themselves mix partners. `ApplyMatrixTerms` includes their flip masks in the
offset span and computes both parts within each coset [Extended 2255–2355],
[Extended 2442–2561].

Consider a controlled rotation on a control certainly equal to zero. A full
expansion of $D_0 I+D_1 V$ might need to cancel several rounded terms to recover
the input. Extracting the control gives $b=0$ directly. Now put the control in
$|+\rangle$. Both terms matter, and retaining them coherently is necessary if a
later H is to reveal interference [UnitaryTests 697–794].

### 6.3 Compute and uncompute

In a circuit that computes and later undoes a transformation, tiny coefficients
are particularly difficult to interpret. Suppose a legitimate amplitude is
$10^{-20}$. Applying a unitary and its adjoint in floating point can leave an
error of order $10^{-16}$ from the large amplitudes around it. A single absolute
cutoff cannot both remove that error and retain the original value.

In exact mode `ApplyMatrixGate` can instead **remember the input components**
for a bounded sequence of verified local unitaries [Extended 1789–1857]. The
current state is materialized after each operation, so ordinary queries see its
actual effect. The saved starting point is called the anchor in the code.

1. The first eligible action saves amplitudes, signs and statistics. Entries
   retain their descriptor, compiled action and qubits. The common basis can
   stay where it is while these actions update components.
2. An adjacent exact matrix adjoint can restore the anchor immediately
   [Extended 2639–2677]. For a longer history, search backwards past disjoint
   operations. The first overlapping operation must match. A different
   intervening gate on the same wires blocks that cancellation.
3. Accept an inverse verified by the descriptors or an exact matrix adjoint on
   matching wires. Fingerprints reject mismatches cheaply. A fingerprint match
   alone is insufficient. Symmetric controls of doubly controlled gates and the
   two Fredkin targets can be interchanged [Extended 2726–2770].
4. Remove the matched action and replay the other entries in order from an
   earlier saved point. Checkpoints reduce repeated replay when unwinding a nest
   of gates [Extended 2771–2878].

For example, after a verified gate on qubit 0, a native H on qubit 1 can remain
in the basis when the first gate is undone. Applying that H on qubit 0 would
break the history. An ordinary raw matrix can match a remembered adjoint
exactly, but approximate unitarity alone cannot start a certified history.

`UnitaryHistory` holds at most 32 entries. A new sequence starts when that
capacity is exceeded. Replay may keep up to five extra checkpoints within a 64
MiB checkpoint budget [Extended 3467–3504]. Native operations that change
coefficients, overlapping basis operations, measurements, filters, successful
Kraus calls, reset, restoring a snapshot and setting the approximation policy
can end the history. Outside the retained sequence normal floating-point
cancellation applies. The user's `SaveState` slot is independent of this
mechanism. See [UnitaryTests 438–537] for disjoint, overlapping and capacity
cases.

## [Chapter 7] Filters and Kraus branches

### 7.1 What a nonunitary matrix does

For input $|\psi\rangle$ and a specified filter $F$,

$$
|\widetilde\psi\rangle=F|\psi\rangle,\qquad
w=\langle\psi|F^\dagger F|\psi\rangle,\qquad
|\psi_F\rangle=|\widetilde\psi\rangle/\sqrt w .
$$

When $F^\dagger F\le I$, $w$ is a success probability. An arbitrary matrix
accepted by `ApplyGate` can have a weight above one. For a nonzero result, QCSim
updates the simulator in place to the **normalized state**. The call returns no
weight. Compute $w$ on the input if it is needed. In particular a common
positive rescaling of $F$ changes $w$ and leaves the normalized output fixed.

**Example.** Prepare $|+\rangle$ and take $F=\operatorname{diag}(1,1/2)$. Here
$F=(3I+Z)/4$ and $F^\dagger F=(5I+3Z)/8$. The input has $\langle Z\rangle=0$, so
$w=5/8$. The output is $(2|0\rangle+|1\rangle)/\sqrt5$. Its Z expectation is
$3/5$ and its probability of one is $1/5$.

```cpp
#include <iostream>
#include "ExtendedStabilizer.h"

int main() {
    QC::ExtendedStabilizer sim(1);
    sim.ApplyH(0);
    const double weight = (5.0 + 3.0 * sim.ExpectationValue("Z")) / 8.0;
    Eigen::MatrixXcd filter = Eigen::MatrixXcd::Identity(2, 2);
    filter(1, 1) = 0.5;
    sim.ApplyGate(QC::Gates::AppliedGate<>(filter, 0));
    std::cout << weight << ' ' << sim.ExpectationValue("Z") << ' '
              << sim.GetQubitProbability(0) << '\n';
}
```

Expect `0.625 0.6 0.2`. In the moving H basis the unnormalized coefficients are
$3/4$ and $1/4$. Squaring and adding gives the same $5/8$. The physical Z filter
is **off-diagonal** in this frame, so it has created a second label. For a
general small filter, expand $F^\dagger F$ in Paulis as in Section 6.2, using
its original scale, and sum the corresponding physical expectations.

### 7.2 Normalization and failure

`ApplyMatrixSum` handles a nonzero scalar times identity by keeping its unit
phase. For other matrices it computes the new amplitudes, obtains their norm,
divides if needed, and runs the component policy [Extended 1860–1944]. Three
details matter for small or singular results.

* The positive scale removed in compilation reduces the risk of overflow or
  underflow. If the straightforward squared norm is too small or nonfinite, the
  implementation recomputes the length with scaled accumulation. Division can
  proceed without forming a very large reciprocal. A length within four double
  epsilons of one is left alone [Extended 1894–1922], [Extended 1991–2075].
* A verified unitary cannot annihilate a nonzero state. For other matrices a
  sufficiently positive Gershgorin lower bound on the scaled Gram matrix lets
  the code avoid a backup. This bound chooses storage for recovery and never
  changes the operator [Extended 1753–1787].
* For a potentially annihilating operator the code backs up the labels and
  coefficients. A zero operator or a zero resulting norm raises
  `std::domain_error`. For example applying $|1\rangle\langle1|$ to $|0\rangle$
  cannot define a conditional state. The rollback path restores the components
  and statistics [Precision 713–785]. A filter can still end the private inverse
  history.

If the input has already been approximated, postselection can greatly amplify
its error. [Chapter 11](#chapter-11-approximation-and-error-bounds) explains the
separate bookkeeping for this case.

### 7.3 One branch versus a channel

Amplitude damping with strength $\gamma$ has

$$
K_0=|0\rangle\langle0|+\sqrt{1-\gamma}|1\rangle\langle1|,
\qquad K_1=\sqrt\gamma\,|0\rangle\langle1|.
$$

On a normalized input the jump probability is $p_1=\gamma\,\mathrm{Pr}(q=1)$.
For the preceding example $\gamma=3/4$, so $p_1=3/8$ and $p_0=5/8$. The jump
branch yields $|0\rangle$. The no-jump branch is exactly the example above.
Averaging the final population of one gives $(5/8)(1/5)+(3/8)0=1/8$.

### 7.4 Sampling a quantum trajectory

Use `ApplyKrausOperator` to supply a draw and `ApplyKrausOperatorSeeded` to use
the simulator's measurement stream. Both follow the
[MPS interface](../QCSim/MPSSimulator.h) and return the **zero-based index** of
the selected operator. One call advances a single pure-state trajectory. Repeat
the draw independently on each trajectory to estimate an ensemble average. The
[MPO simulator](../QCSim/MPOSimulator.h) can evolve the unobserved mixed state
$\sum_j K_j\rho K_j^\dagger$ directly.

For a nonempty family define

$$
w_j=\|K_j|\psi\rangle\|^2,\qquad
W=\sum_j w_j,\qquad
s=\min\left\{j:\sum_{i=0}^j w_i>uW\right\},
\qquad
|\psi_s\rangle=\frac{K_s|\psi\rangle}{\sqrt{w_s}} .
$$

Here $0\le u<1$. A complete family satisfies $\sum_j K_j^\dagger K_j=I$, so
$W=1$ for normalized input. QCSim also accepts incomplete families. For example,
passing only $K_0$ conditions on no jump whenever that outcome has positive
weight. A zero-weight branch has an empty interval, even at $u=0$. In the
preceding damping example, $u=5/8$ belongs to the jump interval.

```cpp
#include <cmath>
#include <iostream>
#include <vector>
#include "ExtendedStabilizer.h"

int main() {
    using Matrix = Eigen::MatrixXcd;
    std::vector<Matrix> damping(2, Matrix::Zero(2, 2));
    damping[0](0, 0) = 1.;
    damping[0](1, 1) = .5;
    damping[1](0, 1) = std::sqrt(.75);

    QC::ExtendedStabilizer sim(1);
    sim.ApplyH(0);
    sim.SaveState();
    for (double u : {.4, .8}) {
        sim.RestoreState();
        const auto branch = sim.ApplyKrausOperator(damping, u, 0);
        std::cout << branch << ' ' << sim.GetQubitProbability(0) << '\n';
    }
    sim.RestoreState();
    sim.SetSeed(3511);
    const auto sampled = sim.ApplyKrausOperatorSeeded(damping, 0);
    return sampled > 1;
}
```

The two printed lines are `0 0.2` and `1 0`. Restoring the prepared state before
each call makes the second draw refer to the same input as the first. Without
the restore, another damping step on the no-jump state would have jump
probability $(3/4)(1/5)=3/20$.

The two methods accept the same target lists. Supply the draw immediately
after the operator family in the explicit version.

| Matrix size | Explicit call | Seeded call |
|---|---|---|
| $2\times2$ | `(ops, u, q0)` | `(ops, q0)` |
| $4\times4$ | `(ops, u, q0, q1)` | `(ops, q0, q1)` |
| $8\times8$ | `(ops, u, q0, q1, q2)` | `(ops, q0, q1, q2)` |

The family is a `std::vector<Eigen::MatrixXcd>`. The first target supplies the
**low bit** of the row and column. For `(q0, q1, q2) = (65, 2, 129)`, the matrix
entry $(2,5)$ maps the local input $|101\rangle$ to $|010\rangle$. It reads
qubits 65 and 129 as ones and qubit 2 as zero. Targets may be nonadjacent and in
any order.

[`ExtendedStabilizer::ApplyKraus`](../QCSim/ExtendedStabilizer.h) validates the
entire family before sampling. An empty family, repeated targets, wrong
dimensions, nonfinite entries or a draw outside $[0,1)$ raise
`std::invalid_argument`. An out-of-range target raises `std::out_of_range`. If
every image vanishes, `std::domain_error` leaves the state and statistics
unchanged. The seeded path advances the engine by one uniform draw on success. A
rejected call and an explicit draw both leave the engine untouched. A successful
step ends the private inverse history and preserves the user's saved state.

### 7.5 Extracting the target bits from a frame

A matrix entry can be very small compared with its neighbors. Expanding
$\operatorname{diag}(1,10^{-200})$ into $I$ and $Z$ would round both
coefficients to $1/2$ and lose its entire action on $|1\rangle$.
[`FrameKraus`](../QCSim/FrameKraus.h) instead constructs short vectors on which
the **original matrix** acts directly. Each vector has $d=2^k$ entries for $k$
targets. Different vectors describe orthogonal states of the remaining wires.

Write $A^x=U^\dagger X^x U$ and $B^z=U^\dagger Z^z U$, with $x,z$ masks on the
targets. Each $A^x B^z$ sends a logical label $b$ to a label obtained by XOR
with its flip mask, times a fourth root of unity. `Prepare` computes all $d^2$
actions with the inverse tableau. Their distinct masks form a binary subspace.
`Gather` visits each occupied coset once and looks up missing labels as zeros.
Even with three targets each group has at most 64 labels.

To see why these groups suffice, let $\Pi_0=d^{-1}\sum_z B^z$ project all
physical targets onto zero. For a base label $b$ choose one $t$ per distinct
$A^t$ flip modulo the flips of the $B^z$. Keep the representatives for which
$\Pi_0 A^t|b\rangle$ is nonzero. For each such $t$ the vectors

$$
|v_{t,j}\rangle\ \propto\ A^j\Pi_0 A^t|b\rangle
=\frac{1}{d}\sum_z(-1)^{t\cdot z} A^{j\oplus t}B^z|b\rangle,
\qquad 0\le j<d
$$

have the same spectator state and target value $j$. Different $j$ are orthogonal
by their target bits. Different surviving $t$ at fixed $j$ have disjoint logical
support by construction. A product $B^z$ with no flip acts on $b$ by a sign. If
that sign disagrees with $(-1)^{t\cdot z}$, its terms cancel in pairs and the
block is empty. Otherwise all products with the same flip contribute equally.
`ForEachBlock` keeps one representative per distinct Z flip. With $R$ such
flips, each normalized vector has $R$ terms of modulus $1/\sqrt R$. The common
factor cancels from the draw and final normalization.

For each block, gather $a_j=\langle v_{t,j}|U^\dagger|\psi\rangle$ with
conjugated phases. The weight of operator $K_i$ is the sum of $\|K_i a\|^2$ over
all blocks. Amplitudes within a block interfere **before** squaring. For the
selected operator, `Apply` scatters $K_s a$ back with the forward phases,
normalizes once and then applies the component policy. Testing the other
operators costs no pruning events.

### 7.6 Scaling and special cases

* **Scaled Cliffords.** If $K_i=c_i C_i$ for a Clifford $C_i$, then
  $w_i=|c_i|^2$. `ScaledClifford` checks the relative phases by exact sign
  changes and real/imaginary swaps and sends the canonical matrix through
  [Clifford recognition](../QCSim/LocalCliffordRecognition.h). A family entirely
  of scaled Cliffords and zeros needs no label scan. This includes Pauli noise.
  Even in a mixed family a selected scaled Clifford updates only the basis, up
  to global phase.
* **A single matrix entry.** For a one-component frame, $c|r\rangle\langle j|$
  can be applied by conditioning the target measurements on $j$ and flipping the
  bits in $r\oplus j$. The draw has already established that this outcome is
  possible. The measurement rebase in Chapter 9 keeps the output in one
  component.
* **Small and large weights.** `Gather` scales each populated column by a power
  of two. `ComputeWeights` offsets those scales in the operator and takes out a
  common power of two for each image. An unoccupied column cannot set the scale.
  [`DrawKraus`](../QCSim/KrausDraw.h), shared with the
  [statevector's scaled path](../QCSim/QubitRegister.h), compares the cumulative
  weight and $uW$ exactly for the computed binary significands and exponents.
  For $\{I,10^{-200}X,I\}$ the draw $u=1/2$ selects the middle branch even
  though its squared weight underflows a double.
* **Cancellation.** When changing basis, `BasisSum` compares the real and
  imaginary residuals separately with $64\epsilon$ times the sum of the
  corresponding absolute contributions. This prevents a vanished column from
  being amplified during scaling. The matrix step treats a squared norm below
  $(64\epsilon)^2 d\sum_{a,r,c}|K_{rc}a_c|^2$ as unresolved, where the sum runs
  over the input blocks $a$ and their matrix entries. Both checks are relative
  to the terms being combined. An isolated small amplitude survives. The
  user-controlled truncation in Chapter 11 is separate.

## [Chapter 8] Observables and basis probabilities

### 8.1 Interference in a Pauli expectation

Insert the Pauli action of Chapter 3 into $\langle\psi|P|\psi\rangle$,

$$
\langle P\rangle=\sum_{b\in L}a^*_{b\oplus x}\,h(b)\,a_b,
\qquad a_t=0\text{ for }t\notin L.
$$

If $x=0$, this is a sum of signed probabilities $h(b)|a_b|^2$. If $x\ne0$, only
pairs with both endpoints occupied contribute. Each complete pair contributes
twice the real part of one directed term. The code visits both directions, sums
complex contributions and returns the real part [Extended 3325–3363]. A Pauli
expectation can now take any value between $-1$ and $1$.

For Chapter 1 take $U=X_1\mathrm{CX}_{0\to2} H_0$. The image of $X_0X_2$ is
$Z_0$. Its expectation is $c^2-s^2=\cos\theta$. The image of $X_0Y_2$ is
$-Y_0 Z_2$, which exchanges the occupied labels. Its expectation is
$2cs=\sin\theta$. Replacing the frame with a classical mixture of its labels
leaves the first result unchanged and sets the second to zero. This is a more
sensitive phase check than a count comparison.

### 8.2 Implementation and reduced states

`ExpectationValue` reads the first character on qubit 0, accepts either case for
`I X Y Z` and supplies trailing identities. Empty or all-identity input returns
one. A string wider than the register raises `std::invalid_argument`. An
unrecognized letter raises `std::runtime_error` [Extended 657–707],
[Extended 1044–1068].

With one component `XorImage` can first combine masks without full phase
arithmetic [Frames 441–471]. A net X bit proves the answer is zero. When every
contributing row is diagonal, the signs and label parity suffice. If individual
flips cancel, their product can have a nontrivial sign. That case needs a fresh
signed multiplication just like the general frame. A multi-component expectation
also needs the packed index when the final image has a nonzero flip.

`GetQubitProbability(q)` reads the Z image and clamps $(1-\langle Z_q\rangle)/2$
to $[0,1]$ [Extended 649–655]. This is the probability of **one**. Both
expectation and single-qubit probability are noncollapsing queries. The Pauli
reconstruction of reduced density matrices still works. Now the one-qubit Bloch
vector can point in arbitrary directions. For example, disentangling Chapter 1
leaves qubit 0 with
$(\langle X\rangle,\langle Y\rangle,\langle Z\rangle)=(0,-\sin\theta,\cos\theta)$.

### 8.3 The probability of a full physical bit string

For one component the state is $U|b\rangle$. Write it as $(UX^b)|0^n\rangle$. In
the inverse images this substitution flips each sign by $z\cdot b$.
`BasisDistribution::BuildFromInverse` applies that correction to a copy of the Z
rows, then uses the ordinary affine support algorithm [Distribution 14–29],
[Distribution 106–114]. The distribution is local to this query. It is not
retained as a live simulator cache.

For several components the distribution need not be uniform on its support. In
principle one could add the amplitudes $\sum_b a_b\langle y|U|b\rangle$ for a
requested physical string $y$. QCSim instead uses the probability chain rule,

$$
p(y)=\prod_{q=0}^{n-1}p(y_q\mid y_0,\ldots,y_{q-1}).
$$

`getBasisStateProbability` clones the simulator, visits qubits from zero
upwards, multiplies by the conditional probability of the requested bit and
calls `MeasureConditioned` on the clone [Extended 183–225]. A returned bit
different from the request gives zero. The live state, snapshot and random
stream survive. With an approximate policy the clone also uses that policy in
its intermediate projections.

**A numerical limit.** A nonfinite conditional or a conditional at most
$10^{-15}$ causes this path to return zero. The test is on each conditional, not
on the final product. For instance `ApplyRy(0,2e-8)` on $|0\rangle$ creates a
partner of amplitude about $10^{-8}$ in exact mode. The true probability of one
is about $10^{-16}$, and `getBasisStateProbability(1)` reports zero. The
component is still present. A product of many ordinary conditionals can also
underflow. There is no frame equivalent of the ordinary simulator's
`ContainsBasisState` or `Log2BasisStateProbability`. For many shots use
[the sampler](#chapter-10-sampling-without-collapse) instead of enumerating
these queries.

## [Chapter 9] Projection and measurement

### 9.1 Dispatch in the logical basis

`Measure(q)` measures physical $Z_q$. `MeasureConditioned(q,m)` passes a
requested Boolean outcome to the same implementation [Extended 633–647]. Let
$Q=U^\dagger Z_q U$ and $Q|b\rangle=h(b)|b\oplus x\rangle$. The branch of
eigenvalue $(-1)^m$ is the projection onto $(I+(-1)^m Q)/2$ in logical
coordinates, followed by normalization.

`MeasurementPivot` finds the lowest set bit of $x$, if any. `MeasureImage` first
checks the component count [Extended 1197–1215].

| Situation | Routine | Consequence |
|---|---|---|
| One label | `MeasureSingleStabilizer` | Fixed parity or a fair bit. |
| Several, $x=0$ | `MeasureDiagonalFrame` | Select one parity class. |
| Several, $x\ne0$ | `MeasureOffDiagonalFrame` | Pair labels and rebase. |

A nonzero X mask guarantees a fair bit **only for one occupied label**. With
several labels it can even give a deterministic result through interference.

### 9.2 Diagonal projection

When $x=0$, each label is already an eigenvector. The result on $b$ is
$r\oplus(z\cdot b)$ where $r$ is the negative-sign bit. Accumulate the weights
$w_0,w_1$ of the two classes separately. Select one with probability
$w_1/(w_0+w_1)$ or use the forced bit. The simulator compacts the surviving
labels in their original order, multiplies amplitudes by $1/\sqrt{w_m}$ and
invalidates the component index [Extended 1151–1195].

For a concrete example start with a general $R_Y(\theta)|0\rangle$ in the
identity basis. Both labels can be present even though the measurement image is
diagonal. The branch weights are $\cos^2(\theta/2)$ and $\sin^2(\theta/2)$. In
contrast, the ordinary simulator has just one input label, so a diagonal image
always fixes the result.

### 9.3 Off-diagonal projection

Let $p$ be the pivot. Use the member $r$ of each pair with $r_p=0$ as its
representative and set $t=r\oplus x$. The two logical eigenvectors are

$$
|\chi_{r,m}\rangle=\frac{|r\rangle+(-1)^m h(r)|t\rangle}{\sqrt2}.
$$

Apply $Q$ to check the eigenvalue using $h(r)h(t)=1$. Orthogonality between
different pairs is automatic. The projection coefficient is an inner product, so
the phase multiplying $a_t$ is the complex conjugate of $h(r)$,

$$
c_{r,m}=\langle\chi_{r,m}|(a_r|r\rangle+a_t|t\rangle)
       =\frac{a_r+(-1)^m h(t)a_t}{\sqrt2},\qquad
w_m=\sum_{r:\,r_p=0}|c_{r,m}|^2 .
$$

This is where using $h(r)$ in place of $h(t)$ would produce the wrong answer for
a Y image. In each pair $|c_{r,0}|^2+|c_{r,1}|^2=|a_r|^2+|a_t|^2$. A missing
endpoint contributes zero amplitude, so that pair alone divides its weight
equally between the two outcomes.

`MeasureOffDiagonalFrame` implements two passes [Extended 1216–1320].

1. Build `measurementPairs` with the packed index. Skip the second occurrence of
   a complete pair. Keep an incomplete pair even if the only present component
   has pivot one. Use `NotFound` for the absent endpoint.
2. Sum the squared magnitudes of both branch coefficients. Draw against the
   normalized one weight unless the result is forced or the normalized
   probability is already zero or one.
3. Revisit the pairs for the selected outcome. Drop exact zeros, write
   $c_{r,m}/\sqrt{w_m}$ to `nextAmplitudes` and put $r$ with its pivot set to
   $m$ in `nextSigns`. If only $t$ was present, recover $r=t\oplus x$.
4. For a live measurement, call `RebaseZ` once. Swap the component buffers,
   invalidate the lookup and call `PruneComponents`. A sampler can supply
   precomputed images instead of updating the live map.

The new basis maps label $r\oplus m e_p$ to $U|\chi_{r,m}\rangle$. In the
ordinary projection derivation, this is exactly $UV_0$.
`CliffordBasisMap::RebaseZ` therefore passes `false` to `CollapseZ` even for
outcome one [Frames 484–502]. The label already carries $m$. Encoding it again
in the map sign would cancel it. This outcome-independent change of basis is
also what lets many shots share the same preparation.

### 9.4 Two examples that catch phase and pairing errors

**Imaginary phase.** On $|0\rangle$ apply `ApplyRx(0,std::acos(-1.0)/4)`,
`ApplyS(0)` and `ApplyH(0)`. The coefficients are $c,-is$ with $c=\cos(\pi/8)$,
$s=\sin(\pi/8)$, and $U=HS$. The Z image is $S^\dagger X S=-Y$, so $h(1)=+i$.
The two projected amplitudes are $(c+s)/\sqrt2$ and $(c-s)/\sqrt2$. The
probability of one is about 0.146447. Reversing the phase would give about
0.853553. Omitting interference would give 0.5.

**Missing partner.** [FrameTests 1149–1227] applies Ry angles 0.55 and 0.45 on
qubits 0 and 1 with a cap of three components. The smallest coefficient, at 11,
is removed. After H on qubit 0, physical Z on that wire has logical image $X_0$.
The two pairs are $(00,01)$ and $(10,11)$. For the normalized truncated input,

$$
w_m=\frac{|a_{00}+(-1)^m a_{01}|^2+|a_{10}|^2}{2}.
$$

The second pair contributes to **both** outcomes. Dropping it would change the
probability and the state of qubit 1. The test projects a statevector with the
same truncation, repeats the measurement after restore and checks subsequent
gates.

### 9.5 One label, forced outcomes and reset

`MeasureSingleStabilizer` reads diagonal parity directly. With a flip mask it
chooses a fair or forced bit. If the stored label has pivot one, its surviving
coefficient acquires $(-1)^m h(b)$ and the label is first XORed with $x$.
Finally the pivot is set to $m$, and a live measurement rebases the map
[Extended 3365–3424], [Frames 473–502]. The extra factor is global for one
remaining component.

A forced impossible outcome has **two different behaviors** in this revision.

* With a single label and a diagonal image, the routine returns the actual bit.
  For example `MeasureConditioned(0,true)` on the initial one-qubit zero state
  returns `false`.
* In the multi-component paths a selected weight of zero raises
  `std::runtime_error`. For example put qubit 0 into two components by
  `ApplyRy(0,0.3)` and force qubit 1 of a fresh two-qubit register to one.

Check the physical branch probability first and check the returned bit when
conditioning. For a speculative branch use `Clone()`. The live `Measure` entry
clears inverse history and updates any prior approximation bound before
dispatch, even if the requested branch is impossible.

For a single-wire reset on a trajectory, use
`if (sim.Measure(q)) sim.ApplyX(q)`. As in the ordinary simulator, an unread
reset of part of an entangled state generally gives a mixed ensemble. For other
Pauli measurements use the basis change and parity construction with `Measure`
in place of `MeasureQubit`, then undo the basis gates.

## [Chapter 10] Sampling without collapse

### 10.1 What a count key means

`SampleCounts(qubits,shots)` packs the outcome for `qubits[i]` at bit $i$ of a
`size_t`. `SampleCountsMany` uses `vector<bool>` keys in the same order.
Repeated indices repeat the same result. Both return unordered histograms and
validate the wires before returning an empty map for zero shots or an empty
request. A packed request longer than `numeric_limits<size_t>::digits` raises
`std::invalid_argument` [Extended 227–259].

The target behavior is to start each shot from the same state and measure in
request order. The caller's live components, statistics and saved snapshot must
survive. The random engine must end where sequential measurements with restore
would leave it. The implementation uses two algorithms depending on the starting
frame size.

### 10.2 A single component

`ForEachSample` builds an ordered marginal `BasisDistribution` from `ZImages()`
with the one label's sign correction. The free variables are chosen in request
order. One draw of `dist(gen) < 0.5` per independent random bit matches
`MeasureSingleStabilizer`. Sampling then XORs the selected directions with the
offset [Extended 842–859], [Distribution 31–103]. The distribution is prepared
once per call. The ordinary marginal construction explains the elimination.

### 10.3 A coherent superposition

If several components are occupied, sampling a random component first would
remove cross terms. Instead `PrepareMeasurementImages` takes the ordered
physical Z images and computes a sequence of measurement rows and pivots
**once** [Extended 827–840]. All these physical observables commute. After a
pivot, the image of each later observable can be updated without knowing the
sampled outcome.

For a later row with X at the pivot, multiply by the measured row and set Z at
the pivot. For a later row without X there, clear the pivot Z. These are the
commuting cases of the inverse-tableau update with the outcome stored in the
labels [Tableau 413–431]. A repeated physical observable becomes deterministic
after its first measurement.

The shot loop at [Extended 860–926] now needs only a `FrameComponents` copy and
the prepared rows.

1. Copy the original labels and amplitudes into a measurement workspace. Reuse
   its buffers and reset the temporary statistics for the next shot.
2. Call `MeasureImage` on successive prepared images with no basis pointer.
   Projection, interference and any active pruning happen on temporary
   components. All branch dependence is in these components.
3. Pack the outcomes, update the histogram and eventually copy the engine and
   distribution state back to the caller.

When the request is longer than the register, the code prepares only first
occurrences. A repeated position copies the earlier bit. If several components
remain, the workspace also reproduces the normalization arithmetic of a
deterministic diagonal measurement. Even a very small rounding difference could
otherwise affect a later conditional draw.

This avoids copying or collapsing both full tableaus for each shot. It still
pays for coherent projection of the surviving components. [FrameTests 2479–2671]
compares counts and subsequent random draws with sequential measurements and
checks that the live and saved frames survive, including in approximate mode.

## [Chapter 11] Approximation and error bounds

### 11.1 Choosing a policy

Every normalized pure state has an expansion in the current basis. In the worst
case all $2^n$ labels are occupied. An approximation policy trades some of those
labels for error. It acts on **logical amplitudes in the current frame**. A
small coefficient can belong to a physical state spread over many computational
strings.

`ExtendedStabilizerApproximationPolicy::Exact()` is the default. Its tolerance
and component limit must both be zero. `Approximate(tolerance,componentLimit)`
requires a finite nonnegative tolerance and at least one active control. A zero
limit means unlimited. Calling `SetApproximationPolicy` with an approximate
policy applies it **immediately** to the live state [Extended 33–76],
[Extended 737–760], [Extended 934–949].

```cpp
#include <cmath>
#include <iostream>
#include "ExtendedStabilizer.h"

int main() {
    using Policy = QC::ExtendedStabilizerApproximationPolicy;
    QC::ExtendedStabilizer sim(1);
    sim.ApplyH(0);
    sim.ApplyRz(0, std::acos(-1.0) / 4);
    sim.SaveState();
    sim.SetApproximationPolicy(Policy::Approximate(0.0, 1));
    const auto stats = sim.GetApproximationStatistics();
    std::cout << stats.discardedComponents << ' ' << stats.pruningEvents << ' '
              << stats.cumulativeDiscardedWeight << ' '
              << sim.GetApproximationErrorBound() << '\n';
    sim.ApplyH(0);
    std::cout << sim.GetQubitProbability(0) << '\n';
    sim.RestoreState();
    sim.ApplyH(0);
    std::cout << sim.GetQubitProbability(0) << '\n';
}
```

Expect approximately `1 1 0.146447 0.382683`, then `0` and `0.146447`. The
pre-cut state is $H(c|0\rangle-is|1\rangle)$ in the notation of Chapter 1.
Keeping the larger coefficient leaves $H|0\rangle$. **Before** the last H, both
exact and approximate runs give equal Z probabilities. **After** it, the
discarded weight is visible. A histogram at the instant of pruning can miss the
approximation entirely.

### 11.2 What survives a cut

For an incoming coefficient vector $a$ let $N=\|a\|_2$. `PruneComponents` takes
the following steps in approximate mode [Extended 1355–1463].

1. Compute $|a_b|$ for each component and accumulate a scaled norm. Reject
   nonfinite magnitudes or zero total norm. Record the first largest component.
2. Keep the entries with $|a_b|>\tau N$. Equality with the tolerance is removed.
   If none pass, retain the first largest component. The threshold is on
   **amplitude**, so a tolerance of $10^{-3}$ corresponds to a squared fraction
   of $10^{-6}$ per component.
3. If a positive cap is exceeded, `nth_element` selects the largest remaining
   entries, with earlier component indices winning ties. Sort the selected
   indices back into their previous order before compacting labels and
   amplitudes.
4. Accumulate retained and discarded norms separately. Subtracting nearly equal
   squared norms could hide a small discarded branch. If a nonzero component was
   dropped, normalize the retained amplitudes and update the statistics.
   Removing exact zeros alone is not a pruning event.

Changing back to `Exact()` stops future intentional losses. It cannot
reconstruct missing coefficients or erase the existing bound. To recover the
exact branch of the example, restore the snapshot taken before the cut.

### 11.3 Why the square root appears

Write the normalized state using orthogonal retained and discarded unit vectors
$|k\rangle,|d\rangle$,

$$
|\psi\rangle=\sqrt{1-\delta}\,|k\rangle+\sqrt\delta\,|d\rangle,\qquad
\delta=\frac{\|a_{\rm discarded}\|_2^2}{\|a\|_2^2}.
$$

The normalized output is $|k\rangle$. The squared overlap is $1-\delta$. In
their two-dimensional span the difference of the pure-state density matrices has
eigenvalues $\pm\sqrt\delta$. Hence the trace distance
$D=\tfrac12\|\rho-\sigma\|_1$ is $\sqrt\delta$. If there is no discard the
distance is zero.

Unitary evolution preserves trace distance. The triangle inequality adds the
successive local distances, giving

$$
D_{\mathrm{bound}}=\min\left(1,\sum_j\sqrt{\delta_j}\right).
$$

A measurement event's probability can differ by at most $D_{\mathrm{bound}}$. A
Pauli expectation can differ by at most $2D_{\mathrm{bound}}$, since it is the
difference of two complementary probabilities. These bounds describe the effect
of intentional truncation under unitary evolution. Floating-point error, the
small conditional cutoff in Chapter 8 and finite-shot uncertainty are separate.

| Field in `GetApproximationStatistics()` | Meaning |
|---|---|
| `discardedComponents` | Total discarded nonzero coefficients. |
| `pruningEvents` | Number of cuts that dropped nonzero coefficients. |
| `cumulativeDiscardedWeight` | Sum of local squared fractions. |
| `traceDistanceErrorBound` | Accumulated distance bound. |

The cumulative weight can exceed one. It describes the individual cuts, so
reading it as a final infidelity would be misleading.
`GetApproximationErrorBound()` returns the accumulated distance bound.

The implementation takes a `nextafter` step toward positive infinity for the
local norm ratio and the accumulated distance, with saturation at one. It
squares the rounded local distance for the reported weight [Extended 1443–1463].
This explains a possible last-bit difference from a hand calculation.

### 11.4 Conditioning can amplify the earlier error

Suppose an approximate state discards its only amplitude in a rare measurement
branch. The unconditioned state can have small trace distance from the input,
but the approximation can no longer predict the state conditioned on that
branch. Dividing by the branch norm is the problematic step.

`AccountForMeasurementConditioning` raises any previous positive bound to one on
a live measurement, before choosing the branch. This conservative policy applies
even to a deterministic result. Starting from a zero bound, an off-diagonal
projection can still produce a new pruning event [Extended 633–642],
[Extended 928–932], [Extended 1310–1320]. Sampling and a basis-probability query
use private workspaces, so they do not promote the caller's bound.

A successful nonscalar filter also promotes a previous positive bound unless
`preservesBound` applies. Verified unitaries preserve the prior bound, as do raw
matrices whose Gram matrix agrees with identity entry by entry within
$10^{-12}$. This tolerance affects error bookkeeping alone. It does not replace
a gate by a unitary, change a coefficient or authorize inverse restoration
[Extended 1753–1787], [Extended 1936–1944], [UnitaryTests 907–933]. Nonzero
scalar multiples of identity take the separate phase-only return.

For a Kraus step, only the selected branch affects the statistics. A recognized
scaled Clifford preserves the previous bound. A general image raises a previous
positive bound to one unless the same unitary check passes. With no previous
loss, pruning the normalized output contributes its usual local error.

## [Chapter 12] Snapshots, performance and verification

### 12.1 State lifetime

The two simulators share a tableau but differ in what a copy or reset means.

| Action | Ordinary stabilizer | Extended stabilizer |
|---|---|---|
| Saved data | Inverse tables | Frames, policy and statistics |
| Reset | `Reset()` keeps the saved slot | `Reset(n)` clears it |
| Clone | New seed | Copy the current random stream |
| Restore | Continue the stream | Continue the stream |
| Z measurement | `MeasureQubit(q)` | `Measure(q)` or `MeasureConditioned(q,m)` |

In the ordinary simulator, reset keeps the width. The extended simulator
can resize on reset. It retains the policy and clears statistics.
`setToBasisState` also clears the saved slot. Cloning the extended simulator
copies the current and saved frames, policy, statistics, random engine and
distribution, and threading flag. The private inverse history starts empty.

`SaveState` replaces the saved slot. `RestoreState` leaves it reusable and is a
no-op without one. A successful restore clears the internal unitary history.
Ordinary C++ copy construction and assignment of `ExtendedStabilizer` are
deleted. `Clone()` returns an independently mutable `unique_ptr`
[Extended 94–116], [Extended 709–735], [Extended 791–803]. Use
`SetSeed(uint64_t)` to seed the `mt19937_64` engine and reset the real
distribution. The older `SetRandomSeed` entry also exists [Extended 261–265].

Frame copies preserve physical data and omit transient component indices and
working buffers [Frames 540–571]. A query on a const simulator can update
scratch rows or a lookup table. Use independent instances for concurrent
queries. `SetMultithreading` can enable the shared OpenMP rebasing kernel on
sufficiently wide live projections. It does not make one instance safe to access
concurrently [Extended 78–84], [Frames 497–502], [Tableau 660–675].

### 12.2 Estimating time and storage

For $n$ qubits, $W=\lceil n/64\rceil$ and $K$ occupied labels, the two inverse
tables use about $4nW$ words plus signs and padding. Labels use $KW$ words and
amplitudes use $K$ complex doubles. At $n=256$ each label has 32 bytes and its
coefficient normally has 16 bytes. One million occupied components already
require about 48 MB for those two arrays alone. The hash index, reserved
capacity, workspaces, saved frame and any history checkpoints add to this
figure.

| Task | Principal work |
|---|---|
| Native Clifford basis gate | A fixed number of row operations on $W$ words. |
| Recognized axis rotation | Update the basis and apply $K$ common phases. |
| Pauli expectation | Up to $K$ parities and partner lookups over $W$ words. |
| Flat sum of $B$ terms | $B 2^m$ contributions per coset of rank $m$. |
| Kraus step | Gather local inputs once and scatter one selected image. |
| Diagonal measurement | Scan the labels and compact one parity class. |
| Off-diagonal measurement | Pair labels and rebase in up to $O(nW)$ work. |
| Terminal shots | Prepare requested measurement images once per call. |
| Whole-string probability | One affine build or up to $n$ projections. |

A native Clifford basis update skips the coefficient array. A flat sum
prepares the images and $2^m$ offsets. It gathers up to $2^m$ labels per
occupied coset. Packed parity and lookup costs depend on $W$.

For a Kraus family with $M$ operators on $k$ targets, put $d=2^k\le8$.
With $G$ occupied cosets of $N\le d^2$ labels each, gather $GN$ complex
entries once. The dense products cost $O(MGNd)$. Only the selected image
needs output labels. Scaled Clifford mixtures skip the cosets.

Several components require temporary coefficient evolution for each shot.
The whole-string query uses an affine build for one label and a clone
with conditional projections for several.

To diagnose growth, log `GetFrameSize()` before and after the operation in
question, then distinguish a change of basis from a change of coefficients. For
instance, arbitrarily many native Clifford entanglers can leave one label.
Applying a non-Clifford Ry on each fresh wire of an identity frame can produce
$2^n$ occupied labels even though the state remains a product. In that case the
[MPS representation](../QCSim/MPSSimulator.h) can be far smaller.

### 12.3 Checks against the statevector

The [CMake test list](../CMakeLists.txt) registers `extended_stabilizer`,
corresponding to `QCSim 8` [Main 807–812]. In a configured build with tests
enabled, run both suites when changing a shared tableau operation.

```sh
ctest -C Release -R "^(clifford_simulator|extended_stabilizer)$" --output-on-failure
```

`TestExtStabilizer` gathers the frame tests [FrameTests 2254–2357]. Additional
matrix, precision and inverse regressions run through `checkGates` in
[GatesTests.cpp](../QCSim/GatesTests.cpp), reached by the statevector selection
`QCSim 1` [Main 759–770], [Main 816–832]. The following checks are useful when
narrowing down a discrepancy.

| Question | Regression or independent check |
|---|---|
| Does the basis still represent a Clifford? | `CliffordBasisMap::IsConsistent` checks the symplectic relations. Also check unique labels, equal label and amplitude counts, finite entries and unit norm [FrameTests 143–232]. |
| Do two representations give the same physical state? | `CheckExtStabilizerState` compares all $4^n$ Pauli expectations on small registers [FrameTests 254–324]. This detects relative phases while ignoring global phase. Larger tests use selected observables [FrameTests 409–505]. |
| Did a Clifford alter the label convention? | Check direct quarter turns [FrameTests 651–748] separately from basis-only operations [FrameTests 1439–1507]. |
| Is the partner lookup correct across word boundaries? | `TestExtStabilizerPackedBoundaryOracle` and `TestExtStabilizerPackedIndexReuse` [FrameTests 1229–1353]. |
| Does a Kraus step choose the correct state? | [`TestExtStabilizerKraus`](../QCSim/ExtStabilizerTests.cpp) compares both sides of a branch boundary and every Pauli expectation against the statevector for all three arities. It also checks incomplete families, seeded replay, extreme weights, rejected calls, a 130-qubit projection and pruning. |
| Does measurement preserve subsequent interference? | Project the reference onto the actual returned outcome [FrameTests 233–253]. Compare the conditioned state, then apply more gates [FrameTests 1354–1438]. |
| Did pruning respect the stated bound? | Compare exact and truncated circuits before conditioning [FrameTests 363–403], [FrameTests 1080–1148]. |
| Does a filter or inverse silently erase a small component? | Exercise an annihilating operator, a nearby inverse, a changed descriptor and a very small coefficient [Precision 713–806], [UnitaryTests 658–696], [UnitaryTests 795–850]. |
| Do shots agree with sequential measurement? | Compare the histogram and the next random draw, including repeated wires and a saved state [FrameTests 2479–2671]. |

For two pure states the full Pauli comparison even supplies a numerical
distance. Expand their density matrices in the orthogonal Pauli basis. Since
$\operatorname{Tr}[(\rho-\sigma)^2]=2D^2$ for pure states,

$$
D^2=2^{-(n+1)}\sum_P
\big(\langle P\rangle_\rho-\langle P\rangle_\sigma\big)^2 .
$$

This is the check in `CheckApproximationBound`. It uses public observables and
an independent statevector, so it remains valid when two simulators represent
the same state using entirely different labels. For a first debugging pass the
two measurements in Chapter 1 already separate two common failures. A wrong
diagonal expectation points to labels or weights. A wrong off-diagonal
expectation with correct weights calls for checking partner lookup, the source
phase and coherent addition.

[Extended 78–109]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L78-L109
[Extended 98–136]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L98-L136
[Extended 3426–3446]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L3426-L3446
[Extended 2952–2986]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L2952-L2986
[Extended 3302–3323]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L3302-L3323
[Extended 290–296]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L290-L296
[Extended 1216–1320]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1216-L1320
[Frames 261–320]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Frame.h#L261-L320
[Frames 497–531]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Frame.h#L497-L531
[Frames 21–132]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Frame.h#L21-L132
[Frames 540–631]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Frame.h#L540-L631
[Frames 154–205]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Frame.h#L154-L205
[Frames 578–600]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Frame.h#L578-L600
[Extended 98–179]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L98-L179
[Extended 805–825]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L805-L825
[Frames 407–437]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Frame.h#L407-L437
[Tableau 632–641]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/CliffordTableau.h#L632-L641
[Extended 1070–1136]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1070-L1136
[Extended 269–372]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L269-L372
[Frames 321–405]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Frame.h#L321-L405
[Extended 617–631]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L617-L631
[FrameTests 1439–1507]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtStabilizerTests.cpp#L1439-L1507
[Extended 374–390]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L374-L390
[Angles 10–36]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/GateAngles.h#L10-L36
[Extended 951–999]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L951-L999
[FrameTests 651–748]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtStabilizerTests.cpp#L651-L748
[Extended 2880–2914]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L2880-L2914
[Extended 2987–3051]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L2987-L3051
[Extended 3248–3323]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L3248-L3323
[Extended 3052–3127]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L3052-L3127
[Extended 3185–3247]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L3185-L3247
[Extended 1322–1351]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1322-L1351
[Extended 3049–3056]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L3049-L3056
[Extended 3281–3300]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L3281-L3300
[Extended 2142–2253]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L2142-L2253
[Extended 2929–2952]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L2929-L2952
[UnitaryTests 795–850]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedUnitaryRegressionTests.h#L795-L850
[Local 14–23]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/LocalPauliSum.h#L14-L23
[Local 88–167]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/LocalPauliSum.h#L88-L167
[Pauli 17–116]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/LocalPauli.h#L17-L116
[Extended 1546–1567]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1546-L1567
[Extended 399–408]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L399-L408
[Extended 1465–1468]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1465-L1468
[Extended 410–421]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L410-L421
[Extended 423–449]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L423-L449
[Extended 451–459]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L451-L459
[Extended 461–499]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L461-L499
[Extended 1471–1484]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1471-L1484
[Extended 511–534]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L511-L534
[Extended 1011–1042]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1011-L1042
[Extended 1493–1518]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1493-L1518
[Extensions 200–218]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/LocalGateExtensions.h#L200-L218
[Extended 1520–1544]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1520-L1544
[Extended 535–581]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L535-L581
[Extensions 14–74]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/LocalGateExtensions.h#L14-L74
[Extended 1610–1622]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1610-L1622
[Extended 1653–1678]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1653-L1678
[Extensions 178–198]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/LocalGateExtensions.h#L178-L198
[Extended 1624–1651]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1624-L1651
[Extended 1678–1752]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1678-L1752
[Extended 2255–2355]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L2255-L2355
[Extended 2442–2561]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L2442-L2561
[UnitaryTests 697–794]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedUnitaryRegressionTests.h#L697-L794
[Extended 1789–1857]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1789-L1857
[Extended 2639–2677]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L2639-L2677
[Extended 2726–2770]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L2726-L2770
[Extended 2771–2878]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L2771-L2878
[Extended 3467–3504]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L3467-L3504
[UnitaryTests 438–537]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedUnitaryRegressionTests.h#L438-L537
[Extended 1860–1944]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1860-L1944
[Extended 1894–1922]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1894-L1922
[Extended 1991–2075]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1991-L2075
[Extended 1753–1787]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1753-L1787
[Precision 713–785]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/PauliGatePrecisionRegressionTests.h#L713-L785
[Extended 3325–3363]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L3325-L3363
[Extended 657–707]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L657-L707
[Extended 1044–1068]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1044-L1068
[Frames 441–471]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Frame.h#L441-L471
[Extended 649–655]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L649-L655
[Distribution 14–29]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/CliffordProbability.h#L14-L29
[Distribution 106–114]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/CliffordProbability.h#L106-L114
[Extended 183–225]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L183-L225
[Extended 633–647]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L633-L647
[Extended 1197–1215]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1197-L1215
[Extended 1151–1195]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1151-L1195
[Frames 484–502]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Frame.h#L484-L502
[FrameTests 1149–1227]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtStabilizerTests.cpp#L1149-L1227
[Extended 3365–3424]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L3365-L3424
[Frames 473–502]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Frame.h#L473-L502
[Extended 227–259]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L227-L259
[Extended 842–859]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L842-L859
[Distribution 31–103]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/CliffordProbability.h#L31-L103
[Extended 827–840]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L827-L840
[Tableau 413–431]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/CliffordTableau.h#L413-L431
[Extended 860–926]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L860-L926
[FrameTests 2479–2671]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtStabilizerTests.cpp#L2479-L2671
[Extended 33–76]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L33-L76
[Extended 737–760]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L737-L760
[Extended 934–949]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L934-L949
[Extended 1355–1463]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1355-L1463
[Extended 1443–1463]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1443-L1463
[Extended 633–642]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L633-L642
[Extended 928–932]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L928-L932
[Extended 1310–1320]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1310-L1320
[Extended 1936–1944]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L1936-L1944
[UnitaryTests 907–933]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedUnitaryRegressionTests.h#L907-L933
[Extended 94–116]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L94-L116
[Extended 709–735]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L709-L735
[Extended 791–803]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L791-L803
[Extended 261–265]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L261-L265
[Frames 540–571]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Frame.h#L540-L571
[Extended 78–84]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedStabilizer.h#L78-L84
[Frames 497–502]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Frame.h#L497-L502
[Tableau 660–675]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/CliffordTableau.h#L660-L675
[Main 807–812]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Tests.cpp#L807-L812
[FrameTests 2254–2357]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtStabilizerTests.cpp#L2254-L2357
[Main 759–770]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Tests.cpp#L759-L770
[Main 816–832]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/Tests.cpp#L816-L832
[FrameTests 143–232]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtStabilizerTests.cpp#L143-L232
[FrameTests 254–324]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtStabilizerTests.cpp#L254-L324
[FrameTests 409–505]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtStabilizerTests.cpp#L409-L505
[FrameTests 1229–1353]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtStabilizerTests.cpp#L1229-L1353
[FrameTests 233–253]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtStabilizerTests.cpp#L233-L253
[FrameTests 1354–1438]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtStabilizerTests.cpp#L1354-L1438
[FrameTests 363–403]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtStabilizerTests.cpp#L363-L403
[FrameTests 1080–1148]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtStabilizerTests.cpp#L1080-L1148
[Precision 713–806]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/PauliGatePrecisionRegressionTests.h#L713-L806
[UnitaryTests 658–696]: https://github.com/aromanro/QCSim/blob/c4a9c6a683904cf7ec909d0abc849e2df94ee319/QCSim/ExtendedUnitaryRegressionTests.h#L658-L696
[QCSim `c4a9c6a6`]: https://github.com/aromanro/QCSim/tree/c4a9c6a683904cf7ec909d0abc849e2df94ee319

<!-- markdownlint-configure-file
{"MD043": {"headings": [
  "# QCSim's extended stabilizer simulator", "## Reading paths", "*"
]}}
-->
