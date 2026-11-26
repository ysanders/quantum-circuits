# Circuit design

## Purpose and scope

A circuit can use other circuits as subcircuits. Each
subcircuit is stored once, however often it is used, and each use binds its
ports to the caller's wires. A consumer walks the circuit from the root and
descends into any subcircuit it does not recognise. An extractor for
Qualtran, Cirq, Qiskit or another library stops at operations its target
provides. The author need not choose a target library.

The library's circuit types are an abstraction over the [stream](#stream)
language. Every circuit they build lowers to a stream. The stream gives a
circuit's operational semantics: a program of primitive operations in time
order, including scalar phase. A circuit gives its
denotational semantics: the exact operation it implements, with one global
phase. The circuit types should express everything the stream can; anything
they cannot yet express is a gap to close.

The scope has three parts:

- **Circuit construction:** operations, wiring, preparation, measurement
  and subcircuits.
- **Rotation synthesis:** approximate a specified single-qubit rotation to
  a requested accuracy using Clifford+T gates.
- **Coherent arithmetic:** construct additions, multiplications and
  polynomial evaluations on quantum registers. Python builds the circuit;
  the quantum computer performs the arithmetic.

Exact single-qubit Clifford+T algebra, circuits with CZ and subcircuit
uses, boundary preparation and measurement, and the stream are implemented
today, as are Cuccaro addition and the fixed-point Horner reference below;
see [README.md](README.md). Classical register sizing for exact Horner
chains is implemented. A general polynomial circuit constructor remains
planned.

[Arithmetic example](#arithmetic-example) · [Circuit representation](#circuit-representation) ·
[Subcircuits](#subcircuits) · [Stream](#stream) ·
[Equality and hashing](#equality-and-hashing) ·
[Example: CCZ](#example-ccz) · [External tools](#external-tools) ·
[Implementation order](#implementation-order) · [To Do](#to-do)

## Arithmetic example

Grover–Rudolph state preparation motivates coherent polynomial evaluation:
a rotation angle requires an arcsine calculation on a value in a quantum
register. A truncated Taylor series gives one possible, inefficient
approximation. This example illustrates the arithmetic required; it does
not prescribe an approximation method.

For `p(x) = a_0 + a_1*x + ... + a_d*x**d`, a constructor takes coefficients,
register widths and numerical conventions. It builds arithmetic for an
input register that may be in superposition. One possible interface is:

```text
|x> |0> |0_work>  ->  |x> |p_tilde(x)> |0_work>
```

Here `p_tilde(x)` is the finite-precision result encoded as a bit string.
The map must preserve coherence across x values and restore the working
qubits. In the state-preparation example, the result controls a rotation,
then its calculation can be uncomputed.

Such constructions need explicit register order, reusable adders and
multipliers, and working-qubit restoration. Their bodies must remain
inspectable so a subroutine's implementation can be changed independently.

Polynomial approximation, finite-precision arithmetic and rotation synthesis
have separate approximation errors. The gate algebra describes the chosen
circuit exactly, including phase; agreement with the requested function or
rotation is approximate.

**Full-product reference.** Each input is a decoded integer times its
own power of two. Align the product and coefficient to the finer of
their two grids. In those units, if one output unit is `2**d` with
`d > 0`, add `2**(d-1)` and take the arithmetic right shift by `d`.
This computes one nearest rounding with ties toward positive infinity
for the full sum. For a finer output grid, append low zero bits instead.
Check whether the rounded extreme corner products plus the coefficient
fit before building the circuit: the two input registers vary
independently, and a bilinear product attains its extrema at corners.

The accumulator starts with the aligned coefficient and rounding bias.
Schoolbook multiplication adds every shifted row without discarding any
of its low bits. For signed inputs, sign-extend the masked multiplicand
row and subtract the multiplier's sign row. The chosen width holds the
exact biased sum for every input. Copy the rounded result's bit string,
then subtract the same full product and remove the offset. This resets
the accumulator, row and carry to zero. All operations compose exact
NOT, CNOT and Toffoli, so every basis amplitude is exactly +1 and the
discarded measurements cannot distinguish inputs. The error is at most
half an output unit (zero when the output grid is fine enough); no
overflow convention or Horner-chain precision policy is assumed.

For accumulator width `W` and product shift `s` on the common grid,
row `i` needs an adder of width `W-s-i`. If the multiplicand has `m`
bits, writing and clearing that row takes `2*m` Toffolis; its adder takes
`2*(W-s-i-1)` more. Each row runs twice, at seven T gates per Toffoli.
The two `W`-bit registers (accumulator and row) and one carry require
`2*W+1` work qubits. These are counts for this construction.

**Exact Horner register plan.** Size the value registers for the whole
chain before building a circuit. For integer coefficients and an input
with `p` fractional bits, stage `k` stores the partial polynomial on the
`kp`-fractional-bit grid. Its next stored integer is
`X * Y + a * 2**((k+1)*p)`, where `X` and `Y` are the decoded input and
current accumulator integers, and `a` is the next coefficient. The
planner checks the four endpoint products of the two full input formats
and sizes the next format for the resulting integer interval. Using the
same assumption as the standalone step makes the plan directly usable
with it, but treating `X` and `Y` as independent can overestimate the
width. For example, the actual range of `x*(1-x)` is tighter than the
product of independent ranges for `x` and the intermediate accumulator.

The resulting plan has no gates and does not prescribe scratch, register
lifetimes, uncomputation, or an accuracy policy for approximate chains.

**Implemented example: one Horner step.** Take six-bit integers `X = 32*x`,
`Y = 32*y`, with `0 ≤ X ≤ 8` and `32 ≤ Y ≤ 40`. We want the nearest
six-bit encoding of `1 + x*y`, choosing the larger result at a tie:

```text
F = floor((1024 + X*Y + 16) / 32)
```

The circuit initializes a twelve-bit product register at `1024 + 16`.
Schoolbook multiplication adds one shifted row per bit of `X`, using a
twelve-bit Cuccaro adder. The largest sum on the promised domain is 1360,
so bits 5 through 10 give `F` without overflow. Six CNOTs copy those bits
into the zero output register. The multiplication is then undone and the
offset removed. Each of the 25 work bits now measures zero, so discarding
those outcomes reveals nothing about the input.

This gives numerical error at most half an output unit, or 1/64. The
circuit action for the chosen rounding is exact, including on superpositions:
the reversible gates permute basis states with coefficient +1.
Each row costs 12 Toffolis to write and clear its six partial products,
plus 22 for the forward and return carry passes over eleven low bits.
The six rows are evaluated twice. At seven T gates per Toffoli, that is
`2 * 6 * (12 + 22) * 7 = 2856` T gates for this decomposition. No
optimality or physical runtime is implied.

**Alternative: truncate each row before addition.** In the method of
[Häner, Roetteler and Svore, Appendix A](https://arxiv.org/pdf/1805.12445#page=6),
one avoids the full product register. For unsigned width `n` and `f`
fractional bits, let `X`, `Y` and `Z` be the input bit strings interpreted
as integers, and `X[i]` be bit `i` of `X`. The update is:

```text
Z <- (Z + sum(X[i] * floor(Y * 2**i / 2**f) for i in range(n))) mod 2**n
```

For a right shift, the circuit loads only the surviving bits of `Y`
into a zero work register. The addition still has to propagate carry
through all of `Z`. For a left shift, the unchanged low bits of `Z`
need not participate. Each controlled copy is undone after its addition,
so one work register and one carry bit suffice. The circuit chooses a
Cuccaro adder and retains the calls to those adders and controlled copies.
The paper's resource estimates use different adders.

Where the fixed-point result does not overflow, each right shift loses at
most one unit in the last place. The errors of several rows can add up,
unlike rounding a full product once. In the six-bit example at
`x = 7/32, y = 39/32`, the pre-truncated circuit returns `39/32`, whereas
rounding the full product returns `41/32`. The exact result is `1297/1024`.
The full-domain error and count comparison is in [README.md](README.md#fixed-point-arithmetic).
This implements one unsigned operation at a supplied precision; it
does not choose working precisions or implement a Horner chain.

## Circuit representation

The primitive operations are single-qubit Clifford gates, T, CZ on two
distinct qubits, and single-qubit preparation and measurement in the
computational basis. Physical placement, routing and scheduling belong to
external consumers.

The library stores a circuit as wires that meet at CZ vertices and
[subcircuit uses](#subcircuits). Lowering turns this stored form into
the [stream](#stream)'s sequence of operations.

### Segments and CZ vertices

A segment is a stretch of wire between two vertices, or between a vertex
and an end of the wire. Each segment carries a `WireOp`: the exact product
of its Clifford+T gates. Combining consecutive one-qubit operations uses
the existing algebra. In the stream, a segment lowers to CLIF and T records
in alternation, with at most one CLIF between consecutive T gates.
The scalar factors of those Clifford runs are retained as PHASE records.
Lowering a unitary circuit therefore preserves its exact matrix, including
global phase.

The elementary intersection is CZ, which acts on two distinct wires:

```text
CZ |a,b> = (-1)**(a*b) |a,b>
```

CZ is symmetric in its arguments. Larger operations have bodies built from
CZ and one-qubit processing. An operation's definition is independent of
its chosen body, as the CCZ example below shows.

In the stored form, each CZ is a vertex where two wires meet. A wire
with no vertex has a single segment.

`Circuit` stores each wire's segments in order. Each vertex is a CZ
wire pair or a `Use`. Vertices on disjoint wires can be applied in either
order. Of the vertices with no predecessor left on any of their wires,
the one with the lexicographically smallest sorted tuple of wire indices
comes next. The sorting is only a key; it does not change the order of
ports in a use.

For example, CZ(2, 3) followed by CZ(0, 1) is stored as (0, 1), (2, 3). But
CZ(1, 2) followed by CZ(0, 1) keeps its order, because on wire 1 the CZ
(0, 1) comes after (1, 2). The stream follows the stored
order: the segments that end at a vertex precede the CZ or use. The
final segments and any remaining measurements come last.

### Exact composition of one-wire circuits (proposed)

Applying X then Z gives $iY$; reversing the order gives $-iY$. Both
products act identically on the Pauli axes, but they are different
matrices. The proposed design keeps the axis action in `Clifford` and the
scalar on the circuit. The current API uses `Clif` and `WireOp`; the
Python below illustrates the proposal.

**`Clifford`: a signed action on the Pauli axes.** Conjugation by a
Clifford permutes X, Y and Z and gives each image a sign. `image_signs`
lists those signs in source order X, Y, Z; `z_axis` names the unsigned
destination of Z. The sign of the permutation must equal the product of
the three image signs. Given those signs and the destination of Z, only
one ordering of the remaining axes works. The eight sign choices and three
destinations encode all 24 actions. Composing two `Clifford` values
composes their signed actions and returns another `Clifford`, with no
scalar.

**`Wire`: an exact one-wire circuit.** A wire applies the matrix
representative of its initial Clifford, then a sequence of axis T gates
in execution order. For example, `t_axes='xy'` applies the X-axis T before
the Y-axis T. Each gate has eigenvalues 1 and $\omega=\exp(i\pi/4)$ on
the positive and negative eigenstates of its Pauli axis, respectively.
Adjacent axes must differ. This normal form minimises T-count for the
isolated one-qubit operator
([Giles and Selinger, Proposition 8.2](https://arxiv.org/pdf/1312.6584#page=12)).

Converting a `Clifford` to a `Wire` uses the existing phase-zero matrix
representative (`Clif(frame, phase=0)`), an empty T sequence and phase
exponent zero. For X, Y and Z the representatives are the standard Pauli
matrices.

```python
X = Clifford(image_signs='+--', z_axis='Z')
Z = Clifford(image_signs='--+', z_axis='Z')
x = Wire(initial=X, t_axes='')
z = Wire(initial=Z, t_axes='')

xz = then(x, z)  # Z @ X =  iY: initial Y, no T gates, phase 2
zx = then(z, x)  # X @ Z = -iY: initial Y, no T gates, phase 6
```

`then(a, b)` returns a `Wire` that applies `a` first. If the two wire
matrices are $\omega^j A$ and $\omega^k B$, then $A$ and $B$ include all
their gates but omit their global scalars. `then` reduces $BA$ to
$\omega^d R$, where $R$ is the phase-zero normal-form matrix. The result
carries $R$ and exponent $j+k+d$ modulo eight.

**`Circuit`: one scalar for the CZ network.** The proposal replaces the
phases on individual segments with one circuit exponent. Inserting a
standalone `Wire` as an unconditional segment adds its exponent to the
enclosing `Circuit` and stores a phase-zero segment, leaving the original
`Wire` unchanged. Under coherent control this scalar is a relative phase;
it cannot move to the enclosing circuit as a global scalar.

### Preparation and measurement

Preparation of `|0>` creates a wire. Z measurement destroys a wire and
produces a classical outcome. Both act on one qubit in the computational
basis; other preparations and measurements are circuits built from them.
H after preparation produces `|+>`; H before Z measurement gives X
measurement.

Preparation and measurement are separate from the unitary `WireOp` algebra.

### Boundaries and validity

The stream has separate ordered input and output boundaries, with
quantum or classical ports. Preparation and measurement allow these
boundaries to differ in size and type. In `Circuit`, inputs are quantum
and each wire either returns a result or ends by discarding its classical
measurement bit. The default output order is ascending wire index among
the results. An explicit `output_order` permutes just the surviving wires:
its entry at position `i` names the wire returned at output port `i`.
Changing that order changes the ordered result, not the states on the
wires. This is how a caller can receive a QFT result in bit-reversed
wire order without SWAP gates. If a later operation requires those
states on particular fixed wires, a change to the output list alone
does not move them there.

A circuit records event order along each wire as well as which wires meet.
Storage order and internal names have no mathematical meaning. A circuit's
denotation includes its boundary order and its one global phase. `Circuit`
now stores a phase on every segment, and their product is that global
phase; see [To Do](#to-do).

Validity concerns connections, not simplification. Two consecutive equal
CZs form a valid circuit; cancelling them is a transformation.

## Subcircuits

A subcircuit is a circuit used inside another. It has ordered ports, and
each use binds them to wires of the calling circuit. For example, a
three-qubit subcircuit's ports 0, 1 and 2 can bind to wires (a, b, c) in one
use and (x, y, z) in another. Both uses refer to the one stored subcircuit;
the wire names belong to the uses. The stream calls a stored subcircuit a
definition.

In the current API, `Use` binds all child wires by wire index. The input
binding keeps just those entries whose child wires start at input ports.
The result lists the bound wires in the child's declared output order.
For a child that takes wires `(0, 1)` and returns them as `(1, 0)`, a use
bound to `(3, 1)` returns `(1, 3)`. The `START` or `REQUEST` inputs are
`(3, 1)`; the `END` or `REQUEST` outputs are `(1, 3)`. The state on caller
wire 3 remains on wire 3. A caller can use the returned wire indices in
any order when wiring subsequent calls or its own output ports, without
changing the child's declaration or digest.

A child that prepares a wire can only bind it to a caller wire marked
`prepared` with no earlier vertex. A child that measures a wire can only
bind it to a caller wire marked `measured` with no later vertex. The caller
uses an identity segment before delegated preparation or after delegated
measurement; there is no qubit on which that segment could otherwise act.
A caller must mark discarded any wire whose bit the child discarded.
It may also discard a bit returned by a child. The owner of each boundary
operation emits it once. A scratch wire may now be prepared, measured
and discarded entirely within one child; no name for it crosses the
stream boundary. The authored use still binds that wire by index.
Discard suppresses the outcome, not the effect of the measurement on
entangled data. Acting on classical outcomes remains unimplemented.

Subcircuits form a directed acyclic graph (DAG). A circuit points to
already constructed subcircuits; it does not contain copies of their gate
lists. First-use blocks and later requests share a definition with the
same canonical record digest. The ability to reuse one definition does
not make the digest a test of mathematical equivalence.

`Circuit.t_count` computes each reachable authored body's subtotal once:
the sum of its own segment T counts and the count of each use. It counts
the chosen decomposition, without cancelling gates across its boundaries.
The result is not a minimum for the whole circuit or a hardware estimate.
Compact authoring saves space on repeated uses only if their structure is
shared. A use's Python representation shows the binding; inspect
`use.circuit` for the body. Ordinary Python equality and hashing are not
DAG traversals. The separate stream `expand` function still materialises
all elementary operations when explicitly called.

## Stream

The stream gives a circuit's operational semantics. It writes a circuit as
records in time order, one per line, in 7-bit ASCII. Emitting it to
consumers is a secondary use.

Fields are separated by single spaces, and every line, including the last,
ends with a line feed. A name is a nonempty string of ASCII letters, digits
and underscores. A label is printable ASCII without spaces or parentheses.
A name list is written in parentheses, with each entry `q:name` for a
quantum name or `c:name` for a classical one.

### Records

Quantum operations:

- `PHASE k`: multiply by `exp(i*pi*k/4)`, where `k` is an integer from 0 to
  7. This is an unconditional scalar with no wire operand. A definition
  with no ports can consist of a PHASE record alone.
- `CLIF k q`: the exact single-qubit Clifford `Clif(k, phase=0)`. Frame
  `k` denotes the matrix product `P[k % 4] R[k // 4]`, with
  `P = (I, X, Y, Z)` and `R = (I, H, S, HS, SH, HSH)`, as in `Clif`.
- `T q`.
- `CZ a b`, with `a` and `b` distinct.
- `PREP q`: prepare `|0>` under a new name `q`.
- `MEAS q`: measure `q` in the computational basis. Afterwards `q` names
  the classical outcome.

`CLIF`, `T` and `CZ` take an optional condition `if c`, where `c` is a
classical name. The gate acts only when `c` is 1.

PHASE records may occur anywhere inside a definition. Their exponents add
modulo eight. `Circuit.to_stream` collects each definition's own factors into one PHASE
record before its END and omits it when the exponent is zero. A child's
PHASE stays in its definition and applies at every use. These factors
include phases arising in the Clifford decomposition; summing the
segments' `WireOp.phase` fields alone would not recover them.

Classical operations write a new name: `XOR a b -> c`, `AND a b -> c` and
`NOT a -> c`. `DISCARD c` ends a classical name. `REPORT c` ends it and
returns its value; only the root reports.

Definitions:

- `START d (names)` opens definition `d` and binds its ordered input ports.
- `END d (names)` closes it and binds its ordered output ports.
- `REQUEST d (ins) (outs)` uses a definition that has already ended.

The stream is one definition, the root. A definition's first use appears
inline between `START` and `END`; later uses are `REQUEST` records.
`START` and `END` nest and match by `d`. No `d` opens twice, and a
`REQUEST` follows its definition's `END`, which excludes recursion.

### Names

- **Single assignment:** `PREP`, a classical operation, the root's `START`
  list or a `REQUEST` output list introduces a name. No name is introduced
  twice. `MEAS` turns a quantum name into a classical one.
- **Uses:** an inline block and a `REQUEST` are both uses. A use's input
  list is its `START` list or `ins`; its output list is its `END` list or
  `outs`. A name in both lists continues, and the definition's `START` name
  at that input position must be its `END` name at that output position. A
  name only in the input list ends at the use. A name only in the output
  list is new to the caller.
- **Kinds:** a gate uses a quantum name only while it is quantum. A
  classical name can be read any number of times, as a condition or an
  input.
- **Ending:** within each definition, each quantum name ends exactly once,
  by `MEAS`, a use or the `END` list. Each classical name, including a
  measured one, ends exactly once, by `DISCARD`, `REPORT`, a use or the
  `END` list.
- **Scope:** a definition's records use only its `START` names, the names
  it introduces and the names its uses return.

### Digests

A definition's label `d` is its digest: `sha256:` followed by the SHA-256
of the definition's records as stream text, with `d` omitted from its own
`START` and `END`. Before hashing, `START` names become their positions 0,
1, 2 and so on; introduced names continue the count in order of
introduction. Each nested `START ... END` block becomes the `REQUEST` record
for that use.

Phase records are included in the digest, so identity and minus identity
have different digests. The digest depends on record order. Library
normalisation makes equal constructions emit equal records. Equal digests
then identify a definition across streams, as a standard library needs.
For now a stream contains
every definition it uses; linking against a library can come later.

### Meaning

Replacing each `REQUEST` by its definition's body, with ports rebound and
internal names made fresh, gives a flat straight-line program. That program
is the circuit. A condition decides whether a gate acts, never which record
comes next. Each use contributes all of its body's PHASE records, including
repeated uses of the same definition. On a unitary circuit, evaluating the
flat program gives exactly the circuit's matrix, including global phase,
with output factors in the order specified by the root's `END` list.

`quantum_circuits.stream` checks these rules and computes this meaning;
[README.md](README.md#the-stream) documents it.

### Example

Measurement-based uncomputation of AND, used twice. The inputs `t` and `u`
hold `a AND b` and `b AND c`. Labels in angle brackets are placeholders,
which `assign_digests` replaces with digests.

```text
START <root> (q:a q:b q:c q:t q:u)
START <undo> (q:a q:b q:t)
CLIF 4 t
MEAS t
CZ a b if t
DISCARD t
END <undo> (q:a q:b)
REQUEST <undo> (q:b q:c q:u) (q:b q:c)
END <root> (q:a q:b q:c)
```

`CLIF 4` is H. The `REQUEST` binds ports 0, 1 and 2 to `b`, `c` and `u`.
To compute `<undo>`, the hasher renames `a`, `b` and `t` to 0, 1 and 2.

## Equality and hashing

Identical definitions should have identical digests. Equivalent definitions
need not, because canonicalisation trades against efficiency. Simple
equivalent circuits should share a digest, as `op('TT')` and `S` already
share a stored form. Complex equivalent circuits will likely not.

Local ports allow reuse on different caller wires while preserving
argument roles. A further goal is to give fragments the same canonical
body and digest when they differ only by a permutation of qubit indices.
Canonicalisation must retain the boundary permutations needed to reconnect
each use correctly. It need not delay circuit construction.

The [stream](#stream) gives a digest's encoding. Child digests enter a
parent's, forming a Merkle DAG. Python's `hash()` is not a persistent
identifier, and a topological traversal does not provide canonical graph
labelling.

Different bodies can implement the same operation: moving T through CZ is
one example. Recognising such identities is later transformation work.

## Example: CCZ

CCZ is defined by `CCZ |a,b,c> = (-1)**(a*b*c) |a,b,c>`. It negates
`|111>` and fixes the other computational basis states. Its definition is
independent of the body chosen to implement it.

This body uses six CZ vertices, listed in an order consistent with each
wire.

```text
vertex   0     1     2     3     4     5
wires    b,c   a,c   b,c   a,c   a,b   a,b
```

Each wire meets four vertices and has five segments: one from the input,
three between vertices and one to the output. Their operators are gate
words in execution order:

```text
a:   I    I           I        T           I
b:   I    I           T H      H T^-1 H    H
c:   H    H T^-1 H    H T H    H T^-1 H    H T
```

Seven segments carry one T or T^-1 each.

### Why this body is CCZ

H, CZ, H on a target wire implements CNOT: addition modulo 2, written `^`.
Vertices 0 to 3 add into c; vertices 4 and 5 add into b. Together, these
additions restore the input bits.

T contributes `omega**x` on bit x, where `omega = exp(i*pi/4)`; T^-1
contributes `omega**(-x)`. The seven gates act on a, b, c, a^b, a^c, b^c
and a^b^c, with T^-1 on the pairwise sums. Thus:

```text
a + b + c - (a^b) - (a^c) - (b^c) + (a^b^c) = 4*a*b*c
```

The total factor is `omega**(4*a*b*c)`, which equals `(-1)**(a*b*c)`.

## External tools

Resource estimators translate logical circuits into hardware and time
requirements under a machine model. Those estimates depend on layout,
scheduling, error correction and magic-state supply, not just gate counts.

Rottnest coordinates such a compilation and estimation pipeline. Qualtran
represents algorithms as composable blocks, called bloqs, and supports
[resource counting over their call graph](https://qualtran.readthedocs.io/en/latest/resource_counting/call_graph.html).
Both are possible consumers. Their teams decide whether and how to read
the stream.

### Rottnest research

These notes summarise public code and papers examined on 16 and 17 November
2026. No backend code or adapter was run.

| Tool | Role in the recorded pipeline |
| --- | --- |
| Rottnest | Reads logical circuits, coordinates compilation and reports resource estimates |
| Pandora | Stores circuits in a database and divides them into reusable pieces |
| Cabaliser | Compiles a piece into a graph state and measurement description |
| T scheduler | Synthesises rotations and schedules their T-state resources |

Rottnest divides a circuit into pieces called widgets that fit a machine
register. Cabaliser translates each into a graph state, local Clifford
operations and measurements. A graph state is prepared from `|+>` qubits
by applying CZ along its graph's edges. This graph describes a state; it
is distinct from the wires and CZs of this library's circuits.

Later stages handle layout, scheduling, magic states and code distance.
See [Nguyen et al., Section V](https://arxiv.org/abs/2509.13546) for the
pipeline, [Saadatmand et al.](https://arxiv.org/abs/2406.06015) for the
machine, and [Moflic et al.](https://arxiv.org/abs/2507.20677) for Pandora.

An adapter from the stream to Rottnest would meet four differences:

- **Vocabulary:** Cabaliser accepts basic Cliffords, CNOT, CZ, tagged Z
  rotations and measurement on numbered qubits. Its additional output
  Clifford labels are not accepted as input. It has no preparation
  instruction; every qubit enters a widget as an input.
- **Rotations:** each tagged rotation adds a graph qubit and is synthesised
  later. Expanding it into T gates beforehand changes this representation.
  Angles are in units of pi; precision is run-wide despite the presence of
  per-rotation tolerance fields.
- **Reuse:** START/END markers open and close a cost frame; REQUEST adds a
  finished frame's cost to the current one. The composer does no qubit
  remapping. Markers also end widgets, so call boundaries can affect
  estimates.
- **Semantics:** the parser strips classical control and applies the gate
  unconditionally, and the pipeline decomposes CCZ into T gates.
  Cabaliser conditions only a Pauli, on a qubit measured in the same
  instruction. The stream's other conditioned gates and its classical
  operations have no counterpart.

Sources: [Cabaliser](https://github.com/QSI-BAQS/cabaliser) (`9bc6ed1`),
[rottnest_py](https://github.com/QSI-BAQS/rottnest_py) (`0109b89`),
[t_scheduler](https://github.com/QSI-BAQS/t_scheduler) (`5af6a31`) and
[rottnest_example_executables](https://github.com/QSI-BAQS/rottnest_example_executables)
(`289b3dc`). Private repositories and Pandora's source were not examined.

### Library boundary

Consumers read the stream or inspect circuits directly: ordered ports,
operations and the bindings of their subcircuits, without expanding every
use. An adapter translates either into its consumer's format,
decomposition and call boundaries.

The library and the stream both keep exact phase. A consumer that does not
need phase can omit it in its adapter. The library's semantics remain
independent of consumer limitations. No adapter is implemented yet.

## Implementation order

The remaining work on circuits closes the gaps between what
`Circuit` can express and what the stream can:

- **Classical data and boundaries:** gates conditioned on measurement
  outcomes, `XOR`, `AND`, `NOT` and `REPORT`. A measured result can already
  be discarded instead of returned.

Rotation synthesis and further arithmetic constructors would extend the
current adder and fixed-point example. General equivalence machinery, permutation
canonicalisation and adapters can follow as needed.

## To Do

- **One phase per circuit.** Store a single global phase in `Circuit`,
  with unphased segments, so that circuits differing only in where phase
  sits compare equal.
- **Stream rule tests.** Match each rule-breaking stream in
  `tests/test_stream.py` to the error for the rule it breaks. A case that
  fails for an incidental reason now passes unnoticed.
- **Stream module.** Give `quantum_circuits/stream.py` another design pass.
  Text parsing, checking and expansion could be separate modules.
