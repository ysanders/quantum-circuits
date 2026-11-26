# Quantum circuits

This codebase is written entirely for me.

Use it if you like it.

## What this is

This is my library for writing testable reference implementations of quantum algorithms so I can check that different implementations of the same routine are correct and compare what they cost.

A circuit can use other circuits as subcircuits. Reusing a subcircuit
keeps one authored body, and consumers can inspect it without expanding
its uses. [DESIGN.md](DESIGN.md) explains the model and its uses, including
polynomial evaluation and possible extractors to other libraries.

Today the package provides the exact single-qubit Clifford+T algebra that
labels wire segments: composition, inverses, integer powers and H/S/T
output with the minimum T count. Operators have unique stored forms,
including phase, for exact equality and hashing.

A `Circuit` holds wires that meet at CZ vertices or subcircuit uses. A
wire can start by preparing `|0>` and end with a measurement in the
computational basis.

`quantum_circuits.stream` parses, checks and expands the stream: the text
format that gives a circuit's operational semantics.

The arithmetic module builds a Cuccaro adder, a full-product fixed-point
Horner step, and two six-bit examples. The circuit API does not yet express
classical feed-forward or synthesise rotations. The older circuit prototype
remains in Git history.

The package and its tests use only the Python standard library.

[Current API](#current-api) · [Development](#development) ·
[Circuit design](DESIGN.md)

## Current API

The package exports `Clif`, `WireOp`, `op`, `Circuit`, `Use`
and the gate constants `I`, `X`, `Y`, `Z`, `H`, `S` and `T`.

### Exact operators on one qubit

A `WireOp` is an immutable, exact one-qubit Clifford+T operator, including
phase. Its constructor is `WireOp(initial: Clif, axes: str = '')`.

- `initial` is a Clifford gate, held as a `Clif`. It acts first.
- `axes` contains x, y and z, each denoting a T gate about that axis.
  They act from left to right, with no equal adjacent letters.

In matrix order:

```text
WireOp(C, 'xyz') = T_z T_y T_x C
T_z = diag(1, exp(i*pi/4))
T_x = H T_z H
T_y = S H T_z H S^-1
```

`op(*parts, phase=0)` builds a `WireOp` from strings, `Clif` values and
`WireOp` values, in execution order. Strings accept I, X, Y, Z, H, S and T;
whitespace is ignored. The integer `phase` multiplies the result by
`exp(i*pi/4)**phase` and is reduced modulo eight. The package's gate
constants are `WireOp` values.

```python
from quantum_circuits import Clif, H, I, S, T, op

assert op("HS") == S @ H
assert op(Clif.from_word("HS")) == S @ H
assert op("TT") == S
assert T.inverse() @ T == I
assert T ** 8 == I
assert (H @ S) ** 3 == op(phase=1)
assert not op(phase=1).is_identity

u = op("HTSHT")
word = "".join(u.iter_gates())
assert op(word) == u
assert word.count("T") == u.t_count
```

| Interface | What it gives |
| --- | --- |
| `u.initial`, `u.axes` | The two stored fields. They cannot be changed |
| `a @ b` | The matrix product. It applies b and then a |
| `u.inverse()` | The exact inverse |
| `u ** n` | An integer power. Zero and negative powers work |
| `u.t_count` | The fewest T gates that any word for this operator can have |
| `u.is_clifford`, `u.is_identity` | Exact tests. They take the phase into account |
| `u.phase` | The power of `exp(i*pi/4)` in the stored form, modulo eight |
| `u.unphased()` | The operator divided by `exp(i*pi/4)**u.phase` |
| `u.iter_gates()` | A word in H, S and T, in the order the gates act. It has exactly `t_count` T gates. Each run of H and S is a shortest word for its Clifford gate |
| Equality and hashing | Two operators are equal when their stored fields are equal |
| `repr(u)` | Python code that evaluates to `u` |

`WireOp(...)` requires fields already in canonical form; use `op` to
reduce arbitrary words. Reduction uses finite tables and exact integer
arithmetic. Uniqueness and minimal T count follow from
[Giles and Selinger, Proposition 8.2](https://www.mscs.dal.ca/~selinger/papers/ma-remarks.pdf).
The emitted word need not minimise the total H and S count.

For a long word, pass all the parts to one call of `op`. Building the
operator one `@` at a time copies the growing string each time.

### Clifford values

A `Clif` is an exact Clifford gate on one qubit, phase included.
`Clif(frame, phase=0)` stands for the matrix
`omega**phase * P[pauli] * R[rep]`. Here `omega = exp(i*pi/4)` and
`frame = 4*rep + pauli`. `P` is the list `(I, X, Y, Z)`. `R` is the list
`(I, H, S, HS, SH, HSH)`, with each product written in matrix order. There
are 24 frames and eight phases, which gives 192 values.

`Clif.from_word(word, phase=0)` builds a `Clif` from a word. The letters act
in the order written. The word may contain I, X, Y, Z, H and S. Spaces are
ignored. The result is multiplied by `omega**phase`.

`op(c)` turns a `Clif` into a `WireOp`. The module
`quantum_circuits.clifford` defines its own constants `I`, `X`, `Y`, `Z`,
`H` and `S`. Those are `Clif` values. The constants exported by the package
are `WireOp` values.

A `Clif` supports `@` for the matrix product, `inverse()` and `is_identity`.
Its fields `frame`, `phase`, `rep` and `pauli` are read-only. Equality and
hashing include the phase. `repr` gives Python code that evaluates to the
value.

### Circuits

A circuit stores `segments[w]`, the operators on wire `w` before, between
and after its vertices. A vertex is a CZ wire pair `(a, b)` with `a < b`
or a `Use(child, wires)`. Vertices follow the fixed order in
[DESIGN.md](DESIGN.md#segments-and-cz-vertices).

`Use(child, wires)` binds child wire `i` to caller wire `wires[i]`.
The indices must be distinct. The child is unchanged and can be used
again, with the same or different bindings. For example:

```python
from quantum_circuits import Circuit, H, I, Use

# Child wire 0 is the control; child wire 1 is the target.
cnot = Circuit(((I, I), (H, H)), ((0, 1),))
# Apply that child with caller wire 1 controlling caller wire 0.
reversed_cnot = Circuit(((I, I), (I, I)), (Use(cnot, (1, 0)),))
assert reversed_cnot.t_count == 0
```

`Circuit(..., output_order=(...))` specifies which wire each output port
returns, in port order. List every wire that is not discarded exactly once.
It does not move states, change input order or add gates. This expresses
the bit reversal at the end of a QFT when only the order of the returned
wires matters.

```python
from quantum_circuits import Circuit, I, T, Use

child = Circuit(((T,), (I,)), output_order=(1, 0))
call = Use(child, (3, 1))
assert call.output_wires == (1, 3)       # the child applies T to wire 3
assert call.output_wires[::-1] == (3, 1)  # use another order in the caller
```

The child declares its own output order. A caller can use the returned
wire indices in either order without defining another child. That does
not change the child's declared interface.

Preparation starts a qubit; measurement ends it and leaves a classical bit
at the same name. Mark a measured wire `discarded` to end the bit too:

```python
from quantum_circuits import Circuit, I

# Wire 0 is data. Wire 1 is scratch that starts and finishes in |0>.
scratch = frozenset({1})
circuit = Circuit(((I,), (I,)), prepared=scratch,
                  measured=scratch, discarded=scratch)
assert circuit.input_wires == circuit.output_wires == (0,)
```

`prepared`, `measured` and `discarded` are frozensets of wire indices.
The inputs are the wires not in `prepared`, in wire order. Of the wires
returned, each measured wire returns its bit; the others return qubits.
`input_wires` and `output_wires` give the indices; `inputs` and `outputs`
give their kinds. Discard does not prove scratch was clean before measurement.

If a child prepares a wire, the caller marks it prepared and leaves the
preceding segment equal to `I`. If a child measures a wire, the caller
marks it measured and leaves the following segment equal to `I`; no later
vertex may use it. If the child discards the bit, the caller must mark it
discarded as well. The caller may also discard a bit the child returned.
Classical feed-forward is not yet supported by `Circuit`.

`to_stream(names=None)` returns checked records. The names are given in
wire-index order and default to `q0`, `q1` and so on. A definition is inline
at its first use; later uses refer to it by digest. Each definition
keeps its own exact phase in a `PHASE k` record before END if its
scalar is not 1. Every use contributes that phase.

`Circuit.t_count` counts the T gates of the authored decomposition,
including every use. It visits each reachable circuit object once
and does not expand uses. The count need not be minimal. Run
`python3 -m examples.controlled_s` for two controlled-S implementations
with a clean scratch wire (3 and 14 T gates) and a repeated example with
over a trillion T gates.

`quantum_circuits.circuit.lower_operator(u, qubit)` gives the stream
records for one operator, including phase. CLIF and T records alternate,
with at most one CLIF between T gates and exactly `u.t_count` T gates.
A final PHASE record carries any scalar contributed by the decomposition.
It includes the phases of the Clifford runs, not just `u.phase`.

### Fixed-point arithmetic

`cuccaro_adder(n)` adds two unsigned `n`-bit registers using the
[ripple-carry adder of Cuccaro et al.](https://arxiv.org/abs/quant-ph/0410184).
Its wires hold `a`, `b`, then one carry bit `c`. It replaces `b` with
`(a + b + c) mod 2**n` and leaves `a` and `c` unchanged. All registers
in this module list the least significant bit first.

`fixed_point_horner_step(x, y, output, coefficient)` computes
`coefficient + x*y` exactly before rounding once to the output grid. The
formats independently set register width, fractional bits and whether
the encoding is signed two's complement. Supply the coefficient as an
`int` or `Fraction` with a power-of-two denominator. The circuit rounds
to nearest, with ties toward positive infinity (also for negative values).

Supply three registers in order `x, y, z`, with `z` initially zero. The
circuit keeps both inputs, writes the result into `z`, and clears its work
qubits before measuring and discarding them. On a nonzero `z` it XORs the
result bit string into it. The constructor rejects an output format that
cannot hold every rounded result over both full input formats. It does
not wrap or saturate.

```python
from fractions import Fraction
from quantum_circuits.arithmetic import FixedPoint, fixed_point_horner_step

x = FixedPoint(2, 1)                 # unsigned, step 1/2
y = FixedPoint(3, 2, signed=True)    # two's complement, step 1/4
output = FixedPoint(5, 2, signed=True)
step = fixed_point_horner_step(x, y, output, Fraction(-3, 16))
assert step.input_wires == step.output_wires == tuple(range(10))
assert step.t_count == 420
assert len(step.prepared) == 15
```

For example, this maps `x = 3/2, y = -3/4` to `z = -5/4`. The exact
value is `-21/16`; the output error is `1/16`. The example's counts
describe this circuit, not a minimum or a hardware estimate.

Use `quantum_circuits.horner.plan_exact_horner` to size the value registers
of an exact Horner chain before building any steps. Give it a
`FixedPoint` input format and a tuple of integer coefficients from
highest power to constant. The plan lists the initial constant and every
subsequent stage in order, with its coefficient, format and bounds on the
decoded integer stored at that scale.

```python
from quantum_circuits.arithmetic import FixedPoint
from quantum_circuits.horner import plan_exact_horner

plan = plan_exact_horner(FixedPoint(2, 2), (-1, 1, 0))  # x(1 - x)
assert plan.output_format == FixedPoint(5, 4)
assert tuple(s.format.width for s in plan.stages) == (1, 3, 5)
```

The plan uses the full ranges of both input formats at each step, so it
works with the existing step without assuming a narrower input range.
It need not use the fewest bits. It does not allocate scratch or decide
when to uncompute each stage. Run `python3 -m examples.exact_horner` to
see this example's plan and circuit count.

`horner_step()` computes one particular step: `z = 1 + x*y`, rounded
to the nearest multiple of 1/32, rounding ties up. The caller supplies
three six-bit registers `x, y, z` in that order, with five fractional bits.
The promised ranges are `0 ≤ x ≤ 1/4`, `1 ≤ y ≤ 5/4`, and `z = 0`.
This is not a general polynomial evaluator.

```python
from quantum_circuits.arithmetic import horner_step

step = horner_step()
assert step.input_wires == step.output_wires == tuple(range(18))
assert step.t_count == 2856
```

The circuit restores all 25 work qubits to zero before measuring them
and discarding the outcomes.

`hrs_horner_step()` uses the same input and output registers. It follows
[Häner, Roetteler and Svore, Appendix A](https://arxiv.org/pdf/1805.12445#page=6):
truncate each shifted row before adding it to the output, rather than
holding the full product. The circuit needs only seven work qubits, but it
can lose precision at every addition.

| Decomposition | Logical T gates | Work qubits | Largest absolute error on the promised domain |
| --- | ---: | ---: | ---: |
| Full product, then round | 2,856 | 25 | 1/64 |
| Truncate each row first | 714 | 7 | 49/1024 |

The second circuit is cheaper but does not meet the first circuit’s 1/64
bound. The table gives counts for these Cuccaro-based implementations, not
the original paper's Toffoli estimates. Use `python3 -m examples.hrs_horner`
to build and count both.

For other unsigned formats, `hrs_multiply_add(width, fractional_bits)`
adds this pre-truncated product into an existing accumulator. The wire
order is `x, y, z, work, carry`. Each register has `width` qubits and the
last carry bit is separate. The caller supplies zero work and carry
and gets them back as zero. The result wraps at the given width.
See [the arithmetic example](DESIGN.md#arithmetic-example) for the exact
encoded operation.

### The stream

`quantum_circuits.stream` reads, checks and expands the text format in
[DESIGN.md](DESIGN.md#stream). The package does not re-export it.

- `parse_stream(text)` turns stream text into a tuple of records. It checks
  the format, not the rules.
- `format_stream(records)` writes records as stream text.
- `assign_digests(records)` replaces placeholder labels with digests and
  checks every other rule.
- `check_stream(records)` checks every rule, including that each label is
  its definition's digest. It returns a `Program`, which holds each
  `Definition` in canonical form, in the order they end, root last.
- `expand(program)` replaces every use by its definition's body. It returns
  a `FlatCircuit` of operation records, named 0, 1, 2 and so on.

A stream that breaks the format or a rule raises `StreamError`, a
`ValueError` that names the offending line or record. Records are frozen
dataclasses: `Phase`, `CliffordGate`, `TGate`, `CZGate`, `Prepare`, `Measure`,
`ClassicalOp`, `Discard`, `Report`, `Start`, `End` and `Request`. Name lists
hold `Port(kind, name)` values, with kind `QUANTUM` (`'q'`) or `CLASSICAL`
(`'c'`).

`Phase(k)` represents `PHASE k`, an unconditional scalar with no wire
operand. It requires an integer from 0 to 7. Phase records enter definition
digests and are retained at every use when a program is expanded. In
particular, identity and minus identity have different stream digests.

```python
from quantum_circuits.stream import (
    assign_digests, check_stream, expand, format_stream, parse_stream,
)

text = (
    "START <root> (q:x)\n"
    "START <work> (q:x)\n"
    "PREP w\n"
    "CZ x w\n"
    "MEAS w\n"
    "DISCARD w\n"
    "END <work> (q:x)\n"
    "REQUEST <work> (q:x) (q:x)\n"
    "END <root> (q:x)\n"
)
program = check_stream(assign_digests(parse_stream(text)))
assert len(program.definitions) == 2
flat = expand(program)
assert format_stream(flat.operations).splitlines()[4:6] == ["PREP 2", "CZ 0 2"]
```

## Development

Use Python 3.10 or later. Run these from the project root.

```sh
python3 -m examples.basic
python3 -m examples.controlled_s
python3 -m examples.hrs_horner
python3 -m unittest discover -v
python3 tools/generate_clifford_tables.py --check
```

For use from another project, optionally install in editable mode:

```sh
python3 -m pip install -e .
```

### What the tests check

- All 36,864 Clifford products against independent matrices, and
  associativity for every triple of frames.
- Distinctness of the 8,832 stored forms with up to four T gates, and
  minimal T counts against an exact matrix lower bound up to six T gates.
- Words, phases, inverses, powers, H/S/T output, input validation, hashing
  and reduction of a long word without recursion.
- Circuits in `tests/test_circuit.py`: the stored CZ order.
  `tests/test_subcircuits.py` tests ordered use bindings and returns, exact phase,
  preparation and measurement across uses, and non-expanding T counts.
  It checks two controlled-S decompositions against the same exact
  clean-scratch requirement for every data basis input.
- All 81 promised Horner input pairs against an independent nearest-point
  calculation, including all work bits before measurement. The test verifies
  each elementary bit flip by its exact matrix (including phase), then follows
  their actual wiring. It also checks modular addition and pre-truncated
  multiply-add for widths 1 to 4, as well as the cheaper Horner step’s
  worst-case error and restoration of workspace.
- The lowering of every operator with at most three T gates, against
  independent exact matrices including phase, in `tests/test_lowering.py`.
- The stream in `tests/test_stream.py`: text round trips, a digest computed
  independently from DESIGN.md's encoding, digests that ignore names,
  expansion with fresh names and phase at every use, and one stream breaking
  each rule.

The exact matrix reference shares basic scalar arithmetic with the table
generator, but uses neither runtime tables nor reduction code. A separate
reference uses floating-point complex matrices. The matrix checks are
bounded. The general single-qubit normal-form guarantee rests on the
theorem cited above.

### Generated tables

`quantum_circuits/_clifford_tables.py` is generated. Do not edit its
entries. Change the generator, regenerate with
`python3 tools/generate_clifford_tables.py`, and then verify with `--check`.

### Style of the code

Use direct, conventional Python with explicit invariants and local mutation
where it clarifies an algorithm. [AGENTS.md](AGENTS.md) gives the full
working rules. The table generator separates exact arithmetic, table
construction and source output; it finds shortest H/S words by breadth-first
search.

### Where things are

| Location | What it holds |
| --- | --- |
| `quantum_circuits/clifford.py` | Exact Clifford values and their products |
| `quantum_circuits/operators.py` | Exact Clifford+T values, their reduction, and their output as gates |
| `quantum_circuits/_clifford_tables.py` | The generated finite tables |
| `quantum_circuits/circuit.py` | Circuits of intersecting wires and their lowering to the stream |
| `quantum_circuits/arithmetic.py`, `reversible.py` | Cuccaro addition, fixed-point Horner steps and their reversible gates |
| `quantum_circuits/stream.py` | Stream records, text, checker, digests and expansion |
| `tools/generate_clifford_tables.py` | The exact, reproducible table generator |
| `tests/test_clifford.py`, `tests/test_operators.py` | Tests of the algebra and the public interface |
| `tests/test_circuit.py`, `tests/test_subcircuits.py` | Tests of stored order, bindings, exact contracts and hierarchical counts |
| `tests/test_lowering.py` | Tests of lowering operators to stream records |
| `tests/test_stream.py` | Tests of the stream format, rules and expansion |
| `tests/exact_reference.py`, `tests/reference.py` | The exact and the numerical reference matrices |
| `examples/basic.py`, `examples/controlled_s.py` | Runnable algebra, subcircuit and counting examples |
| `DESIGN.md` | Purpose, circuit model, the stream, arithmetic use case and external-tool context |
