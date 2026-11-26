"""Check the exact bit permutation and the numerical error separately."""

import unittest
from dataclasses import replace
from fractions import Fraction

from quantum_circuits.arithmetic import cuccaro_adder, horner_step
from quantum_circuits.reversible import CNOT, NOT, TOFFOLI
from quantum_circuits.stream import Discard, Measure, Prepare, Request, TGate, check_stream, expand
from tests import exact_reference as exact
from tests.test_subcircuits import exact_column


def bit_flips(circuit):
    """Read the actual checked circuit, stopping at exactly verified gates.

    Every non-leaf operation must call a subcircuit. A phase record, a
    reordered result, or any unknown primitive cannot silently pass as a
    classical gate. The first wires of each certified leaf are the controls.
    """
    program = check_stream(circuit.to_stream())
    definitions = {d.digest: d for d in program.definitions}
    leaves = {check_stream(g.to_stream()).root.digest for g in (NOT, CNOT, TOFFOLI)}

    def visit(definition, wires):
        if definition.outputs != definition.inputs:
            raise ValueError('expected wires returned in their original order')
        if definition.digest in leaves:
            yield sum(1 << wire for wire in wires[:-1]), 1 << wires[-1]
            return
        names = {port.name: wire for port, wire in zip(definition.inputs, wires)}
        for call in definition.body:
            if not isinstance(call, Request) or call.outputs != call.inputs:
                raise ValueError('expected an unconditional call on unchanged wires')
            arguments = tuple(names[p.name] for p in call.inputs)
            yield from visit(definitions[call.label], arguments)

    return tuple(visit(program.root, tuple(range(len(program.root.inputs)))))


def apply_flips(gates, bits):
    for controls, target in gates:
        if bits & controls == controls:
            bits ^= target
    return bits


class ArithmeticTests(unittest.TestCase):
    def test_exact_low_level_gates_including_phase(self):
        for gate in (NOT, CNOT, TOFFOLI):
            flat = expand(check_stream(gate.to_stream()))
            target = 1 << (gate.wire_count - 1)
            controls = target - 1
            for bits in range(2 * target):
                expected = [exact.ZERO] * (2 * target)
                out = bits ^ target if bits & controls == controls else bits
                expected[out] = exact.ONE  # not just unit magnitude
                self.assertEqual(exact_column(flat, bits), tuple(expected))

    def test_cuccaro_modular_addition_and_carry_restoration(self):
        for width in range(1, 5):
            gates = bit_flips(cuccaro_adder(width))
            modulus = 1 << width
            for a in range(modulus):
                for b in range(modulus):
                    for carry in (0, 1):
                        before = a + (b << width) + (carry << (2 * width))
                        result = (a + b + carry) % modulus
                        after = a + (result << width) + (carry << (2 * width))
                        self.assertEqual(apply_flips(gates, before), after)

    def test_invalid_adder_width(self):
        for width in (0, -1):
            with self.assertRaises(ValueError):
                cuccaro_adder(width)
        for width in (True, 2.5):
            with self.assertRaises(TypeError):
                cuccaro_adder(width)

    def test_horner_rounding_and_clean_workspace(self):
        # Expose the very same circuit's scratch immediately before its
        # destructive measurements. A dirty bit is now a wrong output.
        circuit = replace(horner_step(), prepared=frozenset(), measured=frozenset(),
                          discarded=frozenset())
        gates = bit_flips(circuit)
        worst_error = Fraction(0)
        for x in range(9):
            for y in range(32, 41):
                ideal = 1 + Fraction(x * y, 32**2)
                # Independent definition of nearest: search the output grid;
                # on a tie prefer the higher encoding.
                result = min(range(64), key=lambda z: (abs(Fraction(z, 32) - ideal), -z))
                worst_error = max(worst_error, abs(Fraction(result, 32) - ideal))
                for z in (0, 45):
                    bits = x | (y << 6) | (z << 12)
                    expected = x | (y << 6) | ((z ^ result) << 12)
                    self.assertEqual(apply_flips(gates, bits), expected, (x, y, z))
        self.assertEqual(worst_error, Fraction(1, 64))
        # Every accepted basis input has amplitude +1 and leaves the same
        # all-zero scratch. Linearity extends the map to their superpositions.

    def test_public_horner_boundary_and_t_count(self):
        step = horner_step()
        self.assertEqual(step.input_wires, tuple(range(18)))
        self.assertEqual(step.output_wires, tuple(range(18)))
        scratch = frozenset(range(18, 43))
        self.assertEqual(step.prepared, scratch)
        self.assertEqual(step.measured, scratch)
        self.assertEqual(step.discarded, scratch)
        program = check_stream(step.to_stream())
        flat = expand(program)
        prepared = tuple(r.qubit for r in flat.operations if isinstance(r, Prepare))
        measured = tuple(r.qubit for r in flat.operations if isinstance(r, Measure))
        discarded = tuple(r.name for r in flat.operations if isinstance(r, Discard))
        self.assertEqual(len(prepared), 25)
        self.assertCountEqual(measured, prepared)
        self.assertCountEqual(discarded, prepared)
        self.assertEqual(flat.outputs, flat.inputs)
        # Six rows, done twice. A row needs twelve Toffolis to write/erase
        # its six partial products and 2*(12-1) more in the 12-bit adder.
        self.assertEqual(step.t_count, 2 * 6 * (12 + 2 * 11) * 7)
        self.assertEqual(step.t_count, sum(isinstance(r, TGate) for r in flat.operations))


if __name__ == '__main__':
    unittest.main()
