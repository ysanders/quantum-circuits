"""Check the Horner reference against the mathematical output grid."""

import unittest
from dataclasses import replace
from fractions import Fraction

from quantum_circuits.arithmetic import FixedPoint, fixed_point_horner_step
from quantum_circuits.stream import (
    Discard, Measure, Port, Prepare, TGate, check_stream, expand, format_stream, parse_stream,
)
from tests import exact_reference as exact
from tests.reversible_reference import apply_flips, bit_flips
from tests.stream_reference import exact_column, run_tiny_stream


def decoded(bits, fmt):
    if fmt.signed and bits & (1 << (fmt.width - 1)):
        bits -= 1 << fmt.width
    return Fraction(bits, 1 << fmt.fractional_bits)


def without_boundaries(circuit):
    # This exposes each scratch wire for a direct zero check, without
    # changing the operations performed before its measurement.
    return replace(circuit, prepared=frozenset(), measured=frozenset(),
                   discarded=frozenset())


class FixedPointHornerTests(unittest.TestCase):
    def test_round_against_exact_output_grid_and_restore_workspace(self):
        cases = [
            (FixedPoint(2, 1, sx), FixedPoint(3, 2, sy), FixedPoint(6, 1, True),
             Fraction(-3, 16))
            for sx in (False, True) for sy in (False, True)
        ]
        cases += [
            # Output precision exceeds that of the exact sum.
            (FixedPoint(1, 0, True), FixedPoint(3, 2, True), FixedPoint(9, 5, True),
             Fraction(1, 8)),
            # Implicit leading fractional zeros, and a negative minimum
            # that rounds to representable zero in an unsigned output.
            (FixedPoint(2, 3), FixedPoint(2, 2), FixedPoint(4, 3), Fraction(-1, 64)),
            # Integer input and output, with half ties on both sides of zero.
            (FixedPoint(3, 0, True), FixedPoint(2, 0), FixedPoint(6, 0, True),
             Fraction(-1, 2)),
            # Offset wider than the product; the rounded output is still exact.
            (FixedPoint(1, 0), FixedPoint(1, 0), FixedPoint(9, 0, True), -129),
            # Coefficient and product already lie on the output grid.
            (FixedPoint(2, 1, True), FixedPoint(2, 1), FixedPoint(6, 2, True),
             Fraction(1, 4)),
        ]
        for x, y, z, coefficient in cases:
            with self.subTest(x=x, y=y, output=z, coefficient=coefficient):
                circuit = fixed_point_horner_step(x, y, z, coefficient)
                gates = bit_flips(without_boundaries(circuit))
                first_output = x.width + y.width
                output_grid = tuple((decoded(k, z), k) for k in range(1 << z.width))
                for a in range(1 << x.width):
                    for b in range(1 << y.width):
                        ideal = coefficient + decoded(a, x) * decoded(b, y)
                        value, encoding = min(output_grid,
                                              key=lambda item: (abs(ideal - item[0]), -item[0]))
                        self.assertLessEqual(abs(value - ideal), Fraction(1, 2 << z.fractional_bits))
                        for initial in (0, (1 << z.width) - 1):
                            preserved = a | (b << x.width)
                            before = preserved | (initial << first_output)
                            after = preserved | ((initial ^ encoding) << first_output)
                            self.assertEqual(apply_flips(gates, before), after, (a, b, initial))

    def test_fit_is_checked_after_rounding(self):
        bit = FixedPoint(1, 0)
        fixed_point_horner_step(bit, bit, bit, Fraction(-1, 2))
        with self.assertRaisesRegex(ValueError, r'range \(1, 2\) does not fit'):
            fixed_point_horner_step(bit, bit, bit, Fraction(1, 2))
        with self.assertRaisesRegex(ValueError, r'range \(-1, 0\) does not fit'):
            fixed_point_horner_step(bit, bit, bit, Fraction(-3, 4))

    def test_invalid_format_or_coefficient(self):
        for args in ((True, 0), (2, 0.5), (2, 0, 1)):
            with self.assertRaises(TypeError):
                FixedPoint(*args)
        for args in ((0, 0), (1, -1)):
            with self.assertRaises(ValueError):
                FixedPoint(*args)
        bit = FixedPoint(1, 0)
        with self.assertRaises(TypeError):
            fixed_point_horner_step(1, bit, bit, 0)
        for coefficient in (0.5, True):
            with self.assertRaises(TypeError):
                fixed_point_horner_step(bit, bit, bit, coefficient)
        with self.assertRaisesRegex(ValueError, 'power-of-two'):
            fixed_point_horner_step(bit, bit, bit, Fraction(1, 3))

    def test_public_boundaries_hierarchy_and_cost(self):
        x, y, z = FixedPoint(2, 1), FixedPoint(3, 2, True), FixedPoint(5, 2, True)
        circuit = fixed_point_horner_step(x, y, z, Fraction(-3, 16))
        self.assertEqual(circuit.input_wires, tuple(range(10)))
        self.assertEqual(circuit.output_wires, tuple(range(10)))
        scratch = frozenset(range(10, 25))
        self.assertEqual(circuit.prepared, scratch)
        self.assertEqual(circuit.measured, scratch)
        self.assertEqual(circuit.discarded, scratch)
        flat = expand(check_stream(circuit.to_stream()))
        prepared = tuple(r.qubit for r in flat.operations if isinstance(r, Prepare))
        measured = tuple(r.qubit for r in flat.operations if isinstance(r, Measure))
        discarded = tuple(r.name for r in flat.operations if isinstance(r, Discard))
        self.assertEqual(len(prepared), 15)
        self.assertCountEqual(measured, prepared)
        self.assertCountEqual(discarded, prepared)
        self.assertEqual(flat.inputs, flat.outputs)
        # Two multiply-add calls reuse one body. Each row is written
        # and cleared using 3 Toffolis each time; adder widths are 6 and 5.
        multiply_calls = [use for use in circuit.vertices if len(use.wires) > 2]
        self.assertEqual(len(multiply_calls), 2)
        self.assertIs(multiply_calls[0].circuit, multiply_calls[1].circuit)
        self.assertEqual(circuit.t_count, 2 * 7 * (2 * 6 + 2 * (5 + 4)))
        self.assertEqual(circuit.t_count, sum(isinstance(r, TGate) for r in flat.operations))

    def test_tiny_public_stream_for_every_target_seed(self):
        signed_bit, bit = FixedPoint(1, 0, True), FixedPoint(1, 0)
        signed_pair = FixedPoint(2, 0, True)
        circuit = fixed_point_horner_step(signed_bit, bit, signed_pair, -1)
        records = parse_stream(format_stream(circuit.to_stream()))
        flat = expand(check_stream(records))
        self.assertEqual(flat.inputs, tuple(Port('q', str(i)) for i in range(4)))
        self.assertEqual(flat.outputs, flat.inputs)
        prepared = {r.qubit for r in flat.operations if isinstance(r, Prepare)}
        self.assertEqual(len(prepared), 7)

        # -1 + x*y gives -1 (11) except when x=-1 and y=1, then -2 (10).
        # Checking 01 and 10 as target seeds also rules out a pre-XOR swap.
        for operands, encoding in enumerate((0b11, 0b11, 0b11, 0b10)):
            for seed in range(4):
                with self.subTest(operands=operands, seed=seed):
                    state, discarded = run_tiny_stream(flat, operands | (seed << 2))
                    self.assertEqual(state, {operands | ((seed ^ encoding) << 2): exact.ONE})
                    self.assertEqual(discarded, dict.fromkeys(prepared, 0))

    def test_exact_full_stream_column_with_negative_result(self):
        signed_bit, bit = FixedPoint(1, 0, True), FixedPoint(1, 0)
        circuit = fixed_point_horner_step(signed_bit, bit, signed_bit, 0)
        flat = expand(check_stream(without_boundaries(circuit).to_stream()))
        expected = [exact.ZERO] * (1 << circuit.wire_count)
        expected[7] = exact.ONE  # |x=-1, y=1, z=0> -> |x=-1, y=1, z=-1>
        self.assertEqual(exact_column(flat, 3), tuple(expected))


if __name__ == '__main__':
    unittest.main()
