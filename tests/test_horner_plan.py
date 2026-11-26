"""The classical plan must precede and fit the arithmetic it specifies."""

import unittest
from dataclasses import FrozenInstanceError
from fractions import Fraction
from unittest.mock import patch

from examples.exact_horner import build_example
from quantum_circuits.arithmetic import FixedPoint, fixed_point_horner_step
from quantum_circuits.horner import plan_exact_horner
from quantum_circuits.stream import check_stream, expand, format_stream, parse_stream
from tests import exact_reference as exact
from tests.test_fixed_point_horner import run_tiny_stream


class ExactHornerPlanTests(unittest.TestCase):
    def test_explicit_compatible_formats_before_any_gates(self):
        x = FixedPoint(2, 2)
        with patch('quantum_circuits.arithmetic._compose', side_effect=AssertionError):
            plan = plan_exact_horner(x, (-1, 1, 0))
        self.assertEqual(plan.input_format, x)
        self.assertEqual(tuple(s.format for s in plan.stages),
                         (FixedPoint(1, 0, True), FixedPoint(3, 2), FixedPoint(5, 4)))
        self.assertEqual(tuple(s.integer_bounds for s in plan.stages),
                         ((-1, -1), (1, 4), (0, 21)))
        self.assertEqual(plan.output_format, plan.stages[-1].format)
        with self.assertRaises(FrozenInstanceError):
            plan.stages[-1].coefficient = 1
        # True x(1-x) is smaller, but widening preserves the independently
        # callable step's guard for all bit strings on its input ports.
        with self.assertRaisesRegex(ValueError, 'does not fit'):
            fixed_point_horner_step(x, plan.stages[1].format, FixedPoint(3, 4), 0)

    def test_exact_polynomial_through_the_existing_step_and_checked_stream(self):
        x = FixedPoint(2, 2)
        plan = plan_exact_horner(x, (-1, 1, 0))
        circuit = build_example(plan)
        self.assertEqual(len(circuit.inputs), x.width)
        self.assertEqual(len(circuit.outputs), x.width + plan.output_format.width)
        flat = expand(check_stream(parse_stream(format_stream(circuit.to_stream()))))
        for code in range(1 << x.width):
            value = Fraction(code, 1 << x.fractional_bits)
            result = (1 << plan.output_format.fractional_bits) * value * (1 - value)
            self.assertEqual(result.denominator, 1)
            state, discarded = run_tiny_stream(flat, code)
            self.assertEqual(state, {code | (int(result) << x.width): exact.ONE})
            self.assertEqual(len(discarded), len(circuit.discarded))
            self.assertEqual(set(discarded.values()), {0})

    def test_signed_and_unsigned_stage_bounds(self):
        for x in (FixedPoint(3, 0), FixedPoint(3, 2, True), FixedPoint(2, 4, True)):
            for coefficients in ((-4,), (0,), (4, 0, -9, 2), (-4, 0, 3), (0, 0, 1)):
                plan = plan_exact_horner(x, coefficients)
                self.assertEqual(tuple(s.coefficient for s in plan.stages), coefficients)
                for k, stage in enumerate(plan.stages):
                    with self.subTest(x=x, coefficients=coefficients, stage=k):
                        f = stage.format.fractional_bits
                        self.assertEqual(f, k * x.fractional_bits)
                        lo, hi = stage.integer_bounds
                        min_format, max_format = stage.format.integer_bounds
                        self.assertLessEqual(min_format, lo)
                        self.assertLessEqual(hi, max_format)
                        for code in range(x.integer_bounds[0], x.integer_bounds[1] + 1):
                            value = Fraction(code, 1 << x.fractional_bits)
                            partial = sum(c * value**(k-i)
                                          for i, c in enumerate(coefficients[:k+1]))
                            scaled = partial * (1 << f)
                            self.assertEqual(scaled.denominator, 1)
                            self.assertLessEqual(lo, scaled)
                            self.assertLessEqual(scaled, hi)
                        if k:
                            previous = plan.stages[k-1].format
                            fixed_point_horner_step(x, previous, stage.format,
                                                     stage.coefficient)

    def test_large_input_does_not_need_input_enumeration(self):
        x = FixedPoint(256, 128)
        plan = plan_exact_horner(x, (1,) + (0,) * 20)
        self.assertEqual(plan.output_format, FixedPoint(5120, 2560))

    def test_reject_invalid_coefficients_and_input(self):
        x = FixedPoint(2, 1)
        with self.assertRaisesRegex(ValueError, 'constant'):
            plan_exact_horner(x, ())
        for coefficients in ([1, 2], (1.0,), (True,), (Fraction(1),)):
            with self.subTest(coefficients=coefficients), self.assertRaisesRegex(TypeError, 'integers'):
                plan_exact_horner(x, coefficients)
        with self.assertRaisesRegex(TypeError, 'FixedPoint'):
            plan_exact_horner(2, (1,))


if __name__ == '__main__':
    unittest.main()
