"""Stored vertex order and structural equality of authored circuits."""

import unittest
from dataclasses import replace
from unittest.mock import patch

from examples.controlled_s import repeat_by_doubling
from quantum_circuits import Circuit, I, T, Use, WireOp, op
from quantum_circuits.reversible import CNOT


class StoredOrderTests(unittest.TestCase):
    def test_constructor_requires_stored_order(self) -> None:
        segments = ((I, I), (I, I), (I, I), (I, I))
        Circuit(segments, ((0, 1), (2, 3)))
        with self.assertRaises(ValueError):
            Circuit(segments, ((2, 3), (0, 1)))

    def test_constructor_rejects_inconsistent_values(self) -> None:
        cases = {
            'too few segments': lambda: Circuit(((I,), (I, I)), ((0, 1),)),
            'pair out of order': lambda: Circuit(((I, I), (I, I)), ((1, 0),)),
            'missing wire': lambda: Circuit(((I, I), (I, I)), ((0, 2),)),
            'prepared wire out of range': lambda: Circuit(((I,),), (), frozenset({1})),
        }
        for description, attempt in cases.items():
            with self.subTest(description), self.assertRaises(ValueError):
                attempt()
        with self.assertRaises(TypeError):
            Circuit(((I,),), (), {0})


class StructuralEqualityTests(unittest.TestCase):
    def test_sharing_is_optional_but_bindings_are_ordered(self):
        wires = (0, 1)
        segments = ((I, I, I), (I, I, I))
        shared = Circuit(segments, (Use(CNOT, wires), Use(CNOT, wires)))
        copied = Circuit(segments, (Use(replace(CNOT), wires), Use(replace(CNOT), wires)))
        self.assertEqual(shared, copied)
        self.assertEqual({shared: 'two calls'}[copied], 'two calls')

        reversed_binding = Circuit(segments, (Use(CNOT, wires), Use(CNOT, (1, 0))))
        self.assertNotEqual(shared, reversed_binding)

    def test_nested_phase_and_authored_boundaries_matter(self):
        plain = Circuit(((I,),))
        phased = Circuit(((op(phase=1),),))
        wire = frozenset({0})
        measured = replace(plain, measured=wire)
        pairs = (
            (plain, phased),
            (plain, replace(plain, prepared=wire)),
            (plain, measured),
            (measured, replace(measured, discarded=wire)),
            (plain, replace(plain, output_order=(0,))),
            (CNOT, replace(CNOT, output_order=(1, 0))),
        )
        for left, right in pairs:
            with self.subTest(left=left, right=right):
                self.assertNotEqual(left, right)
        self.assertNotEqual(repeat_by_doubling(plain, 3), repeat_by_doubling(phased, 3))

    def test_child_hash_collision_preserves_inequality(self):
        class CollidingOp(WireOp):
            def __hash__(self):
                return 0

        first = repeat_by_doubling(Circuit(((CollidingOp(I.initial),),)), 2)
        second = repeat_by_doubling(Circuit(((CollidingOp(I.initial, 'z'),),)), 2)
        self.assertEqual(hash(first), hash(second))
        self.assertNotEqual(first, second)

    def test_deep_independent_chains_compare_and_hash(self):
        def chain(gate):
            circuit = Circuit(((gate,),))
            for _ in range(1100):
                circuit = Circuit(((I, I),), (Use(circuit, (0,)),))
            return circuit

        left = chain(T)
        right = chain(T)
        self.assertEqual(left, right)
        self.assertEqual(hash(left), hash(right))
        self.assertNotEqual(left, chain(I))

    def test_repeated_doubling_visits_stored_uses(self):
        levels = 40
        left = repeat_by_doubling(Circuit(((T,),)), levels)
        right = repeat_by_doubling(Circuit(((T,),)), levels)
        # Count reads of the child at each use. Fail early if a traversal
        # follows the exponentially many paths through these two small DAGs.
        child_slot = Use.circuit
        reads = 0

        def read_child(use):
            nonlocal reads
            reads += 1
            if reads > 40 * levels:
                self.fail('comparison and hashing repeatedly descended into shared children')
            return child_slot.__get__(use)

        with patch.object(Use, 'circuit', property(read_child)):
            self.assertEqual(left, right)
            self.assertEqual(hash(left), hash(right))


if __name__ == '__main__':
    unittest.main()
