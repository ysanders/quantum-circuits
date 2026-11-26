"""Exercise authored uses through lowering, checking and small exact validation."""

import unittest

from examples.controlled_s import controlled_s_implementations, repeat_by_doubling
from quantum_circuits import Circuit, H, I, T, Use, op
from quantum_circuits.stream import (
    CliffordGate, CZGate, FlatCircuit, Measure, Phase, Port, Prepare, Request,
    TGate, check_stream, expand, format_stream, parse_stream,
)
from tests import exact_reference as exact


def exact_column(flat: FlatCircuit, basis: int) -> tuple[exact.Scalar, ...]:
    """Apply a small unconditional unitary stream to one basis vector exactly.

    The first port is the low bit of the basis index. Keep every amplitude,
    not just the observed output label, so phase errors are visible.
    """
    bit_masks = {port.name: 1 << position for position, port in enumerate(flat.inputs)}
    state = [exact.ZERO] * (1 << len(bit_masks))
    state[basis] = exact.ONE
    for record in flat.operations:
        if isinstance(record, Phase):
            phase = exact.PHASES[record.exponent]
            state = [exact.multiply_scalars(phase, value) for value in state]
        elif isinstance(record, CZGate) and record.condition is None:
            both = bit_masks[record.first] | bit_masks[record.second]
            for index in range(len(state)):
                if index & both == both:
                    state[index] = exact.negate_scalar(state[index])
        elif isinstance(record, (CliffordGate, TGate)) and record.condition is None:
            matrix = exact.FRAMES[record.frame] if isinstance(record, CliffordGate) else exact.T
            a, b, c, d = matrix
            mask = bit_masks[record.qubit]
            for low in range(len(state)):
                if not low & mask:
                    high = low | mask
                    x, y = state[low], state[high]
                    state[low] = exact.add_scalars(
                        exact.multiply_scalars(a, x), exact.multiply_scalars(b, y))
                    state[high] = exact.add_scalars(
                        exact.multiply_scalars(c, x), exact.multiply_scalars(d, y))
        else:
            raise ValueError('this exact reference needs an unconditional unitary stream')
    if flat.outputs != flat.inputs:
        raise ValueError('this reference expects unchanged output order')
    return tuple(state)


class SubcircuitTests(unittest.TestCase):
    def test_ordered_binding_determines_roles_and_does_not_rename_the_definition(self):
        cnot = Circuit(((I, I), (H, H)), ((0, 1),))
        caller = Circuit(((I, I), (I, I), (I,)), (Use(cnot, (1, 0)),))
        records = caller.to_stream(('target', 'control', 'spectator'))
        program = check_stream(parse_stream(format_stream(records)))
        self.assertEqual(program.definitions[0].digest, check_stream(cnot.to_stream()).root.digest)
        self.assertEqual(program, check_stream(caller.to_stream()))
        flat = expand(program)
        for bits in range(8):
            expected = [exact.ZERO] * 8
            target_flip = (bits >> 1) & 1
            expected[bits ^ target_flip] = exact.ONE
            self.assertEqual(exact_column(flat, bits), tuple(expected))

    def test_shared_inline_and_requested_use_each_contribute_exact_phase(self):
        child = Circuit(((op(phase=3),),))
        equivalent_body = Circuit(((op(phase=3),),))
        self.assertIsNot(child, equivalent_body)
        parent = Circuit(
            ((I, op(phase=1)), (I, I)),
            (Use(child, (0,)), Use(equivalent_body, (1,))),
        )
        records = parent.to_stream()
        program = check_stream(records)
        self.assertEqual(len(program.definitions), 2)
        self.assertEqual(sum(isinstance(record, Request) for record in records), 1)
        flat = expand(program)
        self.assertEqual(flat.operations, (Phase(3), Phase(3), Phase(1)))
        for bits in range(4):
            expected = [exact.ZERO] * 4
            expected[bits] = exact.PHASES[7]
            self.assertEqual(exact_column(flat, bits), tuple(expected))

    def test_two_uses_can_create_distinct_wires_and_return_measurements(self):
        child = Circuit(((H,), (T,)), prepared=frozenset({0}), measured=frozenset({1}))
        parent = Circuit(
            ((I, I), (I, I), (I, I, I), (I, I, I)),
            (Use(child, (2, 0)), Use(child, (3, 1)), (2, 3)),
            prepared=frozenset({2, 3}), measured=frozenset({0, 1}),
        )
        program = check_stream(parent.to_stream())
        flat = expand(program)
        self.assertEqual(flat.inputs, (Port('q', '0'), Port('q', '1')))
        self.assertEqual(flat.outputs,
                         (Port('c', '0'), Port('c', '1'), Port('q', '2'), Port('q', '3')))
        self.assertEqual(flat.operations, (
            Prepare('2'), CliffordGate(4, '2'), TGate('0'), Measure('0'),
            Prepare('3'), CliffordGate(4, '3'), TGate('1'), Measure('1'),
            CZGate('2', '3'),
        ))
        self.assertEqual(parent.t_count, 2)

    def test_subcircuit_boundaries_propagate_through_more_than_one_level(self):
        child = Circuit(((H,),), prepared=frozenset({0}), measured=frozenset({0}))
        parent = Circuit(((I, I),), (Use(child, (0,)),),
                         prepared=frozenset({0}), measured=frozenset({0}))
        root = Circuit(((I, I),), (Use(parent, (0,)),),
                       prepared=frozenset({0}), measured=frozenset({0}))
        flat = expand(check_stream(root.to_stream()))
        self.assertEqual(flat.inputs, ())
        self.assertEqual(flat.operations, (Prepare('0'), CliffordGate(4, '0'), Measure('0')))
        self.assertEqual(flat.outputs, (Port('c', '0'),))

    def test_constructor_rejects_bad_use_binding_and_order(self):
        child = Circuit(((I,), (I,)))
        for binding in ((0,), (0, 0), (-1, 1)):
            with self.subTest(binding=binding), self.assertRaises(ValueError):
                Use(child, binding)
        for binding in ([0, 1], (False, 1)):
            with self.subTest(binding=binding), self.assertRaises(TypeError):
                Use(child, binding)
        with self.assertRaisesRegex(ValueError, 'outside'):
            Circuit(((I,), (I,)), (Use(child, (0, 2)),))
        with self.assertRaisesRegex(ValueError, 'stored order'):
            Circuit(((I, I),) * 4, (Use(child, (3, 2)), (0, 1)))

    def test_constructor_rejects_bad_lifetimes_at_a_use(self):
        prep = Use(Circuit(((I,),), prepared=frozenset({0})), (0,))
        meas = Use(Circuit(((I,),), measured=frozenset({0})), (0,))
        with self.assertRaisesRegex(ValueError, 'unused prepared wire'):
            Circuit(((I, I),), (prep,))
        with self.assertRaisesRegex(ValueError, 'unused prepared wire'):
            Circuit(((I, I, I), (I, I)), ((0, 1), prep), prepared=frozenset({0}))
        with self.assertRaisesRegex(ValueError, 'identity segment before'):
            Circuit(((op(phase=1), I),), (prep,), prepared=frozenset({0}))
        with self.assertRaisesRegex(ValueError, 'must be measured'):
            Circuit(((I, I),), (meas,))
        with self.assertRaisesRegex(ValueError, 'identity segment after'):
            Circuit(((I, T),), (meas,), measured=frozenset({0}))
        with self.assertRaisesRegex(ValueError, 'cannot be used after'):
            Circuit(((I, I, I), (I, I)), (meas, (0, 1)), measured=frozenset({0}))

    def test_two_authored_decompositions_under_one_exact_contract(self):
        for circuit, count in zip(controlled_s_implementations(), (3, 14)):
            with self.subTest(count=count):
                program = check_stream(circuit.to_stream())
                flat = expand(program)
                self.assertEqual(circuit.t_count, count)
                self.assertEqual(sum(isinstance(r, TGate) for r in flat.operations), count)
                # Test all four input columns with scratch zero. Linearity
                # then gives exact agreement on their entire span.
                for data in range(4):
                    expected = [exact.ZERO] * 8
                    expected[data] = exact.PHASES[2] if data == 3 else exact.ONE
                    self.assertEqual(exact_column(flat, data), tuple(expected))

    def test_large_repeated_authoring_stays_compact(self):
        parity_phase, _ = controlled_s_implementations()
        repeated = repeat_by_doubling(parity_phase, 39)
        self.assertEqual(repeated.t_count, 3 * 2**39)
        self.assertNotIn('Circuit(', repr(Use(parity_phase, (0, 1, 2))))
        records = repeated.to_stream()
        self.assertLess(len(records), 150)
        program = check_stream(records)
        self.assertEqual(len(program.definitions), 41)
        # Count the checked definitions independently of Circuit.t_count.
        counts = {}
        for definition in program.definitions:
            counts[definition.digest] = sum(
                counts[r.label] if isinstance(r, Request) else isinstance(r, TGate)
                for r in definition.body
            )
        self.assertEqual(counts[program.root.digest], 3 * 2**39)

    def test_count_and_lowering_are_not_limited_by_python_recursion(self):
        circuit = Circuit(((T,),))
        for _ in range(1100):
            circuit = Circuit(((I, I),), (Use(circuit, (0,)),))
        self.assertEqual(circuit.t_count, 1)
        self.assertEqual(len(check_stream(circuit.to_stream()).definitions), 1101)


if __name__ == '__main__':
    unittest.main()
