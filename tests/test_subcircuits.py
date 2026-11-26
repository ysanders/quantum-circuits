"""Exercise authored uses through lowering, checking and small exact validation."""

import unittest
from dataclasses import replace

from examples.controlled_s import controlled_s_implementations, repeat_by_doubling
from quantum_circuits import Circuit, H, I, T, Use, X, op
from quantum_circuits.stream import (
    CliffordGate, CZGate, End, FlatCircuit, Measure, Phase, Port, Prepare,
    Request, StreamError, TGate, check_stream, expand, format_stream, parse_stream,
)
from tests import exact_reference as exact


def exact_column(flat: FlatCircuit, basis: int) -> tuple[exact.Scalar, ...]:
    """Apply a small unconditional unitary stream to one basis vector exactly.

    The first port is the low bit in both the input and output ordering.
    Keep every amplitude, not just the output label, so phase errors are visible.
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
    if set(flat.outputs) != set(flat.inputs):
        raise ValueError('this reference expects output wires to be the same set as the inputs')
    result = [exact.ZERO] * len(state)
    for index, amplitude in enumerate(state):
        output_index = sum(1 << position for position, port in enumerate(flat.outputs)
                           if index & bit_masks[port.name])
        result[output_index] = amplitude
    return tuple(result)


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

    def test_output_order_changes_the_ordered_boundary_and_no_operations(self):
        plain = Circuit(((op(X, phase=5),), (T,), (I,)))
        reordered = replace(plain, output_order=(2, 0, 1))
        self.assertIs(reordered.segments, plain.segments)
        self.assertEqual(plain.output_wires, (0, 1, 2))
        names = ('a', 'b', 'c')
        original = check_stream(plain.to_stream(names))
        records = reordered.to_stream(names)
        result = check_stream(parse_stream(format_stream(records)))
        self.assertEqual(records[-1].ports, (Port('q', 'c'), Port('q', 'a'), Port('q', 'b')))
        self.assertNotEqual(result.root.digest, original.root.digest)
        self.assertEqual(result, check_stream(reordered.to_stream()))
        flat = expand(result)
        self.assertEqual(flat.operations, expand(original).operations)
        self.assertEqual(reordered.t_count, plain.t_count)
        for bits in range(8):
            a, b, c = ((bits >> i) & 1 for i in range(3))
            expected = [exact.ZERO] * 8
            expected[c + 2 * (a ^ 1) + 4 * b] = exact.PHASES[5 + b]
            self.assertEqual(exact_column(flat, bits), tuple(expected))

    def test_use_passes_3_1_and_returns_1_3_without_swapping_the_wires(self):
        ordered_child = Circuit(((T,), (op(X, phase=3),)), output_order=(1, 0))
        call = Use(ordered_child, (3, 1))
        self.assertEqual(call.output_wires, (1, 3))
        segments = ((I,), (I, I, I), (I,), (I, I, I))
        root = Circuit(segments, (call, call))
        records = root.to_stream(('a', 'b', 'c', 'd'))
        program = check_stream(records)
        child = program.definitions[0]
        b, d = Port('q', 'b'), Port('q', 'd')
        self.assertIn(End(child.digest, (b, d)), records)
        request = Request(child.digest, (d, b), (b, d))
        self.assertIn(request, records)
        plain = replace(ordered_child, output_order=None)
        plain_use = Use(plain, (3, 1))
        plain_root = Circuit(segments, (plain_use, plain_use))
        self.assertEqual(expand(program), expand(check_stream(plain_root.to_stream())))
        self.assertEqual(expand(program).operations,
                         (TGate('3'), CliffordGate(1, '1'), Phase(3)) * 2)
        self.assertEqual(root.t_count, plain_root.t_count)

        # A caller may choose a different order for a subsequent use, but
        # the stream's REQUEST must not lie about the callee's continuing wires.
        request_index = records.index(request)
        wrong = replace(request, outputs=(d, b))
        with self.assertRaisesRegex(StreamError, 'does not return that input'):
            check_stream(records[:request_index] + (wrong,) + records[request_index + 1:])
        cnot = Circuit(((I, I), (H, H)), ((0, 1),))
        after_call = Circuit(segments, (call, Use(cnot, call.output_wires)))
        reverse_roles = Circuit(segments, (call, Use(cnot, call.output_wires[::-1])))
        self.assertEqual(expand(check_stream(after_call.to_stream())).operations[-3:],
                         (CliffordGate(4, '3'), CZGate('1', '3'), CliffordGate(4, '3')))
        self.assertEqual(expand(check_stream(reverse_roles.to_stream())).operations[-3:],
                         (CliffordGate(4, '1'), CZGate('3', '1'), CliffordGate(4, '1')))

    def test_reordered_prepared_and_measured_ports_keep_wire_identity_and_kind(self):
        child = Circuit(((H,), (T,), (X,)), prepared=frozenset({0, 2}),
                        measured=frozenset({1, 2}), output_order=(2, 1, 0))
        self.assertEqual(child.outputs, ('c', 'c', 'q'))
        parent = Circuit(
            ((I, I),) * 6,
            (Use(child, (4, 0, 2)), Use(child, (5, 1, 3))),
            prepared=frozenset({2, 3, 4, 5}), measured=frozenset({0, 1, 2, 3}),
            output_order=(5, 2, 0, 4, 1, 3),
        )
        records = parent.to_stream()
        program = check_stream(parse_stream(format_stream(records)))
        child_digest = program.definitions[0].digest
        self.assertIn(Request(child_digest, (Port('q', 'q1'),),
                              (Port('c', 'q3'), Port('c', 'q1'), Port('q', 'q5'))), records)
        flat = expand(program)
        self.assertEqual(flat.inputs, (Port('q', '0'), Port('q', '1')))
        self.assertEqual(flat.operations, (
            Prepare('2'), CliffordGate(4, '2'), TGate('0'), Measure('0'),
            Prepare('3'), CliffordGate(1, '3'), Measure('3'),
            Prepare('4'), CliffordGate(4, '4'), TGate('1'), Measure('1'),
            Prepare('5'), CliffordGate(1, '5'), Measure('5'),
        ))
        self.assertEqual(flat.outputs, (Port('q', '4'), Port('c', '3'), Port('c', '0'),
                                        Port('q', '2'), Port('c', '1'), Port('c', '5')))
        self.assertEqual(parent.t_count, 2)

    def test_output_order_must_be_an_exact_permutation(self):
        segments = ((I,), (I,))
        for order in ((), (0,), (0, 0), (0, 2), (0, -1), (0, 1, 2)):
            with self.subTest(order=order), self.assertRaisesRegex(ValueError, 'exactly once'):
                Circuit(segments, output_order=order)
        for order in ([0, 1], (False, 1), ('0', 1)):
            with self.subTest(order=order):
                with self.assertRaisesRegex(TypeError, 'tuple of wire indices'):
                    Circuit(segments, output_order=order)
        self.assertEqual(Circuit(segments, output_order=(0, 1)).to_stream(),
                         Circuit(segments).to_stream())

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
