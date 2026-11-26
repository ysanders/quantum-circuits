"""A measured wire may end without returning its classical bit."""

from dataclasses import replace
import unittest

from quantum_circuits import Circuit, H, I, T, Use
from quantum_circuits.stream import (
    CZGate, CliffordGate, Discard, End, Measure, Port, Prepare, Request,
    TGate, check_stream, expand, format_stream, parse_stream,
)


class DiscardTests(unittest.TestCase):
    def test_one_wire_is_discarded_and_another_returns_its_bit(self):
        circuit = Circuit(((I,), (T,), (I,)), measured=frozenset({0, 2}),
                          discarded=frozenset({0}), output_order=(2, 1))
        records = circuit.to_stream(('drop', 'data', 'keep'))
        self.assertEqual(circuit.inputs, ('q', 'q', 'q'))
        self.assertEqual(circuit.outputs, ('c', 'q'))
        self.assertEqual(circuit.output_wires, (2, 1))
        self.assertEqual(records[1:-1], (Measure('drop'), Discard('drop'),
                                         TGate('data'), Measure('keep')))
        self.assertEqual(records[-1].ports, (Port('c', 'keep'), Port('q', 'data')))
        self.assertEqual(circuit.t_count, 1)
        self.assertEqual(check_stream(parse_stream(format_stream(records))),
                         check_stream(circuit.to_stream()))
        self.assertEqual(replace(circuit, output_order=None).output_wires, (1, 2))
        self.assertNotEqual(check_stream(records).root.digest,
                            check_stream(replace(circuit, discarded=frozenset(),
                                                 output_order=None).to_stream()).root.digest)

    def test_child_can_return_a_bit_for_the_parent_to_discard(self):
        child = Circuit(((H,),), measured=frozenset({0}))
        caller = Circuit(((I, I),), (Use(child, (0,)),), measured=frozenset({0}),
                         discarded=frozenset({0}))
        records = caller.to_stream(('x',))
        self.assertIsInstance(records[-3], End)
        self.assertEqual(records[-3].ports, (Port('c', 'x'),))
        self.assertEqual(records[-2], Discard('x'))
        flat = expand(check_stream(records))
        self.assertEqual(flat.operations, (CliffordGate(4, '0'), Measure('0'), Discard('0')))
        self.assertEqual(flat.outputs, ())

    def test_inline_and_requested_child_discard_through_nested_reordered_bindings(self):
        # Child keeps wire 1, consumes input 0, and makes and discards wire 2
        # entirely inside its body. A caller cannot infer all three names
        # from either the input list or the output list alone.
        child = Circuit(((I,), (I, I), (H, I)), vertices=((1, 2),),
                        prepared=frozenset({2}), measured=frozenset({0, 2}),
                        discarded=frozenset({0, 2}))
        a, b = Use(child, (2, 4, 0)), Use(child, (3, 5, 1))
        self.assertEqual(a.output_wires, (4,))
        self.assertEqual(b.output_wires, (5,))
        mid = Circuit(((I, I),) * 6, (a, b), prepared=frozenset({0, 1}),
                      measured=frozenset({0, 1, 2, 3}), discarded=frozenset({0, 1, 2, 3}),
                      output_order=(5, 4))
        mid_use = Use(mid, (5, 4, 3, 2, 1, 0))
        self.assertEqual(mid_use.output_wires, (0, 1))
        root = Circuit(((I, I),) * 6, (mid_use,), prepared=frozenset({4, 5}),
                       measured=frozenset({2, 3, 4, 5}), discarded=frozenset({2, 3, 4, 5}),
                       output_order=(1, 0))
        records = root.to_stream(('a', 'b', 'c', 'd', 'e', 'f'))
        program = check_stream(parse_stream(format_stream(records)))
        self.assertEqual(len(program.definitions), 3)
        self.assertIn(Prepare('f'), records)  # local to first use, not on its boundary
        self.assertIn(Request(program.definitions[0].digest,
                              (Port('q', 'c'), Port('q', 'a')), (Port('q', 'a'),)), records)
        self.assertEqual(program, check_stream(root.to_stream()))
        flat = expand(program)
        self.assertEqual(flat.outputs, (Port('q', '1'), Port('q', '0')))
        self.assertEqual(flat.operations, (
            Prepare('4'), CliffordGate(4, '4'), CZGate('1', '4'),
            Measure('3'), Discard('3'), Measure('4'), Discard('4'),
            Prepare('5'), CliffordGate(4, '5'), CZGate('0', '5'),
            Measure('2'), Discard('2'), Measure('5'), Discard('5'),
        ))

    def test_all_private_child_has_no_boundary(self):
        private = frozenset({0})
        child = Circuit(((I,),), prepared=private, measured=private, discarded=private)
        all_wires = frozenset({0, 1})
        parent = Circuit(((I, I),) * 2, (Use(child, (0,)), Use(child, (1,))),
                         prepared=all_wires, measured=all_wires, discarded=all_wires)
        with self.assertRaises(ValueError):
            parent.to_stream(('first', 'bad name'))
        records = parent.to_stream(('first', 'second'))
        program = check_stream(records)
        self.assertIn(Request(program.definitions[0].digest, (), ()), records)
        self.assertEqual(expand(program).operations, (Prepare('0'), Measure('0'), Discard('0'),
                                                     Prepare('1'), Measure('1'), Discard('1')))
        self.assertEqual(parent.inputs, ())
        self.assertEqual(parent.outputs, ())

    def test_constructor_rejects_nonmeasured_discard_bad_output_and_use_after_end(self):
        end = frozenset({0})
        with self.assertRaisesRegex(ValueError, 'only measured wires'):
            Circuit(((I,),), discarded=end)
        with self.assertRaisesRegex(TypeError, 'frozenset'):
            Circuit(((I,),), measured=end, discarded={0})
        with self.assertRaisesRegex(ValueError, 'not a wire index'):
            Circuit(((I,),), measured=end, discarded=frozenset({False}))
        with self.assertRaisesRegex(ValueError, 'surviving wire'):
            Circuit(((I,),), measured=end, discarded=end, output_order=(0,))
        erase = Use(Circuit(((I,),), measured=end, discarded=end), (0,))
        with self.assertRaisesRegex(ValueError, 'must be discarded'):
            Circuit(((I, I),), (erase,), measured=end)
        with self.assertRaisesRegex(ValueError, 'cannot be used after'):
            Circuit(((I, I, I), (I, I)), (erase, (0, 1)), measured=end, discarded=end)
        with self.assertRaisesRegex(ValueError, 'identity segment after'):
            Circuit(((I, H),), (erase,), measured=end, discarded=end)


if __name__ == '__main__':
    unittest.main()
