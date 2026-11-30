"""Read and apply the bit flips of circuits built from certified reversible gates."""

from quantum_circuits.reversible import CNOT, NOT, TOFFOLI
from quantum_circuits.stream import Request, check_stream


def bit_flips(circuit):
    """Read the actual checked circuit, stopping at exactly verified gates.

    Every non-leaf operation must call a subcircuit. A phase record, a
    reordered result, or any unknown primitive cannot silently pass as a
    classical gate. The first wires of each certified leaf are the controls.
    """
    program = check_stream(circuit.to_stream())
    definitions = {d.digest: d for d in program.definitions}
    leaves = {check_stream(g.to_stream()).root.digest for g in (NOT, CNOT, TOFFOLI)}

    flips = []
    pending = [(program.root, tuple(range(len(program.root.inputs))))]
    while pending:
        definition, wires = pending.pop()
        if definition.outputs != definition.inputs:
            raise ValueError('expected wires returned in their original order')
        if definition.digest in leaves:
            flips.append((sum(1 << wire for wire in wires[:-1]), 1 << wires[-1]))
            continue
        names = {port.name: wire for port, wire in zip(definition.inputs, wires)}
        # Push the last call first so the bit flips are read in execution order.
        for call in reversed(definition.body):
            if not isinstance(call, Request) or call.outputs != call.inputs:
                raise ValueError('expected an unconditional call on unchanged wires')
            arguments = tuple(names[p.name] for p in call.inputs)
            pending.append((definitions[call.label], arguments))
    return tuple(flips)


def apply_flips(gates, bits):
    for controls, target in gates:
        if bits & controls == controls:
            bits ^= target
    return bits
