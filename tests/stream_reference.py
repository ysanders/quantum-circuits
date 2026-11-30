"""Exact reference execution for small, expanded circuits."""

from quantum_circuits.stream import (
    CZGate, CliffordGate, Discard, FlatCircuit, Measure, Phase, Port, Prepare, TGate,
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


def run_tiny_stream(flat: FlatCircuit, initial: int) -> tuple[dict[int, exact.Scalar], dict[str, int]]:
    """Execute the small stream exactly, requiring deterministic measurements.

    The returned discard log is test instrumentation, not a circuit output.
    Keep only nonzero amplitudes, since this test starts in a basis state.
    """
    live = {port.name: 1 << i for i, port in enumerate(flat.inputs)}
    next_bit = len(live)
    state = {initial: exact.ONE}
    classical: dict[str, int] = {}
    discarded: dict[str, int] = {}

    for record in flat.operations:
        if isinstance(record, Prepare):
            # No state index contains the new bit: it starts at zero.
            live[record.qubit] = 1 << next_bit
            next_bit += 1
        elif isinstance(record, Measure):
            mask = live.pop(record.qubit)
            outcomes = {int(bool(index & mask)) for index in state}
            if len(outcomes) != 1:
                raise ValueError(f'expected a deterministic scratch measurement: {record.qubit}')
            classical[record.qubit] = outcomes.pop()
            state = {index & ~mask: amplitude for index, amplitude in state.items()}
        elif isinstance(record, Discard):
            discarded[record.name] = classical.pop(record.name)
        elif isinstance(record, Phase):
            phase = exact.PHASES[record.exponent]
            state = {i: exact.multiply_scalars(phase, a) for i, a in state.items()}
        elif isinstance(record, CZGate) and record.condition is None:
            both = live[record.first] | live[record.second]
            state = {i: exact.negate_scalar(a) if i & both == both else a
                     for i, a in state.items()}
        elif isinstance(record, (CliffordGate, TGate)) and record.condition is None:
            matrix = exact.FRAMES[record.frame] if isinstance(record, CliffordGate) else exact.T
            mask = live[record.qubit]
            updated = {}
            for index, amplitude in state.items():
                column = int(bool(index & mask))
                low = index & ~mask
                for row, target in enumerate((low, low | mask)):
                    entry = matrix[2 * row + column]
                    if entry != exact.ZERO:
                        term = exact.multiply_scalars(entry, amplitude)
                        updated[target] = exact.add_scalars(updated.get(target, exact.ZERO), term)
            state = {i: a for i, a in updated.items() if a != exact.ZERO}
        else:
            raise ValueError(f'unexpected operation in the tiny stream: {record!r}')

    if classical or set(flat.outputs) != {Port('q', name) for name in live}:
        raise ValueError('expected only the surviving quantum wires as outputs')
    visible = {
        sum(1 << bit for bit, port in enumerate(flat.outputs) if index & live[port.name]): amplitude
        for index, amplitude in state.items()
    }
    return visible, discarded
