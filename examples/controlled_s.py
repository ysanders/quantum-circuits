"""Two exact controlled-S implementations and a large repeated call graph."""

from quantum_circuits import Circuit, I, S, T, Use
from quantum_circuits.reversible import CNOT, TOFFOLI
from quantum_circuits.stream import check_stream


def controlled_s_implementations() -> tuple[Circuit, Circuit]:
    """Both implement |a,b,0> -> i**(a*b) |a,b,0>, with wires in that order."""
    # Apply T to a and b, and T^-1 to a XOR b. The CNOTs restore b.
    # a + b - (a XOR b) = 2*a*b, so the resulting phase is i**(a*b).
    parity_phase = Circuit(
        ((T, I, I), (T, T.inverse(), I), (I,)),
        (Use(CNOT, (0, 1)), Use(CNOT, (0, 1))),
    )

    # DESIGN.md's seven-T CCZ body; H on its third wire converts it to
    # Toffoli. Compute a*b into the scratch, apply S there, then uncompute.
    wires = (0, 1, 2)
    compute_phase = Circuit(
        ((I, I, I), (I, I, I), (I, S, I)),
        (Use(TOFFOLI, wires), Use(TOFFOLI, wires)),
    )
    return parity_phase, compute_phase


def repeat_by_doubling(routine: Circuit, doublings: int) -> Circuit:
    """An example of authoring 2**doublings consecutive uses of a routine."""
    wires = tuple(range(routine.wire_count))
    segments = ((I, I, I),) * routine.wire_count
    for _ in range(doublings):
        use = Use(routine, wires)
        routine = Circuit(segments, (use, use))
    return routine


def main() -> None:
    parity_phase, compute_phase = controlled_s_implementations()
    print(f'Parity phase: {parity_phase.t_count} T gates')
    print(f'Compute, phase, uncompute: {compute_phase.t_count} T gates')
    repeated = repeat_by_doubling(parity_phase, 39)
    records = repeated.to_stream()
    program = check_stream(records)
    print(f'Repeated parity phase: {repeated.t_count:,} T gates')
    print(f'Checked stream: {len(program.definitions)} definitions, {len(records)} records')


if __name__ == '__main__':
    main()
