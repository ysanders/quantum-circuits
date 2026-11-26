"""Compare two circuits for one unsigned six-bit Horner step."""

from quantum_circuits.arithmetic import horner_step, hrs_horner_step


def main() -> None:
    for name, step in (
        ('Full product, then round', horner_step()),
        ('Truncate each row before addition', hrs_horner_step()),
    ):
        print(f'{name}: {step.t_count:,} T gates, {len(step.prepared)} work qubits')
        step.to_stream()  # Check the actual definitions and their wire bindings.


if __name__ == '__main__':
    main()
