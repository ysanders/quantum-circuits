"""Plan x(1-x) first, then compose the exact Horner steps."""

from quantum_circuits import Circuit, I, Use, X
from quantum_circuits.arithmetic import FixedPoint, fixed_point_horner_step
from quantum_circuits.horner import ExactHornerPlan, plan_exact_horner


def build_example(plan: ExactHornerPlan) -> Circuit:
    """Wire the planned stages for x(1-x), keeping only x and the result."""
    seed, middle, result = plan.stages
    if (seed.coefficient, middle.coefficient, result.coefficient) != (-1, 1, 0):
        raise ValueError('this example expects the coefficients (-1, 1, 0)')
    first = fixed_point_horner_step(
        plan.input_format, seed.format, middle.format, middle.coefficient,
    )
    second = fixed_point_horner_step(
        plan.input_format, middle.format, result.format, result.coefficient,
    )

    strips = (plan.input_format, seed.format, middle.format, result.format)
    end = 0
    registers = []
    for fmt in strips:
        registers.append(tuple(range(end, end + fmt.width)))
        end += fmt.width
    x, initial, intermediate, output = registers

    # Each child prepares and discards its own scratch. Give each use its
    # own names, rather than treating wire indices as a physical layout.
    work = []
    for step in (first, second, first):
        work.append(tuple(range(end, end + len(step.prepared))))
        end += len(step.prepared)
    calls = (
        Use(first, x + initial + intermediate + work[0]),
        Use(second, x + intermediate + output + work[1]),
        # A step XORs into its target. Repeating it clears the intermediate
        # without touching the result, which is already on other wires.
        Use(first, x + initial + intermediate + work[2]),
    )

    segments = [(I,) * (1 + sum(wire in use.wires for use in calls))
                for wire in range(end)]
    # The planner chose a one-bit signed format for -1. Set that bit
    # before the first call and clear it again after the last.
    segments[initial[0]] = (X, I, X)
    private = frozenset(initial + intermediate + work[0] + work[1] + work[2])
    return Circuit(tuple(segments), calls, prepared=private | frozenset(output),
                   measured=private, discarded=private)


def main() -> None:
    plan = plan_exact_horner(FixedPoint(2, 2), (-1, 1, 0))
    for i, stage in enumerate(plan.stages):
        print(f'Stage {i}: {stage.format}; integer bounds {stage.integer_bounds}')
    circuit = build_example(plan)
    print(f'Input: {len(circuit.inputs)} qubits; result: {plan.output_format.width} qubits')
    print(f'T count (including cleanup): {circuit.t_count}')


if __name__ == '__main__':
    main()
