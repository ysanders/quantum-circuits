"""Plan the value registers of an exact fixed-point Horner chain."""

from dataclasses import dataclass

from .arithmetic import FixedPoint

__all__ = ['ExactHornerPlan', 'HornerStage', 'plan_exact_horner']


@dataclass(frozen=True)
class HornerStage:
    """A coefficient and the format and bounds of the value after adding it.

    Bounds are decoded integers in units of `2**(-format.fractional_bits)`.
    They bound the leading constant at stage zero, and thereafter bound the
    sum for every pair of bit strings in the two input register formats.
    """

    coefficient: int
    format: FixedPoint
    integer_bounds: tuple[int, int]


@dataclass(frozen=True)
class ExactHornerPlan:
    """The input format and the accumulator formats in evaluation order."""

    input_format: FixedPoint
    stages: tuple[HornerStage, ...]

    @property
    def output_format(self) -> FixedPoint:
        """The format of the exact polynomial value."""
        return self.stages[-1].format


def _stage(coefficient: int, fractional_bits: int, lo: int, hi: int) -> HornerStage:
    if lo < 0:
        # A signed width b fits precisely when ~lo and max(0, hi)
        # each fit in b - 1 unsigned bits.
        width = 1 + max((~lo).bit_length(), max(0, hi).bit_length())
    else:
        width = max(1, hi.bit_length())
    return HornerStage(coefficient, FixedPoint(width, fractional_bits, lo < 0), (lo, hi))


def plan_exact_horner(
    input_format: FixedPoint, coefficients: tuple[int, ...],
) -> ExactHornerPlan:
    """Size all registers for an integer-coefficient Horner chain, without gates.

    Give the coefficients from highest power down to the constant. The
    plan includes the initial constant register; use a one-element tuple
    for a constant polynomial. Leading zeros in the tuple keep their stages.

    At stage k the output has k times the input's fractional bits, so no
    rounding is needed. Each step's bounds use both entire input formats,
    as fixed_point_horner_step does. This can overestimate the range in a
    real chain, but every planned step works with that constructor as-is.
    The plan does not choose wire lifetimes or size the arithmetic scratch.
    """
    if not isinstance(input_format, FixedPoint):
        raise TypeError('input_format must be a FixedPoint format')
    if type(coefficients) is not tuple or any(type(c) is not int for c in coefficients):
        raise TypeError('coefficients must be a tuple of integers')
    if not coefficients:
        raise ValueError('give at least the constant coefficient')

    initial = coefficients[0]
    stages = [_stage(initial, 0, initial, initial)]
    for k, coefficient in enumerate(coefficients[1:], start=1):
        fractional_bits = k * input_format.fractional_bits
        # On the new grid, the product uses X*Y, and the integer
        # coefficient contributes coefficient * 2**fractional_bits.
        offset = coefficient << fractional_bits
        previous_format = stages[-1].format
        corners = tuple(x * y for x in input_format.integer_bounds
                        for y in previous_format.integer_bounds)
        stages.append(_stage(coefficient, fractional_bits,
                             min(corners) + offset, max(corners) + offset))
    return ExactHornerPlan(input_format, tuple(stages))
