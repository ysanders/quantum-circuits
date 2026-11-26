"""Cuccaro addition and fixed-point arithmetic, as circuits of subcircuits."""

from dataclasses import dataclass, replace
from fractions import Fraction

from .circuit import Circuit, Use, _stored_order
from .operators import I
from .reversible import CNOT, NOT, TOFFOLI

__all__ = [
    'FixedPoint', 'cuccaro_adder', 'fixed_point_horner_step', 'horner_step',
    'hrs_horner_step', 'hrs_multiply_add',
]


@dataclass(frozen=True)
class FixedPoint:
    """Binary format with an implicit scale of 2**(-fractional_bits).

    Signed formats use two's complement. The low bit is on the first wire.
    A scale may put every stored bit to the right of the binary point.
    """

    width: int
    fractional_bits: int
    signed: bool = False

    def __post_init__(self) -> None:
        if type(self.width) is not int or type(self.fractional_bits) is not int:
            raise TypeError('width and fractional_bits must be integers')
        if self.width < 1 or self.fractional_bits < 0:
            raise ValueError('width must be positive and fractional_bits nonnegative')
        if type(self.signed) is not bool:
            raise TypeError('signed must be a boolean')

    @property
    def integer_bounds(self) -> tuple[int, int]:
        """Return the smallest and largest decoded integers before scaling."""
        if self.signed:
            half = 1 << (self.width - 1)
            return -half, half - 1
        return 0, (1 << self.width) - 1


def _compose(wire_count: int, *calls: Use) -> Circuit:
    """Wire together the given calls in execution order, with no gates between."""
    degrees = [0] * wire_count
    for call in calls:
        for wire in call.wires:
            degrees[wire] += 1
    segments = tuple((I,) * (degree + 1) for degree in degrees)
    order = _stored_order(wire_count, [tuple(sorted(call.wires)) for call in calls])
    return Circuit(segments, tuple(calls[i] for i in order))


# Wire order (a, b, carry). MAJ stores the outgoing carry in a. On the
# return pass UMA restores a and the incoming carry, leaving a^b^carry in b.
_MAJ = _compose(3, Use(CNOT, (0, 1)), Use(CNOT, (0, 2)), Use(TOFFOLI, (1, 2, 0)))
_UMA = _compose(3, Use(TOFFOLI, (1, 2, 0)), Use(CNOT, (0, 2)), Use(CNOT, (2, 1)))


def cuccaro_adder(width: int) -> Circuit:
    """Map (a,b,c) to (a, a+b+c mod 2**width, c), with unit amplitude.

    Wire order: width little-endian bits for each of a and b, then one
    carry bit c. Use c=0 for ordinary addition. Based on Cuccaro et al.,
    arXiv:quant-ph/0410184, Sec. 2 (MAJ and the two-CNOT UMA).
    """
    if type(width) is not int:
        raise TypeError('adder width must be an integer')
    if width < 1:
        raise ValueError('adder width must be positive')
    a = tuple(range(width))
    b = tuple(range(width, 2 * width))
    carries = (2 * width,) + a[:-1]
    triples = tuple(zip(a[:-1], b[:-1], carries[:-1]))
    # At the high bit no outgoing carry is needed: just XOR the sum into b.
    return _compose(2 * width + 1,
                    *(Use(_MAJ, bits) for bits in triples),
                    Use(CNOT, (a[-1], b[-1])), Use(CNOT, (carries[-1], b[-1])),
                    *(Use(_UMA, bits) for bits in reversed(triples)))


def _masked_copy(width: int) -> Circuit:
    """XOR a row into scratch, controlled by one bit.

    Wires: control, row bits, then the scratch bits for those row bits.
    """
    return _compose(1 + 2 * width, *(
        Use(TOFFOLI, (0, 1 + j, 1 + width + j)) for j in range(width)
    ))



def _bitwise_not(wires: tuple[int, ...]) -> tuple[Use, ...]:
    return tuple(Use(NOT, (wire,)) for wire in wires)


def _full_multiply_add(x: FixedPoint, y: FixedPoint, width: int, shift: int) -> Circuit:
    # Wires: X, Y, accumulator, reusable row, carry. Width was chosen by
    # the caller so that no original Y bit is truncated by a product shift.
    x_wires = tuple(range(x.width))
    y_wires = tuple(range(x.width, x.width + y.width))
    first = x.width + y.width
    accumulator = tuple(range(first, first + width))
    row = tuple(range(first + width, first + 2 * width))
    carry = first + 2 * width
    mask = _masked_copy(y.width)

    calls = []
    for i, control in enumerate(x_wires):
        target = accumulator[shift + i:]
        write = Use(mask, (control,) + y_wires + row[:y.width])
        # The masked sign is zero whenever the entire row is disabled.
        extend = tuple(Use(CNOT, (row[y.width - 1], wire))
                       for wire in row[y.width:len(target)]) if y.signed else ()
        add = Use(cuccaro_adder(len(target)), row[:len(target)] + target + (carry,))
        # A signed X's last bit contributes a negative row. On this
        # suffix, NOT(ADD(NOT(A), R)) = A - R in two's complement.
        invert = _bitwise_not(target) if x.signed and i == x.width - 1 else ()
        calls.extend((write, *extend, *invert, add, *invert, *extend, write))
    return _compose(carry + 1, *calls)


def fixed_point_horner_step(
    x: FixedPoint, y: FixedPoint, output: FixedPoint, coefficient: int | Fraction,
) -> Circuit:
    """Compute coefficient + x*y exactly, then round once to the output grid.

    Coefficient must be an int or Fraction with a power-of-two denominator.
    Use nearest rounding with ties toward +infinity. Every input pair in
    the two formats must fit the output after rounding; otherwise
    construction raises ValueError.

    Wires hold x, y, z, least significant bit first within each register.
    With z=0, return x and y unchanged and put the rounded value in z.
    On other z the circuit XORs the same result encoding into z. Scratch
    is prepared, restored to zero, then measured and discarded.
    """
    if not all(isinstance(fmt, FixedPoint) for fmt in (x, y, output)):
        raise TypeError('x, y and output must be FixedPoint formats')
    if type(coefficient) not in (int, Fraction):
        raise TypeError('coefficient must be an int or Fraction, not a float')
    c = Fraction(coefficient)
    if c.denominator & (c.denominator - 1):
        raise ValueError('coefficient must have a power-of-two denominator')

    product_frac = x.fractional_bits + y.fractional_bits
    coefficient_frac = c.denominator.bit_length() - 1
    common_frac = max(product_frac, coefficient_frac)
    shift = common_frac - product_frac
    drop = common_frac - output.fractional_bits
    # For drop > 0, arithmetic right shift floors even for negative
    # values. Adding half the output unit first chooses the upper tie.
    bias = (1 << (drop - 1)) if drop > 0 else 0
    offset = (c.numerator << (common_frac - coefficient_frac)) + bias
    corners = tuple((a * b) << shift for a in x.integer_bounds for b in y.integer_bounds)
    product_lo, product_hi = min(corners), max(corners)
    lo, hi = offset + product_lo, offset + product_hi
    rounded = (lo >> drop, hi >> drop) if drop >= 0 else (lo << -drop, hi << -drop)
    output_lo, output_hi = output.integer_bounds
    if rounded[0] < output_lo or rounded[1] > output_hi:
        raise ValueError(
            f'rounded integer range {rounded} does not fit output {output.integer_bounds}'
        )

    # Keep the full shifted product plus sign, and enough extra bits
    # for the coefficient and the rounding bias even at the extremes.
    width = max(x.width + y.width + shift + 1, (~lo).bit_length() + 1, hi.bit_length() + 1)
    first_output = x.width + y.width
    first_work = first_output + output.width
    accumulator = tuple(range(first_work, first_work + width))
    row = tuple(range(first_work + width, first_work + 2 * width))
    carry = first_work + 2 * width
    multiply = Use(_full_multiply_add(x, y, width, shift),
                   tuple(range(first_output)) + accumulator + row + (carry,))
    initialise = _bitwise_not(tuple(wire for i, wire in enumerate(accumulator)
                                    if (offset >> i) & 1))
    # Widen finer outputs with low zeros and sign extension on the high
    # end. Allowing high sign copies also covers an unusually wide z.
    copy = tuple(Use(CNOT, (accumulator[min(i + drop, width - 1)], first_output + i))
                 for i in range(output.width) if i + drop >= 0)
    # Conjugate the same multiply-add body by bitwise complement to
    # subtract the product. After subtraction, undo the initial Xs.
    invert = _bitwise_not(accumulator)
    body = _compose(carry + 1, *initialise, multiply, *copy,
                    *invert, multiply, *invert, *initialise)
    scratch = frozenset(accumulator + row + (carry,))
    return replace(body, prepared=scratch, measured=scratch, discarded=scratch)


def _multiply_add() -> Circuit:
    """Add the product of two six-bit inputs into a twelve-bit accumulator.

    In schoolbook row i, bit j of y goes to place i+j if bit i of x is set.
    The other places of the row are zero. After addition, applying the same
    Toffolis clears the row for reuse. The row and carry must start at zero.
    """
    x = tuple(range(6))
    y = tuple(range(6, 12))
    accumulator = tuple(range(12, 24))
    row = tuple(range(24, 36))
    carry = 36
    # Local row circuit: the x bit, six y bits, six destination bits.
    mask = _masked_copy(6)
    add = Use(cuccaro_adder(12), row + accumulator + (carry,))
    calls = []
    for i, bit in enumerate(x):
        write_row = Use(mask, (bit,) + y + row[i:i + 6])
        calls.extend((write_row, add, write_row))
    return _compose(37, *calls)


def horner_step() -> Circuit:
    """Return (x, y, z XOR F) with the workspace prepared, cleaned and discarded.

    x, y, z are six-bit registers, low bit first, with five fractional bits.
    For 0 <= x <= 1/4, 1 <= y <= 5/4 and z=0 the output represents 1+x*y
    rounded to nearest, ties upward. For input encodings X=32*x, Y=32*y,
    the output encoding is F = 32 + (X*Y + 16)//32.
    """
    x = tuple(range(6))
    y = tuple(range(6, 12))
    z = tuple(range(12, 18))
    product = tuple(range(18, 30))
    row = tuple(range(30, 42))
    carry = 42
    multiply = Use(_multiply_add(), x + y + product + row + (carry,))

    # At product scale, 1 is 1024 and half an output unit is 16.
    # Add both before multiplying, then take bits 5 through 10.
    offset = (Use(NOT, (product[10],)), Use(NOT, (product[4],)))
    copy = tuple(Use(CNOT, (source, target)) for source, target in zip(product[5:11], z))

    # Reuse multiply-add for subtraction. In twelve-bit arithmetic,
    # complement(complement(P) + X*Y) = P - X*Y. Undo the offset last.
    complement = tuple(Use(NOT, (bit,)) for bit in product)
    body = _compose(43, *offset, multiply, *copy, *complement, multiply,
                    *complement, *offset)
    scratch = frozenset(product + row + (carry,))
    return replace(body, prepared=scratch, measured=scratch, discarded=scratch)


def hrs_multiply_add(width: int, fractional_bits: int) -> Circuit:
    """Add an unsigned pre-truncated fixed-point product into z.

    Wires are x, y, z, one row register (all of length width), then one
    carry bit. Each register starts with the least significant bit. The
    row and carry must start at zero and are returned to zero.

    For bit i of the encoded integer X, add (Y * 2**i) // 2**fractional_bits
    to Z if that bit is one. Each row loses its low bits before addition.
    The encoded result wraps modulo 2**width. Based on Häner, Roetteler
    and Svore, arXiv:1805.12445, Appendix A, using Cuccaro adders.
    """
    if type(width) is not int or type(fractional_bits) is not int:
        raise TypeError('width and fractional_bits must be integers')
    if width < 1 or not 0 <= fractional_bits <= width:
        raise ValueError('width must be positive and fractional_bits in [0, width]')

    x = tuple(range(width))
    y = tuple(range(width, 2 * width))
    z = tuple(range(2 * width, 3 * width))
    row = tuple(range(3 * width, 4 * width))
    carry = 4 * width

    calls = []
    adders: dict[int, Circuit] = {}
    masks: dict[int, Circuit] = {}
    for i, control in enumerate(x):
        shift = i - fractional_bits
        if shift < 0:
            # Discard low bits before adding. A carry from this row can
            # still propagate into any higher bit of the accumulator.
            kept = y[-shift:]
            target = z
        else:
            # The high bits shifted past the register would wrap away.
            kept = y[:width - shift]
            target = z[shift:]
        if not kept:
            continue

        row_width, add_width = len(kept), len(target)
        if row_width not in masks:
            masks[row_width] = _masked_copy(row_width)
        if add_width not in adders:
            adders[add_width] = cuccaro_adder(add_width)
        write_row = Use(masks[row_width], (control,) + kept + row[:row_width])
        add_row = Use(adders[add_width], row[:add_width] + target + (carry,))
        calls.extend((write_row, add_row, write_row))

    return _compose(4 * width + 1, *calls)


def hrs_horner_step() -> Circuit:
    """Compute 1 + x*y with the HRS row truncation, on the six-bit example.

    x, y, z have five fractional bits, least significant bit first. With
    z initially zero, the output is 1 plus the sum of truncated rows.
    On 0 <= x <= 1/4 and 1 <= y <= 5/4 the maximum error is 49/1024.
    The seven work qubits are prepared, restored to zero, and discarded.
    """
    width, fractional_bits = 6, 5
    multiply_add = hrs_multiply_add(width, fractional_bits)
    scratch = frozenset(range(3 * width, multiply_add.wire_count))
    # In this format one is the high bit. Flipping that bit adds one
    # modulo two, irrespective of the previous contents of z.
    add_one = Use(NOT, (2 * width + fractional_bits,))
    body = _compose(multiply_add.wire_count,
                    Use(multiply_add, tuple(range(multiply_add.wire_count))), add_one)
    return replace(body, prepared=scratch, measured=scratch, discarded=scratch)
