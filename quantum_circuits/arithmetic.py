"""Cuccaro addition and fixed-point arithmetic, as circuits of subcircuits."""

from dataclasses import replace

from .circuit import Circuit, Use, _stored_order
from .operators import I
from .reversible import CNOT, NOT, TOFFOLI

__all__ = ['cuccaro_adder', 'horner_step', 'hrs_horner_step', 'hrs_multiply_add']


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
