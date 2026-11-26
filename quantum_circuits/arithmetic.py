"""Cuccaro addition and one fixed-point Horner step, as circuits of subcircuits."""

from dataclasses import replace

from .circuit import Circuit, Use, _stored_order
from .operators import I
from .reversible import CNOT, NOT, TOFFOLI

__all__ = ['cuccaro_adder', 'horner_step']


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
    mask = _compose(13, *(Use(TOFFOLI, (0, 1 + j, 7 + j)) for j in range(6)))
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
