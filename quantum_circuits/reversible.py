"""Exact bit-flip gates used by reversible arithmetic (controls come first)."""

from .circuit import Circuit, Use
from .operators import H, I, T, X, op

NOT = Circuit(((X,),))
CNOT = Circuit(((I, I), (H, H)), ((0, 1),))

# The seven-T phase-polynomial construction in DESIGN.md, "Example: CCZ".
CCZ = Circuit(
    (
        (I, I, I, T, I),
        (I, I, op('TH'), op(H, T.inverse(), H), H),
        (H, op(H, T.inverse(), H), op('HTH'), op(H, T.inverse(), H), op('HT')),
    ),
    ((1, 2), (0, 2), (1, 2), (0, 2), (0, 1), (0, 1)),
)
TOFFOLI = Circuit(((I, I), (I, I), (H, H)), (Use(CCZ, (0, 1, 2)),))
