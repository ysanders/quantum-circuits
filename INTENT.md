# Intent

I write this library for my own research. I want a testable reference for major quantum algorithms, so I can find out which of the decompositions I write can actually be validated at the sizes I care about, and what they cost in T gates.

## What success looks like

For a representative algorithm, I can follow the circuit back to the mathematical construction, check that its subroutines implement what they claim, and trace the T count to the decomposition I chose. I can compare two implementations of the same quantum routine against the same requirements and see where their T counts differ.

For large circuits built from repeated subroutines, even ones with a trillion T gates when expanded, I can inspect the structure, run useful checks and count T gates without holding the full expansion in memory. I can distinguish what I have proved from what I have tested at small sizes, and a logical T count from a hardware estimate.

## What takes priority

- **Preserve the mathematics.** Keep the exact meaning of the circuit, including global phase, the order of inputs and outputs, and dependencies on measurement outcomes. A global phase can become relative under coherent control. An approximate circuit can have an exact meaning; its approximation error is a separate claim.
- **Keep the decomposition visible.** I want to see which subroutines I chose. Freezing, hashing and normalisation are useful when they make circuits easier to reuse, check or count. They do not settle when differently grouped circuits should compare equal.
- **Make extraction useful without letting it dictate what I write.** Qualtran is my main extraction target. Rottnest is incidental, and Blackadder is a separate project. If a downstream tool wants a different representation, I prefer to adapt the export rather than obscure the authored decomposition or change what it means. Physical layout and scheduling are outside this library’s purpose.

## When I would reconsider

A concrete algorithm could show that the structure I keep makes validation or counting impractical, or that extraction cannot communicate a distinction that matters to the answer. I would use a reproducible check, count or comparison to see where the difficulty lies before deciding whether to change the representation, the extraction target or the priorities themselves.
