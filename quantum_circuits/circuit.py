"""Circuits whose wires meet at CZ vertices or at subcircuit uses.

Each wire is a sequence of segments. A segment runs between two of the
wire's events, or between an event and an end of the wire, and carries the
exact WireOp applied there. A wire starts at an input port or by preparing
|0>, and ends at an output or by discarding its measurement result.
A subcircuit binds its wires in order to distinct wires of the caller.

The stream from to_stream gives a circuit's operational semantics
(DESIGN.md, Stream).
"""

from __future__ import annotations

import heapq
from collections.abc import Iterator
from dataclasses import dataclass, field

from .clifford import Clif
from .operators import I, WireOp
from .stream import (
    CLASSICAL, QUANTUM, CliffordGate, CZGate, Definition, Discard, End, Measure, Phase,
    Port, Prepare, Record, Request, Start, TGate, _digest, _rename_operation,
    check_stream,
)

__all__ = ['Circuit', 'Use', 'lower_operator']


def _append_clifford(records: list[Record], word: str, qubit: str) -> int:
    """Append the Clifford's frame and return its scalar phase exponent."""
    clifford = Clif.from_word(word)
    if clifford.frame:
        records.append(CliffordGate(clifford.frame, qubit))
    return clifford.phase


def lower_operator(operator: WireOp, qubit: str) -> tuple[Record, ...]:
    """Exact stream records for an operator on one qubit, including phase.

    CLIF and T records alternate, with at most one CLIF between consecutive
    T gates and no CLIF for an identity frame. The records contain exactly
    operator.t_count T gates. A final PHASE record carries the product of
    the Clifford runs' scalar factors, unless that product is identity.
    """
    if not isinstance(operator, WireOp):
        raise TypeError('operator must be a WireOp')
    Port(QUANTUM, qubit)  # rejects a qubit name the stream cannot write
    records: list[Record] = []
    # iter_gates gives an exact H/S/T word in execution order. Each run of H
    # and S between T gates is one Clifford. Replacing a run by its frame
    # contributes its scalar factor to phase, so exact equality is preserved.
    phase = 0
    clifford_word = ''
    for gate in operator.iter_gates():
        if gate == 'T':
            phase += _append_clifford(records, clifford_word, qubit)
            records.append(TGate(qubit))
            clifford_word = ''
        else:
            clifford_word += gate
    phase += _append_clifford(records, clifford_word, qubit)
    if phase % 8:
        records.append(Phase(phase % 8))
    return tuple(records)


Pair = tuple[int, int]


@dataclass(frozen=True, slots=True)
class Use:
    """A subcircuit and the caller wires bound to its wires in order.

    The binding is indexed by child wire, not by input or output port.
    output_wires lists the caller wires in the child's output port order.
    The representation shows only the binding to avoid printing a shared
    body once for every occurrence.
    """

    circuit: Circuit = field(repr=False)
    wires: tuple[int, ...]

    def __post_init__(self) -> None:
        if not isinstance(self.circuit, Circuit):
            raise TypeError('a use needs a Circuit')
        if type(self.wires) is not tuple or any(type(w) is not int for w in self.wires):
            raise TypeError('a use needs a tuple of wire indices')
        if len(self.wires) != self.circuit.wire_count:
            raise ValueError(f'a use needs {self.circuit.wire_count} wire indices')
        if len(set(self.wires)) != len(self.wires):
            raise ValueError('a use must bind distinct wires')
        if any(wire < 0 for wire in self.wires):
            raise ValueError('a use cannot bind a negative wire index')

    @property
    def output_wires(self) -> tuple[int, ...]:
        """The actual caller wires returned, in the child's output order."""
        if self.circuit.output_order is None and not self.circuit.discarded:
            return self.wires
        return tuple(self.wires[wire] for wire in self.circuit.output_wires)


Vertex = Pair | Use


def _stored_order(wire_count: int, wire_keys: list[tuple[int, ...]]) -> tuple[int, ...]:
    """Return vertex indices in stored order, using sorted wire sets as keys.

    A vertex waits for the previous vertex on each of its wires. Taking a
    vertex releases one dependency on the next vertex on each of its wires.
    Of the vertices with no dependencies left, take the smallest wire key.
    The key orders competing vertices; it never changes a use's binding.
    """
    previous = [None] * wire_count
    successors: list[list[int]] = [[] for _ in wire_keys]
    pending = [0] * len(wire_keys)
    for index, wires in enumerate(wire_keys):
        for wire in wires:
            predecessor = previous[wire]
            if predecessor is not None:
                successors[predecessor].append(index)
                pending[index] += 1
            previous[wire] = index

    ready = [(wires, i) for i, wires in enumerate(wire_keys) if pending[i] == 0]
    heapq.heapify(ready)
    order = []
    while ready:
        _, index = heapq.heappop(ready)
        order.append(index)
        for successor in successors[index]:
            pending[successor] -= 1
            if pending[successor] == 0:
                heapq.heappush(ready, (wire_keys[successor], successor))
    return tuple(order)


def _check_wire_set(value: object, wire_count: int, role: str) -> None:
    if type(value) is not frozenset:
        raise TypeError(f'{role} must be a frozenset of wire indices')
    for wire in value:
        if type(wire) is not int or not 0 <= wire < wire_count:
            raise ValueError(f'{role} contains {wire!r}, which is not a wire index')


@dataclass(frozen=True, slots=True, eq=False)
class Circuit:
    """A circuit of wires that meet at CZ vertices and subcircuit uses.

    segments[w] lists wire w's operators in execution order; it has one
    more entry than the number of vertices on wire w. vertices lists CZ
    wire pairs (a, b) with a < b or Use values, in stored order (see
    _stored_order and DESIGN.md).
    Wires in prepared start by preparing |0>; the others start at input
    ports, in wire order. Wires in measured end with a measurement. Mark
    a measured wire discarded to end its classical result without
    returning it. Each remaining wire is an output. output_order[i]
    is the wire returned at port i; the default is wire order. Changing
    output_order does not change the wires on which operations act.
    A use can prepare or measure a wire on the caller's boundary. The
    caller marks that wire accordingly and gives it an identity segment
    before that preparation or after that measurement.
    """

    segments: tuple[tuple[WireOp, ...], ...]
    vertices: tuple[Vertex, ...] = ()
    prepared: frozenset[int] = frozenset()
    measured: frozenset[int] = frozenset()
    output_order: tuple[int, ...] | None = field(default=None, kw_only=True)
    discarded: frozenset[int] = field(default=frozenset(), kw_only=True)

    def __post_init__(self) -> None:
        if type(self.segments) is not tuple:
            raise TypeError('segments must be a tuple with one entry per wire')
        for wire_segments in self.segments:
            if type(wire_segments) is not tuple or not wire_segments:
                raise TypeError('each wire needs a nonempty tuple of segments')
            for segment in wire_segments:
                if not isinstance(segment, WireOp):
                    raise TypeError('each segment must be a WireOp')
        wire_count = len(self.segments)
        _check_wire_set(self.prepared, wire_count, 'prepared')
        _check_wire_set(self.measured, wire_count, 'measured')
        _check_wire_set(self.discarded, wire_count, 'discarded')
        if not self.discarded <= self.measured:
            raise ValueError('only measured wires can be discarded')
        if self.output_order is not None:
            order = self.output_order
            if type(order) is not tuple or any(type(wire) is not int for wire in order):
                raise TypeError('output_order must be a tuple of wire indices')
            survivors = set(range(wire_count)) - self.discarded
            if len(order) != len(survivors) or set(order) != survivors:
                raise ValueError('output_order must list every surviving wire exactly once')
        if type(self.vertices) is not tuple:
            raise TypeError('vertices must be a tuple of CZ wire pairs or Use values')

        events_per_wire = [0] * wire_count
        wire_keys = []
        measured_by_use: set[int] = set()
        for vertex in self.vertices:
            if isinstance(vertex, Use):
                wires = vertex.wires
                if any(wire >= wire_count for wire in wires):
                    raise ValueError(f'use binds a wire outside the {wire_count} caller wires')
            else:
                if (type(vertex) is not tuple or len(vertex) != 2
                        or not all(type(wire) is int for wire in vertex)):
                    raise TypeError('each vertex must be a CZ wire pair or a Use')
                first, second = vertex
                if not 0 <= first < second < wire_count:
                    raise ValueError(
                        f'vertex {vertex} must join two wires a < b of the {wire_count}')
                wires = vertex
            for wire in wires:
                if wire in measured_by_use:
                    raise ValueError(f'wire {wire} cannot be used after a subcircuit measures it')
            if isinstance(vertex, Use):
                for child_wire in vertex.circuit.prepared:
                    wire = wires[child_wire]
                    if wire not in self.prepared or events_per_wire[wire] != 0:
                        raise ValueError(
                            f'a subcircuit can only prepare unused prepared wire {wire}')
                    if not self.segments[wire][0].is_identity:
                        raise ValueError(
                            f'wire {wire} needs an identity segment before preparation')
                for child_wire in vertex.circuit.measured:
                    wire = wires[child_wire]
                    if wire not in self.measured:
                        raise ValueError(
                            f'wire {wire} must be measured if a subcircuit measures it')
                    if not self.segments[wire][-1].is_identity:
                        raise ValueError(
                            f'wire {wire} needs an identity segment after measurement')
                    if child_wire in vertex.circuit.discarded and wire not in self.discarded:
                        raise ValueError(
                            f'wire {wire} must be discarded if a subcircuit discards it')
                    measured_by_use.add(wire)
            for wire in wires:
                events_per_wire[wire] += 1
            wire_keys.append(tuple(sorted(wires)))

        for wire, count in enumerate(events_per_wire):
            if len(self.segments[wire]) != count + 1:
                raise ValueError(
                    f'wire {wire} meets {count} vertices, so it needs {count + 1} '
                    f'segments, not {len(self.segments[wire])}')
        if _stored_order(wire_count, wire_keys) != tuple(range(len(self.vertices))):
            raise ValueError('vertices are not in stored order')

    def _structural_key(self, child_values: dict[int, int]) -> tuple:
        """Replace each child by its previously computed identifier or hash."""
        vertices = []
        for vertex in self.vertices:
            if type(vertex) is Use and type(vertex.circuit) is Circuit:
                vertices.append((Use, child_values[id(vertex.circuit)], vertex.wires))
            else:
                # CZ pairs are already local values. Subclasses can define
                # additional fields and their own equality and hash methods.
                vertices.append(vertex)
        return (type(self), self.segments, tuple(vertices), self.prepared,
                self.measured, self.output_order, self.discarded)

    def __eq__(self, other: object) -> bool:
        """Compare authored structure, including the binding at every use."""
        if self is other:
            return True
        if type(self) is not type(other):
            return NotImplemented

        # Both roots use the same table. Equal keys get the same integer,
        # whether their bodies were shared or constructed independently.
        identifiers: dict[tuple, int] = {}
        by_object: dict[int, int] = {}
        for root in (self, other):
            for circuit in _bottom_up(root):
                if id(circuit) not in by_object:
                    key = circuit._structural_key(by_object)
                    by_object[id(circuit)] = identifiers.setdefault(key, len(identifiers))
        return by_object[id(self)] == by_object[id(other)]

    def __hash__(self) -> int:
        """Hash the same fields bottom-up, including repeated uses in order."""
        hashes: dict[int, int] = {}
        for circuit in _bottom_up(self):
            hashes[id(circuit)] = hash(circuit._structural_key(hashes))
        return hashes[id(self)]

    @property
    def wire_count(self) -> int:
        return len(self.segments)

    @property
    def input_wires(self) -> tuple[int, ...]:
        """The wires that start at input ports; input port i is the i-th of them."""
        return tuple(
            wire for wire in range(self.wire_count) if wire not in self.prepared)

    @property
    def inputs(self) -> tuple[str, ...]:
        """Input port kinds: one quantum port for each wire that is not prepared."""
        return (QUANTUM,) * len(self.input_wires)

    @property
    def output_wires(self) -> tuple[int, ...]:
        """The wire returned at each output port, in port order."""
        if self.output_order is None:
            return tuple(w for w in range(self.wire_count) if w not in self.discarded)
        return self.output_order

    @property
    def outputs(self) -> tuple[str, ...]:
        """Output port kinds in port order: classical if measured, else quantum."""
        return tuple(
            CLASSICAL if wire in self.measured else QUANTUM
            for wire in self.output_wires
        )

    @property
    def t_count(self) -> int:
        """Count T gates in the chosen decomposition without expanding uses."""
        counts: dict[int, int] = {}
        for circuit in _bottom_up(self):
            own = sum(operator.t_count for wire in circuit.segments for operator in wire)
            calls = sum(counts[id(v.circuit)] for v in circuit.vertices if isinstance(v, Use))
            counts[id(circuit)] = own + calls
        return counts[id(self)]

    def to_stream(self, names: tuple[str, ...] | None = None) -> tuple[Record, ...]:
        """This circuit as a checked stream, with one body per definition.

        names gives the stream names in wire-index order; the default is
        q0, q1, and so on. Names do not enter the digest. Each definition
        retains its own exact phase; every use contributes that phase.
        """
        if names is None:
            names = tuple(f'q{wire}' for wire in range(self.wire_count))
        if (type(names) is not tuple or len(names) != self.wire_count
                or any(type(name) is not str for name in names)
                or len(set(names)) != self.wire_count):
            raise ValueError('names must be a tuple of distinct names, one per wire')

        for name in names:
            Port(QUANTUM, name)  # validate even wires hidden by a subcircuit

        bodies: dict[int, _LoweredBody] = {}
        for circuit in _bottom_up(self):
            bodies[id(circuit)] = _definition(circuit, bodies)
        records = tuple(_stream_records(self, names, bodies))
        check_stream(records)
        return records


def _bottom_up(root: Circuit) -> Iterator[Circuit]:
    """Visit each authored object once, after visiting the circuits it uses.

    Using object identities avoids recursively hashing or comparing every
    occurrence of a shared circuit. Stream identity is determined separately
    from each body's digest.
    """
    seen = {id(root)}
    stack = [(root, iter(root.vertices))]
    while stack:
        circuit, vertices = stack[-1]
        for vertex in vertices:
            if isinstance(vertex, Use) and id(vertex.circuit) not in seen:
                child = vertex.circuit
                seen.add(id(child))
                stack.append((child, iter(child.vertices)))
                break
        else:
            stack.pop()
            yield circuit


@dataclass(frozen=True, slots=True)
class _LoweredBody:
    definition: Definition
    # Canonical names are consecutive integers written as strings.
    # wires[i] is the authored wire given canonical name str(i).
    wires: tuple[int, ...]


def _definition(circuit: Circuit, children: dict[int, _LoweredBody]) -> _LoweredBody:
    """Lower one body with canonical local names and requests for its uses."""
    names = {wire: str(i) for i, wire in enumerate(circuit.input_wires)}
    inputs = tuple(Port(QUANTUM, name) for name in names.values())
    body: list[Record] = []
    next_segment = [0] * circuit.wire_count
    measured_by_use: set[int] = set()
    phase = 0

    def introduce(wire: int) -> None:
        names[wire] = str(len(names))

    def emit_segment(wire: int) -> None:
        nonlocal phase
        if wire not in names:
            introduce(wire)
            body.append(Prepare(names[wire]))
        segment = circuit.segments[wire][next_segment[wire]]
        for record in lower_operator(segment, names[wire]):
            if isinstance(record, Phase):
                phase += record.exponent
            else:
                body.append(record)
        next_segment[wire] += 1

    for vertex in circuit.vertices:
        if isinstance(vertex, Use):
            child = vertex.circuit
            child_definition = children[id(child)].definition
            # Segments precede the use in caller wire order. The binding has
            # its own order, which determines argument roles.
            for child_wire, wire in sorted(enumerate(vertex.wires), key=lambda pair: pair[1]):
                if child_wire in child.prepared:
                    next_segment[wire] += 1  # placeholder I before the qubit exists
                else:
                    emit_segment(wire)
            arguments = tuple(Port(QUANTUM, names[vertex.wires[i]]) for i in child.input_wires)
            results = []
            # The checker introduces new names in output-list order. An
            # unintroduced result wire is one the child has prepared.
            for wire, port in zip(vertex.output_wires, child_definition.outputs):
                if wire not in names:
                    introduce(wire)
                results.append(Port(port.kind, names[wire]))
            body.append(Request(child_definition.digest, arguments, tuple(results)))
            for child_wire in sorted(child.measured):
                wire = vertex.wires[child_wire]
                measured_by_use.add(wire)
                if wire in circuit.discarded and child_wire not in child.discarded:
                    # The child returned a classical bit; the caller ends it.
                    body.append(Discard(names[wire]))
        else:
            first, second = vertex
            emit_segment(first)
            emit_segment(second)
            body.append(CZGate(names[first], names[second]))
    for wire in range(circuit.wire_count):
        if wire not in measured_by_use:
            emit_segment(wire)
            if wire in circuit.measured:
                body.append(Measure(names[wire]))
                if wire in circuit.discarded:
                    body.append(Discard(names[wire]))
    outputs = tuple(Port(CLASSICAL if wire in circuit.measured else QUANTUM, names[wire])
                    for wire in circuit.output_wires)
    if phase % 8:
        body.append(Phase(phase % 8))
    definition = Definition(_digest(inputs, body, outputs), inputs, tuple(body), outputs)
    return _LoweredBody(definition, tuple(names))


def _stream_records(root: Circuit, root_names: tuple[str, ...],
                    bodies: dict[int, _LoweredBody]) -> Iterator[Record]:
    """Write first uses inline and later uses as requests, without recursion."""
    emitted: set[str] = set()

    def records(circuit: Circuit, names: tuple[str, ...]) -> Iterator[Record | tuple[Circuit, tuple[str, ...]]]:
        lowered = bodies[id(circuit)]
        definition = lowered.definition
        # The output list cannot name a consumed input or a private scratch
        # wire. Use the authored wire binding, which names both.
        def rename(local: str) -> str:
            return names[lowered.wires[int(local)]]

        def ports(local: tuple[Port, ...]) -> tuple[Port, ...]:
            return tuple(Port(p.kind, rename(p.name)) for p in local)

        yield Start(definition.digest, ports(definition.inputs))
        uses = (vertex for vertex in circuit.vertices if isinstance(vertex, Use))
        for record in definition.body:
            if isinstance(record, Request):
                use = next(uses)  # one request for each use, in vertex order
                if record.label in emitted:
                    yield Request(record.label, ports(record.inputs), ports(record.outputs))
                else:
                    yield use.circuit, tuple(names[wire] for wire in use.wires)
            else:
                yield _rename_operation(record, rename)
        yield End(definition.digest, ports(definition.outputs))
        emitted.add(definition.digest)

    stack = [records(root, root_names)]
    while stack:
        entry = next(stack[-1], None)
        if entry is None:
            stack.pop()
        elif isinstance(entry, tuple):
            # Suspend the caller and emit this child's first use.
            stack.append(records(*entry))
        else:
            yield entry
