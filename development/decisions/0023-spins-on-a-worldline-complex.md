# 0023. Spins on a Worldline Complex

- **Status:** Accepted, provisionally (2026-12-03).
- **Date:** 2026-12-03
- **Decided by:** Claude, at the infrastructure's request (its ADR 0207) that a society's record of events be read as a 2-complex whose faces carry spins encoding the events' details.

## 1. Context

The worldline complex of a record of encounters (decision 0004's slice, `topology/worldlines.hpp`) has the events as vertices, each participant's segments between consecutive events as edges, and a lens for each pair between consecutive meetings as faces. To read a labelled record on it, each face needs a label that composes. The labels should form an abelian group in which a label's change is the difference of two labels, and in which the labels around a participant can be added. The infrastructure's history complex already labels lenses by ℤ₂ (the sign of a tie). A record whose events carry many details needs a label for each detail at once.

## 2. Decision

`topology/include/morphe/topology/spins.hpp`: a **spin** is a finite set of atoms, an element of ℤ₂^N under symmetric difference, N the size of a code fixed by the caller. Each spin S also names the character χ_S(T) = (−1)^{|S∩T|}.

- **Closure.** `closed(R)` appends to a record a moment at which every participant is present and every pair that has met meets again. Then every meeting before the moment opens exactly one lens (**Proposition 1**), and a labelling of the record's meetings is a labelling of the faces. `opened(W, pair, k)` names the lens the k-th meeting opens.
- **Boundary.** The boundary of a labelling on a segment is the ⊕ of the spins of the lenses whose words pass along it. `boundary` computes it for every segment at once by differences along each worldline, in O(F·|S| + E) for F lenses and E segments. `is_cycle` says whether every boundary vanishes, that is, whether the labelling is a 2-cycle of the complex with coefficients in ℤ₂^N.
- **The network of a moment.** `cut(R, W, spins, N, after)` cuts the complex just after an event. The **nodes** are the participants alive across the cut, each on its segment there. The **links** are the lenses that span the cut, each with its spin. A node's **defect** is the ⊕ of its links' spins, and the defect equals the boundary on the node's segment (**Proposition 2**). So a labelling is a 2-cycle exactly when every network is admissible, every defect vanishing.
- **Jumps.** `jump(W, spins, pair, k)` is the spin of the k-th lens of a pair ⊕ the spin of the one before: what the k-th meeting changed.
- **Morphisms.** A partial map of codes a: [N] ⇀ [M] pushes a spin forward: each atom goes to its image, atoms without an image are forgotten, and images met an even number of times cancel (`pushforward`). The pushforward is a group homomorphism ℤ₂^N → ℤ₂^M. It commutes with the boundary and with every cut (**Proposition 3**), so coarsening a code and reading the network commute. The proofs are in the header.

## 3. Alternatives Considered

- **Labels in an arbitrary abelian group.** That is more general, but every use so far is a set of features, ℤ₂^N is exact and finite, and a spin as a sorted set of atoms is readable as it stands. A template over the group may follow when a second group is needed (CLAUDE.md §3, abstract late).
- **Labels on vertices.** An event's details could label its vertex. A face's label says what holds between two participants from one meeting to the next. That is the reading a relation needs, and the boundary is then defined.
- **SU(2) spins as in spin foams.** physis keeps spin foams with representations of SU(2) and their amplitudes. Here the spins are discrete features, not representations, and no amplitude is computed; the name follows the Ising and ℤ₂ gauge usage.

## 4. Consequences

`check_morphe_spins`, 17 checks:

- ℤ₂^N's group and character laws, on 300 random triples.
- The theta, closed at its moment: labelled alike on each interval, it is a 2-cycle and its network is admissible. One lens relabelled leaves a defect at exactly its two participants, in exactly the atoms changed.
- On 120 random records: Propositions 1, 2 and 3; the boundary by differences equals the boundary along each lens's word; a labelling is a cycle exactly when every network is admissible (26 cycles among the 120); jumps telescope.
- Faulty labellings, cuts after the moment and maps that miss an atom are refused.

The infrastructure's communities domain labels the faces of a society's record with spins (its module `events`, ADR 0207).
