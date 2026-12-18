--------------------------- MODULE EnvRobust ---------------------------
\* Formal specification of the Track 1b selection logic in
\* src/env_vulnerability.py: a position is robustly conserved when every
\* well-populated cluster with data reaches the identity threshold (the
\* minimum over those clusters), the shortlist keeps robust and exposed
\* positions, and shortlisted positions group into stretches (neighbours at
\* most GAP apart, transitively).
\*
\* Exact integer arithmetic: identity[c][i] = num[c][i] / den[c][i] and
\* Conserved(c, i) == num[c][i] * RDEN >= RNUM * den[c][i], with
\* RNUM/RDEN = 17/20 = 0.85 (env.ROBUST_THRESH). hasData[c][i] is the code's
\* `ok` (>= 3 valid sequences and a reference residue), so a cluster without
\* data is skipped exactly like NaN in nanmin. Exposure is an input set at
\* its own threshold (0.20).
\*
\* Invariants: I1 soundness, I2 exposure and data, I3 monotone in the well
\* set (except from the empty set, where NaN flips to a value), I4 the empty
\* well set gives an empty shortlist, I5-I9 the stretch partition
\* (equivalence, connectivity, ordering, bounded steps).
EXTENDS Naturals, FiniteSets, TLC

CONSTANTS Pos, C, well, num, den, hasData, exposed, GAP

RNUM == 17
RDEN == 20

ASSUME WellSubset == well \subseteq C
ASSUME ExposedSubset == exposed \subseteq Pos
\* Positions are naturals so gap comparisons never wrap around.
ASSUME PosNat == Pos \subseteq Nat
\* A fraction exists wherever one is compared.
ASSUME DenPositive == \A c \in C, i \in Pos : den[c][i] > 0
\* GAP is the code's STRETCH_GAP.
ASSUME GapNat == GAP \in Nat

Conserved(c, i) == num[c][i] * RDEN >= RNUM * den[c][i]

HasDataOf(S, i) == \E c \in S : hasData[c][i]

\* The min over the clusters in S that have data, as a predicate (no floats).
RobustOf(S, i) == HasDataOf(S, i)
                   /\ \A c \in S : hasData[c][i] => Conserved(c, i)

\* The code's candidate set: robust and exposed. The existential in RobustOf
\* is why an empty well set gives {}, not the vacuous all-exposed set.
ShortlistOf(S) == { i \in Pos : RobustOf(S, i) /\ i \in exposed }

\* ---- stretches: connected components of the shortlist under gaps <= GAP ----
Cand == ShortlistOf(well)

Near(x, y) == x \in Cand /\ y \in Cand
              /\ (IF x <= y THEN y - x ELSE x - y) <= GAP

Closed(S) == \A x \in S, y \in Cand : Near(x, y) => y \in S

\* Least closed set containing i: an intersection over all closed sets,
\* which is the transitive closure without recursion.
Chain(i) == { j \in Cand :
              \A S \in SUBSET Cand : (i \in S /\ Closed(S)) => j \in S }

\* ---- properties ----
\* I1: a shortlisted position reaches the threshold in every well cluster
\* that has data (the min is a lower bound).
I1_Sound == \A i \in ShortlistOf(well), c \in well :
    hasData[c][i] => Conserved(c, i)

\* I2: a shortlisted position has data and is exposed.
I2_Exposed == ShortlistOf(well) \subseteq
    { i \in Pos : HasDataOf(well, i) /\ i \in exposed }

\* I3: on positions where the smaller cluster set already has data, adding
\* clusters can only shrink the shortlist (the min can only decrease). Plain
\* monotonicity is false: a position without data in S1 can enter through a
\* new cluster, and the empty set shortlists nothing (I4).
I3_ClusterMonotone == \A S1, S2 \in SUBSET C :
    S1 \subseteq S2 =>
        ShortlistOf(S2) \intersect { i \in Pos : HasDataOf(S1, i) }
            \subseteq ShortlistOf(S1)

\* I4: no well-populated cluster gives an empty shortlist.
I4_EmptyWell == ShortlistOf({}) = {}

\* I5: every candidate is in its own chain (a least closed set).
I5_Partition == \A i \in Cand : i \in Chain(i)

\* I6: chains are equal or disjoint.
I6_Equivalence == \A i, j \in Cand :
    Chain(i) = Chain(j) \/ Chain(i) \intersect Chain(j) = {}

\* I7: connectivity is transitive.
I7_Connected == \A i \in Cand : \A j \in Chain(i) : Chain(j) = Chain(i)

\* I8: distinct chains do not interleave (they are ordered intervals).
I8_Ordered == \A i, j \in Cand : Chain(i) # Chain(j) =>
    \/ (\A x \in Chain(i), y \in Chain(j) : x < y)
    \/ (\A x \in Chain(i), y \in Chain(j) : y < x)

\* I9: consecutive members of a chain are at most GAP apart.
I9_Steps == \A i \in Cand : \A x \in Chain(i) : \A y \in Chain(i) :
    x < y /\ (\A z \in Chain(i) : x < z => y <= z) => y - x <= GAP

Inv == I1_Sound /\ I2_Exposed /\ I3_ClusterMonotone /\ I4_EmptyWell
       /\ I5_Partition /\ I6_Equivalence /\ I7_Connected /\ I8_Ordered
       /\ I9_Steps
=============================================================================
