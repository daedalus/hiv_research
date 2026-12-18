--------------------------- MODULE EnvMap ---------------------------
\* Formal specification of the reference-anchored position mapping in
\* src/lib/align.py (aligned_pairs / map_to_reference): walk the alignment
\* columns keeping 0-based counters over the reference and the query, advance
\* a counter only on a non-gap character, and emit a pair only where both are
\* non-gap.
\*
\* Invariants: I1 emitted positions are in range, I2 the pairs are strictly
\* order-preserving (an off-by-one or a shifted gap breaks it), I3 the emitted
\* set equals a direct prefix count over the consumed columns (running
\* counters vs naive counting - two derivations of the same set), I4 the
\* counters equal those prefix counts minus one, I5 the reference positions
\* are distinct (a duplicate would be silently overwritten in the dict).
EXTENDS Integers, Naturals, FiniteSets, Sequences, TLC

CONSTANTS Columns, RefLen, QueryLen

\* number of non-gap characters of one side in the first i columns
RefCount(i) == Cardinality({ j \in 1..i : Columns[j][1] # "-" })
QueryCount(i) == Cardinality({ j \in 1..i : Columns[j][2] # "-" })

ASSUME RefFits == RefCount(Len(Columns)) <= RefLen
ASSUME QueryFits == QueryCount(Len(Columns)) <= QueryLen

VARIABLES consumed, rpos, qpos, emitted

\* rpos/qpos start at -1 like the code, so the first residue is position 0
Init == consumed = 0 /\ rpos = -1 /\ qpos = -1 /\ emitted = {}

Step ==
    LET col == Columns[consumed + 1]
        r2 == rpos + (IF col[1] # "-" THEN 1 ELSE 0)
        q2 == qpos + (IF col[2] # "-" THEN 1 ELSE 0)
        both == col[1] # "-" /\ col[2] # "-"
    IN consumed < Len(Columns)
       /\ consumed' = consumed + 1
       /\ rpos' = r2
       /\ qpos' = q2
       /\ emitted' = IF both THEN emitted \cup {<<r2, q2>>} ELSE emitted

Next == Step
        \/ (consumed = Len(Columns) /\ UNCHANGED <<consumed, rpos, qpos, emitted>>)

Spec == Init /\ [][Next]_<<consumed, rpos, qpos, emitted>>

\* ---- properties ----
\* I1: emitted positions are 0-based indices into the two sequences.
I1_Bounds == \A p \in emitted : p[1] \in 0..RefLen-1 /\ p[2] \in 0..QueryLen-1

\* I2: strictly order-preserving, so no duplicate reference position.
I2_Monotone == \A p, q \in emitted : p[1] < q[1] => p[2] < q[2]

\* I3: the walk emits exactly the both-non-gap pairs of the consumed prefix,
\* with positions counted directly from the prefix.
I3_Exact == emitted =
    { <<RefCount(j) - 1, QueryCount(j) - 1>> :
        j \in { k \in 1..consumed : Columns[k][1] # "-" /\ Columns[k][2] # "-" } }

\* I4: the counters are the prefix counts minus one.
I4_Counters == rpos = RefCount(consumed) - 1 /\ qpos = QueryCount(consumed) - 1

\* I5: the reference positions are distinct (a dict would drop a duplicate).
I5_Distinct == Cardinality({ p[1] : p \in emitted }) = Cardinality(emitted)

Inv == I1_Bounds /\ I2_Monotone /\ I3_Exact /\ I4_Counters /\ I5_Distinct
=====================================================================
