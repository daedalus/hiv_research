------------------------ MODULE CigarWalk -------------------------
\* Formal specification of the CIGAR accounting in
\* src/hiv_fusion_detect.py (aligned_query_length / parse_sam_segments):
\* walk the ops of a CIGAR left to right, advance the query counter only on
\* ops that consume the query (M, I, =, X) and the reference counter only on
\* ops that consume the reference (M, D, N, =, X); S, H and P consume neither.
\*
\* The counters are compared with direct prefix sums (two derivations of the
\* same totals), and the SAM read-length accounting
\* aligned + soft-clipped = len(SEQ) is the invariant a malformed CIGAR breaks.
EXTENDS Naturals, Sequences, TLC

CONSTANTS Ops, ReadLen

QueryOps == {"M", "I", "=", "X"}
RefOps == {"M", "D", "N", "=", "X"}

ASSUME OpsWellFormed == Ops \in Seq(Nat \times {"M", "I", "D", "N", "S", "H", "P", "=", "X"})
ASSUME ReadLenNat == ReadLen \in Nat

\* direct prefix sums, recursive over the op index
RECURSIVE QuerySum(_), RefSum(_), SoftSum(_)
QuerySum(k) == IF k = 0 THEN 0 ELSE
    QuerySum(k - 1) + (IF Ops[k][2] \in QueryOps THEN Ops[k][1] ELSE 0)
RefSum(k) == IF k = 0 THEN 0 ELSE
    RefSum(k - 1) + (IF Ops[k][2] \in RefOps THEN Ops[k][1] ELSE 0)
SoftSum(k) == IF k = 0 THEN 0 ELSE
    SoftSum(k - 1) + (IF Ops[k][2] = "S" THEN Ops[k][1] ELSE 0)

VARIABLES i, qpos, rpos

Init == i = 0 /\ qpos = 0 /\ rpos = 0

Step ==
    i < Len(Ops) /\
    LET op == Ops[i + 1] IN
    i' = i + 1 /\
    qpos' = qpos + (IF op[2] \in QueryOps THEN op[1] ELSE 0) /\
    rpos' = rpos + (IF op[2] \in RefOps THEN op[1] ELSE 0)

Next == Step \/ (i = Len(Ops) /\ UNCHANGED <<i, qpos, rpos>>)

Spec == Init /\ [][Next]_<<i, qpos, rpos>>

\* ---- properties ----
\* I1: the query counter never passes the read length.
I1_QueryBound == qpos <= ReadLen

\* I2: after k ops the counter equals the direct prefix sum.
I2_QueryExact == qpos = QuerySum(i)

\* I3: the reference counter is its own prefix sum.
I3_RefExact == rpos = RefSum(i)

\* I4: a well-formed SAM CIGAR accounts for the whole read:
\* aligned query + soft clips = len(SEQ). Hard clips are not in SEQ.
I4_SeqAccounting == i = Len(Ops) => qpos + SoftSum(i) = ReadLen

Inv == I1_QueryBound /\ I2_QueryExact /\ I3_RefExact /\ I4_SeqAccounting
===================================================================
