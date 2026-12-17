---------------------------- MODULE Coverage ----------------------------
\* Formal specification of the discrete logic in src/bnab_coverage.py.
\* A finite set of strains S, antibodies A, a susceptibility relation N
\* (N \subseteq A \times S), and an epitope-class map cls : A -> SomeSet.
\*
\* We verify four properties over ALL antibody combinations (SUBSET A):
\*   P1 Coverage is monotone under adding antibodies.
\*   P2 Resilient coverage is monotone under adding antibodies.
\*   P3 Resilient strains are always covered.
\*   P4 A strain is resilient  <=>  it is hit by >= 2 distinct classes.
\*      (This is the identity that justifies the durability metric:
\*       durability = |Resilient| / |S|.)
\*
\* TLA+ verifies this logic, not the floating-point IC50 values or the ODE
\* numerics in Track 2 - those are outside what TLC can check.
EXTENDS Naturals, FiniteSets, TLC

CONSTANTS S, A, N, cls

\* strains neutralised by at least one antibody in the combination
Hit(combo) == { s \in S : \E a \in combo : <<a, s>> \in N }

\* distinct epitope classes that hit strain s using antibodies in combo
ClassesHit(combo, s) ==
    LET hitters == { a \in combo : <<a, s>> \in N }
    IN  { cls[a] : a \in hitters }

\* covered strains held by at most one class (one mutation escapes them)
Fragile(combo) == { s \in Hit(combo) : Cardinality(ClassesHit(combo, s)) <= 1 }

\* covered strains held by >= 2 classes
Resilient(combo) == Hit(combo) \ Fragile(combo)

P1_CoverageMonotone ==
    \A c1, c2 \in SUBSET A : c1 \subseteq c2 => Hit(c1) \subseteq Hit(c2)

P2_ResilienceMonotone ==
    \A c1, c2 \in SUBSET A : c1 \subseteq c2 => Resilient(c1) \subseteq Resilient(c2)

P3_ResilientSubsetCovered ==
    \A c \in SUBSET A : Resilient(c) \subseteq Hit(c)

P4_ResilientIsMultiClass ==
    \A c \in SUBSET A :
        Resilient(c) = { s \in S : Cardinality(ClassesHit(c, s)) >= 2 }

Inv ==
    /\ P1_CoverageMonotone
    /\ P2_ResilienceMonotone
    /\ P3_ResilientSubsetCovered
    /\ P4_ResilientIsMultiClass

=======================================================================
