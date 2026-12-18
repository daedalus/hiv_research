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

\* ---- resistance bounds (src/bnab_coverage.py: resistance_bounds) ----
\* f[a] = r[a]/D is the fraction of circulating strains resistant to
\* antibody a. Only antibodies that neutralise a strain can fail on it, so
\* for the hitters H(s, c) the failure probability is bracketed by
\*   optimistic  prod r[a] / D^|H|   (resistance independent across bnAbs)
\*   pessimistic max  r[a] / D      (resistance fully shared)
\* The operators below use the common denominator D^|H| and return the
\* covered-strain numerators, exactly the bracket's integer arithmetic.
CONSTANTS r, r2, D

ASSUME ResistanceInRange == \A a \in A : /\ r[a] \in 0..D
                                   /\ r[a] <= r2[a]
                                   /\ r2[a] \in 0..D

Hitters(c, s) == { a \in c : <<a, s>> \in N }

RECURSIVE Prod(_)
Prod(T) == IF T = {} THEN 1
           ELSE LET x == CHOOSE y \in T : TRUE IN x * Prod(T \ {x})

Max(T) == CHOOSE m \in T : \A x \in T : x <= m

\* everyone neutralises: no failure possible
Denom(c, s) == D^Cardinality(Hitters(c, s))

OptCovered(rr, c, s) == Denom(c, s) - Prod({ rr[a] : a \in Hitters(c, s) })

PessCovered(rr, c, s) ==
    IF Hitters(c, s) = {} THEN 0
    ELSE Denom(c, s) - Max({ rr[a] : a \in Hitters(c, s) })
                          * D^(Cardinality(Hitters(c, s)) - 1)

SensCovered(c, s) == IF Hitters(c, s) = {} THEN 0 ELSE Denom(c, s)

\* P5 the two assumptions bracket the resistance-free coverage
P5_BoundsBracket ==
    \A c \in SUBSET A, s \in S : /\ PessCovered(r, c, s) <= OptCovered(r, c, s)
                                /\ OptCovered(r, c, s) <= SensCovered(c, s)

\* P6 zero resistance reproduces the sensitive coverage exactly
P6_ZeroResistance ==
    (\A a \in A : r[a] = 0) =>
        \A c \in SUBSET A, s \in S : /\ OptCovered(r, c, s) = SensCovered(c, s)
                                   /\ PessCovered(r, c, s) = SensCovered(c, s)

\* P7 more resistance never increases covered strains
P7_ResistanceMonotone ==
    \A c \in SUBSET A, s \in S : /\ OptCovered(r2, c, s) <= OptCovered(r, c, s)
                                /\ PessCovered(r2, c, s) <= PessCovered(r, c, s)

InvRes ==
    /\ P5_BoundsBracket
    /\ P6_ZeroResistance
    /\ P7_ResistanceMonotone

Inv ==
    /\ P1_CoverageMonotone
    /\ P2_ResilienceMonotone
    /\ P3_ResilientSubsetCovered
    /\ P4_ResilientIsMultiClass

=======================================================================
