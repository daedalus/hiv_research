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
\*   P5-P7 The resistance bounds bracket the resistance-free coverage, are
\*      exact without resistance, and shrink as resistance grows.
\*   P8 The function sum counts multiplicity (a set-valued Sum would collapse
\*      equal terms - it did, until the joint enumeration needed the exact sum).
\* CoverageJoint.tla adds the exhaustive joint distribution behind the
\* per-strain resistance values, which are pointwise, not jointly attainable.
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
\* per strain with H = Hitters(c, s), coverage = 1 - P(all fail) and, for
\* conditional failure probabilities q(a, s), the Frechet bounds over every
\* joint distribution of failures bracket P(all fail):
\*   max(0, sum q - (|H|-1))  <=  P(all fail)  <=  min q
\* PessCovered and OptCovered plug q = f in at *every* strain. That is
\* pointwise only: the nested joint (fail a iff U < f[a]) also fails
\* antibodies on strains they do not neutralise, so when hit sets differ the
\* endpoints need not be jointly attainable - CoverageJoint.tla enumerates
\* the physical joints. PessCovered is the worst-case value at q = f,
\* OptCovered the best case, and coverage_independent (1 - prod f[a]) is a
\* model value strictly inside, not an endpoint. The operators use D^|H| and
\* return covered-strain numerators, exactly the bracket's integer arithmetic.
CONSTANTS r, r2, D

ASSUME ResistanceInRange == \A a \in A : /\ r[a] \in 0..D
                                   /\ r[a] <= r2[a]
                                   /\ r2[a] \in 0..D

Hitters(c, s) == { a \in c : <<a, s>> \in N }

\* sum a function over a set: summing a set of values would collapse equal
\* terms, so { rr[a] : a \in Hitters } loses duplicates
RECURSIVE SumF(_, _)
SumF(T, g) == IF T = {} THEN 0
              ELSE LET x == CHOOSE y \in T : TRUE IN g[x] + SumF(T \ {x}, g)

Max(T) == CHOOSE m \in T : \A x \in T : x <= m

Min(T) == CHOOSE m \in T : \A x \in T : m <= x

\* everyone neutralises: no failure possible
Denom(c, s) == D^Cardinality(Hitters(c, s))

\* worst case: P(all fail) = min f
PessCovered(rr, c, s) ==
    IF Hitters(c, s) = {} THEN 0
    ELSE Denom(c, s) - Min({ rr[a] : a \in Hitters(c, s) })
                          * D^(Cardinality(Hitters(c, s)) - 1)

\* best case: P(all fail) = max(0, sum f - (|H|-1))
OptCovered(rr, c, s) ==
    IF Hitters(c, s) = {} THEN 0
    ELSE Denom(c, s) - Max({ 0,
              SumF(Hitters(c, s), [a \in Hitters(c, s) |-> rr[a]])
              - (Cardinality(Hitters(c, s)) - 1) * D })
              * D^(Cardinality(Hitters(c, s)) - 1)

SensCovered(c, s) == IF Hitters(c, s) = {} THEN 0 ELSE Denom(c, s)

\* P5 the sharp bracket nests inside the resistance-free coverage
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

\* P8 the function sum counts multiplicity: |T| copies of 1 sum to |T|,
\* which a set-valued Sum fails (Sum({1}) = 1 for every non-empty T)
P8_SumCountsMultiplicity ==
    \A T \in SUBSET A : SumF(T, [a \in T |-> 1]) = Cardinality(T)

InvRes ==
    /\ P5_BoundsBracket
    /\ P6_ZeroResistance
    /\ P7_ResistanceMonotone

Inv ==
    /\ P1_CoverageMonotone
    /\ P2_ResilienceMonotone
    /\ P3_ResilientSubsetCovered
    /\ P4_ResilientIsMultiClass
    /\ P8_SumCountsMultiplicity

=======================================================================
