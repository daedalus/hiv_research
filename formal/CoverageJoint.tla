--------------------- MODULE CoverageJoint ---------------------
\* Joint attainability of the per-strain resistance bracket in Coverage.tla.
\*
\* The per-strain operators plug q = f in as the conditional failure
\* probability at every strain. A physical joint instead assigns each strain s
\* a failure subset F of Hitters(c, s) with an integer count m[<<s, F>>]:
\*   - each strain carries the same mass MASS (equal strain weights, so
\*     D = |S| * MASS),
\*   - each antibody in the combo fails on exactly r[a] strain-mass overall
\*     (its global marginal),
\*   - the mean covered-strain numerator is
\*       JointCovered == D - Sum_s m[<<s, Hitters(c, s)>>]
\*     (a strain nobody in the combo hits is never covered: its all-fail
\*     count is the whole MASS).
\*
\* P9 JointCovered never exceeds the mean OptCovered: the lower Frechet bound
\* is convex in the conditional marginals, so averaging cannot beat its value
\* at the mean f (Jensen). The pessimistic mean has no such guarantee in
\* either direction - CoveragePanel4 exhibits a joint below it and none
\* reaching the optimistic mean.
EXTENDS Coverage

ASSUME EqualWeights == \E x \in Nat : D = Cardinality(S) * x

MASS == D \div Cardinality(S)

RECURSIVE ProdF(_, _)
ProdF(T, g) == IF T = {} THEN 1
               ELSE LET x == CHOOSE y \in T : TRUE IN g[x] * ProdF(T \ {x}, g)

Cells(c) == UNION { {s} \X SUBSET Hitters(c, s) : s \in S }

\* every joint consistent with the marginals; empty when r is impossible
\* (some antibody resistant on more strain-mass than it neutralises)
Joint(c) ==
    LET cells == Cells(c) IN
    { m \in [cells -> 0..MASS] :
        /\ \A s \in S :
             SumF(SUBSET Hitters(c, s),
                  [F \in SUBSET Hitters(c, s) |-> m[<<s, F>>]]) = MASS
        /\ \A a \in c :
             SumF({ cell \in cells : a \in cell[2] },
                  [cell \in { cell \in cells : a \in cell[2] } |-> m[cell]])
                 = r[a] }

JointCovered(c, m) == D - SumF(S, [s \in S |-> m[<<s, Hitters(c, s)>>]])

ProdDen(c) == ProdF(S, [s \in S |-> Denom(c, s)])

\* The mean per-strain values are compared as integers scaled by
\* D * ProdDen(c): JointNum is JointCovered/|S| scaled, Mean*Num the means.

JointNum(c, m) == JointCovered(c, m) * Cardinality(S) * ProdDen(c)

MeanOptNum(c) ==
    SumF(S, [s \in S |->
             OptCovered(r, c, s) * D * (ProdDen(c) \div Denom(c, s))])

MeanPessNum(c) ==
    SumF(S, [s \in S |->
             PessCovered(r, c, s) * D * (ProdDen(c) \div Denom(c, s))])

P9_JointNestsInMeanOpt ==
    \A c \in SUBSET A : \A m \in Joint(c) : JointNum(c, m) <= MeanOptNum(c)

InvJoint == P9_JointNestsInMeanOpt

================================================================
