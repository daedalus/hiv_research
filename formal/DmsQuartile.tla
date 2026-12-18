-------------------------- MODULE DmsQuartile --------------------------
\* Formal specification of the quartile labelling in
\* src/dms_validation.py: positions are labelled top (>= q75) or bottom
\* (<= q25) quartile of a measurement, with the pandas linear-interpolation
\* quantile, inclusive thresholds, and no label where the value is missing.
\*
\* Exact integer arithmetic: values are naturals and the quantile is a
\* quarter-integer QNum / 4, so the comparisons are integral
\* (4 * val[p] >= QNum(3)) and a tie at the threshold is included.
\* Kth(k) is the k-th order statistic, defined without sorting.
\*
\* Invariants: I1 the top labels are an upper set, I2 the bottom labels are a
\* lower set, I3 at least a quarter of the present positions are top
\* labelled, I4 constant data labels everything both ways.
EXTENDS Naturals, FiniteSets, TLC

CONSTANTS Pos, present, val

ASSUME PresentSubset == present \subseteq Pos
ASSUME PresentNonempty == present # {}
ASSUME ValNat == \A p \in present : val[p] \in Nat

n == Cardinality(present)

\* k-th smallest value (1-based), exact under ties.
Kth(k) == CHOOSE v \in {val[p] : p \in present} :
    Cardinality({p \in present : val[p] <= v}) >= k
    /\ Cardinality({p \in present : val[p] < v}) < k

\* quarter * (n - 1) = 4k + r, so the quantile is (a1*(4-r) + a2*r) / 4.
QNum(quarter) ==
    LET num == quarter * (n - 1)
        k == num \div 4
        r == num - 4 * k
        a1 == Kth(k + 1)
        a2 == Kth(IF k + 2 <= n THEN k + 2 ELSE n)
    IN IF r = 0 THEN 4 * a1 ELSE a1 * (4 - r) + a2 * r

\* inclusive, so ties at the threshold all count
High(p) == p \in present /\ 4 * val[p] >= QNum(3)
Low(p) == p \in present /\ 4 * val[p] <= QNum(1)

\* ---- properties ----
\* I1: the top labels are an upper set.
I1_Upper == \A p, q \in present : High(p) /\ val[p] <= val[q] => High(q)

\* I2: the bottom labels are a lower set.
I2_Lower == \A p, q \in present : Low(p) /\ val[q] <= val[p] => Low(q)

\* I3: at least a quarter of the present positions are top labelled.
I3_AtLeastQuarter == 4 * Cardinality({p \in present : High(p)}) >= n

\* I4: constant data labels every position both ways.
I4_Constant == (\A p, q \in present : val[p] = val[q]) =>
    {p \in present : High(p)} = present
    /\ {p \in present : Low(p)} = present

Inv == I1_Upper /\ I2_Lower /\ I3_AtLeastQuarter /\ I4_Constant
=========================================================================
