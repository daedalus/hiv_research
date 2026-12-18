----------------------- MODULE StratifiedRank -----------------------
\* Formal specification of the label-free core of src/stratified_model.py:
\* exposure strata and the within-stratum robustness percentile.
\*
\* bins[p] is the qcut stratum of position p (0 = unbinnable, the code's -1;
\* strata are monotone in exposure, which is the contract qcut provides).
\* Ranks are exact integers: outnum/outden = (rank - 1/2) / |stratum|, and
\* a singleton stratum scores 1/2.
EXTENDS Naturals, FiniteSets, TLC

CONSTANTS P, exposure, robust, robust2, bins, p0

ASSUME PointInP == p0 \in P
\* monotone binning for every binnable position
ASSUME MonotoneBins ==
    \A i, j \in P : bins[i] > 0 /\ bins[j] > 0 /\ exposure[i] <= exposure[j]
                    => bins[i] <= bins[j]
\* the second robustness map may differ only outside p0's stratum
ASSUME AgreesInStratum ==
    \A q \in { p \in P : bins[p] = bins[p0] } : robust2[q] = robust[q]

Stratum(s) == { p \in P : bins[p] = s }

Size(s) == Cardinality(Stratum(s))

Rank(s, p) == Cardinality({ q \in Stratum(s) : robust[q] <= robust[p] })

\* (rank - 1/2) / |stratum| as a fraction, 1/2 for a singleton stratum
OutNum(s, p) == IF Size(s) < 2 THEN 1 ELSE 2 * Rank(s, p) - 1

OutDen(s, p) == IF Size(s) < 2 THEN 2 ELSE 2 * Size(s)

\* ---- properties ----
\* R1: every position gets a proper fraction in (0, 1], even unbinnable ones
\* (the constant-exposure case collapses to one stratum and still lands here)
R1_InRange ==
    \A p \in P : /\ 0 < OutNum(bins[p], p)
                 /\ OutNum(bins[p], p) <= OutDen(bins[p], p)

\* R2: the percentile is monotone in robustness inside a stratum
R2_MonotoneWithin ==
    \A i, j \in P : bins[i] = bins[j] /\ robust[i] <= robust[j] =>
        OutNum(bins[i], i) * OutDen(bins[j], j)
            <= OutNum(bins[j], j) * OutDen(bins[i], i)

\* R3: only p0's own stratum can move its percentile - compare like with like
R3_StratumIsolation ==
    LET rank2(p) == Cardinality({ q \in Stratum(bins[p0]) : robust2[q] <= robust2[p] })
        num2 == IF Size(bins[p0]) < 2 THEN 1 ELSE 2 * rank2(p0) - 1
        den2 == IF Size(bins[p0]) < 2 THEN 2 ELSE 2 * Size(bins[p0])
    IN  num2 * OutDen(bins[p0], p0) = OutNum(bins[p0], p0) * den2

\* R4: the strata partition P
BinValues == { bins[q] : q \in P }

R4_Partition ==
    /\ \A p \in P : \E s \in BinValues : p \in Stratum(s)
    /\ \A s, t \in BinValues : s /= t => Stratum(s) \cap Stratum(t) = {}

Inv == R1_InRange /\ R2_MonotoneWithin /\ R3_StratumIsolation /\ R4_Partition

=============================================================================
