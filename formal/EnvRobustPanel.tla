----------------------- MODULE EnvRobustPanel -----------------------
\* Concrete panel for EnvRobust.tla.
\* Three clusters, two well populated; c3 has data but is not in `well`, so
\* it must not constrain the shortlist (positions 1, 2, 5 are 0/20 there but
\* 17-20/20 in c1/c2).
\* Shortlist: {1, 2, 5, 10, 11, 15, 19}.
\*   - position 3 (16/20 = 0.80 in c2) sits between shortlisted 2 and 5:
\*     grouping is by gap, not contiguity;
\*   - position 5 is exactly 17/20 = 0.85 in c1 (threshold boundary) and
\*     5 - 2 = 3 = GAP, so it still merges;
\*   - position 15 has no data in c1 and is conserved through c2 only (NaN
\*     skipped); position 16 has no data at all though exposed;
\*   - stretches: {1, 2, 5}, {10, 11}, {15}, {19} (11->15 and 15->19 are 4).
\* I3 is non-vacuous: Shortlist(well) and HasData({c1}) share 1, 2, 5, 10,
\* 11, 19; and position 6 joins under well = {c1} alone (10/20 in c2), which
\* is why plain monotonicity cannot hold.
EXTENDS Naturals, TLC

Pos == 1..19
C == {"c1", "c2", "c3"}
WellSet == {"c1", "c2"}
Gap == 3
ExposedSet == {1, 2, 5, 6, 10, 11, 15, 16, 19}

NoDataC1 == {15, 16}
NoDataC2 == {16}

N1 == 1 :> 20 @@ 2 :> 20 @@ 3 :> 20 @@ 4 :> 20 @@ 5 :> 17 @@ 6 :> 20
      @@ 7 :> 10 @@ 8 :> 10 @@ 9 :> 10 @@ 10 :> 20 @@ 11 :> 20 @@ 12 :> 20
      @@ 13 :> 10 @@ 14 :> 10 @@ 15 :> 0 @@ 16 :> 0 @@ 17 :> 0 @@ 18 :> 10
      @@ 19 :> 20
N2 == 1 :> 20 @@ 2 :> 20 @@ 3 :> 16 @@ 4 :> 20 @@ 5 :> 18 @@ 6 :> 10
      @@ 7 :> 10 @@ 8 :> 10 @@ 9 :> 10 @@ 10 :> 20 @@ 11 :> 20 @@ 12 :> 20
      @@ 13 :> 10 @@ 14 :> 10 @@ 15 :> 20 @@ 16 :> 0 @@ 17 :> 20 @@ 18 :> 10
      @@ 19 :> 20
N3 == [ i \in Pos |-> IF i \in {1, 2, 5} THEN 0 ELSE 10 ]

NumMap == "c1" :> N1 @@ "c2" :> N2 @@ "c3" :> N3
\* Nested one-argument functions: TLC 1.8 fails on f[c][i] when f is built by the
\* multi-binder constructor [c \in C, i \in Pos |-> ...] (it compares <<c, i>> to c).
DenMap == [ c \in C |-> [ i \in Pos |-> 20 ] ]
HasDataMap == [ c \in C |-> [ i \in Pos |->
    CASE c = "c1" -> i \notin NoDataC1
      [] c = "c2" -> i \notin NoDataC2
      [] OTHER -> TRUE ] ]

INSTANCE EnvRobust WITH
    Pos <- Pos,
    C <- C,
    well <- WellSet,
    num <- NumMap,
    den <- DenMap,
    hasData <- HasDataMap,
    exposed <- ExposedSet,
    GAP <- Gap

\* trivial one-state machine so TLC evaluates the constant invariant
VARIABLE dummy
Init == dummy = 0
Next == UNCHANGED dummy
Spec == Init /\ [][Next]_dummy
====================================================================
