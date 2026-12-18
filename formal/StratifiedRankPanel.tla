----------------------- MODULE StratifiedRankPanel -----------------------
\* Concrete panel for StratifiedRank.tla.
\* Two strata plus one unbinnable singleton; p0 sits in stratum 2 while
\* robust2 differs only in stratum 1, so R3 is non-vacuous.
EXTENDS Naturals, FiniteSets, TLC

Positions == {"p1", "p2", "p3", "p4", "p5"}

Exposure == "p1" :> 1 @@ "p2" :> 2 @@ "p3" :> 5 @@ "p4" :> 6 @@ "p5" :> 9

Robust == "p1" :> 3 @@ "p2" :> 1 @@ "p3" :> 5 @@ "p4" :> 2 @@ "p5" :> 7

Robust2 == "p1" :> 0 @@ "p2" :> 4 @@ "p3" :> 5 @@ "p4" :> 2 @@ "p5" :> 7

Bins == "p1" :> 1 @@ "p2" :> 1 @@ "p3" :> 2 @@ "p4" :> 2 @@ "p5" :> 0

INSTANCE StratifiedRank WITH
    P <- Positions,
    exposure <- Exposure,
    robust <- Robust,
    robust2 <- Robust2,
    bins <- Bins,
    p0 <- "p3"

\* trivial one-state machine so TLC evaluates the constant invariant
VARIABLE dummy
Init == dummy = 0
Next == UNCHANGED dummy
Spec == Init /\ [][Next]_dummy

=====================================================================
