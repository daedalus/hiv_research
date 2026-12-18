----------------------- MODULE NestedCVPanel -----------------------
\* Concrete panel for NestedCV.tla.
\* Three antibodies, two penalties. Excluding ab0 from its own selection
\* gives l2 for both score functions; had ab0 been included, a1's scores
\* (l1 100 vs 0, then 0 vs 100) would flip the choice between them, so
\* I4 is non-vacuous on this panel.
EXTENDS Naturals, FiniteSets, TLC

Antibodies == {"a1", "a2", "a3"}

Penalties == {"l1", "l2"}

Score1 == "a1" :> ("l1" :> 100 @@ "l2" :> 0)
       @@ "a2" :> ("l1" :> 1 @@ "l2" :> 9)
       @@ "a3" :> ("l1" :> 1 @@ "l2" :> 9)

Score2 == "a1" :> ("l1" :> 0 @@ "l2" :> 100)
       @@ "a2" :> ("l1" :> 1 @@ "l2" :> 9)
       @@ "a3" :> ("l1" :> 1 @@ "l2" :> 9)

INSTANCE NestedCV WITH
    A <- Antibodies,
    L2 <- Penalties,
    sc1 <- Score1,
    sc2 <- Score2,
    ab0 <- "a1"

\* trivial one-state machine so TLC evaluates the constant invariant
VARIABLE dummy
Init == dummy = 0
Next == UNCHANGED dummy
Spec == Init /\ [][Next]_dummy

=====================================================================
