--------------------- MODULE EscapeSelectionPanel ---------------------
\* Concrete panel for EscapeSelection.tla.
\* Four variants on three columns, p over PDEN = 100, alpha = 1/10 and
\* alpha2 = 2/10. Ranks: v3 (1), v1 (5), v2 (9), v4 (40). At alpha the
\* step-up threshold is rank 2, so v1 is called even though its own rank
\* test fails - exactly the monotone-q case I1 covers. v2 is the only
\* sensitivity-associated variant (sign 2).
EXTENDS Naturals, FiniteSets, TLC

Variants == {"v1", "v2", "v3", "v4"}

ColumnOf == "v1" :> "c1" @@ "v2" :> "c1" @@ "v3" :> "c2" @@ "v4" :> "c3"

PNum == "v1" :> 5 @@ "v2" :> 9 @@ "v3" :> 1 @@ "v4" :> 40

SignOf == "v1" :> 1 @@ "v2" :> 2 @@ "v3" :> 1 @@ "v4" :> 1  \* v2 marks sensitivity

INSTANCE EscapeSelection WITH
    V <- Variants,
    col <- ColumnOf,
    pnum <- PNum,
    sign <- SignOf,
    PDEN <- 100,
    alpha_num <- 1,
    alpha_den <- 10,
    alpha2_num <- 2

\* trivial one-state machine so TLC evaluates the constant invariant
VARIABLE dummy
Init == dummy = 0
Next == UNCHANGED dummy
Spec == Init /\ [][Next]_dummy

=====================================================================
