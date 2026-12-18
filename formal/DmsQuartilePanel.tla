----------------------- MODULE DmsQuartilePanel -----------------------
\* Concrete panel for DmsQuartile.tla.
\* Five present positions (6 is absent), with a tie at the top:
\* q75 = value 4 (r = 0), so {4, 5} are top labelled, and q25 = value 2,
\* so {1, 2} are bottom labelled. The tie at 4 is the inclusive threshold;
\* position 6 must never be labelled.
EXTENDS Naturals, TLC

Pos == 1..6
Present == {1, 2, 3, 4, 5}
Val == 1 :> 1 @@ 2 :> 2 @@ 3 :> 3 @@ 4 :> 4 @@ 5 :> 4

INSTANCE DmsQuartile WITH
    Pos <- Pos,
    present <- Present,
    val <- Val

\* trivial one-state machine so TLC evaluates the constant invariant
VARIABLE dummy
Init == dummy = 0
Next == UNCHANGED dummy
Spec == Init /\ [][Next]_dummy
======================================================================
