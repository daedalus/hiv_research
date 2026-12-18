---------------------- MODULE DmsQuartilePanel2 -----------------------
\* Concrete panel for DmsQuartile.tla where I4 is non-vacuous.
\* Every present value is equal, so the quantile equals it and every
\* position is labelled both top and bottom quartile.
EXTENDS Naturals

Pos == 1..5
Present == {1, 2, 3}
Val == [ p \in Present |-> 4 ]

INSTANCE DmsQuartile WITH
    Pos <- Pos,
    present <- Present,
    val <- Val

\* trivial one-state machine so TLC evaluates the constant invariant
VARIABLE dummy
Init == dummy = 0
Next == UNCHANGED dummy
Spec == Init /\ [][Next]_dummy
=======================================================================
