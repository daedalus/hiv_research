----------------------- MODULE FusionMatchPanel -----------------------
\* Concrete panel for FusionMatch.tla.
\* Two expected pairs compete for one call (the greedy trap). The maximum
\* matching and the empty one are both checked, so Berge's equivalence is
\* exercised in both directions.
EXTENDS Naturals, FiniteSets, TLC

Expected == {"e1", "e2"}

Calls == {"c1"}

Compat == { <<"e1", "c1">>, <<"e2", "c1">> }

MaxM == { <<"e1", "c1">> }

MAX == INSTANCE FusionMatch WITH
    E <- Expected, C <- Calls, Adj <- Compat, M <- MaxM

SUB == INSTANCE FusionMatch WITH
    E <- Expected, C <- Calls, Adj <- Compat, M <- {}

Inv == MAX!Inv /\ SUB!Inv

\* trivial one-state machine so TLC evaluates the constant invariant
VARIABLE dummy
Init == dummy = 0
Next == UNCHANGED dummy
Spec == Init /\ [][Next]_dummy

=====================================================================
