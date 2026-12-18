----------------------- MODULE CoveragePanel2 ----------------------
\* Denser second panel to exercise the invariants non-trivially:
\* 5 antibodies, 5 strains, 3 epitope classes, overlapping hits.
EXTENDS Naturals, FiniteSets, TLC

Strains == {"u1", "u2", "u3", "u4", "u5"}

Antibodies == {"b1", "b2", "b3", "b4", "b5"}

Suscept ==
    { <<"b1", "u1">>, <<"b1", "u2">>,
      <<"b2", "u2">>, <<"b2", "u3">>,
      <<"b3", "u1">>, <<"b3", "u3">>, <<"b3", "u4">>,
      <<"b4", "u4">>, <<"b4", "u5">>,
      <<"b5", "u1">>, <<"b5", "u5">> }

ClassOf == "b1" :> "P" @@ "b2" :> "P" @@ "b3" :> "Q" @@ "b4" :> "R" @@ "b5" :> "R"

\* no resistance for the base invariants; the bounds are checked on Panel3
RZero == [ a \in Antibodies |-> 0 ]

INSTANCE Coverage WITH
    S <- Strains,
    A <- Antibodies,
    N <- Suscept,
    cls <- ClassOf,
    r <- RZero,
    r2 <- RZero,
    D <- 4

\* trivial one-state machine so TLC evaluates the constant invariant
VARIABLE dummy
Init == dummy = 0
Next == UNCHANGED dummy
Spec == Init /\ [][Next]_dummy

====================================================================
