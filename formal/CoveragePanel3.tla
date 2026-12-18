----------------------- MODULE CoveragePanel3 -----------------------
\* Concrete panel for the resistance bounds (Coverage.tla P5-P7).
\* Same 4-antibody toy as CoveragePanel, with resistance numerators over
\* D = 4: a1 1/4, a2 4/4, a3 0, a4 2/4. Resistance2 raises a1 and a3 so
\* the P7 monotonicity invariant is non-trivial.
EXTENDS Naturals, FiniteSets, TLC

Strains == {"s1", "s2", "s3", "s4"}

Antibodies == {"a1", "a2", "a3", "a4"}

Suscept ==
    { <<"a1", "s1">>, <<"a1", "s2">>,
      <<"a2", "s1">>, <<"a2", "s2">>,
      <<"a3", "s1">>, <<"a3", "s3">>, <<"a3", "s4">>,
      <<"a4", "s3">>, <<"a4", "s4">> }

ClassOf == "a1" :> "X" @@ "a2" :> "X" @@ "a3" :> "Y" @@ "a4" :> "Y"

Resistance == "a1" :> 1 @@ "a2" :> 4 @@ "a3" :> 0 @@ "a4" :> 2

Resistance2 == "a1" :> 2 @@ "a2" :> 4 @@ "a3" :> 1 @@ "a4" :> 4

INSTANCE Coverage WITH
    S <- Strains,
    A <- Antibodies,
    N <- Suscept,
    cls <- ClassOf,
    r <- Resistance,
    r2 <- Resistance2,
    D <- 4

\* trivial one-state machine so TLC evaluates the constant invariant
VARIABLE dummy
Init == dummy = 0
Next == UNCHANGED dummy
Spec == Init /\ [][Next]_dummy

====================================================================
