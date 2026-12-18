----------------------- MODULE CoveragePanel -----------------------
\* Concrete small panel instantiating the abstract Coverage spec.
\* Mirrors the unit-test toy panel:
\*   a1,a2 target class X and hit {s1,s2}
\*   a3 targets class Y and hits {s1,s3,s4}
\*   a4 targets class Y and hits {s3,s4}
\* strain s1 is the only strain hit by two distinct classes.
EXTENDS Naturals, FiniteSets, TLC

Strains == {"s1", "s2", "s3", "s4"}

Antibodies == {"a1", "a2", "a3", "a4"}

Suscept ==
    { <<"a1", "s1">>, <<"a1", "s2">>,
      <<"a2", "s1">>, <<"a2", "s2">>,
      <<"a3", "s1">>, <<"a3", "s3">>, <<"a3", "s4">>,
      <<"a4", "s3">>, <<"a4", "s4">> }

ClassOf == "a1" :> "X" @@ "a2" :> "X" @@ "a3" :> "Y" @@ "a4" :> "Y"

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
