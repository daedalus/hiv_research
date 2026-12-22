--------------------- MODULE CoveragePanel4 ---------------------
\* Concrete panel: the per-strain resistance bracket is pointwise, not joint.
\* 2 strains, 2 antibodies, D = 4 (equal strain mass MASS = 2):
\*   a1 neutralises both strains, a2 only s1; r = (3, 1), so f = (3/4, 1/4).
\* Per strain (q = f plugged in):
\*   Pess: s1 12/16 = 0.75, s2 1/4 = 0.25  -> mean 0.5
\*   Opt:  s1 16/16 = 1.0,  s2 1/4 = 0.25  -> mean 0.625
\* Exhaustive physical joints give coverage numerators in [1, 2] over D = 4,
\* i.e. [0.25, 0.5]: a joint lies below the pessimistic mean and none reaches
\* the optimistic mean.
EXTENDS Naturals, FiniteSets, TLC

Strains == {"s1", "s2"}

Antibodies == {"a1", "a2"}

Suscept == { <<"a1", "s1">>, <<"a1", "s2">>, <<"a2", "s1">> }

ClassOf == "a1" :> "X" @@ "a2" :> "Y"

Resistance == "a1" :> 3 @@ "a2" :> 1

Resistance2 == "a1" :> 4 @@ "a2" :> 3

INSTANCE CoverageJoint WITH
    S <- Strains,
    A <- Antibodies,
    N <- Suscept,
    cls <- ClassOf,
    r <- Resistance,
    r2 <- Resistance2,
    D <- 4

\* the gap: JointCovered stays in [1, 2] while the per-strain means are
\* 0.5 (2) and 0.625 (2.5) in the same D units
JointGap ==
    LET c == Antibodies IN
    /\ Joint(c) # {}
    /\ \E m \in Joint(c) : JointNum(c, m) < MeanPessNum(c)
    /\ \A m \in Joint(c) : JointNum(c, m) < MeanOptNum(c)

\* the enumeration really reaches both ends (JointCovered in {1, 2},
\* scaled by |S| * ProdDen = 2 * 64), not just one joint
JointRange ==
    LET c == Antibodies IN
    { JointNum(c, m) : m \in Joint(c) } = { 128, 256 }

\* trivial one-state machine so TLC evaluates the constant invariants
VARIABLE dummy
Init == dummy = 0
Next == UNCHANGED dummy
Spec == Init /\ [][Next]_dummy

================================================================
