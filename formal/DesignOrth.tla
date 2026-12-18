------------------------ MODULE DesignOrth ------------------------
\* Formal specification of the orthogonal screening algebra in
\* src/lib/design.py (hadamard / screen): with a design D over N runs and
\* factors whose entries are -1 or +1, the coded main effect of factor f for
\* a response y is (1/N) * Eff(N, f, y), where Eff is the signed sum over runs.
\*
\* Invariants: I1 every factor column is balanced (orthogonal to the intercept),
\* I2 distinct columns are orthogonal, I3 a pure main-effect response is
\* recovered exactly and no other factor sees it, I4 the folded design cancels
\* 2-factor aliasing (triple products vanish).
EXTENDS Naturals, Integers, FiniteSets, TLC

CONSTANTS N, Factors, D

ASSUME NPos == N \in Nat /\ N > 0
ASSUME SignValues == \A r \in 1..N, f \in Factors : D[r][f] \in {-1, 1}

RECURSIVE Dot(_, _, _), Eff(_, _, _)
Dot(k, f, g) == IF k = 0 THEN 0 ELSE Dot(k - 1, f, g) + D[k][f] * D[k][g]
Eff(k, f, y) == IF k = 0 THEN 0 ELSE Eff(k - 1, f, y) + D[k][f] * y[k]

\* the folded design: the negated rows after the original ones
Folded(k, f) == IF k <= N THEN D[k][f] ELSE -D[k - N][f]

RECURSIVE Triple(_, _, _, _)
Triple(k, i, j, l) == IF k = 0 THEN 0 ELSE
    Triple(k - 1, i, j, l) + Folded(k, i) * Folded(k, j) * Folded(k, l)

\* ---- properties ----
\* I1: a factor column is balanced (orthogonal to the all-ones intercept).
I1_Balance == \A f \in Factors : Eff(N, f, [k \in 1..N |-> 1]) = 0

\* I2: distinct factor columns are orthogonal.
I2_Orthogonal == \A f, g \in Factors : f # g => Dot(N, f, g) = 0

\* I3: a response that is exactly one factor's column is recovered on that
\* factor (N) and is invisible to every other factor (0).
I3_Recovery == \A i, j \in Factors :
    Eff(N, j, [k \in 1..N |-> D[k][i]]) = IF i = j THEN N ELSE 0

\* I4: in the folded design every main effect is unaliased with any 2-factor
\* interaction, i.e. the triple products vanish.
I4_AliasFold == \A i, j, l \in Factors : i # j /\ j # l /\ i # l =>
    Triple(2 * N, i, j, l) = 0

Inv == I1_Balance /\ I2_Orthogonal /\ I3_Recovery /\ I4_AliasFold
===================================================================
