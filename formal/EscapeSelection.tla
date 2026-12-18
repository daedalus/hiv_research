----------------------- MODULE EscapeSelection -----------------------
\* Formal specification of the selection logic in src/escape_validation.py:
\* per residue-variant p-values, the resistance direction, the BH step-up
\* over the variant family, and the projection onto alignment columns.
\*
\* Exact integer arithmetic: p[v] = pnum[v] / PDEN and the level is
\* alpha = alpha_num / alpha_den, so every comparison is integral.
\*
\* The central invariant is I1: the monotone adjusted q-value rejects a
\* variant exactly when some rank at or after it passes the step-up test,
\*   q_(i) = min_{j >= i} p_(j) * m / j   vs   exists j >= i: p_(j) * m / j <= alpha.
\* A q-value that is not made monotone (a bug this repo once had) violates it.
EXTENDS Naturals, FiniteSets, TLC

CONSTANTS V, col, pnum, sign, PDEN, alpha_num, alpha_den, alpha2_num

ASSUME DistinctP == \A u, v \in V : pnum[u] = pnum[v] => u = v
ASSUME AlphaRange == 0 < alpha_num /\ alpha_num <= alpha_den
ASSUME Alpha2Range == alpha_num <= alpha2_num /\ alpha2_num <= alpha_den
ASSUME PNumRange == \A v \in V : pnum[v] \in 1..PDEN
ASSUME SignRange == \A v \in V : sign[v] \in 0..2   \* 0 none, 1 resistant, 2 sensitive

m == Cardinality(V)

\* rank 1 is the smallest p-value
Rank(v) == Cardinality({ u \in V : pnum[u] <= pnum[v] })

At(i) == CHOOSE v \in V : Rank(v) = i

\* BH step-up threshold: the largest rank with p_(i) < i * alpha / m
\* (strict, matching the code's q < alpha; the conventional <= differs
\* only at an exact boundary)
StepUp(al_num) == { i \in 1..m : pnum[At(i)] * m * alpha_den < i * al_num * PDEN }

K(al_num) == IF StepUp(al_num) = {}
             THEN 0
             ELSE CHOOSE j \in StepUp(al_num) : \A i \in StepUp(al_num) : i <= j

\* BH rejects every variant at or below the step-up rank
Called(al_num, v) == Rank(v) <= K(al_num)

\* adjusted q-values as exact fractions: q_(i) = min_{j >= i} p_(j) * m / j
QArg(i) == CHOOSE j \in i..m : \A l \in i..m : pnum[At(j)] * l <= pnum[At(l)] * j

QNum(i) == pnum[At(QArg(i))] * m
QDen(i) == QArg(i)

\* the monotone q-value rejects when some rank at or after it passes
Rejected(v) == \E j \in Rank(v)..m :
                   pnum[At(j)] * m * alpha_den < j * alpha_num * PDEN

\* family-level escape: BH over variants, then the resistance direction
RESISTANT == 1  \* sign[v] = RESISTANT means the variant marks resistance

Escape(v) == Called(alpha_num, v) /\ sign[v] = RESISTANT

EscapeCols == { col[v] : v \in { u \in V : Escape(u) } }

\* ---- properties ----
\* I1: monotone q-value == step-up rule (a non-monotone q would call a
\* variant that no rank supports)
I1_CalledEqualsRejected ==
    \A v \in V : Called(alpha_num, v) = Rejected(v)

\* I2: q is monotone in the rank
I2_QMonotone ==
    \A i, j \in 1..m : i <= j => QNum(i) * QDen(j) <= QNum(j) * QDen(i)

\* I3: raising the level never unsets a call
I3_AlphaMonotone ==
    \A v \in V : Called(alpha_num, v) => Called(alpha2_num, v)

\* I4: a sensitivity-associated variant is never called escape
I4_EscapeIsDirected ==
    \A v \in V : Escape(v) => sign[v] = RESISTANT

Inv == I1_CalledEqualsRejected /\ I2_QMonotone
       /\ I3_AlphaMonotone /\ I4_EscapeIsDirected

=============================================================================
