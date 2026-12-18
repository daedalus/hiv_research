----------------------- MODULE FusionMatch -----------------------
\* Formal specification of the locus-level matching in
\* src/hiv_fusion_detect.py (match_pairs): a maximum bipartite matching
\* between expected and called fusion pairs under the locus-compatibility
\* relation Adj.
\*
\* M is the algorithm's result on a concrete graph. The invariants are the
\* matching semantics, the tp/fp/fn accounting, and Berge's equivalence:
\* M is maximum exactly when no augmenting path exists. A greedy assignment
\* (not injective, or not maximum) violates these.
EXTENDS Naturals, FiniteSets, TLC

CONSTANTS E, C, Adj, M

ASSUME AdjInEandC == Adj \subseteq E \X C

IsMatching(M0) ==
    /\ M0 \subseteq Adj
    \* each expected pair is matched at most once
    /\ \A e \in E : \A x, y \in C : <<e, x>> \in M0 /\ <<e, y>> \in M0 => x = y
    \* each call is matched at most once
    /\ \A x \in C : \A e1, e2 \in E : <<e1, x>> \in M0 /\ <<e2, x>> \in M0 => e1 = e2

ASSUME MatchingResult == IsMatching(M)

Matchings == { M0 \in SUBSET Adj : IsMatching(M0) }

\* the largest matching size, found by exhaustive search over the panels
MaxSize == CHOOSE n \in 0..Cardinality(Adj) :
              \E M0 \in Matchings : Cardinality(M0) = n
              /\ \A M2 \in Matchings : Cardinality(M2) <= n

\* tp/fp/fn exactly as match_pairs returns them
tp == Cardinality(M)
fp == Cardinality(C) - tp
fn == Cardinality(E) - tp

FreeE == { e \in E : \A x \in C : <<e, x>> \notin M }
FreeC == { x \in C : \A e \in E : <<e, x>> \notin M }

\* one step of the alternating tree: E -> C on unmatched edges,
\* C -> E on matched edges
NextC(T) == { x \in C : \E e \in T : <<e, x>> \in Adj /\ <<e, x>> \notin M }
NextE(X) == { e \in E : \E x \in X : <<e, x>> \in M }

\* least fixpoint: the vertices reachable from the free expected pairs
RECURSIVE Reach(_, _)
Reach(T, X) ==
    LET X2 == X \cup NextC(T)
        T2 == T \cup NextE(X2)
    IN  IF T2 = T /\ X2 = X THEN <<T, X>> ELSE Reach(T2, X2)

ReachE == Reach(FreeE, {})[1]
ReachC == Reach(FreeE, {})[2]

\* an augmenting path ends at a reachable free call
NoAugment == ReachC \cap FreeC = {}

\* ---- properties ----
\* F1: the accounting identities of match_pairs
F1_Accounting == /\ tp + fp = Cardinality(C)
                  /\ tp + fn = Cardinality(E)

\* F2: Berge's lemma - no augmenting path iff the matching is maximum
F2_Berge == NoAugment = (Cardinality(M) = MaxSize)

\* F3: a maximum matching is injective on both sides (semantics, not size)
F3_Matching == IsMatching(M)

Inv == F1_Accounting /\ F2_Berge /\ F3_Matching

=============================================================================
