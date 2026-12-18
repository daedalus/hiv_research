----------------------- MODULE NestedCV -----------------------
\* Formal specification of the nested leave-one-antibody-out CV in
\* src/vulnerability_model.py: the outer fold scores one held-out antibody,
\* the inner folds select the L2 penalty from the remaining antibodies only.
\*
\* Scores are abstract integers: sc[a][l] is antibody a's inner-fold AUC at
\* penalty l. Every inner fold has the same number of antibodies, so ranking
\* the mean is ranking the integer sum.
EXTENDS Naturals, FiniteSets, TLC

CONSTANTS A, L2, sc1, sc2, ab0

ASSUME AntibodyInA == ab0 \in A
ASSUME PenaltiesNonempty == L2 /= {}
\* the held-out antibody's scores are the only ones allowed to differ
ASSUME AgreeOutside == \A a \in A \ {ab0}, l \in L2 : sc1[a][l] = sc2[a][l]

\* the outer training set: everyone but the held-out antibody
Train(ab) == A \ {ab}

\* the inner training set when `inner` is held out inside the outer fold
InnerTrain(ab, inner) == Train(ab) \ {inner}

RECURSIVE SumOver(_, _, _)
SumOver(sc, T, l) ==
    IF T = {}
    THEN 0
    ELSE LET x == CHOOSE y \in T : TRUE IN sc[x][l] + SumOver(sc, T \ {x}, l)

\* inner objective of the outer fold for ab at penalty l
SumSc(sc, ab, l) == SumOver(sc, Train(ab), l)

\* the L2 chosen for ab: the argmax over the inner folds
Chosen(sc, ab) == CHOOSE l \in L2 : \A l2 \in L2 : SumSc(sc, ab, l2) <= SumSc(sc, ab, l)

\* ---- properties ----
\* I1: an outer fold never trains on its own test antibody
I1_OuterTestExcluded == \A ab \in A : ab \notin Train(ab)

\* I2: an inner fold never trains on its own inner test antibody
I2_InnerTestExcluded == \A ab, i \in A : i /= ab => i \notin InnerTrain(ab, i)

\* I3: the outer folds are the singletons - they partition A
I3_OuterFoldsPartition ==
    LET Folds == { {ab} : ab \in A }
    IN  /\ \A a \in A : \E f \in Folds : a \in f
        /\ \A f, g \in Folds : f /= g => f \cap g = {}

\* I4: the held-out antibody's own scores cannot change its L2 choice
\* (the leakage property; a selection that pooled all antibodies fails it)
I4_NoLeakage == Chosen(sc1, ab0) = Chosen(sc2, ab0)

Inv == I1_OuterTestExcluded /\ I2_InnerTestExcluded
       /\ I3_OuterFoldsPartition /\ I4_NoLeakage

=============================================================================
