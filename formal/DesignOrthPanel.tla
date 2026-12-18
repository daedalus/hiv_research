--------------------- MODULE DesignOrthPanel ---------------------
\* Concrete panel for DesignOrth.tla: the three factor columns of the H4
\* Hadamard matrix (intercept dropped), so every invariant is exercised
\* exactly: balanced columns, pairwise orthogonal, recovery = 4, and the
\* folded design's triple products vanish. Nested one-argument functions:
\* TLC 1.8 cannot section a function built by the multi-binder constructor.
EXTENDS Naturals, Integers, FiniteSets

N == 4
Factors == {"a", "b", "c"}
D == [ r \in 1..N |->
        [ f \in Factors |->
            CASE f = "a" -> (IF r \in {2, 4} THEN -1 ELSE 1)
              [] f = "b" -> (IF r \in {3, 4} THEN -1 ELSE 1)
              [] OTHER -> (IF r \in {2, 3} THEN -1 ELSE 1) ] ]

INSTANCE DesignOrth WITH
    N <- N,
    Factors <- Factors,
    D <- D

\* trivial one-state machine so TLC evaluates the constant invariant
VARIABLE dummy
Init == dummy = 0
Next == UNCHANGED dummy
Spec == Init /\ [][Next]_dummy
====================================================================
