--------------------- MODULE FairUniversePanel ---------------------
\* Concrete panel for FairUniverse.tla.
\* Contacts at 0-based {0, 3, 6} label 1-based {1, 4, 7}; 7 is outside the
\* 6 valid positions, so I1's intersection is non-trivial and I4 keeps three
\* distinct labels. Exposure and robustness are both partial, so the
\* universe {2, 3, 4} is a proper subset and contains exactly one labelled
\* contact (position 4).
EXTENDS Naturals, FiniteSets

Pos == 1..6
Contacts == {0, 3, 6}
HasExposure == {1, 2, 3, 4}
HasRobust == {2, 3, 4, 5}

INSTANCE FairUniverse WITH
    Pos <- Pos,
    Contacts0 <- Contacts,
    HasExposure <- HasExposure,
    HasRobust <- HasRobust

\* trivial one-state machine so TLC evaluates the constant invariant
VARIABLE dummy
Init == dummy = 0
Next == UNCHANGED dummy
Spec == Init /\ [][Next]_dummy
=====================================================================
