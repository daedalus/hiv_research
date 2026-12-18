----------------------- MODULE EpitopeContactsPanel -----------------------
\* Concrete panel for EpitopeContacts.tla.
\* H is the historical bug: an antibody chain that aligns to Env and would be
\* classified Env without the COMPND veto. R is an annotated receptor and S a
\* short unannotated chain, so neither is a partner even though Dist has
\* close pairs for their residues.
EXTENDS Naturals, FiniteSets, TLC

Chains == {"E", "H", "L", "R", "S"}
Antibody == {"H", "L"}
Aligns == {"E", "H"}
LengthOk == {"E", "H", "L", "R"}
Molecule == [ c \in {"E", "H", "L", "R"} |-> "named" ]

Residues == [ c \in Chains |->
              CASE c = "E" -> {"e1", "e2"}
              [] c = "H" -> {"h1"}
              [] c = "L" -> {"l1"}
              [] c = "R" -> {"r1"}
              [] OTHER -> {"s1"} ]

DistPairs == { <<"e1", "h1">>, <<"e2", "h1">>, <<"e1", "l1">>,
               <<"e2", "r1">>, <<"e1", "s1">> }

Dist == [ p \in DistPairs |->
          CASE p = <<"e1", "h1">> -> 3
          [] p = <<"e2", "h1">> -> 6
          [] p = <<"e1", "l1">> -> 5
          [] p = <<"e2", "r1">> -> 4
          [] OTHER -> 1 ]

MAIN == INSTANCE EpitopeContacts WITH
    Chains <- Chains, Antibody <- Antibody, Aligns <- Aligns,
    LengthOk <- LengthOk, Molecule <- Molecule, Residues <- Residues,
    Dist <- Dist, Cutoff <- 5, Cutoff2 <- 6

Inv == MAIN!Inv

\* trivial one-state machine so TLC evaluates the constant invariant
VARIABLE dummy
Init == dummy = 0
Next == UNCHANGED dummy
Spec == Init /\ [][Next]_dummy

=============================================================================
