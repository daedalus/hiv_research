----------------------- MODULE EpitopeContacts -----------------------
\* Formal specification of the Env/antibody chain classification and contact
\* extraction in src/lib/structure.py, the discrete logic behind
\* src/validate_epitopes.py.
\*
\* env_chains vetoes every chain the PDB annotates as antibody before the
\* alignment test - a Fab heavy chain aligns to HxB2 over its whole length -
\* and antibody_partners keeps only non-Env chains that are long enough and
\* either antibody-annotated or unannotated. A contact is an Env residue
\* within the cutoff of a partner residue.
\*
\* Invariants: I1 Env and partners are disjoint; I2 an antibody chain is never
\* Env (the historical bug); I3 every partner is antibody or unannotated;
\* I4 contacts are monotone in the cutoff; I5 Env comes only from aligned
\* chains; I6 partners are long enough.
EXTENDS Naturals, FiniteSets, TLC

CONSTANTS Chains, Antibody, Aligns, LengthOk, Molecule, Residues, Dist,
          Cutoff, Cutoff2

ASSUME CutoffsOrdered == Cutoff <= Cutoff2
ASSUME ResiduesTotal == DOMAIN Residues = Chains

Env == { c \in Chains : c \notin Antibody /\ c \in Aligns }

Partners == { c \in Chains :
              /\ c \notin Env
              /\ c \in LengthOk
              /\ (c \in Antibody \/ c \notin DOMAIN Molecule) }

EnvRes == UNION { Residues[c] : c \in Env }
PartnerRes == UNION { Residues[c] : c \in Partners }

ContactsAt(cut) == { p \in EnvRes \X PartnerRes :
                     p \in DOMAIN Dist /\ Dist[p] <= cut }

I1_Disjoint == Env \cap Partners = {}
I2_AntibodyVeto == Env \subseteq Chains \ Antibody
I3_PartnerRule == \A c \in Partners : c \in Antibody \/ c \notin DOMAIN Molecule
I4_Monotone == ContactsAt(Cutoff) \subseteq ContactsAt(Cutoff2)
I5_EnvAligned == Env \subseteq Aligns
I6_PartnerLength == Partners \subseteq LengthOk

Inv == I1_Disjoint /\ I2_AntibodyVeto /\ I3_PartnerRule /\ I4_Monotone
       /\ I5_EnvAligned /\ I6_PartnerLength

=============================================================================
