------------------------ MODULE FairUniverse ------------------------
\* Formal specification of the fair-universe and contact-label logic in
\* src/validate_epitopes.py:
\*   vuln["is_contact"] = (hxb2_pos - 1) in contact_count   (0-based -> 1-based)
\*   uni = vuln.dropna(subset=["rel_sasa", "cluster_robustness"])
\* The +1 shift is the off-by-one that once compared 0-based contacts with
\* 1-based HxB2 positions: I1 states the label set is exactly the image of the
\* contact set under +1 (restricted to valid positions), and I2-I5 the
\* universe as an intersection that is monotone in the candidate set.
EXTENDS Naturals, FiniteSets, TLC

CONSTANTS Pos, Contacts0, HasExposure, HasRobust

ASSUME Subsets == Contacts0 \subseteq Nat /\ HasExposure \subseteq Pos
                  /\ HasRobust \subseteq Pos
ASSUME PosNat == Pos \subseteq Nat
\* 1-based positions, so p - 1 never truncates below zero
ASSUME PosPositive == \A p \in Pos : p >= 1

\* a contact at 0-based index c labels the 1-based position c + 1
LabelSet == { c + 1 : c \in Contacts0 }

\* p is a contact iff its 0-based index is in the contact set
IsContact(p) == p - 1 \in Contacts0

\* the universe: positions with both a measured exposure and robustness
UniverseOf(S) == { p \in S : p \in HasExposure /\ p \in HasRobust }

Universe == UniverseOf(Pos)

\* ---- properties ----
\* I1: the labelled positions are exactly the shifted contacts. Comparing p
\* itself with the 0-based set (the old bug) violates this at every contact.
I1_LabelShift == { p \in Pos : IsContact(p) } = LabelSet \intersect Pos

\* I2: the universe is exactly the intersection of the three sets.
I2_UniverseExact == Universe = Pos \intersect HasExposure \intersect HasRobust

\* I3: dropping candidates can only shrink the universe.
I3_Monotone == \A S1, S2 \in SUBSET Pos : S1 \subseteq S2 =>
    UniverseOf(S1) \subseteq UniverseOf(S2)

\* I4: the +1 shift is injective, so contacts never collapse into one label
\* (a contact set may still overlap its own shift - the ambiguity the
\* off-by-one exploited - but that is not a collision).
I4_ShiftInjective == Cardinality(LabelSet) = Cardinality(Contacts0)

\* I5: the contacts the universe keeps are exactly the shifted labels it keeps.
I5_LabelsInUniverse == { p \in Universe : IsContact(p) }
    = LabelSet \intersect Universe

Inv == I1_LabelShift /\ I2_UniverseExact /\ I3_Monotone
       /\ I4_ShiftInjective /\ I5_LabelsInUniverse
=====================================================================
