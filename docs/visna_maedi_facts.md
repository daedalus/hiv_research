# Visna-maedi virus: sourced facts

Compiled 2026-12-18. Base source: the English Wikipedia article
"Visna-maedi virus" (permalink `oldid=1383267995`, last edited 2026-11-01;
text CC BY-SA 4.0), paraphrased here and cross-checked against two
open-access reviews it cites: Larruskain & Jugo, *Viruses* 2013
[LJ2013] and Crespo et al., *Veterinary Research* 2011 [C2011].
Sequence data: every NCBI nuccore record for the virus taxon, fetched by
`tools/fetch_vmv_sequences.py` into `data/vmv/` (gitignored) [NCBI].

Sections 1-11 are facts. Section 12 cross-references the sources.
Section 13 is hypotheses and is interpretation, not fact.

Tags in brackets are expanded in [Sources](#sources); [WP] is the
Wikipedia article. Where a fact reaches this document only through
[WP]'s citation of a primary paper, the paper is named in the text and
was not re-read here.

## 1. Classification and nomenclature

- *Lentivirus ovivismae*, family *Retroviridae*, subfamily
  *Orthoretrovirinae*, genus *Lentivirus*; realm *Riboviria*, kingdom
  *Pararnavirae*, phylum *Artverviricota*, class *Revtraviricetes*,
  order *Ortervirales* [WP].
- Synonyms and common names: visna virus, maedi-visna virus, ovine
  lentivirus; "ovine progressive pneumonia" (OPP) is the common US name
  and "Montana sheep disease" an older one [WP].
- It is grouped with caprine arthritis-encephalitis virus (CAEV) as
  small ruminant lentiviruses (SRLV), a viral continuum with evidence of
  cross-species transmission between sheep and goats [LJ2013].
- Two NCBI taxonomy ids cover the entity: 11741 (Visna/maedi virus; the
  query `txid11741[Organism]` is translated to "Visna-maedi virus") and
  2169971 (Visna-maedi virus, in the article's taxon bar) [NCBI][WP].

## 2. History and discovery

- First described in 1954 by Bjørn Sigurdsson in Iceland; maedi and visna
  were endemic sheep conditions only found to be related after his work
  [WP].
- The first lentivirus isolated and characterised, in 1957 by Sigurdsson
  [WP].
- The names are Icelandic: *maedi* = dyspnoea, *visna* = wasting or
  shrinking (of the spinal cord) [WP].
- The disease reached Iceland with Karakul sheep imported from Germany in
  1933; no clinical disease appeared until about six years later
  [WP]. The imported Karakuls never developed signs themselves but
  disseminated the virus to the highly susceptible native Icelandic sheep
  [LJ2013].
- Susceptibility differs between breeds: coarse-wool breeds appear more
  susceptible than fine-wool sheep [WP][LJ2013].

## 3. Associated diseases and clinical signs

- The virus causes encephalitis and chronic pneumonitis in sheep [WP].
- "Visna" is the neurological form (meningoencephalitis), "maedi" the
  pulmonary form (chronic progressive pneumonia); the same virus causes
  both, together with mastitis and arthritis [WP].
- Lifelong persistent infection occurs in lungs, lymph nodes, spleen,
  joints, central nervous system and mammary glands [WP].
- The disease is prevalent in adult sheep and is rare in goats [WP];
  SRLVs infect both sheep and goats [LJ2013].
- Infection can occur at any age, but clinical signs are rare below two
  years and appear mostly over three years of age; this long, silent
  period lets the virus spread to other flocks before diagnosis [WP].
- Gradual onset with relentless weight loss and breathing problems, plus
  cough, abortion, depression, chronic mastitis and arthritis [WP].
- Progression to paralysis and death by inanition; with assisted feeding
  animals can survive for long periods, sometimes over ten years [WP].
  The disease is ultimately fatal [LJ2013].
- There are large economic losses worldwide from long incubation and high
  mortality [WP][LJ2013].
- Strain variation makes different signs predominate in different flocks,
  alongside genetic susceptibility differences [WP].

## 4. Virion structure

- Particles are spheres about 100 nm in diameter, with an icosahedral
  capsid inside an envelope derived from the host plasma membrane [WP].
- Inside the capsid: the nucleoprotein-genome complex plus reverse
  transcriptase and integrase enzymes [WP].
- No crystal structure of the virion has been obtained and the
  icosahedral triangulation number is unknown [WP].

## 5. Genome structure and gene functions

- The genome is positive-strand RNA of about 9.2 kb, reverse-transcribed
  into proviral DNA and integrated into the host genome; the RefSeq
  genome (NC_001452.1, KV1772) is 9202 nt [WP][NCBI].
- It encodes the retroviral structural genes *gag*, *pol* and *env*, the
  regulatory genes *tat* and *rev*, and the auxiliary gene *vif*; a *rev*
  response element (RRE) lies inside *env*, and the genome is flanked by
  5' and 3' LTRs [WP].
- *gag* yields matrix, capsid and nucleocapsid; the matrix links capsid
  and envelope [WP].
- *pol* yields five enzymatic functions: reverse transcriptase (with
  RNase H activity, a heterodimer), dUTPase, integrase and protease
  [WP].
- The dUTPase is not present in all lentiviruses; its role in the visna
  life cycle is unclear, and dUTPase-deficient knockout strains showed no
  decrease in pathogenicity in vivo (Pétursson et al., *J Virol* 1998)
  [WP].
- *env* is translated as one precursor polyprotein (gp150 [C2011]) cleaved
  by a host protease into the surface glycoprotein (gp135 [C2011]) and
  the transmembrane glycoprotein, which anchors the surface protein to
  the envelope lipid bilayer [WP][C2011].
- *tat* encodes a 94-amino-acid protein with a suppressor domain and a
  powerful acidic N-terminal activator domain; it has been proposed to
  act through AP-1 (Fos/Jun) and the TATA-binding protein [WP]. An
  alternative reading is that the product is not a trans-activator but a
  cell-cycle-arrest protein closer to HIV Vpr (Villet et al., *J Virol*
  2003), while other groups describe a genuine Tat (Carruth et al., 1994;
  Morse et al., 1999) [WP].
- *rev* encodes a post-transcriptional regulator that multimerises on the
  RRE stem-loop and is required for unspliced/partially spliced mRNA
  expression, similar to HIV Rev [WP].
- *vif* encodes a 29-kDa protein that induces a weak immune response and
  is essential for infectivity in vivo and in vitro [WP].
- The LTR carries a TATA box at -20, an AP-4 recognition site at -60 and
  several AP-1 sites (the closest bound by Jun/Fos); a duplicated LTR
  motif is associated with extended cell tropism and neurovirulence [WP].

## 6. Viral replication: entry and persistence

- SRLVs enter cells when the glycosylated envelope protein engages a
  cellular receptor, fusing viral and cell membranes [WP][C2011].
- Candidate entry molecules proposed over time: a 30-kDa
  chondroitin-sulfate proteoglycan, MHC class II, CD4 plus CXCR4 (as
  auxiliary fusion components), a 15/30/50-kDa membrane complex, and the
  mannose receptor (CD206) [WP][C2011].
- No molecule has been established as the main essential receptor
  [WP][C2011][LJ2013].
- For the mannose receptor (180-kDa transmembrane C-type lectin with
  eight CRDs; CRD4 and CRD5 bind mannose, fucose and
  N-acetylglucosamine): ConA inhibits VMV infection and mannan restores
  it; mannan blocks infection in synovial-membrane cells and partly in
  macrophages but not in skin fibroblasts; CHO cells expressing mouse MR
  support entry but not productive infection. Three entry patterns were
  proposed: MR as the main route (synovial cells), MR plus an unknown
  receptor (macrophages), MR-independent route (fibroblasts)
  [C2011][WP].
- Reverse transcription and integration establish lifelong persistence
  [WP].
- The incubation period is long (about six years in the Iceland
  outbreak) [WP].
- Replication is restricted: most cells containing viral RNA do not
  produce infectious virus [WP].
- Replication is high only in differentiated macrophages, and infected
  macrophages presenting antigen drive T cells to produce cytokines that
  recruit/differentiate more monocytes, creating a positive feedback
  loop [WP][LJ2013].
- Latency is controlled by interacting cellular and viral transcription
  factors [LJ2013].

## 7. Tropism

- Cells of the monocyte/macrophage lineage are the main target
  [WP][LJ2013][C2011], and permissiveness increases as monocytes mature
  into macrophages [WP][LJ2013].
- Mammary epithelial and endothelial cells can also be infected, implying
  the mammary gland as a viral reservoir [WP].
- Dendritic cells are infectable in vitro [WP].
- SRLV and EIAV are classed as macrophage-tropic and unable to infect T
  lymphocytes, unlike HIV, FIV and BIV, which replicate in macrophages
  and CD4+ T cells [C2011]. Ovine lentivirus does not replicate
  productively in T lymphocytes (Gorrell et al., *J Virol* 1992)
  [LJ2013][WP].

## 8. Transmission

- Horizontal: inhalation of respiratory secretions, especially with
  crowded winter housing; fecal-oral via contaminated drinking water;
  sexual transmission is possible. No transmission link has been made
  for saliva or urine [WP].
- Vertical: free virus and infected cells pass from dam to lamb in
  colostrum and milk, favoured by the permeability of the newborn gut;
  this contributes greatly to endemicity [WP][LJ2013].
- Asymptomatic and diseased animals are both sources [LJ2013].
- One molecular-epidemiology study found non-maternal transmission to be
  the major mode in a ewe flock (Broughton-Neiswanger et al., *Infect
  Genet Evol* 2010, reviewed in [LJ2013]).

## 9. Immune response, vaccines and control

- Humoral and cell-mediated responses are induced, but the virus is not
  cleared [WP][LJ2013].
- Neutralising antibodies appear slowly and at low titres, and
  cell-to-cell spread escapes them [LJ2013].
- In sheep only IgG1 is detected in the antibody response; in goats IgG1
  dominates. A Th2-biased response is associated with clinical disease,
  and mixed IgG1/IgG2 responses with absence of signs (IgG2 possibly
  protective) [LJ2013].
- CD4+/CD8+ ratios fall in bronchoalveolar lavage, synovial fluid and CSF
  of diseased animals because of CD8+ expansion; CTLs may both inhibit
  replication and contribute to lesions [LJ2013].
- Vaccination attempts have failed to induce immunity and have
  occasionally increased viremia and aggravated disease [WP][LJ2013].
- Control relies on limiting transmission and test-and-cull of infected
  animals and their progeny; eradication programmes exist worldwide
  [WP][LJ2013].
- Host genetic factors associated with infection or disease include MHC
  class I/II variants, a CCR5 deletion (about four-fold lower
  transcription, lower proviral burden), TMEM154 haplotypes, and ovine
  TRIM5alpha, which restricts VMV DNA synthesis [LJ2013].

## 10. Model system for HIV

- Visna shares with HIV persistent infection with chronic active
  lymphoproliferation and lentiviral genomic organisation, but does not
  cause severe immunodeficiency and does not infect T lymphocytes
  productively [WP][LJ2013].
- The 1985 discovery of sequence homology and morphological similarity
  between HTLV-III and visna virus (Gonda et al., *Science* 1985), and
  the visna sequence paper relating it to the AIDS virus (Sonigo et al.,
  *Cell* 1985), were early clues in HIV identification and
  characterisation [WP].
- It has been postulated that maedi-visna in sheep is the "equivalent" of
  CNS disease and wasting in AIDS patients [WP].
- Despite limited sequence homology, the similar genomic organisation
  made visna an in vivo and in vitro model for HIV infection and
  antiviral testing [WP].

## 11. Sequence resources (NCBI, fetched 2026-12-18)

`tools/fetch_vmv_sequences.py` fetched all 487 nuccore records for
taxid 11741 into `data/vmv/` (432,483 nt in total; mean 888 nt). The
records are heterogeneous: 14 complete genomes (>= 9000 nt), 150 partial
sequences (1000-8999 nt), and 323 short records (< 1000 nt; these include
14 PDB "Chain" entries). The single RefSeq record is NC_001452.1.

The 14 complete genomes:

| Accession | Length | Title |
|-----------|--------|-------|
| MZ313871 | 9429 | Visna-maedi virus isolate CMV-1 |
| MZ313872 | 9428 | Visna-maedi virus isolate XM-MDV30 |
| PP591900 | 9236 | Visna-maedi virus isolate MVV-NM1 |
| M60610 | 9225 | Visna virus Icelandic strain 1514 |
| M60609 | 9221 | Visna virus Icelandic strain 1514 |
| MW248464 | 9193 | Visna-maedi virus strain NM1111 |
| S51392 | 9203 | maedi-visna-like virus EV1, genomic RNA, 6 genes |
| M10608 | 9203 | Visna/Maedi virus |
| NC_001452 | 9202 | Visna/Maedi virus strain KV1772 (RefSeq) |
| M51543 | 9202 | Visna/Maedi virus Icelandic strains LV1-1 and 1514 |
| L06906 | 9202 | Visna/Maedi virus strain KV1772 |
| S55323 | 9202 | visna virus KV1772, genomic, 6 genes |
| A15114 | 9202 | Visna virus RNA genome |
| HQ848062 | 9175 | Visna/maedi virus isolate 697 |

## 12. Cross-reference

### 12.1 Where the sources agree

- Macrophage tropism and maturation-dependent replication: [WP] (citing
  Gendelman et al. 1986) agrees with [LJ2013] and [C2011].
- No productive T-lymphocyte infection: [WP], [LJ2013] (citing Gorrell
  et al. 1992) and the [C2011] tropism classification all agree. The
  CD4/CXCR4 proposals concern in-vitro fusion, not productive infection,
  so they do not contradict this.
- Vaccine failure and occasional disease enhancement: [WP] and [LJ2013]
  independently state it.
- Coarse-wool breeds more susceptible: [WP] (Straub 2004) and [LJ2013]
  agree.
- Unresolved receptor identity: all three sources say no main receptor is
  established.
- Karakul origin in Iceland: 1933 [WP] vs "the 1930s" [LJ2013] - the same
  event at different precision.
- VMV and CAEV as one SRLV continuum: [WP] (closest relative CAEV) and
  [LJ2013] agree.

### 12.2 Where the sources disagree or the data are uncertain

- **Tat or Vpr?** The article itself reports both readings: Tat activity
  (Carruth 1994; Morse 1999) versus "Vpr-like, no Tat" (Villet 2003).
  A positional check (`tools/vmv_orf_colinearity.py`) favours Vpr: the
  single 95-aa accessory ORF between vif and env starts at normalised
  position -0.003 of that window (0 = vif 3' end, 1 = env start), where
  HIV-1 has vpr (-0.099); HIV tat is at +0.350. Its length (95 aa) is also
  closer to HIV-1 Vpr (96) than Tat (86). Sequence homology is null both
  ways (Tat z +1.5, Vpr z -1.7), so position is the only discriminator and
  the reported Tat activity remains unexplained. Not settled.
- **Receptor identity.** MHC class II, CD4/CXCR4, proteoglycan, a
  15/30/50-kDa complex and the mannose receptor have each been proposed;
  none is established [WP][C2011][LJ2013]. MR expression on CHO cells
  permitted entry but not productive infection [C2011], so binding and
  productive entry are separable.
- **Cell types infected.** The article says the virus is found in
  "monocytes, lymphocytes and macrophages" in one place and that visna
  "does not infect T-lymphocytes" in another [WP]. Both can hold if
  "lymphocytes" means other subsets or latent association, but the
  article does not reconcile them.
- **Age of onset.** The article says signs are rare under two years and
  mostly over three [WP]; these are compatible but imprecise, and no
  exact threshold is sourced.
- **"Might die within six months of infection."** This sentence [WP]
  conflicts with the six-year incubation documented in Iceland. Most
  likely it means six months after clinical signs; the article is
  imprecise.
- **Maintenance in flocks: vertical or non-maternal?** Colostrum/milk is
  emphasised [WP][LJ2013], but Broughton-Neiswanger et al. 2010 found
  non-maternal transmission dominant in one ewe flock [LJ2013]. Route
  importance may be setting-dependent.
- **dUTPase.** The article calls its role unclear while reporting no
  pathogenicity loss in knockout strains [WP]; "no demonstrated role" is
  the accurate statement, not "unclear".
- **"Susceptibility to infection also increases with a higher level"**
  [WP] is an incomplete sentence; meaning unclear (probably age or
  exposure level).
- **Breed susceptibility** is confounded by husbandry, exposure and
  population structure; the genetic component is not isolated
  [LJ2013].
- **Two NCBI taxids** for one entity (11741, 2169971) [NCBI][WP].
- **Dead link.** The Pépin et al. 1998 review PDF cited by the article
  (`http://www.oie.int/doc/ged/D1226.PDF`) returns 404 via woah.org
  (checked 2026-12-18). Recorded in `ROAD_BLOCKERS.md`.

### 12.3 Relation to this repository

- `docs/research_brief.md` §1.1(b) treats HIV Env glycans as a shield.
  VMV is the opposite case: its Env glycans are an entry handle (mannose
  receptor) [C2011]. Glycan dependence in lentiviruses is therefore not
  only a shield feature - relevant to Track 1's glycan-related features.
- The SRLV continuum (VMV/CAEV, cross-species) parallels the HIV-1
  subtype diversity discussed in §1.1(a); sheep breed-genetic effects
  (MHC, CCR5, TMEM154, TRIM5alpha) parallel the host-restriction theme.
- Track 2 models a CD4-T-cell reservoir. VMV persists in monocytes and
  macrophages with restricted replication [WP][LJ2013] - a different
  reservoir cell type, useful as a contrast case for which parts of
  reservoir maintenance require T-cell infection.
- Track 3 optimises bnAb cocktails against neutralisation matrices. VMV
  shows the weak-neutralisation/high-persistence regime, plus vaccine
  enhancement [WP][LJ2013] - the case a bnAb-based HIV vaccine must
  avoid.
- Track 4 tracks the HIV trial pipeline; VMV has no licensed vaccine and
  control is by test-and-cull [WP][LJ2013].

### 12.4 Sequence comparison with HIV-1 (measured)

`tools/compare_vmv_hiv.py` aligns every VMV CDS product (NC_001452.1,
KV1772) against every HIV-1 HXB2 CDS product (NC_001802.1) with local
alignment (BLOSUM62, BLAST-like gap costs), reports the best hit per VMV
protein with a z-score against shuffled VMV sequences (10 shuffles,
seed 0), and measures nucleotide 20-mer sharing. Outputs:
`outputs/vmv_hiv_proteins.csv`, `outputs/vmv_hiv_kmers.csv`.

| VMV protein | len | aligned | identity | z vs shuffle |
|-------------|-----|---------|----------|--------------|
| pol | 1101 | 917 | 38.6% | 176.5 |
| gag | 442 | 399 | 29.8% | 55.5 |
| env | 983 | 229 | 27.5% | 27.1 |
| tat | 94 | 17 | 47.1% | 1.5 |
| rev | 167 | 25 | 24.0% | -0.8 |
| vif | 230 | 62 | 24.2% | -1.7 |

- Protein-level homology is strong for *pol*, *gag* and *env*; *tat*,
  *rev* and *vif* are not distinguishable from the null (the 47.1%
  identity of *tat* covers 17 residues and is what shuffling produces).
- On the Tat-vs-Vpr question: VMV Tat scores z +1.5 against HIV Tat and
  z -1.7 against HIV Vpr (`outputs/vmv_hiv_allpairs.csv`), so sequence
  homology supports neither assignment; the "Vpr-like" reading rests on
  functional evidence (cell-cycle arrest), not sequence.
- Nucleotide-level sharing is zero: 0 of 9,081 VMV 20-mers occur in HXB2
  on either strand (shuffled HXB2 control: also 0). The detectable
  relationship is at the protein-domain level only.

### 12.6 Codon-level selection at glycan sequons (measured, exploratory)

`tools/lentiviral_glycan_dnds.py` maps Env nucleotide sequences (VMV:
the nuccore set; HIV-1 and HIV-2: 1000 and 690 evenly sampled Env records
fetched by `tools/fetch_hiv_env_sequences.py --hiv both`) onto each
reference Env protein (VMV KV1772, HIV-1 HXB2, HIV-2 NC_001722),
keeping codons, scores each reference/query codon pair with Nei-Gojobori
(path-averaged differences), and accumulates pS and pN per reference
position. Positions are split into sequon codons (N and S/T of N-X-S/T)
and the rest, stratified by identity to the reference, and the group
difference is tested by permutation with coverage-matched controls (1000
draws). Outputs: `outputs/lentiviral_dnds_{positions,groups}.csv`.

| virus | stratum | sequon omega | rest omega | delta (pN-pS) | permutation p |
|-------|---------|--------------|------------|----------------|----------------|
| VMV | all | 0.510 | 0.466 | +0.037 | 0.25 |
| VMV | identity 0.35-0.55 | 0.618 | 0.523 | +0.087 | 0.08 |
| VMV | identity 0.75-1.0 | 0.178 | 0.201 | -0.025 | 0.63 |
| HIV-1 | all | 0.424 | 0.497 | -0.066 | 0.94 |
| HIV-1 | identity 0.55-0.75 | 0.370 | 0.461 | -0.086 | 0.92 |
| HIV-1 | identity 0.75-1.0 | 0.506 | 0.545 | -0.038 | 0.88 |
| HIV-2 | all | 0.304 | 0.318 | -0.035 | 0.69 |
| HIV-2 | identity 0.55-0.75 | 0.373 | 0.340 | +0.020 | 0.43 |
| HIV-2 | identity 0.75-1.0 | 0.269 | 0.302 | -0.054 | 0.80 |

- Reading: glycan-site codons are under purifying selection
  (omega well below 1) in all three viruses, but no stratum shows a
  difference from the rest of Env that survives (minimum p 0.08, VMV
  low-identity stratum). The aggregate test of "sequons evolve under a
  different selection regime" is negative in HIV-1, HIV-2 and VMV. The
  0.35-0.55 stratum has too little coverage to be interpretable (no
  position passes the coverage floor).
- Limits: Nei-Gojobori saturates at high divergence (pS up to ~0.8 in the
  lowest-identity strata), positions mix different pairwise distances, and
  the aggregate averages over 47-62 sequon codons - positive selection at
  individual codons would be diluted. Absence of an aggregate difference
  does not exclude site-level selection.
- Site level (FEL-like): per position, a one-sided binomial test of
  nonsynonymous excess over the omega=1 expectation, using only
  single-difference codon pairs (integer counts) and BH q across
  positions. VMV: **0 of 833** positions significant (q<0.05) - no
  positive selection is detected anywhere in Env. HIV-1: 124 of 769, of
  which 12 are sequon codons versus 9.8 expected (hypergeometric P 0.27).
  HIV-2: 85 of 749, of which 1 is a sequon codon versus 5.3 expected - no
  enrichment (P 0.997), if anything a deficit. Positive selection is
  detectable in HIV-1 and HIV-2 Env but is not enriched at glycan codons;
  VMV shows none at all. Together with §12.5 this makes H10 not decidable
  with sequence data: the prediction of entry-constrained glycan
  conservation is not distinguishable from glycan maintenance under the
  glycan shield by these statistics.

### 12.5 Glycan sequon co-preservation (measured, exploratory)

`tools/vmv_glycan_constraint.py` maps every Env sequence onto its
reference (VMV KV1772, HIV-1 HXB2, HIV-2 NC_001722), clusters sequences at 97% identity
and, for each reference N-glycosylation sequon (N at p, S/T at p+2) with
coverage >= 10, measures how often N(p) and S/T(p+2) are kept *jointly*
versus the product of their per-position frequencies. A seeded
permutation (5000 draws, shuffling N labels within each sequon) tests
the excess. Outputs: `outputs/vmv_glycan_{summary,sequons}.csv`.

| virus | set | sequences | sequons | excess | permutation p |
|-------|-----|-----------|---------|--------|---------------|
| VMV | all | 183 | 29 | +0.104 | <0.0002 |
| VMV | clustered 97% | 136 | 29 | +0.092 | <0.0002 |
| VMV | identity 0.35-0.55 | 108 | 26 | -0.007 | 0.82 |
| VMV | identity 0.75-1.0 | 21 | 23 | +0.003 | 0.28 |
| HIV-1 | all | 104 | 31 | +0.048 | <0.0002 |
| HIV-1 | clustered 97% | 96 | 31 | +0.049 | <0.0002 |
| HIV-1 | identity 0.35-0.55 | 16 | 31 | +0.030 | <0.0002 |
| HIV-1 | identity 0.55-0.75 | 23 | 31 | +0.042 | <0.0002 |
| HIV-1 | identity 0.75-1.0 | 57 | 31 | +0.033 | <0.0002 |
| HIV-2 | all | 603 | 25 | +0.043 | <0.0002 |
| HIV-2 | clustered 97% | 345 | 25 | +0.043 | <0.0002 |
| HIV-2 | identity 0.55-0.75 | 100 | 22 | +0.056 | <0.0002 |
| HIV-2 | identity 0.75-1.0 | 239 | 25 | +0.038 | <0.0002 |

- Reading: for VMV the pooled excess does **not** survive stratification
  by identity to the reference - it is zero within both strata, and the
  pooled value is a mixture of low-identity fragments (median identity to
  KV1772 is 0.38) with near-identical clones. For HIV-1 the excess is
  small but stable across all strata, and HIV-2 behaves like HIV-1
  (+0.043 pooled, +0.038 to +0.056 across strata): both HIV types
  co-preserve sequons above independence, VMV does not.
- Limits: the permutation treats sequons as independent and does not
  remove phylogenetic correlation, so the p-values are optimistic; it
  tests co-occurrence given per-position frequencies, not whether
  conservation is caused by entry constraint or immune evasion.
  Hypothesis H10 is not decidable with these sequences.

## 13. Hypotheses

Interpretation, not facts. H1-H8 are the rows added to `HYPOTHESES.csv`
(kind=literature); H9-H10 are open generative hypotheses not yet in the
ledger.

| # | Hypothesis | Decisive test | Status |
|---|------------|---------------|--------|
| H1 | VMV productively infects T lymphocytes | Replication in purified T cells (Gorrell 1992) | disproved |
| H2 | The VMV genome encodes a Tat with the same role as HIV Tat | Functional transactivation vs homology (Carruth 1994; Morse 1999; Villet 2003) | need more info |
| H3 | The mannose receptor is the main VMV receptor | Blocking + MR-transfected cells + expression (Crespo 2011) | need more info |
| H4 | Vaccination against maedi-visna induces protective immunity | Vaccination trials (Straub 2004; [LJ2013]) | disproved |
| H5 | The pol dUTPase is required for neuropathogenicity | dUTPase knockout in sheep (Pétursson 1998) | disproved |
| H6 | Colostrum/milk is the main route maintaining VMV in flocks | Molecular epidemiology of transmission ([LJ2013]) | need more info |
| H7 | Maedi-visna is a validated model for HIV pathogenesis/cure | Compare tropism, immune response, outcome | need more info |
| H8 | Coarse-wool breeds are more susceptible than fine-wool | Breed studies, confounders controlled | need more info |
| H9 | The "Tat" activity is a Vpr function at the HIV vpr genomic position; positional homology resolves H2 | Map VMV ORFs onto HIV genome coordinates; assay cell-cycle arrest | open |
| H10 | Env mannosylation sites are conserved by MR-entry constraint, not immune evasion, so they evolve unlike HIV N-glycans | Compare glycan-site conservation and dN/dS in VMV vs HIV Env; correlate with MR binding | need more info (no sequon-specific difference at aggregate or site level, §12.5-12.6; not decidable with sequence data) |

## Sources

- **[WP]** Wikipedia. *Visna-maedi virus*. Oldid 1383267995, last
  edited 2026-11-01, accessed 2026-12-18.
  https://en.wikipedia.org/wiki/Visna-maedi_virus
- **[LJ2013]** Larruskain A, Jugo BM. Retroviral infections in sheep
  and goats: small ruminant lentiviruses and host interaction.
  *Viruses*. 2013;5(8):2043-61. doi:10.3390/v5082043
  https://pmc.ncbi.nlm.nih.gov/articles/PMC3761241/
- **[C2011]** Crespo H, Reina R, Glaria I, et al. Identification of the
  ovine mannose receptor and its possible role in Visna/Maedi virus
  infection. *Vet Res*. 2011;42(1):28. doi:10.1186/1297-9716-42-28
  https://pmc.ncbi.nlm.nih.gov/articles/PMC3041668/
- **[NCBI]** NCBI nuccore and taxonomy, taxid 11741. Records fetched
  2026-12-18 by `tools/fetch_vmv_sequences.py` into `data/vmv/`
  (gitignored): vmv_nuccore.fasta (487 records), vmv_accessions.tsv,
  vmv_refseq.gb (NC_001452.1).
- Primary papers named in text but not re-read here (accessed via [WP]
  or [LJ2013]): Sigurdsson 1954/1957; Sonigo et al., *Cell* 1985;
  Gonda et al., *Science* 1985; Gendelman et al., *J Virol* 1986;
  Gorrell et al., *J Virol* 1992; Carruth et al., *J Virol* 1994;
  Morse et al., *J Virol* 1999; Pépin et al., *Vet Res* 1998
  (PDF link dead); Pétursson et al., *J Virol* 1998; Villet et al.,
  *J Virol* 2003; Straub, *Comp Immunol Microbiol Infect Dis* 2004;
  Thormar, *AIDS Rev* 2005; Broughton-Neiswanger et al., *Infect Genet
  Evol* 2010.
