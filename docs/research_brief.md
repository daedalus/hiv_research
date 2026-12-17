# HIV Vaccine and Cure Research: State of the Field, 2026

**Prepared:** 17 December 2026 · **Scope:** preventive HIV-1 vaccine research, HIV-1 cure/remission research, and computational open problems.
**Method:** synthesis of peer-reviewed papers, conference reports (AIDS 2026, Rio de Janeiro; CROI 2026), trial registries, and pipeline trackers, with sources linked inline. This is a fast-moving field with small trials and heavy publication bias toward positive results; claims are tagged where useful:

- **[Established]** replicated, controlled evidence
- **[Clinical PoC]** a small or uncontrolled clinical signal, not yet replicated
- **[Preclinical]** animal/in-vitro data only
- **[Open]** hypothesis or contested interpretation

This is a research brief, not medical advice.

---

## Executive summary

1. **Vaccines:** The field has moved from "can we engage a rare bnAb precursor?" (answered yes in humans, 2022–2025) to "can we mature one into a broadly neutralizing antibody?" In 2026 a sequential V3-glycan regimen induced a full BG18-class bnAb response in non-human primates for the first time, and human mRNA immunogens showed early precursor maturation. But **no human vaccine has yet induced protective bnAb breadth**, and every current candidate is Phase 1.
2. **The bar has risen:** twice-yearly lenacapavir PrEP, FDA-approved in June 2025, is ~100% effective in trials. A vaccine must now justify itself against a nearly perfect injectable prevention option, which also complicates placebo-controlled efficacy trials.
3. **Cure:** 13 people have been reported cured/in long-term remission after stem-cell transplants for cancer (as of AIDS 2026), but transplant is not scalable and the mechanism is not understood. No intervention has produced durable ART-free remission outside transplantation. bnAbs delay rebound (RIO trial), CRISPR excision was safe but did not prevent rebound (EBT-101), and block-and-lock remains preclinical.
4. **Where computation can actually help:** the bottlenecks are increasingly data-interpretation bottlenecks – ranking Env vulnerability sites, scoring immunogens before animal work, optimizing bnAb cocktails, and predicting reservoir rebound. Section 3 lays out eight prioritized, concrete problems with deliverables, datasets, and failure modes.

---

# 1. Preventive vaccine

## 1.1 The Env problem

HIV-1 Env is the only target of neutralizing antibodies and one of the most hostile antigens in virology. Five constraints compound:

### (a) Sequence diversity
HIV-1 group M comprises multiple subtypes and circulating recombinant forms, with Env amino-acid differences of roughly 20–35% between subtypes and greater between groups; within a single person the virus diversifies continuously under antibody pressure. A vaccine that matches one strain will not cover the pandemic, and a vaccine that tries to match all strains must induce antibodies tolerant of extraordinary sequence variation ([Haynes et al., JIAS 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081836/); [LANL HIV Env structures](https://www.hiv.lanl.gov/content/sequence/STRUCTURE/ENV.HTML)). This is why the field targets **conserved sites of vulnerability** rather than strains.

### (b) Glycan shielding
gp120 is roughly 50% carbohydrate by mass ([Sutar et al., PLoS One 2021](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0251969)), and the Env trimer carries up to ~90 potential N-linked glycosylation sites ([Nawaz et al., 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13068660/)). Glycans are host-derived, so they are poorly immunogenic, and they physically block antibody access to the protein surface underneath. The shield is not uniform: holes around the V3 loop, the CD4-binding site, the V2 apex, and the MPER are exactly where the most potent bnAbs bind. Glycan holes can also focus responses onto the wrong epitopes, and glycan occupancy varies between strains.

### (c) Immunodominance
The B-cell response is biased toward the most abundant, accessible, and early epitopes. On Env these are often variable loops and non-neutralizing surfaces, so a subunit vaccine can induce high-titer binding antibodies that do not neutralize. In a bnAb vaccine the rare bnAb lineage must also out-compete abundant off-target lineages; the field explicitly frames boosting as needing to keep the lineage "on track" and avoid "competing off-track antibodies" ([Haynes et al., JIAS 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081836/)).

### (d) Germline B-cell rarity
The naive B cells from which bnAbs descend are rare. Depending on the bnAb class, precursor frequencies are typically on the order of ≤1 in 10^5–10^6 naive B cells, and some classes (V2-apex, V3-glycan) require long CDRH3 loops that further restrict the repertoire ([Haynes et al., JIAS 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081836/); [Steichen et al., Science 2024](https://pubmed.ncbi.nlm.nih.gov/38753769/)). A priming immunogen must bind these cells well enough to trigger them despite competition.

### (e) Somatic hypermutation requirements
bnAbs accumulate dozens of somatic mutations over years of chronic infection – commonly 15–30% nucleotide divergence from germline in VH, far above typical vaccine-induced responses – and many required mutations are individually deleterious or statistically improbable ("improbable mutations"). Natural bnAb evolution also fights tolerance checkpoints that remove self-reactive B cells, because many bnAbs are polyreactive ([Haynes et al., JIAS 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081836/); [Wiehe et al., Cell Host Microbe 2024](https://pubmed.ncbi.nlm.nih.gov/38670093/)). The vaccine must therefore do deliberately, in months, what natural infection does inefficiently over years.

**Net:** Env is a multi-objective design problem – conservation vs. accessibility vs. germline engagement vs. immunodominance vs. mutational path.

## 1.2 The germline-targeting sequential immunogen strategy

The design logic is now fairly standardized:

1. **Priming immunogen:** engineered to bind a selected naive precursor with enough affinity to activate it (e.g., eOD-GT8 for VRC01-class; N332-GT5 for BG18-class; V2-apex designs).
2. **Shepherding boosters:** sequential immunogens that select the mutations required for maturation while progressively "restoring" native Env features (the "reduce, then restore" strategy). Mutation-guided design identifies which improbable mutations to select for next.
3. **Final immunogens:** native-like trimers that select for breadth and potency.
4. **Readout:** B-cell lineage sequencing, serum neutralization breadth, and structural validation that the induced antibody binds like the target bnAb class.

This is explicitly iterative "Discovery Medicine": small Phase 1 trials answer one design question at a time before the next immunogen is made ([Haynes et al., JIAS 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081836/)).

## 1.3 The 2026 trial landscape

All current candidates are Phase 1. Trial numbers and statuses should be re-checked against registries; the AVAC and TAG pipeline reports are the best living inventories ([AVAC pipeline, July 2026](https://avac.org/wp-content/uploads/2026/02/vaccine-pipeline-july-10-2026.pdf); [TAG HIV vaccine pipeline, Oct 2026](https://www.treatmentactiongroup.org/wp-content/uploads/2026/10/pipeline_HIV_VAX_2026_V3.pdf)).

| Trial (registry) | Target | Immunogen / platform | Status in 2026 | What it is designed to show |
|---|---|---|---|---|
| **IAVI G004** ([NCT06694753](https://clinicaltrials.gov/study/NCT06694753)) | V3-glycan | mRNA; three immunogens at lower doses, including first-in-human membrane-bound N332-GT5 trimer | Active; first doses 15 Dec 2025 in Soweto, South Africa ([IAVI](https://www.iavi.org/press-release/iavi-announces-first-vaccinations-in-iavi-g004-a-phase-1-clinical-trial-of-a-promising-hiv-vaccine-approach/)) | Safety, dose, and lineage maturation |
| **HVTN 144** ([NCT06033209](https://clinicaltrials.gov/study/NCT06033209)) | V3-glycan | N332-GT5 gp140 + SMNP adjuvant | Phase 1 | Priming of BG18-class precursors in humans |
| **HVTN 321** ([NCT06919016](https://clinicaltrials.gov/study/NCT06919016)) | V3-glycan | Two mRNA vaccines | Phase 1; enrollment full ([site](https://rochestervictoryalliance.org/studies/)) | Sequential boosting |
| **HVTN 322** ([NCT07390474](https://www.centerwatch.com/clinical-trials/listings/NCT07390474/clinical-trial-to-evaluate-the-safety-and-immunogenicity-of-the-v2-apex-directed-immunogens-dv201p-rna-and-dv202b1-rna-in-adult-participants-without-hiv)) | V2 apex | DV201p RNA + DV202b1 RNA; 40 participants | Phase 1, active/recruiting | Precursor engagement and maturation |
| **HVTN 326** | V2 apex | Companion study to HVTN 322 | Phase 1 | Same regimen, complementary readouts ([preclinical rationale](https://www.biorxiv.org/content/10.64898/2026.05.27.728024v1.full.pdf)) |
| **HVTN 312** ([NCT05471076](https://clinicaltrials.gov/study/NCT05471076)) | CD4-binding site | Two priming regimens | Phase 1 | Activation/maturation of CD4bs precursors |
| **HVTN 133** | MPER | MPER peptide-liposome | Completed ([Cell 2024](https://pubmed.ncbi.nlm.nih.gov/38761800/)) | Heterologous neutralizing lineage induction |
| **VRC020** | Fusion peptide | Fusion peptide immunogens | Planned | Extend fusion-domain bnAb induction |

Other relevant programs: IAVI C114, a T-cell vaccine using a gorilla adenovirus platform, began in Africa in 2025; CD4bs immunogens are also being tested across HVTN 300/320, IAVI 002, ACTG 5422 and IAVI C101 ([Haynes et al. 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081836/)).

## 1.4 What has and has not been achieved

**Achieved:**

- **[Established] Germline priming in humans.** IAVI G001 showed that eOD-GT8 60mer can expand VRC01-class precursors in nearly all vaccine recipients ([Leggat et al., Science 2022](https://pubmed.ncbi.nlm.nih.gov/36454825/)); G002/G003 extended this to mRNA delivery and heterologous boosting ([IAVI](https://www.iavi.org/our-work/hiv-vaccines/)).
- **[Clinical PoC] Early maturation in humans.** A 2026 Science paper reported that mRNA-encoded nanoparticle immunogens drove early maturation of bnAb precursors in humans ([Science 2026](https://www.science.org/doi/10.1126/science.adr8382)).
- **[Preclinical] Full bnAb-class induction in NHPs.** A sequential V3-glycan regimen elicited BG18-class bnAbs in non-human primates, with structural confirmation that the antibodies mimicked the target binding mode ([Nature 2026](https://www.nature.com/articles/s41586-026-10837-5); [IAVI](https://www.iavi.org/features/vaccination-induces-hiv-bnabs-in-primates-germline-targeting/)). This is the most important 2026 result, but it is an animal result and did not test protection.
- **[Clinical PoC] Heterologous neutralizing lineages in humans (MPER).** HVTN 133 induced MPER-directed B-cell lineages whose most potent antibodies neutralized 35% of heterologous clade B and 17% of global isolates – real breadth, but far from protective ([Haynes et al. 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081836/)).

**Not achieved:**

- No vaccine has induced broad, potent bnAb responses in humans of the kind that protect in passive-transfer models.
- No efficacy signal since RV144 (31% in Thailand, 2009; waned; not replicated). HVTN 702 was stopped for futility in 2020; Imbokodo showed 14% efficacy (not significant); Mosaico was stopped in 2023 ([MDPI Vaccines review 2025](https://www.mdpi.com/2076-393X/13/7/690)).
- No bnAb-based vaccine has advanced to efficacy testing.
- Durability, polyclonality, and protection remain unproven even in animals.
- **The AMP lesson:** VRC01 protected against sensitive strains (~75% efficacy) but not overall, because most circulating strains were resistant ([NEJM 2021](https://www.nejm.org/doi/full/10.1056/NEJMoa2031738); [Williamson et al. 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13219488/)). A single bnAb specificity is not enough; a vaccine will likely need multiple.
- **The prevention context:** lenacapavir PrEP (subcutaneous, twice yearly) was FDA-approved on 18 June 2025 after PURPOSE-1/2 showed ~100% and 96% efficacy ([CDC MMWR 2025](https://www.cdc.gov/mmwr/volumes/74/wr/mm7435a1.htm); [Gilead](https://www.gilead.com/news/news-details/2025/yeztugo-lenacapavir-is-now-the-first-and-only-fda-approved-hiv-prevention-option-offering-6-months-of-protection)). A vaccine now has to be judged against that, not against placebo alone.

---

# 2. Cure

## 2.1 The latent reservoir barrier

ART suppresses replication but does not kill infected cells. When a CD4 T cell carries an integrated provirus in a transcriptionally silent state, it displays no viral antigen, so neither ART nor the immune system targets it. It can reactivate when ART stops.

Key quantitative and qualitative facts:

- **Rarity but fatality:** replication-competent virus persists in a tiny fraction of CD4 T cells – on the order of 0.01–1 infectious units per million resting CD4 T cells by quantitative viral outgrowth assay (qVOA), with intact proviruses at a similar or lower order of magnitude. Assay-dependent estimates differ by orders of magnitude, and tissue reservoirs add more. A single reactivating cell can re-seed viremia ([Cohn et al., 2020](https://escholarship.org/content/qt82g0m476/qt82g0m476.pdf); [McMyn et al., JCI Insight 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10471168/)).
- **Extreme stability:** the reservoir decays with a half-life of ~44 months during the first ~7 years of ART ([McMyn et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10471168/)), with net estimates ~5.4 years across CD4 subsets ([Reeves et al., Nat Commun 2023](https://www.nature.com/articles/s41467-023-41521-1)) and some long-term estimates ~12 years. Eradication by ART alone would take many decades – commonly quoted as >60 years ([Cohn et al. 2020](https://escholarship.org/content/qt82g0m476/qt82g0m476.pdf)).
- **Clonal expansion:** more than half of reservoir cells can belong to expanded clones, driven by homeostatic proliferation, antigen stimulation, and integration into growth-promoting genes. Expanded clones can carry replication-competent provirus, so the reservoir is maintained even without new infection ([Lau et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8708047/); [JEM review 2026](https://rupress.org/jem/article/223/11/e20252319/283053/The-selected-few-Mechanisms-of-HIV-1-reservoir)).
- **Tissue sanctuaries:** lymph nodes, gut-associated lymphoid tissue, tonsil, cervicovaginal tissue, and CNS can harbor virus with different inducibility, cell composition, and drug exposure. Tissue CD4 populations differ substantially from blood, and gut-draining lymph nodes can be a major source of dissemination ([Nat Commun 2025](https://www.nature.com/articles/s41467-025-65288-9); [JEM 2026](https://rupress.org/jem/article/223/11/e20252319/283053/The-selected-few-Mechanisms-of-HIV-1-reservoir)). Notably, lymph nodes are not always sanctuaries – elite controllers had lower intact-provirus frequency in lymph node cells than blood ([Marzi et al., JCI Insight 2025](https://insight.jci.org/articles/view/197308)).
- **Heterogeneity:** most proviruses are defective, and "intact" by sequence does not mean inducible or replication-competent. The reservoir is a mixture of clones with different integration sites, chromatin states, and reactivation potential.

## 2.2 Strategies and their 2026 status

### Shock and kill
Latency-reversing agents (LRAs: HDAC inhibitors such as vorinostat/romidepsin, BET inhibitors, PKC agonists) aim to force proviral expression, then let immune effectors kill the cell. **Status: disappointing.** In the ROADMAP trial, romidepsin ± 3BNC117 produced median delays to rebound of 28 vs. 18 days – not clinically meaningful ([amfAR](https://www.amfar.org/news/shock-and-kill-trial-falls-short/)). The eCLEAR trial (romidepsin + 3BNC117 in newly diagnosed people) had 7/20 participants without rebound at 84 days and one long controller, but this is confounded by early ART and post-treatment control ([amfAR](https://www.amfar.org/news/shock-and-kill-trial-falls-short/)). LRAs reverse only a subset of proviruses, and killing is inefficient. **[Clinical PoC, weak]**

### Block and lock
Permanently silence the provirus so it never reactivates: Tat inhibitors (e.g., didehydro-cortistatin A), HSP90 inhibitors, epigenetic silencers, CPSF6 modulation. **Status: preclinical.** No Tat inhibitor has entered clinical trials, and no clinical data exist ([MDPI IJMS 2026](https://www.mdpi.com/1422-0067/27/8/3496)). amfAR funded further silencing work in 2026. Attractive if permanent silencing is achievable and safe; unproven on both counts. **[Preclinical]**

### CRISPR proviral excision
EBT-101 (AAV9, dual guide RNAs targeting HIV LTR/gag) was the first CRISPR therapy for HIV to enter humans. **Status: safe, not curative.** No serious adverse events or dose-limiting toxicity, but among five dosed participants, all three who underwent analytical treatment interruption rebounded; one had ~16 weeks of suppression ([aidsmap 2024](https://aidsmap.com/news/crispr-gene-therapy-ebt-101-does-not-prevent-hiv-viral-rebound/); [NCT05144386](https://clinicaltrials.gov/study/NCT05144386)). The fundamental limit is delivery: AAV9 does not reach every reservoir cell, and any survivor can cause rebound. Next-generation non-viral delivery is in vitro so far – e.g., CD4-targeted dual-DARPin lipid nanoparticles carrying CRISPR/Cas for proviral excision and reactivation blockade in latent CD4 cell lines ([Materials Today Bio 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC12936689/)). CCR5 editing (making cells resistant rather than excising provirus) is a distinct strategy in earlier trials.

### Immune-based approaches
- **bnAbs:** RIO (3BNC117-LS + 10-1074-LS) delayed rebound after ATI and was reported as 91% more effective than placebo at maintaining ART-free control to 20 weeks; resistance patterns limited durability ([Lancet HIV 2026](https://www.thelancet.com/journals/lanhiv/article/PIIS2352-3018(26)00059-7/fulltext); [Nat Med 2026 secondary analyses](https://www.nature.com/articles/s41591-026-04644-8)). **[Clinical PoC]** – delay, not cure.
- **Bispecifics / T-cell engagers:** DART molecules (e.g., MGD014/MGD020) redirect CD8 T cells to Env-expressing cells ([review](https://pmc.ncbi.nlm.nih.gov/articles/PMC9468498/)); DELIVER-02 is in the clinic ([NCT07217379](https://clinicaltrials.gov/study/NCT07217379)). Industry attrition is real: a ViiV bispecific was terminated for business reasons ([TAG trials](https://www.treatmentactiongroup.org/trials/)). **[Clinical, early]**
- **DARPin-LNP:** the CD4-targeted dual-DARPin LNP above is an in-vitro proof of concept for non-viral delivery, not a therapy. **[Preclinical]**
- **CAR-T:** 2026 reported early signals of post-ART control in small trials, but numbers are tiny and some participants may be post-treatment controllers; the field is appropriately cautious ([TheBody 2026](https://www.thebody.com/hiv/car-t-gene-therapy-hiv-cure-research-2026); [Caring Cross](https://caringcross.org/press/caring-cross-announces-promising-clinical-data-with-single-dose-anti-hiv-car-t-cell-therapy/)). **[Clinical PoC, confounded]**

### Stem-cell transplant (the only proven cures)
As of AIDS 2026 (July 2026), **13 people** have been reported cured or in long-term remission after allogeneic HSCT for hematological cancer ([aidsmap](https://aidsmap.com/news/two-more-people-cured-hiv-after-stem-cell-transplants-offering-more-clues-long-term/)). The list includes the Berlin patient (Timothy Ray Brown), London (Castillejo), Düsseldorf (Franke), City of Hope (Edmonds), New York, "next Berlin", Geneva (Romuald), French, Chicago, Oslo, Toronto, and the new Essen and Kansas City patients. Key scientific points:

- Most donors were CCR5-Δ32 homozygous, but not all: the Geneva patient received wild-type cells, the "next Berlin" donor was heterozygous, and the New York patient received a mix of cord blood and adult cells. So CCR5 resistance is not the whole mechanism ([Nature 2025 heterozygous case](https://www.nature.com/articles/s41586-025-09893-0); [aidsmap](https://aidsmap.com/news/two-more-people-cured-hiv-after-stem-cell-transplants-offering-more-clues-long-term/)).
- Allogeneic immunity, conditioning intensity, and GVHD may each contribute; there is no single common mechanism.
- These are high-risk procedures appropriate only for people who need transplant for cancer. They are **proofs of principle, not scalable cures**. The useful output is biological insight (what must be eliminated for remission), not a product.

### Post-treatment controllers (PTCs)
A minority of people control HIV after ART interruption without any intervention. A 2025 individual-data meta-analysis of 24 studies found post-treatment control (<50 copies/mL at day 84) in ~6% of early-ART starters vs. ~1% of late starters ([Nat Commun 2025](https://www.nature.com/articles/s41467-025-56116-1)). PTCs are both a hope (maybe the mechanisms can be induced) and a confounder (small ATI trials can be falsely positive). Pediatric remission after very early ART is a related phenomenon (IMPAACT P1115; [TAG trials](https://www.treatmentactiongroup.org/trials/)).

## 2.3 What has and has not been achieved

**Achieved:**

- **[Established] HIV can be cured** in rare people by HSCT – 13 reported cases, with several >5 years off ART.
- **[Established] The reservoir is clonal, tissue-distributed, and extremely stable** – the field understands the barrier far better than it did a decade ago.
- **[Clinical PoC] bnAbs can delay rebound** (RIO) and some immune interventions can produce transient control.
- **[Established] First-in-human CRISPR therapy for HIV was safe** (EBT-101).
- Better trial infrastructure and community involvement, plus PTC biology.

**Not achieved:**

- No scalable cure and no intervention-driven durable remission outside HSCT. The 13 transplant cases do not translate into a therapy for the ~39 million people living with HIV.
- No validated biomarker that a given intervention shrank the reservoir in a way that predicts remission. Most trials report <1 log reductions at best.
- No clearance of the reservoir by shock-and-kill, CRISPR, bnAbs, or block-and-lock.
- No consensus definition of "cure" vs. "long-term remission" – case counting remains informal.

---

# 3. Prioritized open problems for computational work

Why the following eight: HIV research generates enormous public data (sequence, structure, neutralization, repertoire, proviral, trial metadata) but decisions are still made by expert intuition on a handful of examples. Each problem below has a **testable computational deliverable** and a clear consumer (an immunogen designer, a trialist, a cure researcher). None replaces wet-lab experiments; they reduce the number of expensive experiments needed to reach one.

## Priority 1 – Env vulnerability atlas: conserved, accessible, reachable sites

**Problem.** Which sites on Env are simultaneously conserved across group M, exposed on the native trimer, and reachable by a plausible antibody lineage? Humans reason about one epitope at a time from one structure.

**Computation would add.** A joint, reproducible ranking over all residues and epitope clusters: (i) multiple-sequence alignment of intact M-group Env sequences from the LANL database, filtered for one sequence per subject, with per-site entropy, gap frequency, and glycan-site presence; (ii) structural mapping onto current prefusion trimer cryo-EM models with solvent accessibility and glycan occlusion; (iii) intersection with bnAb footprints from Fab-Env complexes and with neutralization data (CATNAP); (iv) escape-tolerance scores from deep mutational scanning where available. The positive control is that known bnAb classes should score high; the interesting output is conserved accessible patches with no known bnAb class.

**Deliverable.** An open "Env vulnerability atlas": per-residue scores, ranked epitope clusters, and a short list of untargeted candidates for immunogen design.

**Data.** [LANL HIV sequence database](https://www.hiv.lanl.gov/), CATNAP, PDB/EMDB, IEDB.

**Failure modes.** Conservation ≠ immunogenicity; database sampling is subtype-biased; structure models may misrepresent glycan dynamics. Treat as hypothesis generation.

## Priority 2 – Immunogen candidate scoring before animal work

**Problem.** Immunogen design is iterative and each NHP experiment is slow and expensive. Which candidate should be tested first, and which will engage a precursor without inducing off-target responses?

**Computation would add.** Structure-based scoring (Rosetta/FoldX or AlphaFold3-based docking) of candidate immunogens against germline and intermediate BCRs from bnAb lineage phylogenies; precursor-frequency priors from naive AIRR-seq repertoire data; a hierarchical Bayesian model trained on the historical germline-targeting record (G001, G002, HVTN 144, etc.) to predict "priming success"; and an off-target scan that flags exposed non-target epitopes. The model's value is calibration and uncertainty, not a magic score.

**Deliverable.** A benchmarked ranking function with holdout predictions on completed trials, plus an uncertainty report for each candidate.

**Data.** PDB germline-targeting complexes, AIRR-seq, published HVTN/IAVI readouts.

**Failure modes.** Few labeled examples, weak affinity prediction for low-affinity germline interactions, and antibody-antigen models that ignore avidity. The honest output may be "we cannot rank these".

## Priority 3 – bnAb cocktail coverage optimization

**Problem.** A single bnAb (VRC01 in AMP) failed overall despite 75% efficacy against sensitive strains ([NEJM 2021](https://www.nejm.org/doi/full/10.1056/NEJMoa2031738)). Which 2–4 bnAb combination covers the most circulating virus, in which regions, with the highest resistance barrier?

**Computation would add.** Treat it as a multi-objective optimization over the CATNAP neutralization matrix: integer programming or submodular selection maximizing coverage weighted by regional subtype prevalence and phylogenetic diversity; matrix completion for missing antibody-virus pairs; resistance-risk scoring from Env sequence motifs; and a Pareto front over breadth, potency, resistance barrier, and manufacturability. This directly informs passive prevention/cure cocktails and sets a target for vaccine-induced polyclonality.

**Deliverable.** Pareto-optimal cocktails per region, with predicted coverage and escape probability, plus sensitivity analysis to assay thresholds.

**Data.** CATNAP, LANL subtype distributions, bnab.io.

**Failure modes.** In-vitro neutralization is not protection; Fc effector function and pharmacokinetics are ignored; the matrix is sparse and biased toward lab strains.

## Priority 4 – Reservoir dynamics and rebound prediction

**Problem.** Trials use time to viral rebound after ATI as the efficacy readout, but rebound is stochastic, ATI is burdensome, and sample sizes are tiny. Can rebound risk be predicted from pre-ATI reservoir features, and can interventions be ranked by predicted change in time to rebound rather than by unvalidated reservoir counts?

**Computation would add.** A two-stage program: (i) a survival model (hierarchical Bayesian, with assay and cohort effects) predicting time to rebound from IPDA, qVOA, near-full-length sequence composition, clonal structure, integration-site features, and immune markers; (ii) a mechanistic model of clonal expansion and reactivation fitted to longitudinal ATI cohorts to explain *why* a predictor works. The second is only worth building after the first shows signal. Outputs include a power calculator for future ATI trials and a ranking of candidate interventions by simulated effect on rebound.

**Deliverable.** A pre-registered benchmark task with held-out cohorts and a public model; trial-simulation software.

**Data.** Published IPDA/qVOA/NFL datasets, RIO placebo arm, IMPAACT P1115, the 24-study PTC meta-analysis.

**Failure modes.** Rebound may be seeded by one rare cell, making it intrinsically unpredictable; cohorts are heterogeneous; overfitting with N of dozens is a serious risk.

## Priority 5 – Proviral intactness and inducibility classification

**Problem.** "Intact" provirus by sequence is a poor proxy for replication competence, and qVOA – the gold standard – is slow and low-throughput. Reservoir measurements drive every cure trial decision.

**Computation would add.** Machine-learning classifiers on near-full-length proviral sequences (intactness, inducibility) calibrated against qVOA labels; integration site and chromatin features as predictors; and deconvolution models that combine bulk HIV DNA, IPDA, and qVOA into a calibrated reservoir estimate with credible intervals. This is a measurement problem, and better measurement improves every other cure analysis.

**Deliverable.** An open classifier plus a calibration report, and a recommended minimal assay panel.

**Data.** Published NFL-seq datasets, IPDA, integration-site libraries.

**Failure modes.** Very few qVOA labels, extreme class imbalance, and inducibility may depend on host state not captured by sequence.

## Priority 6 – Latency-reversal and kill combination design

**Problem.** Shock-and-kill has failed with single LRAs. Which LRA + killer combinations are worth testing, and on what schedule?

**Computation would add.** Integrate CRISPR-screen hits, single-cell transcriptomic responses to LRAs, and PK/PD data into a network model of latency states; simulate schedules; rank combinations by predicted reduction in inducible reservoir. This narrows a huge combination space to a few testable ones.

**Deliverable.** Ranked combination list with mechanistic rationale and predicted PK/PD schedule.

**Failure modes.** Ex-vivo models poorly predict in vivo; the kill step is the bigger unknown than the shock step.

## Priority 7 – Trial pipeline and evidence curation

**Problem.** The cure and vaccine pipelines contain dozens of small trials with overlapping arms, incomplete abstracts, and slow synthesis. Researchers and advocates cannot easily see what has been tested and what has not.

**Computation would add.** Automated extraction from ClinicalTrials.gov, AVAC/TAG pipeline reports, and conference abstracts into a knowledge graph linking immunogens, epitopes, trial designs, and readouts; survival meta-analysis across trials; and gap detection (which immunogen classes have been tested in humans, which have only NHP data). This is unglamorous but directly accelerates the Discovery Medicine loop.

**Deliverable.** A living, reproducible dashboard and an annual meta-analysis.

**Failure modes.** Messy data, publication bias, entity-resolution errors. Requires human curation.

## Priority 8 – Env evolutionary forecasting and immunogen strain selection

**Problem.** Env evolves under antibody pressure, and immunogens are designed against today's sequences. Can the field anticipate where Env is going, analogous to influenza strain selection?

**Computation would add.** Phylogenetic and antigenic-cartography models on M-group Env to forecast dominant variants over 5-year windows; fitness models that account for glycan-site turnover and receptor usage; uncertainty quantification to identify robustly conserved targets. For bnAb vaccines the goal is not strain matching but coverage of future diversity.

**Deliverable.** A probabilistic forecast of Env variant space and a recommended immunization panel.

**Failure modes.** HIV evolution is shaped by within-host dynamics and founder effects; forecasts may have large uncertainty. The vaccine may not need to match strains if bnAbs are truly broad.

## Ranking rationale

Priorities 1–4 are the highest-value now because they combine rich public data, a clear consumer, and a short path to a testable prediction. Priorities 5–6 improve measurement and combination design with sparser labels. Priorities 7–8 are lower scientific risk but high practical or long-horizon value. None substitutes for the experimental loop; each should end with a wet-lab experiment it makes cheaper or more informative.

---

## Appendix: key sources by section

**Vaccine:** [Haynes et al., JIAS 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081836/) · [IAVI G004](https://www.iavi.org/press-release/iavi-announces-first-vaccinations-in-iavi-g004-a-phase-1-clinical-trial-of-a-promising-hiv-vaccine-approach/) · [Nature 2026 NHP bnAb induction](https://www.nature.com/articles/s41586-026-10837-5) · [Science 2026 human precursor maturation](https://www.science.org/doi/10.1126/science.adr8382) · [AVAC pipeline](https://avac.org/wp-content/uploads/2026/02/vaccine-pipeline-july-10-2026.pdf) · [TAG pipeline](https://www.treatmentactiongroup.org/wp-content/uploads/2026/10/pipeline_HIV_VAX_2026_V3.pdf) · [AMP, NEJM 2021](https://www.nejm.org/doi/full/10.1056/NEJMoa2031738) · [Lenacapavir PrEP, MMWR 2025](https://www.cdc.gov/mmwr/volumes/74/wr/mm7435a1.htm) · [Glycan shield review 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13068660/)

**Cure:** [aidsmap, HSCT cases at AIDS 2026](https://aidsmap.com/news/two-more-people-cured-hiv-after-stem-cell-transplants-offering-more-clues-long-term/) · [RIO, Lancet HIV 2026](https://www.thelancet.com/journals/lanhiv/article/PIIS2352-3018(26)00059-7/fulltext) · [EBT-101, aidsmap](https://aidsmap.com/news/crispr-gene-therapy-ebt-101-does-not-prevent-hiv-viral-rebound/) · [ROADMAP/amfAR](https://www.amfar.org/news/shock-and-kill-trial-falls-short/) · [Block-and-lock review 2026](https://www.mdpi.com/1422-0067/27/8/3496) · [DARPin-LNP, Mater Today Bio 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC12936689/) · [JEM reservoir review 2026](https://rupress.org/jem/article/223/11/e20252319/283053/The-selected-few-Mechanisms-of-HIV-1-reservoir) · [Reservoir decay, JCI Insight 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10471168/) · [PTC meta-analysis, Nat Commun 2025](https://www.nature.com/articles/s41467-025-56116-1) · [TAG cure trials](https://www.treatmentactiongroup.org/trials/)
