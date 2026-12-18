# Prior work and novelty

Is each track's headline finding previously reported? Checked 2026-12-18 by web
search (snippets, not full texts): not a systematic review and not proof of
novelty when no direct prior is listed. Verdicts: **descriptive** (no novelty
claim), **replication** (previously reported), **consistent** (prior work
adjacent, same direction), **method** (no direct prior found for the method),
**elementary** (conceptually standard, exact form maybe unpublished).

| Track | Finding | Closest prior work | Verdict |
|-------|---------|--------------------|---------|
| 1 | Env conservation map: MPER/fusion peptide conserved, V1/V2 hypervariable | Long-established Env sequence analyses | descriptive |
| 1b | Conserved + exposed shortlist | Widely used immunogen-design heuristic (e.g. CD4bs accessibility) | previously used concept |
| 1c | Structural contacts do not validate the shortlist (AUC 0.615; exposure 0.681) | ["The breadth of HIV-1 neutralizing antibodies depends on the conservation of key sites in their epitopes"](https://pmc.ncbi.nlm.nih.gov/articles/PMC6581281/) (PLOS Comput Biol 2019): bnAb epitopes as variable as other accessible sites, p 0.50; [antigenic atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC6435357/) (Immunity 2019) | replication |
| 1d | Pooled Fisher positives are largely clade-discriminating; CMH by subtype keeps 36/239 VRC01 columns, 0/30 VRC34.01 | CATNAP ([Yoon 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4489231/)) uses unstratified Fisher; bNAb-ReP ([Rawi 2019](https://www.nature.com/articles/s41598-019-50635-w)) is trained across mixed subtypes. No direct prior found for subtype-stratified de-noising | method |
| 1d | Escape positions anti-enriched for conservation (AUC 0.26-0.40; 0.28/0.33 de-noised) | PLOS Comput Biol 2019 (above); Immunity 2019 atlas; VRC01 escape repeatedly mapped to variable loop D / beta23-V5 ([AMP escape](https://pmc.ncbi.nlm.nih.gov/articles/PMC12636421/), [fitness cost](https://journals.asm.org/doi/10.1128/jvi.03608-14), [diverse pathways](https://journals.plos.org/plospathogens/article?id=10.1371/journal.ppat.1007238)) | replication in direction; our quantification and clade control are refinements |
| 1d | De-noised VRC01 set is contact-enriched in 12/15 VRC01-class structures (marginal, corrected) | Immunity 2019: VRC01 escape rarely at contacts (1 of 5 sites) but near them. No direct prior for the de-noised-set test | quantitative refinement (structures not independent) |
| 1e/1f | Conservation predicts intolerance (0.54), exposure the opposite (0.42), product cancels; no combination rescues | [Haddox et al., PNAS 2018 fitness landscape](https://www.pnas.org/doi/full/10.1073/pnas.1717765115); [Haddox et al., eLife 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5910023/) | replication of the qualitative result |
| 1g | exposure+tolerance score does not transfer BF520 -> TRO.11 (0.190, 0/5) | [Radford et al., J Virol 2025](https://journals.asm.org/doi/10.1128/jvi.00195-25): escape effects differ between divergent Envs, greatly for 3BNC117 | consistent |
| 2 | Cure-strategy ranking by reservoir reduction; robust to reservoir parameters, less to intervention strength | [Shock-and-kill + NK model, Bull Math Biol 2025](https://link.springer.com/article/10.1007/s11538-025-01498-y); [Viruses 2023 review](https://www.mdpi.com/1999-4915/15/10/2119); [Conway et al. review](https://laro.lanl.gov/view/pdfCoverPage?instCode=01LANL_INST&filePid=13158423660003761&download=true) | model class previously reported |
| 2 | Stochastic extinction near-binary per mL, collapses at body scale | [Hill/Rosenbloom/Nowak, PNAS 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4169952): eradication probability depends critically on reservoir size | replication of the idea |
| 2 | ADCC killing does not reduce the latent reservoir under ART | Latency argument is standard; Fc-mediated killing modeled in [bnAb trial modeling 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13308090); [inducer + antibody model, Bull Math Biol 2019](https://link.springer.com/article/10.1007/s11538-019-00621-0) | conclusion previously understood; calibrated quantification is a refinement |
| 3 | Epitope-class diversity maximizes coverage and escape resilience | [Kong 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4325730/); [clade C combinations](https://pmc.ncbi.nlm.nih.gov/articles/PMC4814126/); [Mayer 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9084525); [Divide and conquer 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10256304) | previously reported concept |
| 3 | Resistance-weighted coverage bounds (independent vs shared resistance) | No exact prior found; a Frechet-type bound | elementary, weak novelty |
| 3 | TLA+ spec of Hit/Resilient logic, P1-P4, differential test vs Python | Formal methods in systems biology exist ([Verifiable biology](https://pmc.ncbi.nlm.nih.gov/articles/PMC10169095)); no TLA+ HIV/antibody coverage model found | novel application, modest (P1-P4 are sanity properties) |
| 4 | 2026 trial dashboard (35 trials) | ClinicalTrials.gov; bnAb implementation reviews | descriptive |
| 5 | HIV-host chimeric/readthrough transcripts detectable | [Sherrill-Mix 2015](https://retrovirology.biomedcentral.com/articles/10.1186/s12977-015-0205-1); [Lee 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9096486/); [Venus, PLoS Comput Biol 2022](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1010636) | problem previously addressed |
| 5 | HIV-aware JAFFA reference, simulated-read validation, minimap2 confirmation | [JAFFA, Genome Med 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4445815); fusion-detector benchmarks | engineering novelty; validation synthetic |

## What is novel

- **Strongest:** subtype-stratified de-noising of bNAb-ReP positives plus the
  contact test on the cleaned set (Track 1d). Methodological; the biological
  conclusion replicates prior direction.
- TLA+ specification and differential testing of bnAb coverage logic (Track 3).
  New application, not a deep result.
- HIV-aware JAFFA reference for HIV-host fusion calls (Track 5). Venus already
  targets the general problem, and our validation is synthetic.

## What is not novel

Track 1/1b conservation and shortlist, 1c/1e/1f negatives, 1g non-transfer,
Track 2 cure-strategy comparison and extinction scaling, Track 3 combination
diversity, Track 4 dashboard. These should be framed as replications or
refinements, never as discoveries.

## Caveats

Web search is not a systematic review and these verdicts rest on snippets. A
novelty claim needs a PubMed/bioRxiv/Google Scholar search of the exact terms
and full-text reading. The ledger is also 36 sequential, uncorrected
hypotheses (see `docs/RESULTS.md`): an unreplicated finding has no novelty
claim to make.
