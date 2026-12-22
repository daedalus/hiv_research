# Public HIV/AIDS data sources

Catalogue of the public HIV/AIDS databases, repositories and archives this
project draws on or has evaluated. Compiled 2026-12-18 from the official
entry points; sizes are the latest figures shown on the source pages and
change between releases.

Access terms differ per resource and can change. Check the current terms
before redistribution or clinical use. No entry here is a clinical claim.

## Access-model legend

- **Open**: direct download or web query, no account.
- **Registration**: free account and terms of use.
- **Application**: concept sheet, scientific review or consortium approval.
- **Controlled**: data access agreement, IRB or equivalent.
- **Restricted**: named-user access only (ministry, programme, network).

## 1. Viral sequences, alignments, phylogenetics

| Resource | What it holds | Access |
|---|---|---|
| [LANL HIV Sequence Database](https://hiv.lanl.gov/content/sequence/HIV/mainpage.html) | ~1.5M annotated HIV-1/2, SIV and SHIV sequences (1,476,650 at end-2025); search, geography, intra-patient and NGS interfaces; bulk download | Open |
| [LANL curated alignments](https://hiv.lanl.gov/content/sequence/NEWALIGN/align.html) | Subtype reference, compendium, RIP and neutralization-panel alignments | Open |
| [LANL CRF database](https://hiv.lanl.gov/components/sequence/HIV/crfdb/crfs.comp) | Circulating recombinant forms, breakpoints, reference strains, sequence counts | Open |
| [HIV Sequence Compendium 2026](https://hiv.lanl.gov/content/sequence/HIV/COMPENDIUM/2026compendium.html) | Annual curated alignments: HIV-1/SIVcpz, HIV-2/SIVsmm, primate lentiviruses, proteins | Open PDF |
| [Special-interest alignments](https://www.hiv.lanl.gov/content/sequence/HIV/SI_alignments/datasets.html) | Published longitudinal, SIV and immunology datasets with metadata | Open |
| [LANL genomic epidemiology (Auspice/Nextstrain)](https://nextstrain.org/groups/LANL-HIV-DB) | Interactive trees for genome, Env, Gag and Pol (the Env tree has 4686 strains with subtype, country and date); `tools/fetch_nextstrain_lanl.py` caches the JSON and extracts the panel | Open |
| [GenBank](https://www.ncbi.nlm.nih.gov/genbank/) | Primary nucleotide archive; HXB2 is K03455, HIV-2 ROD is M15390 | Open |
| [ENA](https://www.ebi.ac.uk/ena) | European nucleotide archive and mirror | Open |
| [SRA](https://www.ncbi.nlm.nih.gov/sra) | Raw sequencing reads, including reservoir and deep-sequencing studies | Open |
| [NCBI Virus](https://www.ncbi.nlm.nih.gov/labs/virus/) | Virus-focused interface over GenBank | Open |
| [UniProt](https://www.uniprot.org) | HIV-1 (taxid 11676) and HIV-2 (11709) protein entries; HXB2 reference proteins | Open |
| [PANGEA HIV data](https://www.data.pangea-hiv.org/) | ~38.6k NGS sequences from six sub-Saharan countries with epidemiological metadata | Open/registration |
| [NMDC China HIV Gene Sequences Database](https://nmdc.cn/hiv) | China-focused sequences, typing, QC, transmission-network and resistance tools | Open |
| [HIV-TRACE](https://github.com/veg/hivtrace) | Molecular transmission-cluster inference from FASTA; can compare against LANL public sequences | Open source |
| [jpHMM](http://jphmm.gobics.de/) | Subtype and recombination detection | Open |
| [REGA HIV-1 Subtyping Tool 3.0](http://dbpartners.stanford.edu:8080/RegaSubtyping/stanford-hiv/typingtool/) | Phylogenetic subtyping against pure subtypes and CRFs | Open |
| [Stanford HIV Subtyping Program](https://hivdb.stanford.edu/page/hiv-subtyper) | pol-based subtype, CRF and URF assignment | Open |
| [RIP](https://hiv.lanl.gov/content/sequence/RIP/RIP.html) / [SUDI](https://hiv.lanl.gov/content/sequence/SUDI/sudi.html) | Recombination identification and subtype distance tools | Open |

## 2. Immunology, epitopes, antibodies

| Resource | What it holds | Access |
|---|---|---|
| [LANL HIV Immunology Database](https://www.hiv.lanl.gov/content/immunology/index.html) | 12,670 CTL/CD8+ epitopes, 1,695 helper/CD4+ epitopes, 4,579 antibodies; variant and escape records; CSV/JSON exports | Open |
| [CATNAP](https://hiv.lanl.gov/content/immunology/neutralizing_ab_resources.html) | Neutralization panels: IC50/IC80/ID50, antibody sequences and structures, germline genes, SHM | Open |
| [Neutralization reference strains](https://hiv.lanl.gov/content/nab-reference-strains/html/home.htm) | Standardized virus panels and assay protocols from the Duke Central Reference Laboratory | Open |
| bNAb-ReP | Machine-learning resistance prediction for 33 bNAbs trained on CATNAP (Sci Rep 2019) | Published model and data |
| [IEDB](https://www.iedb.org) | Published HIV epitopes with HLA restrictions and assays; `mhc_ligand_full` download | Open |
| [IMGT/HLA](https://www.ebi.ac.uk/ipd/imgt/hla/) | HLA allele sequences and nomenclature | Open |
| [HLA motifs and supertypes](https://hiv.lanl.gov/content/immunology/motif_scan/motif.html) | HIV epitope-derived binding motifs and supertype dictionaries | Open |
| [HLA typing + epitope mapping datasets](https://www.hiv.lanl.gov/content/immunology/hlatem/index.html) | Study-level peptide reactivity maps with subject HLA types | Open |
| [Hepitope](http://www.hiv.lanl.gov/content/immunology/hepitopes/index.html) / [ELF](https://hiv.lanl.gov/content/sequence/ELF/epitope_analyzer.html) | HLA enrichment in reactive peptides; epitope location finder | Open |
| [RCSB PDB](https://www.rcsb.org) | HIV proteins, Fab complexes, Env trimers, RT-DNA complexes | Open |
| [ImmuneSpace](https://immunespace.org/) | HIPC systems-immunology studies with analysis engine and R interface | Open |
| [ImmPort](https://immport.org) | NIAID immunology repository (flow, HLA, transcriptomics, clinical) | Registration |
| [HVTN public data](https://atlas.scharp.org) | Trial datasets from HVTN 502, 505, 702 and others; AMP results in Harvard Dataverse | Open/registration |
| [IAVIshare](https://bioshare.iavi.org/) | HIV vaccine trial biospecimens and datasets | Request |

## 3. Drug resistance, treatment, chemistry and structures

| Resource | What it holds | Access |
|---|---|---|
| [Stanford HIVdb](https://hivdb.stanford.edu/) | ~310k persons: 267k protease, 282k RT, 48k integrase and 26k capsid HIV-1 sequences, plus HIV-2; genotype-phenotype and genotype-clinical data; interpretation algorithms | Open |
| [HIVdb genotype-phenotype datasets](https://hivdb.stanford.edu/HIVDB3/genopheno-dataset) | Filtered and complete PhenoSense susceptibility results by drug class, with R script | Open |
| [IAS-USA Drug Resistance Mutations list](https://www.iasusa.org/hiv-drug-resistance) | Expert-curated mutation figure and user notes, revised annually | Open PDF |
| [WHO HIV Drug Resistance database](https://extranet.who.int/hivdrug-surveillance/) | Deidentified survey-level epidemiological and sequence data | Restricted |
| [WHO HIVDR reports](https://www.who.int/teams/global-hiv-hepatitis-and-stis-programmes/hiv/treatment/hiv-drug-resistance/data-and-maps) | Global resistance prevalence and trends | Open |
| [EuResist Integrated Database](https://euresist.org/euresist-database) | >105k patients, >100k genotypes, treatment outcomes | Application |
| [RegaDB](https://rega.kuleuven.be/cev/regadb) | Open-source local clinical and resistance data management; Rega, Stanford and ANRS interpretation | Open source |
| [SATuRN RegaDB](http://bioafrica.net/regadb/) | Curated southern-African subtype C resistance and clinical data | Restricted |
| [geno2pheno[resistance]](https://geno2pheno.org/) | Sequence-based resistance interpretation and subtyping | Open |
| [Rega algorithm](https://rega.kuleuven.be/cev/avd/software/rega-algorithm) | XML/PDF resistance rules for HIV-1 and HIV-2 | Open |
| [HIV-ASSIST](https://www.hivassist.com/) | Regimen-ranking decision tool built on HIVdb, DHHS/IAS guidance and drug interactions | Open |
| [NIAID ChemDB](https://chemdb.niaid.nih.gov/) | >311k compounds screened against HIV and HIV enzymes; now served through PubChem | Open |
| [ChEMBL](https://www.ebi.ac.uk/chembl/) | 77,280 HIV-1 activities, 19,411 RT activities, 6,096 HIV-2 activities; assay-level bioactivity | Open |
| [PubChem](https://pubchem.ncbi.nlm.nih.gov/) | Compound structures, NIAID ChemDB assays, ChEMBL deposition | Open |
| [DrugBank](https://go.drugbank.com/) | Antiretroviral structures, targets, interactions, pharmacology | Free academic |
| [AntiviralDB](https://antiviraldb.com/) | Expert-curated approved and experimental antivirals with potency data | Open |
| [HIVdb 3D structure index](https://hivdb.stanford.edu/pages/3DStructures/pr.html) | PDB entries for protease, RT and integrase, classified by ligand, mutation and subtype | Open |

## 4. Clinical cohorts and trial data

| Resource | What it holds | Access |
|---|---|---|
| [CNICS](https://sites.uab.edu/cnics/) | ~30k people in HIV care at US CFAR sites: EHR, labs, patient-reported outcomes, specimens | Request |
| [MACS/WIHS (MWCCS)](https://mwccs.org/) | Decades-long US cohort of men and women; public-use datasets plus controlled data and specimens | Public datasets; concept sheet + DUA for full data |
| [MACS public dataset](https://www.niaid.nih.gov/research/multicenter-aids-cohort-study-public-data-set) | Deidentified longitudinal MACS data since 1984 | Open |
| [WIHS public dataset](https://www.niaid.nih.gov/research/wihs-public-dataset) | Deidentified WIHS data, annual releases | Open |
| [Swiss HIV Cohort Study](https://shcs.ch/about-shcs) | ~22k participants; clinical, virologic, resistance and specimen data | Application |
| [UK CHIC](https://www.ucl.ac.uk/population-health-sciences/uk-collaborative-hiv-cohort-uk-chic-study) | >50k people in UK HIV care, 1996-2021 | Via study team |
| [IeDEA](https://iedea.org/) | International epidemiology Databases to Evaluate AIDS; global care and treatment cohorts | Consortium access |
| [AHRI Data Repository](https://data.ahri.org) | Africa Health Research Institute HDSS, ACDIS HIV surveillance, IeDEA/TIER.net exports | Online application |
| EuroCoord cohorts (ANRS CO4, ICONA, CoRIS, ClinSurv, AMACS, UK CHIC) | European national HIV cohorts harmonized for collaborative analysis | Through each cohort |
| [ACTG / Access Clinical Data at NIAID](https://accessclinicaldata.niaid.nih.gov/) | Patient-level data from ACTG and other NIAID HIV trials | Controlled request |
| [Atlas Science Portal](https://atlas.scharp.org) | SCHARP-hosted data from HVTN, HPTN, MTN, IDCRC, CoVPN, VISC and MHRP | Per study |
| [ClinicalTrials.gov](https://clinicaltrials.gov) | Every registered HIV trial, protocol and results | Open |
| [AACT](https://aact.ctti-clinicaltrials.org/) | The full ClinicalTrials.gov registry as a daily relational database | Account |
| [AVAC Prevention Trials Database](https://avac.org/hiv-prevention-clinical-trials-database) | Curated biomedical prevention trials, planned to completed | Open |
| [TAG Research Toward a Cure Trials](https://www.treatmentactiongroup.org/trials/) | Curated cure-related trials and observational studies | Open |
| [dbGaP](https://www.ncbi.nlm.nih.gov/gap/) | Controlled-access host-genomic and clinical HIV studies | Controlled |
| [NICHD DASH](https://dash.nichd.nih.gov/) | NICHD-funded study data and specimens, including paediatric HIV | Request |
| [YODA](https://yoda.yale.edu/) | Yale Open Data Access; industry trial data requests | Request |
| [NIAID HIV/AIDS specimen repositories](https://niaid.nih.gov/research/hivaids-specimen-repository) | ACTG, HVTN and IMPAACT specimens | Request |

## 5. Epidemiology and surveillance

| Resource | What it holds | Access |
|---|---|---|
| [UNAIDS AIDSinfo](https://aidsinfo.unaids.org/) | Global HIV estimates (2026 estimates data >2.2M rows), databook and country indicators | Open download |
| [UNAIDS AIDS Data Repository](https://adr.unaids.org/) | Country estimation inputs and outputs (Spectrum/Naomi), health boundaries | Open/registered |
| [WHO Global Health Observatory](https://www.who.int/data/gho) | 1000+ indicators including HIV mortality, ART coverage and testing | Open |
| [WHO HIV data and statistics](https://www.who.int/teams/global-hiv-hepatitis-and-stis-programmes/hiv/strategic-information/hiv-data-and-statistics) | Global and regional burden, incidence, mortality, 95-95-95 cascade | Open |
| [PEPFAR Panorama Spotlight](https://data.pepfar.gov/) | MER results and targets, expenditure, HRH by country and sub-national unit | Public subset; DATIM login for full |
| [DATIM](https://datim.org/) | PEPFAR DHIS2 data system and Genie export | Programme accounts |
| [Global Fund Data Explorer](https://data.theglobalfund.org/annual-results) | Grants, budgets and HIV/TB results by country | Open |
| [DHS Program](https://dhsprogram.com/) | Household surveys with HIV biomarker testing in 20+ countries; API and STATcompiler | Registration; extra terms for HIV/GPS |
| [PHIA Data Manager](https://phia-data.icap.columbia.edu/) | Population-based HIV Impact Assessments in 15+ countries: prevalence, incidence, viral load, ARV detection, resistance | Registration |
| [CDC National HIV Surveillance System](https://www.cdc.gov/hiv-data/nhss) | US HIV diagnoses, deaths, prevalence and care outcomes | Open |
| [NCHHSTP AtlasPlus](https://gis.cdc.gov/GRASP/NCHHSTPAtlas/main.html) | US HIV, STI, TB and viral hepatitis plus social determinants, as tables and maps | Open |
| [AIDSvu](https://aidsvu.org/) | US HIV prevalence, new diagnoses, care continuum and PrEP at state, county and ZIP level | Open |
| [AHEAD dashboard](https://ahead.hiv.gov/data) | US Ending the HIV Epidemic indicators | Open |
| [ECDC/WHO Europe HIV/AIDS surveillance](https://www.ecdc.europa.eu/en/publications-data/hivaids-surveillance-europe-2026) | Annual European surveillance report for 53 countries; TESSy case data | Reports open; case data via ECDC agreement |
| [UNICEF HIV/AIDS data](https://data.unicef.org/resources/dataset/hiv-aids-statistical-tables) | Paediatric and adolescent HIV epidemiology, ART coverage, PMTCT, stigma | Open |
| [IHME GBD](https://www.healthdata.org/data-tools-practices/data-access) | Global Burden of Disease HIV estimates: deaths, DALYs, prevalence | Non-commercial licence |
| [IHME GHDx](https://ghdx.healthdata.org/) | Catalogue of global health datasets including PHIA and surveillance series | Open catalogue |

## 6. Host omics and reservoir

| Resource | What it holds | Access |
|---|---|---|
| [GEO](https://www.ncbi.nlm.nih.gov/geo/) | HIV infection, latency, vaccine and transcriptome datasets | Open |
| [SRA](https://www.ncbi.nlm.nih.gov/sra) | Raw HIV and host sequencing reads | Open |
| [dbGaP](https://www.ncbi.nlm.nih.gov/gap/) | Controlled-access HIV host-genetics studies | Controlled |
| [HIV-1, Human Protein Interaction Database](https://www.ncbi.nlm.nih.gov/RefSeq/HIVInteractions/) | 3,142 human genes, 12,786 protein-protein interactions and 1,316 replication interactions | Open |
| [Proviral Sequence Database (PSD)](https://psd.cancer.gov/) | Near-full-length proviral and rebound sequences with host and treatment metadata, intactness annotation | Open, no login |
| [Retrovirus Integration Database (RID)](https://rid.ncifcrf.gov/index.php) | HIV and retroviral integration sites | Open |
| [HIVed](https://hivlatency.erc.monash.edu/) | Differentially expressed host genes and proteins across HIV infection, replication and latency studies | Open |
| [HIHISIV](https://hihisiv.github.io) | Curated and reanalysed HIV/SIV host-response microarray and RNA-seq; v2.0 has 63 experiments | Open |
| [GXB HIV transcriptome browser](http://hiv.gxbsidra.org/dm3/geneBrowser/list) | 2,717 expression profiles in 34 curated HIV datasets | Open |
| [HIV-DRLink](https://github.com/Wei-Shao/HIV-DRLink) | Links resistance mutations to single-genome sequences using HIVdb | Open source |
| HIVIntact (HIV DRP) | Provirus intactness classification | Via HIV DRP |

## 7. Reagents and specimens

| Resource | What it holds | Access |
|---|---|---|
| [BEI Resources / NIH HIV Reagent Program](https://www.beiresources.org/HIV.aspx) | >7,000 HIV reagents: viruses, antibodies, peptides, ARVs, plasmids, cell lines; free except shipping | Registration |
| [NIAID specimen repositories](https://niaid.nih.gov/research/hivaids-specimen-repository) | ACTG, HVTN and IMPAACT clinical specimens | Request |
| [IAVIshare](https://bioshare.iavi.org/) | Vaccine-trial specimens and preclinical material | Request |

## Notes

- LANL, Stanford HIVdb and NCBI are the three backbones: LANL for sequences
  and immunology, HIVdb for resistance and phenotype, NCBI for archival
  sequence and controlled host data.
- Access, not availability, is the main limitation: most clinical cohort and
  trial data are application- or DUA-gated even when public-use extracts exist.
- Some resources are tools rather than datasets (HIV-TRACE, jpHMM,
  geno2pheno, HIV-ASSIST, Hepitope/ELF). They are listed because they define
  the standard analysis semantics the data are interpreted with.
- Automated fetchers in this repo cover the stable open downloads:
  `tools/fetch_hivdb.py` and `tools/fetch_unaids.py`, plus the existing
  `tools/fetch_catnap.py` and `tools/fetch_hivoligodb.py`.
