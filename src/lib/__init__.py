"""Shared infrastructure for the research tracks.

Track modules in ``src/`` orchestrate analyses; everything reusable across
them lives here, grouped by domain:

    paths       project-wide data/output locations
    io          FASTA I/O, NCBI fetches, git clones, downloads
    align       pairwise-alignment mappings onto a reference
    env         HIV-1 Env reference data and cached datasets
    structure   PDB download, parsing, contacts and SASA
    stats       rank-based metrics and multiple-testing corrections
    modeling    standardisation, logistic regression, label helpers
    dms         deep-mutational-scanning dataset helpers
    plotting    headless matplotlib setup
"""
