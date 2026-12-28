# Fed-Genome

Code and derived data for **Fed-Genome: Receiver-Directed Admission with Auditable Boundary Calibration for Cross-Ancestry Genomic Fusion**.

The analysis asks whether the receiving population's own GWAS evidence supports using each European effect in a colorectal cancer polygenic risk score. It evaluates locus-level admission and shared decisions, not individual risk scores.

## Code and data

- [Analysis code](Fed-Genome_GitHub/src/)
- [Derived data for Sections 4.1–4.4](Fed-Genome_GitHub/data/)
- [Data dictionary and original GWAS sources](Fed-Genome_GitHub/DATA.md)
- [Instructions for reproducing the analyses](Fed-Genome_GitHub/README.md)

## Check the results without downloading GWAS files

From the repository root, using Python 3.12:

```sh
cd Fed-Genome_GitHub
python run.py check
```

This offline check uses only the Python standard library. It recounts the verdicts in the accompanying tables, checks agreement between the 26-lead and federation panels, and runs the local and shared rule tests. It does not estimate effects, refit thresholds or recompute the source-frequency variance proxy from raw data.
