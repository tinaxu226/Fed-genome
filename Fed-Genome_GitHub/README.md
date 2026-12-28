# Fed-Genome

Code and derived data for **Fed-Genome: Receiver-Directed Admission with Auditable Boundary Calibration for Cross-Ancestry Genomic Fusion**.

The analysis asks whether the receiving population's own GWAS evidence supports using each European effect in a colorectal cancer polygenic risk score. It evaluates locus-level admission and shared decisions, not individual risk scores.

## Check the results without downloading GWAS files

From this directory, using Python 3.12:

```sh
python run.py check
```

This offline check uses only the Python standard library. It recounts the verdicts in the accompanying tables, checks agreement between the 26-lead and federation panels, and runs the local and shared rule tests. It does not estimate effects, refit thresholds or recompute the source-frequency variance proxy from raw data.

## Reproduce the analyses

Use a dedicated environment. The versions in requirements.txt are those used for the local verification.

```sh
python -m venv .venv
# Activate .venv using the command for your shell.
python -m pip install -r requirements.txt
python run.py figures
python run.py full --inputs "/path/to/external-inputs"
```

- **figures** rebuilds the architecture diagram and graphical abstract without the cohort releases.
- **full** requires the external files described in [DATA.md](DATA.md). It processes large compressed releases, runs the original calibration and resampling procedure, regenerates the twelve derived CSV files, compares them to the supplied tables, and renders the analysis figures. Use Python without optimization. Allow time for repeated fits.
- Each run creates a new local directory under `work/`. It contains intermediate cohort-level statistics. Keep it private. The supplied `data/` files are never overwritten.

## Where to find each result

| Analysis | Main scripts under src/ | Derived files under data/ |
| --- | --- | --- |
| §4.1 Specified gate and inverse-variance fusion | prepare, build_learning_set, crc_sovereignty_gate, score_variance_proxy | lead_decisions, fusion_summary |
| §4.2 Calibration and evaluation | learned_gate_experiment_v3, plot_supplementary_feature_check | cohort_flow, held_out, table_1, thresholds, feature_check, calibration_checks |
| §4.3 Federation and sensitivity | csa_gate, afr_gate, make_manuscript_assets_v3, receiver_sensitivity | table_2A, table_2B, figure_5 |
| §4.4 Post-gate review | audit_agent | audit |

### Reading the comparisons

- FinnGen candidates are clumped within chromosomes at 500 kb. Equal p-values can change the selected lead; the implementation preserves the original per-chromosome quicksort and input order. Use the same release and dependency versions.
- The 109 concordant loci are evaluated by leaving one chromosome out at a time. TPMI results inform the training threshold and evaluate held-out decisions. The held-out BBJ evidence determines admission. The 28 admissions are from these folds, not the single final threshold.
- The full-data threshold (approximately 0.0089) is a separate fit. Its application to the 26 original leads is in `lead_decisions.csv`. The calibration script retains the original bootstrap and permutation sequence (seed 20261023).
- In Table 2B the BBJ column uses the same rematched BBJ decisions as the lead table. A local verdict and the federation's shared action are distinct. Audit flags do not change either decision.

See [DATA.md](DATA.md) for the data dictionary, source access pages and file names. No raw cohort releases, participant-level records or credentials are distributed here.

OpenAI Codex assisted with the graphical abstract plotting code and the packaging of this workflow.
