# Input files and derived data

Companion data for “Fed-Genome: Receiver-Directed Admission with Auditable Boundary Calibration for Cross-Ancestry Genomic Fusion”. The data directory contains derived decisions, not individual genotypes, patient-level scores or original summary-statistics releases. The CSVs support offline checking. A fresh analysis also requires the external inputs below.

## How to read the tables

All CSVs are UTF-8 with headers. Locus identifiers are rsIDs. TRANSFER means the receiver admits the European effect, CANNOT_ASSESS means missing or insufficient support, REJECT means significant evidence in the opposite direction. A federation-level WITHHOLD is distinct from local rejection.

- lead_decisions.csv: 26 FinnGen lead loci. conventional_carries indicates inclusion by conventional fusion; specified is the BBJ verdict at p < 0.05; calibrated_full uses the threshold fitted to all 109 concordant loci.
- fusion_summary.csv: counts and the percentage of the European-frequency additive-variance proxy attributable to conventionally carried loci without sufficient BBJ support. The denominator is the sum of 2f(1-f)beta² for the 23 carried loci, not a patient-level variance estimate.
- held_out.csv: leave-one-chromosome-out predictions for 109 directionally concordant loci. TPMI_support is a same-direction association at p < 0.05 in Taiwan Precision Medicine Initiative (TPMI). It evaluates, but does not decide, each held-out admission.
- thresholds.csv: per-fold training target rate and BBJ p-value cut-off. "none" denotes the final full-data fit, not the rule used for all held-out predictions.
- table_1.csv: paired gate verdict counts split by TPMI support, including the zero cell.
- table_2B.csv: 22 loci with Biobank Japan (BBJ), South Asian (CSA) and African (AFR) verdicts. Two matching rejections trigger shared withholding.
- figure_5.csv: counts of local admissions at eight thresholds on the same 17 loci. The rejection rule is fixed.
- audit.csv: three magnitude flags (absolute European/BBJ estimate ratio) and one shared-resource flag (ratio inapplicable). The source flag is a request to review provenance, not a finding of duplicated individuals.
- calibration_checks.csv: permutation count, observed balanced accuracy, corrected permutation p-value and number of held-out disagreements between the flexible and p-only models.

- table_2A.csv: all ten possible count profiles across three receivers and the corresponding federation action.
- cohort_flow.csv: number of loci remaining at each matching and eligibility step.
- feature_check.csv: selected statistic for each held-out chromosome and training budget. recv_logp represents the BBJ association statistic −log10(p).

## Original resources (obtain under each provider's terms)

- FinnGen R12, C3_COLORECTAL_EXALLC (European source): https://www.finngen.fi/en/access_results and https://r12.risteys.finngen.fi/endpoints/C3_COLORECTAL_EXALLC
- Biobank Japan, hum0197 v3, NHA000162, hum0197.v3.BBJ.CC.v1.zip: https://humandbs.dbcls.jp/en/research/hum0197/v3
- TPMI PheWeb, phecode 153 colorectal cancer: https://pheweb.ibms.sinica.edu.tw/phenotypes
- Pan-UK Biobank, phecode 153, both sexes, phecode-153-both_sexes.tsv.bgz (CSA and AFR): https://pan.ukbb.broadinstitute.org/downloads/
- GTEx v8, Colon_Sigmoid and Colon_Transverse significant variant-gene pairs: https://gtexportal.org/home/downloads/adult-gtex/qtl (Figure 2 annotations only).


- UCSC hg38 to hg19 chain: https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz

## Local filenames for a full run

Keep the files in one directory **outside** this checkout. Input names are case-sensitive. Do not unpack the BBJ zip or decompress the summary-statistics files. Where a portal uses a different download name, use the corresponding local name below.

    finngen_R12_C3_COLORECTAL_EXALLC.gz
    hum0197.v3.BBJ.CC.v1.zip
    tpmi_153_colorectal.saige.txt.gz
    phecode-153-both_sexes.tsv.bgz
    hg38ToHg19.over.chain.gz
    Colon_Sigmoid.v8.signif_variant_gene_pairs.txt.gz
    Colon_Transverse.v8.signif_variant_gene_pairs.txt.gz

Instead of the two colon files, the runner accepts GTEx_Analysis_v8_eQTL.tar containing them under GTEx_Analysis_v8_eQTL/. Use --chain to select a separate local chain file. Access and reuse terms remain with each data provider. The scripts do not request credentials or download data.
