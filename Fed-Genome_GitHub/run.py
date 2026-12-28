"""Fed-Genome: offline checks or a fresh local analysis. No network access required."""
import argparse
import os
from pathlib import Path
import subprocess
import shutil
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"


def call(folder, command, *args):
    print("Running", command, *args, flush=True)
    subprocess.run([sys.executable, "-B", "-X", "utf8", str(folder / (command + ".py")), *args],
                   cwd=folder, check=True)


def make_work():
    parent = ROOT / "work"
    parent.mkdir(exist_ok=True)
    path = Path(tempfile.mkdtemp(prefix="run-", dir=parent))
    print("Local run:", path, flush=True)
    for source in (ROOT / "src").glob("*.py"):
        shutil.copyfile(source, path / source.name)
    return path


def figures(folder, tables):
    call(folder, "draw_fed_genome_architecture_v3")
    call(folder, "draw_graphical_abstract", "Graphical_Abstract.pdf", str(tables))


def full(folder):
    call(folder, "prepare", "leads")
    call(folder, "build_learning_set")
    call(folder, "crc_sovereignty_gate")
    call(folder, "score_variance_proxy")
    call(folder, "prepare", "colon")
    call(folder, "crc_eqtl_annotate")
    call(folder, "prepare", "pan")
    call(folder, "csa_gate")
    call(folder, "afr_gate")
    for n in ("3", "4"):
        call(folder, "audit_agent", "run", "--cohorts", n, "--out",
             f"paper_assets_v3/audit_flags_{n}cohort.json")
    call(folder, "learned_gate_experiment_v3")
    for name in ("make_manuscript_assets_v3", "receiver_sensitivity", "export"):
        call(folder, name)
    call(folder, "verify_data", "derived", str(DATA))
    figures(folder, folder / "derived")
    for name in ("sovereignty_figure", "draw_two_level_figures", "plot_supplementary_feature_check"):
        call(folder, name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["check", "figures", "full"])
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--chain", type=Path)
    args = parser.parse_args()
    if sys.flags.optimize:
        parser.error("Run without -O; checks require assertions.")
    os.environ.update(MPLBACKEND="Agg", PYTHONUTF8="1")
    if args.action == "check":
        call(ROOT / "src", "verify_data", str(DATA))
        for script in ("verify_two_level_gate", "mutation_test_gate"):
            call(ROOT / "src", script)
        return
    if args.action == "figures":
        figures(make_work(), DATA)
        return
    if args.inputs is None:
        parser.error("full requires --inputs pointing to the external inputs listed in DATA.md")
    raw = args.inputs.resolve()
    chain = (args.chain or raw / "hg38ToHg19.over.chain.gz").resolve()
    if raw.is_relative_to(ROOT) or chain.is_relative_to(ROOT):
        parser.error("Keep input files outside this repository.")
    required = [raw / f for f in ("finngen_R12_C3_COLORECTAL_EXALLC.gz", "hum0197.v3.BBJ.CC.v1.zip",
                "tpmi_153_colorectal.saige.txt.gz", "phecode-153-both_sexes.tsv.bgz")] + [chain]
    if not (raw / "GTEx_Analysis_v8_eQTL.tar").is_file():
        required.extend(raw / f"Colon_{t}.v8.signif_variant_gene_pairs.txt.gz"
                        for t in ("Sigmoid", "Transverse"))
    missing = [str(f) for f in required if not f.is_file()]
    if missing:
        parser.error("Missing local inputs:\n" + "\n".join(missing))
    os.environ.update(FED_INPUTS=str(raw), FED_CHAIN=str(chain))
    full(make_work())


if __name__ == "__main__":
    main()
