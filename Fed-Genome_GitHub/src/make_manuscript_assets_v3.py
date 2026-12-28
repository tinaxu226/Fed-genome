# -*- coding: utf-8 -*-
"""Create corrected manuscript assets for the constrained learned gate.

The trade-off panel uses OOF predictions on the current safe concordant
interior. The receiver panel uses the same 17 loci for all four receivers.
The full-data threshold is used only as a candidate stress-test boundary.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "paper_assets_v3"
OUT.mkdir(exist_ok=True)
NOM_SIG, MAF_MIN = 0.05, 0.01
C_FIX, C_LRN, C_FRONT = "#1565C0", "#C62828", "#607D8B"


def as_bool(series):
    if series.dtype == bool:
        return series
    return series.astype(str).str.lower().eq("true")


def learned_p_cut():
    rules = pd.read_csv(HERE / "learned_gate_results_v3" /
                        "full_data_candidate_rules_v3.csv")
    rule = rules.loc[rules.model.eq("p_only")].iloc[0]
    if rule.feature != "recv_logp" or rule.op != ">=":
        raise ValueError("Unexpected full-data candidate rule")
    return float(10 ** (-float(rule.threshold)))


def tradeoff_figure():
    pred = pd.read_csv(HERE / "learned_gate_results_v3" /
                       "oof_predictions_v3.csv")
    frontier = pd.read_csv(HERE / "learned_gate_results_v3" /
                           "matched_coverage_frontier_v3.csv")
    frontier = frontier.loc[frontier.model.eq("p_only")].sort_values(
        "training_coverage_budget")
    pred = pred.loc[as_bool(pred.recv_concordant)].copy()
    if len(pred) != 109:
        raise ValueError(f"Expected 109 concordant OOF decisions, found {len(pred)}")
    confirmed = pred.outcome3.eq("confirmed")

    def point(column):
        admitted = pred[column].eq("TRANSFER")
        n_adm = int(admitted.sum())
        n_conf = int((admitted & confirmed).sum())
        return 100*n_adm/len(pred), 100*n_conf/max(n_adm, 1), n_adm, n_conf

    fixed = point("fixed_verdict")
    selected = point("p_only_selected_verdict")
    fig, ax = plt.subplots(figsize=(7.4, 5.2))
    ax.plot(100*frontier.coverage, 100*frontier.confirmation_rate,
            color=C_FRONT, linewidth=2, marker="o", markersize=5,
            label="Training budgets (15--45%)")
    ax.scatter(fixed[0], fixed[1], s=180, color=C_FIX, edgecolor="white",
               linewidth=1.5, zorder=4, label="Specified gate ($p<0.05$)")
    ax.scatter(selected[0], selected[1], s=180, color=C_LRN,
               edgecolor="white", linewidth=1.5, zorder=4,
               label="Calibrated gate (selected within each fold)")
    ax.scatter(100, 100*confirmed.mean(), s=130, color="#B0BEC5",
               edgecolor="white", linewidth=1.2, zorder=3,
               label="Admit all 109 concordant loci")
    ax.annotate(f"{fixed[2]} admitted\n{fixed[3]} with TPMI support",
                (fixed[0], fixed[1]), xytext=(12, -60),
                textcoords="offset points", fontsize=8.7, color=C_FIX)
    ax.annotate(f"{selected[2]} admitted\n{selected[3]} with TPMI support",
                (selected[0], selected[1]), xytext=(8, 9),
                textcoords="offset points", fontsize=8.7, color=C_LRN)
    ax.set_xlabel("Loci admitted among the 109 eligible loci (%)")
    ax.set_ylabel("Admitted loci with TPMI support (%)")
    ax.set_title("Admission and TPMI support on held-out chromosomes")
    ax.set_xlim(0, 105)
    ax.set_ylim(0, 100)
    ax.grid(alpha=0.25, linestyle=":")
    ax.legend(loc="upper right", fontsize=8.4)
    avoided_unconfirmed = (fixed[2] - fixed[3]) - (selected[2] - selected[3])
    withheld_confirmed = fixed[3] - selected[3]
    ax.text(0.02, 0.03,
            f"{avoided_unconfirmed} fewer admissions without TPMI support\n"
            f"{withheld_confirmed} fewer admission with TPMI support",
            transform=ax.transAxes, fontsize=8.2, color="#455A64",
            bbox=dict(boxstyle="round,pad=0.4", fc="#ECEFF1", ec="#B0BEC5"))
    fig.tight_layout()
    fig.savefig(OUT / "fig_tradeoff.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def common_receiver_panel():
    base = pd.read_csv(HERE / "learning_set.csv")
    pan = pd.read_csv(HERE / "crc_pankb_csa.csv")
    cols = ["rsid", "ref", "alt", "beta_CSA", "se_CSA",
            "neglog10_pval_CSA", "af_controls_CSA", "low_confidence_CSA",
            "beta_AFR", "se_AFR", "neglog10_pval_AFR", "af_controls_AFR",
            "low_confidence_AFR"]
    merged = base.merge(pan[cols], on="rsid", how="inner",
                        suffixes=("_src", "_pan"))
    exact = merged.ref_src.eq(merged.ref_pan) & merged.alt_src.eq(merged.alt_pan)
    swap = merged.ref_src.eq(merged.alt_pan) & merged.alt_src.eq(merged.ref_pan)
    merged = merged.loc[exact | swap].copy()
    flip = swap.loc[merged.index]
    for anc in ("CSA", "AFR"):
        merged.loc[flip, f"beta_{anc}"] *= -1
        merged.loc[flip, f"af_controls_{anc}"] = \
            1 - merged.loc[flip, f"af_controls_{anc}"]

    common = as_bool(merged.recv_usable) & as_bool(merged.out_usable)
    for anc in ("CSA", "AFR"):
        af = merged[f"af_controls_{anc}"].astype(float)
        maf = np.minimum(af, 1-af)
        common &= (merged[f"beta_{anc}"].notna()
                   & merged[f"se_{anc}"].notna()
                   & merged[f"neglog10_pval_{anc}"].notna()
                   & maf.ge(MAF_MIN)
                   & ~as_bool(merged[f"low_confidence_{anc}"]))
    panel = merged.loc[common].copy()
    if len(panel) != 17:
        raise ValueError(f"Expected common panel of 17 loci, found {len(panel)}")
    return panel


def receiver_table():
    panel = common_receiver_panel()
    p_cut = learned_p_cut()

    records = []
    def add(receiver, cases, beta, pval):
        concordant = np.sign(panel.beta_src.astype(float)) == np.sign(beta.astype(float))
        reject = (~concordant) & pval.lt(NOM_SIG)
        fixed = concordant & pval.lt(NOM_SIG)
        candidate = concordant & pval.le(p_cut)
        records.append({
            "receiver": receiver, "cases": cases, "common_loci": len(panel),
            "concordant_interior": int(concordant.sum()),
            "local_REJECT": int(reject.sum()),
            "admit_specified": int(fixed.sum()),
            "admit_specified_pct": 100*fixed.sum()/max(concordant.sum(), 1),
            "admit_candidate": int(candidate.sum()),
            "admit_candidate_pct": 100*candidate.sum()/max(concordant.sum(), 1),
        })

    add("Biobank Japan (EAS)", "8,305", panel.beta_recv, panel.p_recv)
    add("TPMI (Taiwan Han)", "7,733", panel.beta_out, panel.p_out)
    for anc, receiver, cases in (("CSA", "Pan-UKB South Asian", "50"),
                                 ("AFR", "Pan-UKB African", "64")):
        pval = 10 ** (-panel[f"neglog10_pval_{anc}"].astype(float))
        add(receiver, cases, panel[f"beta_{anc}"], pval)

    table = pd.DataFrame(records)
    table.to_csv(OUT / "receiver_verdict_table.csv", index=False)
    panel[["rsid", "chr", "pos", "ref_src", "alt_src"]].to_csv(
        OUT / "receiver_common_17_loci.csv", index=False)
    return table, p_cut


if __name__ == "__main__":
    tradeoff_figure()
    receiver_table()
