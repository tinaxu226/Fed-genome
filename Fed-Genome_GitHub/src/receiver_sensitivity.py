"""Reproduce the Section 4.3 local admission counts and sensitivity figure."""
from make_manuscript_assets_v3 import (
    HERE, OUT, NOM_SIG, common_receiver_panel, learned_p_cut,
)
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


THRESHOLDS = (0.05, 0.04, 0.03, 0.02, 0.01, 0.0089, 0.005, 0.001)


def sweep():
    panel = common_receiver_panel().set_index("rsid")
    ids = pd.read_csv(OUT / "receiver_common_17_loci.csv").rsid
    if not panel.index.is_unique or len(ids) != 17 or set(ids) != set(panel.index):
        raise ValueError("Common panel differs from the original receiver analysis")
    evidence = {"BBJ": (panel.beta_recv, panel.p_recv),
                "TPMI": (panel.beta_out, panel.p_out)}
    for name in ("CSA", "AFR"):
        evidence[name] = (panel[f"beta_{name}"], 10.0 ** -panel[f"neglog10_pval_{name}"])
    counts = pd.DataFrame(index=pd.Index(THRESHOLDS, name="threshold"))
    details = []
    for name, (beta, p) in evidence.items():
        if beta.isna().any() or not p.between(0, 1).all():
            raise ValueError(f"Incomplete {name} evidence")
        same = np.sign(panel.beta_src) == np.sign(beta)
        rejected = ~same & (p < NOM_SIG)
        if not (same & (p <= 0.0089)).equals(same & (p <= learned_p_cut())):
            raise ValueError("Rounding the calibrated threshold changes admissions")
        counts[name] = 0
        for t in THRESHOLDS:
            admitted = same & ((p < t) if t == NOM_SIG else (p <= t))
            counts.loc[t, name] = admitted.sum()
            details.append(pd.DataFrame({
                "threshold": t, "cohort": name, "rsid": panel.index,
                "p": p, "concordant": same,
                "local_verdict": np.select([admitted, rejected],
                                           ["TRANSFER", "REJECT"], "CANNOT_ASSESS"),
            }))
    original = pd.read_csv(OUT / "receiver_verdict_table.csv")
    for t, column in [(NOM_SIG, "admit_specified"), (0.0089, "admit_candidate")]:
        np.testing.assert_array_equal(counts.loc[t], original[column])
    if (counts.diff() > 0).any().any():
        raise ValueError("Admissions increased under a stricter threshold")
    return counts, pd.concat(details, ignore_index=True)


def plot(counts):
    fig, ax = plt.subplots(figsize=(8.4, 4.95), layout="constrained")
    x = np.arange(len(counts))
    ax.set_xlim(-0.36, 7.36)
    ax.set_ylim(-0.62, 12.55)
    ax.set_axisbelow(True)
    ax.set_yticks(range(12))
    ax.set_xticks(x, [f"{v:g}" for v in counts.index])
    ax.grid(axis="y", color="#E0E6EB", linewidth=0.72)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=6, labelsize=10.5, colors="#24394A")
    for t, label in [(0.05, "Specified"), (0.0089, "BBJ calibrated")]:
        i = counts.index.get_loc(t)
        ax.axvline(i, color="#8394A2", linewidth=1.1, linestyle=":", zorder=1)
        ax.text(i, 12.06, label, color="#334D61", ha="center", va="center", fontsize=10)
        ax.get_xticklabels()[i].set_fontweight("bold")
    ax.plot(x, counts.BBJ, "o-", color="#155E9D", lw=2.3, ms=6.5, label="BBJ")
    ax.plot(x, counts.TPMI, "D-", color="#00816A", lw=2.1, ms=5.7, label="TPMI")
    # Nested symbols keep both series visible when the counts coincide.
    ax.plot(x, counts.CSA, "s-", color="#794693", lw=2.4, ms=9, mfc="white",
            mew=1.65, label="CSA")
    ax.plot(x, counts.AFR, "o--", color="#C74A0C", lw=1.9, ms=5, label="AFR",
            gapcolor="white")
    ax.set_ylabel("Loci admitted (out of 17)", fontsize=12, labelpad=10)
    ax.set_xlabel("Tested admission thresholds (less to more stringent)", fontsize=12, labelpad=10)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.015), frameon=False,
              ncol=4, fontsize=11, handlelength=2.6)
    fig.savefig(HERE / "fig_receiver_sensitivity.png", dpi=300, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    results, decisions = sweep()
    results.to_csv(OUT / "receiver_sensitivity_counts.csv")
    decisions.to_csv(OUT / "receiver_sensitivity_loci.csv", index=False)
    plot(results)
    print(results.to_string())
