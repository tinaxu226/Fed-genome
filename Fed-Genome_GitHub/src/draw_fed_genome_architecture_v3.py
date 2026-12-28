"""Full Fed-Genome architecture, with human follow-up inside post-gate audit."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch

ROOT = Path(__file__).resolve().parent
FIGURES = ROOT / "figures"
PDFS = ROOT / "output" / "pdf"
FIGURES.mkdir(exist_ok=True)
PDFS.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none",
                     "pdf.fonttype": 42})
fig = plt.figure(figsize=(14.6, 8.5), facecolor="white")
ax = fig.add_axes([0, 0, 1, 1])
ax.set(xlim=(0, 15.2), ylim=(0, 8.8))
ax.axis("off")
INK, MUTED = "#243746", "#61717D"
BLUE, TEAL, AMBER = "#315F87", "#207469", "#9D641F"
LINE = "#C9D5DE"


def label(x, y, s, size=12, bold=False, color=INK, ha="center"):
    return ax.text(x, y, s, fontsize=size, fontweight="bold" if bold else "normal",
                   color=color, ha=ha, va="center", linespacing=1.5, zorder=4)


def panel(x, y, w, h, fill="#F0F5F9", edge=LINE, rounding=0.12):
    ax.add_patch(FancyBboxPatch((x, y), w, h,
                                boxstyle=f"round,pad=0.02,rounding_size={rounding}",
                                facecolor=fill, edgecolor=edge, lw=1.15, zorder=2))


def arrow(points, color=MUTED, dashed=False):
    style = (0, (4, 3)) if dashed else "solid"
    for a, b in zip(points[:-2], points[1:-1]):
        ax.plot([a[0], b[0]], [a[1], b[1]], lw=1.35, color=color,
                linestyle=style, zorder=3)
    ax.add_patch(FancyArrowPatch(points[-2], points[-1], arrowstyle="-|>",
                                mutation_scale=13, lw=1.35, color=color,
                                linestyle=style, zorder=3))


label(0.45, 8.35, "Fed-Genome architecture", 21, True, ha="left")

# Alternatives select a rule for the same executable gate; they are not serial gates.
label(7.85, 7.88, "Choose one admission threshold", 11.5, color=MUTED)
panel(4.80, 6.70, 2.80, 0.92, edge=BLUE)
label(6.20, 7.34, "Specified gate", 13, True, BLUE)
label(6.20, 6.98, r"Prespecified $\tau_{\mathrm{spec}}=0.05$", 11.5)
label(8.15, 7.15, "OR", 11, True, MUTED)
panel(8.70, 6.70, 5.65, 0.92, fill="#EFF7F3", edge=TEAL)
label(11.525, 7.34, "Calibrated gate", 13, True, TEAL)
label(11.525, 6.98, r"Existing BBJ + TPMI results  $\rightarrow$  select $\tau_{\mathrm{cal}}$", 11.5)
arrow([(6.20, 6.70), (6.20, 6.30), (7.85, 6.30), (7.85, 5.48)], BLUE, True)
arrow([(11.525, 6.70), (11.525, 6.30), (7.85, 6.30), (7.85, 5.48)], TEAL, True)
label(11.45, 6.48, "Fix the selected rule before held-out evaluation", 10.2,
      color=TEAL)

# Independent source and receiver evidence enters before any effect combination.
panel(0.45, 5.05, 2.40, 0.90)
label(1.65, 5.66, "EUR source", 12.5, True, BLUE)
label(1.65, 5.31, "FinnGen effects", 11.5)
panel(0.45, 3.55, 2.40, 1.05)
label(1.65, 4.27, "Receiver evidence", 12.5, True, BLUE)
label(1.65, 3.90, "BBJ / CSA / AFR", 11.5)
arrow([(2.85, 5.50), (3.25, 5.50), (3.25, 4.83), (3.65, 4.83)])
arrow([(2.85, 4.075), (3.25, 4.075), (3.25, 4.83), (3.65, 4.83)])

label(4.83, 5.83, "Align variant, build and alleles", 11, color=MUTED)
panel(3.65, 4.02, 2.36, 1.62, fill="white", edge=BLUE)
label(4.83, 5.33, "Receiver checks", 12.5, True, BLUE)
label(4.22, 4.81, "Presence", 11.2)
label(5.44, 4.81, "MAF", 11.2)
label(4.22, 4.34, "Direction", 11.2)
label(5.44, 4.34, r"$p$-value", 11.2)
arrow([(6.01, 4.83), (7.22, 4.83)])

ax.add_patch(Circle((7.85, 4.83), 0.62, facecolor="#E9F1F7", edgecolor=BLUE,
                    lw=2.0, zorder=3))
label(7.85, 4.83, "G", 25, True, BLUE)
label(7.85, 3.91, "Local gate", 13, True, BLUE)
label(7.85, 3.54, "For each receiver and locus", 10.8, color=MUTED)

# Local execution and shared decisions are separate outputs of receiver verdicts.
arrow([(8.47, 4.83), (9.12, 4.83), (9.12, 5.36), (9.70, 5.36)])
arrow([(8.47, 4.83), (9.12, 4.83), (9.12, 3.71), (9.70, 3.71)])
panel(9.70, 4.72, 4.65, 1.28, edge=BLUE)
label(12.025, 5.69, "Local use", 13, True, BLUE)
label(12.025, 5.30, "TRANSFER  →  include", 11.3)
label(12.025, 4.94, "CANNOT_ASSESS or REJECT  →  exclude", 10.6)
panel(9.70, 3.04, 4.65, 1.28, fill="#FBF5EA", edge=AMBER)
label(12.025, 4.01, "Shared use", 13, True, AMBER)
label(12.025, 3.62, "Count matching REJECT verdicts", 11.3)
label(12.025, 3.26, "At least two  →  withhold for all receivers", 10.6)
label(0.45, 3.07, "BBJ is the primary receiver; CSA and AFR extend the experiment.",
      10.2, color=MUTED, ha="left")

# Both output routes supply records to post-gate audit, not only rejected loci.
arrow([(14.35, 5.36), (14.75, 5.36), (14.75, 2.67), (5.15, 2.67), (5.15, 2.39)])
arrow([(14.35, 3.68), (14.75, 3.68), (14.75, 2.67), (5.15, 2.67), (5.15, 2.39)])

# Human follow-up is part of post-gate audit, not another admission gate.
panel(0.45, 0.35, 13.90, 2.02, fill="#F3F8F6", edge=TEAL)
label(0.75, 2.04, "Post-gate audit", 14, True, TEAL, ha="left")
label(7.50, 2.04, "Keep source, receiver, locus and evidence with each decision", 10.3,
      color=MUTED)
label(4.00, 1.41, "Audit admitted and excluded loci", 12.5, True, TEAL)
label(4.00, 1.03, "Check unassessed loci and BBJ-TPMI directions", 11.2)
label(4.00, 0.71, "Compare effect sizes and trace rejection evidence", 11.2)
arrow([(7.50, 1.20), (8.46, 1.20)], TEAL)
label(11.20, 1.41, "Human follow-up", 12.5, True, TEAL)
label(11.20, 1.03, "Interpret findings and check for evidence reuse", 11.2)
label(11.20, 0.71, "Plan further evidence or replication", 11.2)
label(7.40, 0.16, "Audit findings do not change gate verdicts.", 10.2, color=MUTED)

fig.canvas.draw()
renderer = fig.canvas.get_renderer()
for item in ax.texts:
    bounds = item.get_window_extent(renderer)
    if not (fig.bbox.x0 <= bounds.x0 <= bounds.x1 <= fig.bbox.x1
            and fig.bbox.y0 <= bounds.y0 <= bounds.y1 <= fig.bbox.y1):
        raise RuntimeError(f"Text outside canvas: {item.get_text()}")

for extension in ("svg", "png"):
    destination = FIGURES / f"fed_genome_architecture_v3.{extension}"
    fig.savefig(destination, dpi=230, facecolor="white")
    print(destination)
destination = PDFS / "fed_genome_architecture_v3.pdf"
fig.savefig(destination, facecolor="white")
print(destination)
plt.close(fig)
