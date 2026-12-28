"""Reproduce the source-frequency additive-variance proxy reported in the paper.

This is not target-population PRS performance.  It quantifies how much of the
23-locus source-model variance proxy, 2 p (1-p) beta^2, is carried by loci that
the EAS receiver gate does not admit.
"""

from __future__ import annotations

import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parent
INPUT = ROOT / "crc_sovereignty_gate_loci.csv"
OUTPUT = ROOT / "score_variance_proxy_results.csv"


def as_bool(value: str) -> bool:
    return value.strip().lower() == "true"


rows: list[dict[str, str | float | bool]] = []
with INPUT.open(newline="", encoding="utf-8") as handle:
    for row in csv.DictReader(handle):
        if not as_bool(row["naive_carries"]):
            continue
        p = float(row["af_alt"])
        beta = float(row["beta"])
        variance_proxy = 2.0 * p * (1.0 - p) * beta**2
        rows.append(
            {
                "rsid": row["rsid"],
                "verdict": row["verdict"],
                "reason": row["reason"],
                "source_af": p,
                "source_beta": beta,
                "source_variance_proxy": variance_proxy,
                "admitted": row["verdict"] == "TRANSFER",
            }
        )

total = sum(float(row["source_variance_proxy"]) for row in rows)
withheld = sum(
    float(row["source_variance_proxy"])
    for row in rows
    if not bool(row["admitted"])
)

with OUTPUT.open("w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)

print(f"naive_carries={len(rows)}")
print(f"withheld={sum(not bool(row['admitted']) for row in rows)}")
print(f"total_source_variance_proxy={total:.12g}")
print(f"withheld_source_variance_proxy={withheld:.12g}")
print(f"withheld_share={withheld / total:.6%}")
print(f"wrote={OUTPUT}")
