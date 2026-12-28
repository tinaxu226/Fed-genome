"""Audit agent: checks what the admission gate cannot see while it judges one locus at a time.

Adapted from mimic_audit/audit_agent.py (FallsAgent). The gate asks whether one receiver's
own evidence supports one source locus. The audit agent runs afterwards over every cohort and
flags, without changing any verdict:

  absent_vs_other_cohort     the gate node holds no estimate, yet another cohort of the same
                             ancestry group does, so the locus is unmeasured at the gate node
                             rather than absent from the population
  unconfirmed_vs_other_cohort the gate node's estimate is not significant, yet another cohort
                             of the same ancestry group is significant and concordant
  effect_magnitude_mismatch  an admitted locus whose receiver effect is materially smaller than
                             the source's, so inverse-variance weighting carries a source weight
                             that overshoots in the receiver
  receiver_null_admitted     an admitted locus whose receiver estimate straddles zero once its
                             own interval is read, so admission rests on the source
  cohort_conflicting_directions two cohorts of the same ancestry group disagree in sign for one
                             locus, so neither can stand alone as that group's evidence
  single_rejection           one receiver rejects the effect; flag it for human review
                             without stopping sharing for receivers that admitted it
  corroboration_not_independent a shared withholding whose rejection certificates come from
                             strata that share recruitment, phenotyping or analysis pipelines

It is deterministic (no model and no learned threshold) so it can run unattended after any gate
run. Flags keep rsIDs and cohort labels only, never individual-level data.

    python audit_agent.py run --cohorts 3 --out paper_assets_v3/audit_flags_3cohort.json
    python audit_agent.py run --cohorts 4 --out paper_assets_v3/audit_flags_4cohort.json
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
AUDIT_ID = "audit-v2"

GATE = HERE / "crc_sovereignty_gate_loci.csv"
LEARN = HERE / "learning_set.csv"
CSA_GATE = HERE / "crc_three_node_gate.csv"
AFR_GATE = HERE / "crc_four_node_gate.csv"

NOM_SIG = 0.05
# A receiver effect below this fraction of the source effect means the source weight, which
# inverse-variance fusion applies unchanged when the receiver is absent, overshoots this much.
OVERSTATED = 0.75
# Strata that share recruitment, phenotyping, reference panels or analysis pipelines. Rejection
# certificates drawn from one group are corroboration across strata, not independent witnesses.
SHARED_INFRASTRUCTURE = {"CSA": "pan-ukb", "AFR": "pan-ukb", "EUR": "pan-ukb"}
# Cohorts grouped by the ancestry they are evidence for.
ANCESTRY_GROUP = {"BBJ": "EAS", "TPMI": "EAS"}


def num(s):
    try:
        v = float(s)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(v) else v


def truthy(s):
    return str(s).strip().lower() in ("true", "1", "yes")


def rows(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def shared_finding(verdicts):
    """Inspect the current receivers' decisions, never infer a prior vote from their order."""
    rejecting = [name for name, value in verdicts.items() if value == "REJECT"]
    if len(rejecting) == 1:
        return ("single_rejection", rejecting,
                {"shared_status": "FLAG", "local_verdicts": verdicts})
    if len(rejecting) >= 2:
        shared = {SHARED_INFRASTRUCTURE.get(name) for name in rejecting}
        if len(shared) == 1 and None not in shared:
            return ("corroboration_not_independent", rejecting,
                    {"shared_resource": shared.pop(), "certificates": len(rejecting)})
    return None


def audit(gate: dict[str, dict], learn: dict[str, dict], receivers: dict[str, dict]) -> list[dict]:
    """Flags for one gate run. Keyed by locus, as the gate's own verdicts are."""
    flags = []

    def flag(rsid, code, cohorts, detail):
        flags.append({"rsid": rsid, "code": code, "cohorts": cohorts, "detail": detail})

    for rsid, g in sorted(gate.items()):
        verdict, reason = g.get("verdict", ""), g.get("reason", "")
        l = learn.get(rsid, {})
        b_src = num(l.get("beta_src"))
        b_recv, p_recv, se_recv = num(l.get("beta_recv")), num(l.get("p_recv")), num(l.get("se_recv"))
        b_out, p_out, maf_out = num(l.get("beta_out")), num(l.get("p_out")), num(l.get("maf_out"))
        out_here = truthy(l.get("out_found")) and truthy(l.get("out_aligned"))

        # ---- rules over what the gate withheld -------------------------------
        if verdict == "CANNOT_ASSESS":
            same_group = out_here and ANCESTRY_GROUP.get("TPMI") == ANCESTRY_GROUP.get("BBJ")
            if reason == "absent_in_EAS" and same_group and b_out is not None:
                flag(rsid, "absent_vs_other_cohort", ["BBJ", "TPMI"],
                     {"maf_other": maf_out, "p_other": p_out,
                      "concordant": None if b_src is None else (b_src * b_out > 0)})
            elif (reason == "present_but_unconfirmed" and same_group
                  and p_out is not None and p_out < NOM_SIG
                  and b_src is not None and b_out is not None and b_src * b_out > 0):
                flag(rsid, "unconfirmed_vs_other_cohort", ["BBJ", "TPMI"],
                     {"p_gate_node": p_recv, "p_other": p_out})

        # ---- rules over what the gate admitted -------------------------------
        if verdict == "TRANSFER" and b_src and b_recv is not None:
            ratio = abs(b_recv) / abs(b_src)
            se_src = num(l.get("se_src"))
            # A small ratio alone can be sampling error, so the rule fires only when the two
            # effects are themselves distinguishable.
            z = ((abs(b_src) - abs(b_recv)) / math.sqrt(se_src ** 2 + se_recv ** 2)
                 if se_src and se_recv else None)
            if ratio < OVERSTATED and z is not None and z >= 1.96:
                flag(rsid, "effect_magnitude_mismatch", ["source", "BBJ"],
                     {"receiver_over_source": round(ratio, 3),
                      "source_weight_overshoot": round(1 / ratio, 2) if ratio else None,
                      "z_difference": round(z, 2)})
            if se_recv is not None and abs(b_recv) < 1.96 * se_recv:
                flag(rsid, "receiver_null_admitted", ["BBJ"],
                     {"beta_recv": b_recv, "se_recv": se_recv})

        # ---- rules over cohorts the gate reads one at a time -----------------
        # Opposite signs alone are what sampling noise produces around a null, so the rule
        # fires only when the two estimates are themselves distinguishable.
        se_out = num(l.get("se_out"))
        if (b_recv is not None and b_out is not None and b_recv * b_out < 0
                and se_recv and se_out):
            z = (b_recv - b_out) / math.sqrt(se_recv ** 2 + se_out ** 2)
            if abs(z) >= 1.96:
                flag(rsid, "cohort_conflicting_directions", ["BBJ", "TPMI"],
                     {"beta_gate_node": b_recv, "beta_other": b_out, "z_difference": round(z, 2)})

        finding = shared_finding({"BBJ": verdict, **receivers[rsid]})
        if finding:
            flag(rsid, *finding)
    return flags


def run_audit(cohorts: int = 4) -> dict:
    if cohorts not in (3, 4):
        raise ValueError("Expected FinnGen, BBJ, CSA and optionally AFR")
    gate = {r["rsid"]: r for r in rows(GATE)}
    learn = {r["rsid"]: r for r in rows(LEARN)}
    # Use each receiver's own gate output. The BBJ copies in the extension
    # tables predate the updated matching of the 26 lead loci.
    receivers = {r["rsid"]: {"CSA": r["csa_verdict"]} for r in rows(CSA_GATE)}
    if cohorts == 4:
        afr = {r["rsid"]: r["afr_verdict"] for r in rows(AFR_GATE)}
        for rsid in gate:
            receivers[rsid]["AFR"] = afr.get(rsid, "CANNOT_ASSESS")

    missing = sorted(rsid for rsid in gate if rsid not in learn)
    if missing:
        raise SystemExit(f"{len(missing)} gate loci are absent from learning_set.csv; "
                         "rebuild the learning set from the same harmonized inputs")

    flags = audit(gate, learn, receivers)
    return {"audit_id": AUDIT_ID,
            "cohorts": cohorts,
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "loci": len(gate), "flags": flags}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("run")
    p.add_argument("--cohorts", choices=(3, 4), type=int, default=4)
    p.add_argument("--out", type=Path, default=None)
    a = ap.parse_args()
    if a.cmd != "run":
        ap.error("unknown command")

    report = run_audit(a.cohorts)
    by_code = {}
    for f in report["flags"]:
        by_code.setdefault(f["code"], []).append(f)
    print("audited %d loci, %d flags\n" % (report["loci"], len(report["flags"])))
    for code in sorted(by_code):
        print("%-30s %d" % (code, len(by_code[code])))
        for f in by_code[code]:
            print("    %-13s %-14s %s" % (f["rsid"], "/".join(f["cohorts"]), f["detail"]))
        print()
    if a.out:
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(report, indent=2), encoding="utf-8")
        print("wrote %s" % a.out)


if __name__ == "__main__":
    main()
