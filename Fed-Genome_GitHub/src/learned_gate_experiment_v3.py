# -*- coding: utf-8 -*-
"""Fed-Genome constrained learned-boundary feasibility experiment (v3).

This revision answers one narrow question: can the tunable interior of the
receiver-directed gate be learned at all from the available evidence?

It preserves the v1/v2 outputs and writes only to learned_gate_results_v3/.
The manuscript is not modified by this script.

Key safeguards
--------------
* Hard deference/safety rules remain outside learning.
* TPMI is a proxy label used in learning; this is genomic-region, not
  cross-cohort, generalisation.
* All tuning occurs inside each leave-one-chromosome-out training fold.
* A p-only learner and a precision-calibrated shallow learner are compared at
  the same TRAINING-fold coverage budgets.
* The chromosome bootstrap keeps cluster multiplicities and refits the learner.
* Serialized rule artifacts are re-evaluated independently; hash, bypass, and
  partition negative controls must behave as expected.
* CSA/AFR are behaviour-only stress tests. They have no correctness labels.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
INPUT = HERE / "learning_set.csv"
OUT = HERE / "learned_gate_results_v3"
OUT.mkdir(exist_ok=True)

SEED = 20261023
N_BOOT = 500
N_PERM = 250
NOM_SIG = 0.05
MAF_MIN = 0.01
BUDGETS = (0.15, 0.25, 0.35, 0.45)
WRAPPER_VERSION = "fed-genome-hard-wrapper-v3"

TRANSFER = "TRANSFER"
CANNOT_ASSESS = "CANNOT_ASSESS"
REJECT = "REJECT"

# Raw, unnormalised receiver effect magnitude is deliberately excluded. Its
# apparent transfer failure under low receiver power was already demonstrated.
# Every allowed direction is fixed before outcome-label fitting.
FEATURE_SPECS = {
    "recv_logp": ">=",
    "recv_abs_z": ">=",
    "recv_maf": ">=",
    "recv_info": ">=",
    "src_logp": ">=",
    "src_abs_beta": ">=",
    "se_ratio_recv_src": "<=",
    "maf_divergence": "<=",
}
P_ONLY_SPECS = {"recv_logp": ">="}


def canonical_json(value: dict) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"),
                      ensure_ascii=True)


def artifact_hash(payload: dict) -> str:
    return hashlib.sha256(canonical_json(payload).encode("utf-8")).hexdigest()


def seal_rule(rule: dict, model: str, held_chr: str | None) -> dict:
    payload = {
        "model": model,
        "held_chr": held_chr,
        "feature": rule["feature"],
        "op": rule["op"],
        "threshold": float(rule["threshold"]),
        "coverage_budget": float(rule["coverage_budget"]),
        "wrapper_version": WRAPPER_VERSION,
        "feature_schema": "precision-calibrated-v3",
    }
    return {"payload": payload, "sha256": artifact_hash(payload)}


def verify_artifact(artifact: dict) -> bool:
    return artifact.get("sha256") == artifact_hash(artifact.get("payload", {}))


def add_features(frame: pd.DataFrame) -> pd.DataFrame:
    x = frame.copy()
    eps = 1e-12
    x["chr"] = x.chr.astype(str)
    x["recv_logp"] = -np.log10(np.clip(x.p_recv.astype(float), 1e-300, 1.0))
    x["recv_abs_z"] = x.beta_recv.abs() / np.maximum(x.se_recv, eps)
    x["recv_maf"] = x.maf_recv.astype(float)
    x["recv_info"] = x.info_recv.astype(float)
    x["src_logp"] = -np.log10(np.clip(x.p_src.astype(float), 1e-300, 1.0))
    x["src_abs_beta"] = x.beta_src.abs()
    x["se_ratio_recv_src"] = x.se_recv / np.maximum(x.se_src, eps)
    src_maf = np.minimum(x.af_src.astype(float), 1.0 - x.af_src.astype(float))
    x["maf_divergence"] = np.abs(
        np.log((src_maf + eps) / (x.maf_recv.astype(float) + eps)))
    x["recv_concordant"] = np.sign(x.beta_src) == np.sign(x.beta_recv)
    x["out_concordant"] = np.sign(x.beta_src) == np.sign(x.beta_out)
    sig = x.p_out.astype(float) < NOM_SIG
    x["outcome3"] = np.where(
        sig & x.out_concordant, "confirmed",
        np.where(sig & ~x.out_concordant, "opposed", "unconfirmed"))
    x["confirmed"] = x.outcome3.eq("confirmed")
    x["opposed"] = x.outcome3.eq("opposed")
    x["decision_id"] = x.rsid.astype(str) + "|" + x.chr + ":" + x.pos.astype(str)
    return x.reset_index(drop=True)


def feature_from_raw_row(row, feature: str) -> float:
    """Independent scalar implementation used only by execution checks."""
    eps = 1e-12
    if feature == "recv_logp":
        return -math.log10(min(max(float(row.p_recv), 1e-300), 1.0))
    if feature == "recv_abs_z":
        return abs(float(row.beta_recv)) / max(float(row.se_recv), eps)
    if feature == "recv_maf":
        return float(row.maf_recv)
    if feature == "recv_info":
        return float(row.info_recv)
    if feature == "src_logp":
        return -math.log10(min(max(float(row.p_src), 1e-300), 1.0))
    if feature == "src_abs_beta":
        return abs(float(row.beta_src))
    if feature == "se_ratio_recv_src":
        return float(row.se_recv) / max(float(row.se_src), eps)
    if feature == "maf_divergence":
        src_maf = min(float(row.af_src), 1.0 - float(row.af_src))
        return abs(math.log((src_maf + eps) / (float(row.maf_recv) + eps)))
    raise KeyError(feature)


def apply_predicate(values: np.ndarray, op: str, threshold: float) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    return values >= threshold if op == ">=" else values <= threshold


def wrapper(present: bool, estimable: bool, concordant: bool,
            significant_opposite: bool, learned_accept: bool) -> str:
    if not present or not estimable:
        return CANNOT_ASSESS
    if not concordant:
        return REJECT if significant_opposite else CANNOT_ASSESS
    return TRANSFER if learned_accept else CANNOT_ASSESS


def candidate_thresholds(values: np.ndarray) -> list[float]:
    u = np.unique(values[np.isfinite(values)])
    if len(u) == 0:
        return [0.0]
    if len(u) == 1:
        scale = max(abs(float(u[0])), 1.0) * 1e-10
        return [float(u[0] - scale), float(u[0] + scale)]
    mids = (u[:-1] + u[1:]) / 2.0
    span = max(float(u[-1] - u[0]), 1.0) * 1e-10
    return [float(u[0] - span), *map(float, mids), float(u[-1] + span)]


def weighted_confusion(y: np.ndarray, pred: np.ndarray,
                       weights: np.ndarray) -> tuple[float, float, float, float]:
    y = np.asarray(y, dtype=bool)
    pred = np.asarray(pred, dtype=bool)
    w = np.asarray(weights, dtype=float)
    tp = float(w[y & pred].sum())
    fp = float(w[~y & pred].sum())
    fn = float(w[y & ~pred].sum())
    tn = float(w[~y & ~pred].sum())
    return tp, fp, fn, tn


def balanced_accuracy(y: np.ndarray, pred: np.ndarray,
                      weights: np.ndarray) -> float:
    tp, fp, fn, tn = weighted_confusion(y, pred, weights)
    sens = tp / (tp + fn) if tp + fn else float("nan")
    spec = tn / (tn + fp) if tn + fp else float("nan")
    vals = [z for z in (sens, spec) if np.isfinite(z)]
    return float(np.mean(vals)) if vals else float("nan")


def fit_budget_rule(train: pd.DataFrame, weights: np.ndarray,
                    specs: dict[str, str], budget: float) -> dict:
    """Select a one-predicate rule at a pre-specified training coverage.

    Coverage matching is ranked before label fit. Among equally close rules,
    the TPMI proxy label chooses the rule with more confirmed admissions.
    """
    y = train.confirmed.to_numpy(dtype=bool)
    w = np.asarray(weights, dtype=float)
    total_w = float(w.sum())
    target = budget * total_w
    best = None
    for fi, (feature, op) in enumerate(specs.items()):
        vals = train[feature].to_numpy(dtype=float)
        for ti, threshold in enumerate(candidate_thresholds(vals)):
            pred = apply_predicate(vals, op, threshold)
            admitted_w = float(w[pred].sum())
            confirmed_w = float(w[pred & y].sum())
            unconfirmed_w = admitted_w - confirmed_w
            rank = (abs(admitted_w - target), -confirmed_w,
                    unconfirmed_w, fi, ti)
            if best is None or rank < best[0]:
                best = (rank, {
                    "feature": feature,
                    "op": op,
                    "threshold": float(threshold),
                    "coverage_budget": float(budget),
                    "train_weight": total_w,
                    "train_admitted_weight": admitted_w,
                    "train_coverage": admitted_w / total_w if total_w else np.nan,
                    "train_confirmed_weight": confirmed_w,
                    "train_confirmation_rate": (
                        confirmed_w / admitted_w if admitted_w else np.nan),
                    "train_balanced_accuracy": balanced_accuracy(y, pred, w),
                })
    return best[1]


def fit_frontier(train: pd.DataFrame, weights: np.ndarray,
                 specs: dict[str, str]) -> tuple[dict[float, dict], dict]:
    rules = {b: fit_budget_rule(train, weights, specs, b) for b in BUDGETS}
    # The operating point is selected with training labels only. The complete
    # budget frontier is still reported, so this selection is not hidden.
    selected = min(
        rules.values(),
        key=lambda r: (-r["train_balanced_accuracy"],
                       -r["train_confirmation_rate"]
                       if np.isfinite(r["train_confirmation_rate"]) else np.inf,
                       r["coverage_budget"],
                       list(specs).index(r["feature"])))
    return rules, dict(selected)


def rule_hit(frame: pd.DataFrame, rule: dict) -> np.ndarray:
    return apply_predicate(frame[rule["feature"]].to_numpy(float),
                           rule["op"], float(rule["threshold"]))


def verdicts_from_rule(frame: pd.DataFrame, rule: dict) -> np.ndarray:
    hit = rule_hit(frame, rule)
    concordant = frame.recv_concordant.to_numpy(bool)
    sig_opposite = (~concordant) & (frame.p_recv.to_numpy(float) < NOM_SIG)
    return np.asarray([
        wrapper(True, True, bool(c), bool(s), bool(h))
        for c, s, h in zip(concordant, sig_opposite, hit)
    ], dtype=object)


def fixed_verdicts(frame: pd.DataFrame) -> np.ndarray:
    concordant = frame.recv_concordant.to_numpy(bool)
    learned = frame.p_recv.to_numpy(float) < NOM_SIG
    sig_opposite = (~concordant) & learned
    return np.asarray([
        wrapper(True, True, bool(c), bool(s), bool(a))
        for c, s, a in zip(concordant, sig_opposite, learned)
    ], dtype=object)


def weighted_metrics(frame: pd.DataFrame, verdicts: np.ndarray,
                     weights: np.ndarray | None = None,
                     interior_only: bool = False) -> dict:
    w = np.ones(len(frame), dtype=float) if weights is None else np.asarray(weights, float)
    mask = frame.recv_concordant.to_numpy(bool) if interior_only else np.ones(len(frame), bool)
    admit = np.asarray(verdicts) == TRANSFER
    confirmed = frame.confirmed.to_numpy(bool)
    opposed = frame.opposed.to_numpy(bool)
    denom = float(w[mask].sum())
    admitted = float(w[mask & admit].sum())
    conf = float(w[mask & admit & confirmed].sum())
    opp = float(w[mask & admit & opposed].sum())
    unc = admitted - conf - opp
    total_conf = float(w[mask & confirmed].sum())
    y = confirmed[mask]
    pred = admit[mask]
    bal = balanced_accuracy(y, pred, w[mask])
    return {
        "denominator": denom,
        "admitted": admitted,
        "coverage": admitted / denom if denom else np.nan,
        "confirmed": conf,
        "unconfirmed": unc,
        "opposed": opp,
        "confirmation_rate": conf / admitted if admitted else np.nan,
        "confirmed_recall": conf / total_conf if total_conf else np.nan,
        "balanced_accuracy": bal,
    }


def loco_run(frame: pd.DataFrame, confirmed_override: np.ndarray | None = None,
             save_artifacts: bool = True) -> dict:
    work = frame.copy()
    if confirmed_override is not None:
        work["confirmed"] = np.asarray(confirmed_override, dtype=bool)
    chroms = sorted(work.chr.unique(), key=int)
    models = {"p_only": P_ONLY_SPECS, "shallow": FEATURE_SPECS}
    selected_verdicts = {m: np.full(len(work), "", dtype=object) for m in models}
    frontier_verdicts = {
        m: {b: np.full(len(work), "", dtype=object) for b in BUDGETS}
        for m in models
    }
    rows = []
    artifacts = {m: {} for m in models}
    for held in chroms:
        tr = work[(work.chr != held) & work.recv_concordant].copy()
        te_mask = work.chr.eq(held).to_numpy()
        te = work.loc[te_mask]
        weights = np.ones(len(tr), dtype=float)
        for model, specs in models.items():
            rules, selected = fit_frontier(tr, weights, specs)
            for b, rule in rules.items():
                frontier_verdicts[model][b][te_mask] = verdicts_from_rule(te, rule)
                rows.append({"held_chr": held, "model": model,
                             "selected_operating_point": rule == selected, **rule})
            selected_verdicts[model][te_mask] = verdicts_from_rule(te, selected)
            if save_artifacts:
                artifacts[model][held] = seal_rule(selected, model, held)
    return {"selected": selected_verdicts, "frontier": frontier_verdicts,
            "rules": pd.DataFrame(rows), "artifacts": artifacts}


def finite_architecture_checks() -> dict:
    states = list(itertools.product([False, True], repeat=5))
    outputs = [(s, wrapper(*s)) for s in states]
    deference = all(v != TRANSFER for (p, e, _, _, _), v in outputs
                    if not p or not e)
    safety = all(v != TRANSFER for (_, _, c, _, _), v in outputs if not c)
    learner_reachable = any(v == TRANSFER for _, v in outputs)
    return {
        "states_enumerated": len(states),
        "deference": deference,
        "safety": safety,
        "learner_can_transfer_in_interior": learner_reachable,
        "all_pass": deference and safety and learner_reachable,
        "scope": "finite boolean wrapper; not an SMT proof",
    }


def independent_reference_verdict(row, artifact: dict) -> str:
    if not verify_artifact(artifact):
        raise ValueError("rule artifact hash mismatch")
    rule = artifact["payload"]
    value = feature_from_raw_row(row, rule["feature"])
    learned = value >= rule["threshold"] if rule["op"] == ">=" else value <= rule["threshold"]
    concordant = np.sign(float(row.beta_src)) == np.sign(float(row.beta_recv))
    sig_opposite = (not concordant) and float(row.p_recv) < NOM_SIG
    return wrapper(True, True, bool(concordant), bool(sig_opposite), bool(learned))


def execution_checks(frame: pd.DataFrame, run: dict) -> dict:
    checks = {}
    for model in ("p_only", "shallow"):
        expected = run["selected"][model]
        observed = []
        for row in frame.itertuples(index=False):
            artifact = run["artifacts"][model][str(row.chr)]
            observed.append(independent_reference_verdict(row, artifact))
        observed = np.asarray(observed, dtype=object)
        checks[f"{model}_independent_reexecution_mismatches"] = int(np.sum(expected != observed))
        checks[f"{model}_all_artifact_hashes_valid"] = all(
            verify_artifact(a) for a in run["artifacts"][model].values())

    sample = json.loads(json.dumps(next(iter(run["artifacts"]["shallow"].values()))))
    sample["payload"]["threshold"] += 1e-6
    checks["tampered_threshold_rejected"] = not verify_artifact(sample)

    # Deliberate wrapper bypass: accepting every concordant row must disagree
    # with the executed learned rule on at least one row.
    bypass = np.where(frame.recv_concordant, TRANSFER,
                      np.where(frame.p_recv < NOM_SIG, REJECT, CANNOT_ASSESS))
    checks["wrapper_bypass_detected_rows"] = int(np.sum(
        bypass != run["selected"]["shallow"]))

    # Re-evaluate shuffled partitions from raw rows, merge by stable ID, and
    # compare both verdicts and accepted IVW sufficient statistics.
    rng = np.random.default_rng(SEED + 17)
    part = rng.integers(0, 5, size=len(frame))
    central = {}
    merged = {}
    aggregate_diffs = {}
    for model in ("p_only", "shallow"):
        central[model] = dict(zip(frame.decision_id, run["selected"][model]))
        pieces = []
        nums, dens = [], []
        for p in range(5):
            sub = frame.loc[part == p]
            vals = []
            for row in sub.itertuples(index=False):
                a = run["artifacts"][model][str(row.chr)]
                vals.append(independent_reference_verdict(row, a))
            pieces.extend(zip(sub.decision_id, vals))
            admit = np.asarray(vals) == TRANSFER
            weight = 1.0 / np.maximum(sub.se_src.to_numpy(float), 1e-12) ** 2
            nums.append(float(np.sum(weight[admit] * sub.beta_src.to_numpy(float)[admit])))
            dens.append(float(np.sum(weight[admit])))
        merged[model] = dict(pieces)
        c_admit = run["selected"][model] == TRANSFER
        c_weight = 1.0 / np.maximum(frame.se_src.to_numpy(float), 1e-12) ** 2
        c_num = float(np.sum(c_weight[c_admit] * frame.beta_src.to_numpy(float)[c_admit]))
        c_den = float(np.sum(c_weight[c_admit]))
        aggregate_diffs[model] = {
            "verdict_mismatches": sum(central[model][k] != merged[model][k]
                                      for k in central[model]),
            "ivw_numerator_abs_diff": abs(c_num - sum(nums)),
            "ivw_denominator_abs_diff": abs(c_den - sum(dens)),
        }
    checks["partition_reexecution"] = aggregate_diffs
    checks["all_pass"] = (
        checks["p_only_independent_reexecution_mismatches"] == 0
        and checks["shallow_independent_reexecution_mismatches"] == 0
        and checks["p_only_all_artifact_hashes_valid"]
        and checks["shallow_all_artifact_hashes_valid"]
        and checks["tampered_threshold_rejected"]
        and checks["wrapper_bypass_detected_rows"] > 0
        and all(v["verdict_mismatches"] == 0
                and v["ivw_numerator_abs_diff"] < 1e-8
                and v["ivw_denominator_abs_diff"] < 1e-8
                for v in aggregate_diffs.values()))
    return checks


def bootstrap_refit(frame: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    """Chromosome pairs bootstrap with multiplicity-preserving LOCO refits."""
    chroms = sorted(frame.chr.unique(), key=int)
    rows = []
    for rep in range(N_BOOT):
        draw = rng.choice(chroms, size=len(chroms), replace=True)
        counts = {c: int(np.sum(draw == c)) for c in chroms}
        store = {"fixed": [], "p_only": [], "shallow": []}
        frames, test_weights = [], []
        for held in chroms:
            held_weight = counts[held]
            if held_weight == 0:
                continue
            train = frame[(frame.chr != held) & frame.recv_concordant &
                          frame.chr.map(counts).gt(0)].copy()
            w_train = train.chr.map(counts).to_numpy(float)
            if len(train) < 10 or train.confirmed.sum() == 0:
                continue
            test = frame[frame.chr == held]
            frames.append(test)
            test_weights.extend([held_weight] * len(test))
            store["fixed"].extend(fixed_verdicts(test))
            for model, specs in (("p_only", P_ONLY_SPECS),
                                 ("shallow", FEATURE_SPECS)):
                _, selected = fit_frontier(train, w_train, specs)
                store[model].extend(verdicts_from_rule(test, selected))
        if not frames:
            continue
        test_all = pd.concat(frames, ignore_index=True)
        w_test = np.asarray(test_weights, float)
        metrics = {m: weighted_metrics(test_all, np.asarray(v, object), w_test,
                                       interior_only=True)
                   for m, v in store.items()}
        for a, b in (("shallow", "p_only"), ("shallow", "fixed"),
                     ("p_only", "fixed")):
            for metric in ("coverage", "confirmation_rate", "confirmed_recall",
                           "balanced_accuracy"):
                rows.append({"replicate": rep, "contrast": f"{a}-{b}",
                             "metric": metric,
                             "difference": metrics[a][metric] - metrics[b][metric],
                             "unique_chromosomes": sum(v > 0 for v in counts.values())})
    return pd.DataFrame(rows)


def permutation_diagnostic(frame: pd.DataFrame, observed: dict,
                           rng: np.random.Generator) -> pd.DataFrame:
    """Exploratory label-permutation diagnostic, not a biological null proof."""
    interior_idx = np.flatnonzero(frame.recv_concordant.to_numpy(bool))
    original = frame.confirmed.to_numpy(bool)
    rows = []
    for rep in range(N_PERM):
        perm = original.copy()
        perm[interior_idx] = rng.permutation(original[interior_idx])
        run = loco_run(frame, confirmed_override=perm, save_artifacts=False)
        for model in ("p_only", "shallow"):
            m = weighted_metrics(frame, run["selected"][model],
                                 interior_only=True)
            # Score against the permuted held-out labels, not the real labels.
            temp = frame.copy()
            temp["confirmed"] = perm
            m = weighted_metrics(temp, run["selected"][model], interior_only=True)
            rows.append({"replicate": rep, "model": model,
                         "balanced_accuracy": m["balanced_accuracy"]})
    out = pd.DataFrame(rows)
    for model in ("p_only", "shallow"):
        obs = observed[model]["balanced_accuracy"]
        vals = out.loc[out.model == model, "balanced_accuracy"].to_numpy(float)
        p = (1 + int(np.sum(vals >= obs))) / (1 + len(vals))
        out.loc[out.model == model, "observed_balanced_accuracy"] = obs
        out.loc[out.model == model, "permutation_p"] = p
    return out


def stress_test(frame: pd.DataFrame, full_rules: dict[str, dict]) -> pd.DataFrame:
    """Behaviour only on the common FinnGen/Pan-UKB CSA/AFR lead panel."""
    path = HERE / "crc_pankb_csa.csv"
    if not path.exists():
        return pd.DataFrame()
    pan = pd.read_csv(path)
    src = frame.drop_duplicates("rsid").set_index("rsid")
    rows = []
    decision_rows = []
    for anc in ("CSA", "AFR"):
        for rec in pan.itertuples(index=False):
            if rec.rsid not in src.index or not np.isfinite(getattr(rec, f"beta_{anc}")):
                continue
            s = src.loc[rec.rsid]
            exact = str(rec.ref) == str(s.ref) and str(rec.alt) == str(s.alt)
            swapped = str(rec.ref) == str(s.alt) and str(rec.alt) == str(s.ref)
            if not exact and not swapped:
                continue
            beta = float(getattr(rec, f"beta_{anc}")) * (-1.0 if swapped else 1.0)
            se = float(getattr(rec, f"se_{anc}"))
            p = 10.0 ** (-float(getattr(rec, f"neglog10_pval_{anc}")))
            af = float(getattr(rec, f"af_controls_{anc}"))
            if swapped:
                af = 1.0 - af
            maf = min(af, 1.0 - af)
            low_conf = bool(getattr(rec, f"low_confidence_{anc}"))
            usable = (not low_conf and np.isfinite(beta) and np.isfinite(se)
                      and se > 0 and np.isfinite(p) and maf >= MAF_MIN)
            r = dict(s)
            r.update({"rsid": rec.rsid, "chr": str(s.chr), "pos": int(s.pos),
                      "beta_recv": beta, "se_recv": se, "p_recv": p,
                      "maf_recv": maf, "info_recv": 1.0, "evaluable": usable})
            decision_rows.append((anc, r))
        anc_rows = [r for a, r in decision_rows if a == anc]
        if not anc_rows:
            continue
        d = add_features(pd.DataFrame(anc_rows))
        usable = d.evaluable.to_numpy(bool)
        concordant = d.recv_concordant.to_numpy(bool)
        strategies = {"fixed_p0.05": fixed_verdicts(d)}
        for model in ("p_only", "shallow"):
            strategies[model] = verdicts_from_rule(d, full_rules[model])
        for model, verdict in strategies.items():
            # Override unusable rows after evaluation; production wrappers would
            # receive present/estimable=False for those rows.
            verdict = np.asarray(verdict, object)
            verdict[~usable] = CANNOT_ASSESS
            rows.append({
                "receiver": anc,
                "model": model,
                "matched_loci": len(d),
                "usable_loci": int(usable.sum()),
                "concordant_interior": int((usable & concordant).sum()),
                "transfer": int(np.sum(verdict == TRANSFER)),
                "cannot_assess": int(np.sum(verdict == CANNOT_ASSESS)),
                "reject": int(np.sum(verdict == REJECT)),
                "transfer_of_interior": (int(np.sum(verdict == TRANSFER)) /
                                         max(int((usable & concordant).sum()), 1)),
                "interpretation": "behaviour-only; no receiver-specific outcome label",
            })
    return pd.DataFrame(rows)


def summarise_bootstrap(boot: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (contrast, metric), g in boot.groupby(["contrast", "metric"]):
        vals = g.difference.dropna().to_numpy(float)
        rows.append({"contrast": contrast, "metric": metric,
                     "replicates": len(vals), "mean_difference": float(np.mean(vals)),
                     "ci_low": float(np.quantile(vals, 0.025)),
                     "ci_high": float(np.quantile(vals, 0.975))})
    return pd.DataFrame(rows)


def main() -> None:
    rng = np.random.default_rng(SEED)
    raw = pd.read_csv(INPUT)
    frame = add_features(raw[raw.evaluable.astype(bool)].copy())
    # 2026-11-22: was 157 before the receiver matcher was corrected to fall back on
    # position + alleles when Biobank Japan labels a variant with chr:pos:ref:alt.
    if len(frame) != 174:
        raise RuntimeError(f"expected 174 evaluable decisions, got {len(frame)}")

    run = loco_run(frame)
    fixed = fixed_verdicts(frame)

    summary_rows = []
    for model, verdict in (("fixed", fixed),
                           ("p_only_selected", run["selected"]["p_only"]),
                           ("shallow_selected", run["selected"]["shallow"])):
        summary_rows.append({"model": model, "scope": "all_evaluable",
                             **weighted_metrics(frame, verdict)})
        summary_rows.append({"model": model, "scope": "concordant_interior",
                             **weighted_metrics(frame, verdict, interior_only=True)})
    summary = pd.DataFrame(summary_rows)

    frontier_rows = []
    for model in ("p_only", "shallow"):
        for budget, verdict in run["frontier"][model].items():
            frontier_rows.append({"model": model, "training_coverage_budget": budget,
                                  **weighted_metrics(frame, verdict,
                                                     interior_only=True)})
    frontier = pd.DataFrame(frontier_rows)

    arch = finite_architecture_checks()
    execution = execution_checks(frame, run)

    print("v3: point estimates complete; running multiplicity-preserving refit bootstrap...",
          flush=True)
    boot = bootstrap_refit(frame, rng)
    boot_ci = summarise_bootstrap(boot)

    observed = {
        m: weighted_metrics(frame, run["selected"][m], interior_only=True)
        for m in ("p_only", "shallow")
    }
    print("v3: bootstrap complete; running label-permutation diagnostic...", flush=True)
    perm = permutation_diagnostic(frame, observed, rng)
    perm_summary = perm.groupby("model", as_index=False).agg(
        null_mean_balanced_accuracy=("balanced_accuracy", "mean"),
        null_q025=("balanced_accuracy", lambda z: np.quantile(z, .025)),
        null_q975=("balanced_accuracy", lambda z: np.quantile(z, .975)),
        observed_balanced_accuracy=("observed_balanced_accuracy", "first"),
        permutation_p=("permutation_p", "first"))

    full_rules = {}
    full_rule_rows = []
    interior = frame[frame.recv_concordant].copy()
    for model, specs in (("p_only", P_ONLY_SPECS), ("shallow", FEATURE_SPECS)):
        _, rule = fit_frontier(interior, np.ones(len(interior)), specs)
        full_rules[model] = rule
        full_rule_rows.append({"model": model, **rule})
    stress = stress_test(frame, full_rules)

    # Save every result needed to reproduce the interpretation.
    summary.to_csv(OUT / "summary_metrics_v3.csv", index=False)
    frontier.to_csv(OUT / "matched_coverage_frontier_v3.csv", index=False)
    run["rules"].to_csv(OUT / "fold_rules_v3.csv", index=False)
    boot.to_csv(OUT / "bootstrap_refit_draws_v3.csv", index=False)
    boot_ci.to_csv(OUT / "bootstrap_refit_cis_v3.csv", index=False)
    perm.to_csv(OUT / "permutation_draws_v3.csv", index=False)
    perm_summary.to_csv(OUT / "permutation_summary_v3.csv", index=False)
    pd.DataFrame(full_rule_rows).to_csv(OUT / "full_data_candidate_rules_v3.csv", index=False)
    stress.to_csv(OUT / "receiver_stress_behaviour_v3.csv", index=False)

    pred = frame[["decision_id", "rsid", "chr", "outcome3", "recv_concordant"]].copy()
    pred["fixed_verdict"] = fixed
    pred["p_only_selected_verdict"] = run["selected"]["p_only"]
    pred["shallow_selected_verdict"] = run["selected"]["shallow"]
    for model in ("p_only", "shallow"):
        for b in BUDGETS:
            pred[f"{model}_budget_{b:.2f}"] = run["frontier"][model][b]
    pred.to_csv(OUT / "oof_predictions_v3.csv", index=False)

    (OUT / "rule_artifacts_v3.json").write_text(
        json.dumps(run["artifacts"], indent=2), encoding="utf-8")
    (OUT / "verification_v3.json").write_text(json.dumps(
        {"architecture": arch, "execution": execution}, indent=2), encoding="utf-8")

    manifest = {
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "input_sha256": hashlib.sha256(INPUT.read_bytes()).hexdigest(),
        "seed": SEED, "n_boot": N_BOOT, "n_permutation": N_PERM,
        "n_evaluable": len(frame),
        "n_interior": int(frame.recv_concordant.sum()),
        "outcomes": frame.outcome3.value_counts().to_dict(),
        "budgets": list(BUDGETS),
        "feature_specs": FEATURE_SPECS,
        "interpretive_limits": [
            "TPMI labels participate in learning; this is not cross-cohort validation.",
            "Unconfirmed does not mean harmful or incorrect.",
            "CSA/AFR results are behaviour-only stress tests.",
            "Permutation results are an exploratory label-signal diagnostic.",
        ],
    }
    (OUT / "manifest_v3.json").write_text(json.dumps(manifest, indent=2),
                                           encoding="utf-8")

    pd.set_option("display.width", 220)
    print("\n=== selected operating points (primary learning scope: concordant interior) ===")
    print(summary[summary.scope == "concordant_interior"].to_string(index=False))
    print("\n=== matched TRAINING-coverage frontier, OOF test results ===")
    print(frontier.to_string(index=False))
    print("\n=== refit chromosome-bootstrap paired differences ===")
    print(boot_ci.to_string(index=False))
    print("\n=== permutation diagnostic ===")
    print(perm_summary.to_string(index=False))
    print("\n=== full-data candidate rules (not OOF performance) ===")
    print(pd.DataFrame(full_rule_rows).to_string(index=False))
    print("\n=== CSA/AFR behaviour-only stress test ===")
    print(stress.to_string(index=False))
    print("\n=== verification ===")
    print("architecture:", arch)
    print("execution all_pass:", execution["all_pass"])
    print("wrote ->", OUT)


if __name__ == "__main__":
    main()
