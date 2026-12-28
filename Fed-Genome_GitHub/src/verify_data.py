"""Recount the published comparisons from derived, non-participant records."""
from collections import Counter
from pathlib import Path
import csv
import math
import sys


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def verify(base):
    def read(name):
        return rows(base / (name + ".csv"))
    t, c, r = "TRANSFER", "CANNOT_ASSESS", "REJECT"
    leads = read("lead_decisions")
    bbj = {x["locus"]: x["specified"] for x in leads}
    assert len(leads) == len(bbj) == 26
    assert Counter(bbj.values()) == {t: 12, c: 14}
    assert Counter(x["calibrated_full"] for x in leads) == {t: 10, c: 16}
    carried = [x for x in leads if x["conventional_carries"] == "True"]
    assert len(carried) == 23 and sum(x["specified"] == c for x in carried) == 11
    assert sum(x["calibrated_full"] == c for x in carried) == 13
    assert float(read("fusion_summary")[0]["proxy_share_percent"]) == 43.8
    flow = [int(x["count"]) for x in read("cohort_flow")]
    assert flow == [898, 206, 181, 174, 109]
    held = read("held_out")
    assert len(held) == len({x["locus"] for x in held}) == 109
    counts = Counter((x["specified"], x["calibrated"], x["TPMI_support"]) for x in held)
    table = read("table_1")
    assert [(x["specified"], x["calibrated"]) for x in table] == [(t,t),(t,c),(c,t),(c,c)]
    cells = [[counts[x["specified"], x["calibrated"], k] for k in ("True","False")] for x in table]
    assert cells == [[19,9],[1,9],[0,0],[3,68]]
    assert cells == [[int(x["with_TPMI_support"]),int(x["without_TPMI_support"])] for x in table]
    folds = {str(i) for i in range(1,23)}
    assert {x["held_out_chromosome"] for x in held} == folds
    thresholds = read("thresholds")
    assert len(thresholds) == 23 and {x["held_out_chromosome"] for x in thresholds} == folds | {"none"}
    features = read("feature_check")
    assert len(features) == 88 and all(x["selected_feature"] == "recv_logp" for x in features)
    assert {(x["held_out_chromosome"],float(x["budget"])) for x in features} == {
        (f,b) for f in folds for b in (.15,.25,.35,.45)}
    perm, = read("calibration_checks")
    assert int(perm["permutations"]) == 250 and int(perm["heldout_disagreements"]) == 0
    assert math.isclose(float(perm["permutation_p"]), 1/251)
    assert math.isclose(float(perm["observed_balanced_accuracy"]), (19/23 + 77/86)/2)
    print("PASS: 26 leads; 23 conventional; 109 concordant; paired gate counts; 22 folds; 88 selections")
    action = lambda k: "WITHHOLD" if k >= 2 else ("FLAG" if k else "RETAIN")
    profiles = read("table_2A")
    assert {(int(x[t]),int(x[c]),int(x[r]),x["shared_action"]) for x in profiles} == {
        (i,3-i-j,j,action(j)) for j in range(4) for i in range(4-j)}
    fed = read("table_2B")
    assert len(fed) == len({x["locus"] for x in fed}) == 22
    combos = Counter()
    for x in fed:
        assert x["BBJ"] == bbj[x["locus"]], x["locus"]
        profile = (x["BBJ"],x["CSA"],x["AFR"])
        combos[profile] += 1
        assert x["shared_action"] == action(profile.count(r))
    assert combos == {(t,t,c):1, (t,c,t):2, (t,c,c):8, (c,c,c):10, (t,r,r):1}, combos
    assert [x["locus"] for x in fed if x["shared_action"] == "WITHHOLD"] == ["rs10808556"]
    sensitivity = read("figure_5")
    assert len(sensitivity) == 8
    assert [tuple(int(x[k]) for k in ("BBJ","TPMI","CSA","AFR")) for x in sensitivity
            if float(x["threshold"]) in (.05,.02)] == [(11,8,1,2),(10,8,0,0)]
    audit = read("audit")
    assert len(audit) == 4 and {x["locus"] for x in audit if x["flag"] == "effect_magnitude_mismatch"} == {
        "rs1035209","rs16969681","rs73585909"}
    assert any(x["locus"] == "rs10808556" and x["flag"] == "corroboration_not_independent" for x in audit)
    print("PASS: 10 profiles; 22 local verdict triples; shared decision; sensitivity; four audit flags")


def compare(actual, expected):
    def equal(a,b):
        if a == b:
            return True
        try:
            return math.isclose(float(a), float(b), rel_tol=1e-9, abs_tol=1e-12)
        except ValueError:
            return False
    expected_files = list(expected.glob("*.csv"))
    assert len(expected_files) == 12
    for path in expected_files:
        a, b = rows(actual / path.name), rows(path)
        assert len(a) == len(b), path.name
        for left, right in zip(a,b):
            assert left.keys() == right.keys() and all(equal(left[k], right[k]) for k in right), (path.name,left,right)
    print("PASS: regenerated tables match all 12 reference files")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    verify(Path(sys.argv[1]))
    if len(sys.argv) > 2:
        compare(Path(sys.argv[1]), Path(sys.argv[2]))
