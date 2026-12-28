# -*- coding: utf-8 -*-
"""
Build the learned-gate decision table, reproducibly, from the three sources.

Sources
  FinnGen R12 CRC (EUR, GRCh38)  : source effect        -> candidate_loci_relaxed.csv
  Biobank Japan   (EAS, GRCh37)  : RECEIVER evidence    -> rsID, then lifted position + allele pair
  TPMI phecode153 (TWN, GRCh38)  : proxy OUTCOME label  -> chr:pos + allele matching

Hard constraints fire BEFORE the learner and are recorded, not learned:
  Deference : no receiver estimate            -> CANNOT_ASSESS   (learner not called)
  Safety    : receiver significant & opposite -> REJECT (local)  (learner not called)
Sovereignty is an aggregation-layer property and is NOT a per-locus verdict here;
the shared WITHHOLD layer needs >=2 local REJECTs and is certified separately.
"""
import gzip
from prepare import RAW, CHAIN, LiftOver
import os
import zipfile

import numpy as np
import pandas as pd

TAB = chr(9)
D = os.path.dirname(os.path.abspath(__file__))
MAF_MIN, INFO_MIN, NOM_SIG = 0.01, 0.3, 0.05


def pr(*a):
    print(*a, flush=True)


def fnum(x):
    try:
        return float(x)
    except Exception:
        return np.nan


# ---------------- 1. candidates (source) ------------------------------------
cand = pd.read_csv(os.path.join(D, "candidate_loci_relaxed.csv"))
cand["chr"] = cand["chr"].astype(str)
cand["pos"] = cand["pos"].astype(int)
pr("candidates (EUR p<1e-4, 500kb-clumped) : %d" % len(cand))

# ---------------- 2. receiver: Biobank Japan --------------------------------
pr("reading receiver (BBJ) ...")
want_rs = set(cand["rsid"])
# Biobank Japan labels some variants, indels and some SNVs among them, with a
# chr:pos:ref:alt SNPID instead of an rsID, so an rsID-only lookup records them as
# absent from the receiver. Keep a position index as well and lift the candidates
# from GRCh38 to the GRCh37 coordinates this release uses.
def _bp(s):
    """Some POS values are written in scientific notation, so int() alone raises."""
    return int(float(s))

pr("lifting candidates GRCh38 -> GRCh37 ...")

_lo = LiftOver(str(CHAIN))
lift = {}
for i, r in cand.iterrows():
    hit = _lo.convert_coordinate("chr" + str(r["chr"]), int(r["pos"]))
    if hit:
        lift[i] = (hit[0][0].replace("chr", ""), int(hit[0][1]))
pr("  lifted %d of %d" % (len(lift), len(cand)))

# Materialize only relevant rows, keeping file order and matching priority.
bpos, brow = {}, {}
targets = {k[1] for k in lift.values()}
with zipfile.ZipFile(os.path.join(RAW, "hum0197.v3.BBJ.CC.v1.zip")) as z:
    inner = [n for n in z.namelist() if n.endswith("auto.txt.gz")][0]
    with z.open(inner) as raw:
        chunks = pd.read_csv(raw, sep=TAB, compression="gzip",
                          usecols=["CHR", "POS", "SNPID", "Allele1", "Allele2",
                                   "BETA", "SE", "p.value", "AF_Allele2",
                                   "imputationInfo"],
                          dtype={"SNPID": str}, chunksize=200000)
        for part in chunks:
            coords=part["POS"].astype(float).astype(int)
            subset=part[part.SNPID.isin(want_rs) | coords.isin(targets)]
            for _, r in subset.iterrows():
                if r["SNPID"] in want_rs:
                    brow[r["SNPID"]] = r
                bpos.setdefault((str(r["CHR"]),_bp(r["POS"])),[]).append(r)

# ---------------- 3. outcome: TPMI ------------------------------------------
pr("streaming outcome (TPMI) ...")
key = {}
for i, r in cand.iterrows():
    key.setdefault((r["chr"], r["pos"]), []).append(i)
trow = {}
with gzip.open(os.path.join(RAW, "tpmi_153_colorectal.saige.txt.gz"), "rt",
               errors="replace") as fh:
    hdr = fh.readline().rstrip().split(TAB)
    j = {c: k for k, c in enumerate(hdr)}
    for line in fh:
        v = line.rstrip().split(TAB)
        k = (v[j["CHR"]].replace("chr", ""), int(v[j["POS"]]) if v[j["POS"]].isdigit() else -1)
        if k in key:
            trow.setdefault(k, []).append(v)
pr("  candidate positions present in TPMI   : %d" % len(trow))

# ---------------- 4. merge with explicit allele alignment -------------------
rows = []
for i, r in cand.iterrows():
    rec = dict(rsid=r["rsid"], chr=r["chr"], pos=r["pos"],
               ref=r["ref"], alt=r["alt"],
               beta_src=r["beta"], se_src=r["sebeta"], p_src=r["pval"],
               af_src=r["af_alt"])

    # receiver (rsID match, allele-aligned to source alt)
    rec.update(recv_found=False, recv_aligned=False, beta_recv=np.nan,
               se_recv=np.nan, p_recv=np.nan, maf_recv=np.nan, info_recv=np.nan)
    rec["recv_matched_by"] = ""
    b = brow.get(r["rsid"])
    if b is not None:
        rec["recv_matched_by"] = "rsid"
    else:
        for cand_row in bpos.get(lift.get(i, ("", -1)), []):
            if {cand_row["Allele1"], cand_row["Allele2"]} == {r["ref"], r["alt"]}:
                b, rec["recv_matched_by"] = cand_row, "pos+alleles"
                break
    if b is not None:
        rec["recv_found"] = True
        a1, a2 = b["Allele1"], b["Allele2"]
        sign = 1.0 if (r["alt"] == a2 and r["ref"] == a1) else (
            -1.0 if (r["alt"] == a1 and r["ref"] == a2) else np.nan)
        if pd.notna(sign):
            af = fnum(b["AF_Allele2"])
            rec.update(recv_aligned=True,
                       beta_recv=sign * fnum(b["BETA"]), se_recv=fnum(b["SE"]),
                       p_recv=fnum(b["p.value"]),
                       maf_recv=min(af, 1 - af) if pd.notna(af) else np.nan,
                       info_recv=fnum(b["imputationInfo"]))

    # outcome (chr:pos + allele match, aligned to source alt)
    rec.update(out_found=False, out_aligned=False, beta_out=np.nan, se_out=np.nan,
               p_out=np.nan, maf_out=np.nan, info_out=np.nan, qc_out="")
    for v in trow.get((r["chr"], r["pos"]), []):
        rec["out_found"] = True
        a1, a2 = v[j["Allele1"]], v[j["Allele2"]]
        sign = 1.0 if (r["alt"] == a2 and r["ref"] == a1) else (
            -1.0 if (r["alt"] == a1 and r["ref"] == a2) else np.nan)
        if pd.notna(sign):
            af = fnum(v[j["AF_Allele2"]])
            rec.update(out_aligned=True,
                       beta_out=sign * fnum(v[j["BETA"]]), se_out=fnum(v[j["SE"]]),
                       p_out=fnum(v[j["p.value"]]),
                       maf_out=min(af, 1 - af) if pd.notna(af) else np.nan,
                       info_out=fnum(v[j["imputationInfo"]]), qc_out=v[j["QC"]])
            break
    rows.append(rec)

M = pd.DataFrame(rows)

# ---------------- 5. usability + hard constraints ---------------------------
M["recv_usable"] = (M["recv_aligned"] & M["beta_recv"].notna()
                    & (M["maf_recv"] >= MAF_MIN))
M["out_usable"] = (M["out_aligned"] & M["beta_out"].notna()
                   & M["qc_out"].astype(str).str.upper().str.contains("PASS", na=False)
                   & (M["info_out"] >= INFO_MIN) & (M["maf_out"] >= MAF_MIN))
M["evaluable"] = M["recv_usable"] & M["out_usable"]

# hard constraints (fire before the learner)
M["hc_deference"] = ~M["recv_usable"]                      # no receiver estimate
discordant = np.sign(M["beta_src"]) != np.sign(M["beta_recv"])
M["hc_safety"] = (M["recv_usable"] & discordant
                  & (M["p_recv"] < NOM_SIG))               # local REJECT
M["learner_space"] = M["evaluable"] & ~M["hc_safety"]

# proxy outcome label (pre-specified; NOT ground truth)
M["out_concordant"] = np.sign(M["beta_src"]) == np.sign(M["beta_out"])
M["proxy_positive"] = M["out_concordant"] & (M["p_out"] < NOM_SIG)

M.to_csv(os.path.join(D, "learning_set.csv"), index=False)

print("BBJ found, usable, joint evaluable:",M.recv_found.sum(),M.recv_usable.sum(),M.evaluable.sum())
