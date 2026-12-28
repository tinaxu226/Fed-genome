"""Specified gate on the 26 loci and conventional inverse-variance fusion.
Use the same matched estimates as calibration; no TPMI labels enter BBJ verdicts.
"""
import os, math
from pathlib import Path
import numpy as np, pandas as pd

def two_sided_p(z):
    """Two-sided p-value from a z-score, no scipy needed."""
    return math.erfc(abs(z)/math.sqrt(2.0))

D = str(Path(__file__).resolve().parent)
def p(*a): print(*a, flush=True)

GW_SIG   = 5e-8
MAF_MIN  = 0.01
CLUMP_BP = 500_000
NOM_SIG  = 0.05

TRANSFER, CANNOT_ASSESS, REJECT = "TRANSFER", "CANNOT_ASSESS", "REJECT"

# ---- the gate (pure function, tiered) --------------------------------------
def gate(beta_eur, beta_eas, p_eas, maf_eas, present):
    """Returns (verdict, reason)."""
    if not present or pd.isna(beta_eas):
        return CANNOT_ASSESS, "absent_in_EAS"
    if pd.isna(maf_eas) or maf_eas < MAF_MIN:
        return CANNOT_ASSESS, "rare_not_estimable"
    if np.sign(beta_eur) != np.sign(beta_eas):
        if pd.notna(p_eas) and p_eas < NOM_SIG:
            return REJECT, "significant_opposite"
        return CANNOT_ASSESS, "direction_unconfirmed"
    # concordant sign:
    if pd.isna(p_eas) or p_eas >= NOM_SIG:
        return CANNOT_ASSESS, "present_but_unconfirmed"   # <- rs4954387 powered-null fix
    return TRANSFER, "confirmed_concordant"


data = pd.read_csv(os.path.join(D,"learning_set.csv"))
lead = data.loc[data.p_src < GW_SIG].copy().sort_values('p_src')
lead = lead.rename(columns={'p_src':'pval','beta_src':'beta','af_src':'af_alt','se_src':'sebeta',
                            'beta_recv':'beta_eas','p_recv':'p_eas','maf_recv':'maf_eas',
                            'recv_aligned':'in_eas'})
assert len(lead)==26
bbj_rows={r.rsid:dict(BETA=r.beta_eas, SE=r.se_recv, Allele1=r.ref, Allele2=r.alt)
          for r in lead.itertuples() if r.in_eas}
def naive_meta(r):
    """Return (meta_p, eas_weight_share). EAS-aligned beta/se from bbj_rows."""
    se_eur = r["sebeta"]; beta_eur = r["beta"]
    if pd.isna(se_eur) or se_eur <= 0:
        return (r["pval"], 0.0)               # fall back to EUR p
    w_eur = 1.0/se_eur**2
    rs = r["rsid"]
    if rs in bbj_rows:
        br = bbj_rows[rs]
        try:
            b = float(br["BETA"]); se = float(br["SE"])
            a1, a2 = br["Allele1"], br["Allele2"]
            if r["alt"] == a2 and r["ref"] == a1:   beas = b
            elif r["alt"] == a1 and r["ref"] == a2: beas = -b
            else:                                    beas = None
        except Exception:
            beas, se = None, None
        if beas is not None and se and se > 0:
            w_eas = 1.0/se**2
            bmeta = (w_eur*beta_eur + w_eas*beas)/(w_eur+w_eas)
            smeta = math.sqrt(1.0/(w_eur+w_eas))
            return (two_sided_p(bmeta/smeta), w_eas/(w_eur+w_eas))
    # absent / unusable in EAS -> meta is EUR alone, EAS weight share = 0
    return (r["pval"], 0.0)


lead["verdict"],lead["reason"]=zip(*(gate(r.beta,r.beta_eas,r.p_eas,r.maf_eas,r.in_eas)
                                     for r in lead.itertuples()))
nm = lead.apply(naive_meta, axis=1, result_type="expand")
lead["meta_p"]          = nm[0]
lead["eas_weight_share"]= nm[1]
lead["naive_carries"]   = lead["meta_p"] < GW_SIG
# ---- 10. save ---------------------------------------------------------------
cols = ["chr","pos","rsid","ref","alt","beta","pval","af_alt",
        "beta_eas","p_eas","maf_eas","in_eas","verdict","reason",
        "meta_p","eas_weight_share","naive_carries"]
lead[cols].to_csv(os.path.join(D,"crc_sovereignty_gate_loci.csv"), index=False)
print(lead.verdict.value_counts())
