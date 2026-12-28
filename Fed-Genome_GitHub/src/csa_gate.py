"""
CSA receiver gate — apply the same local logic to the Pan-UKB South Asian stratum.
Input:  crc_pankb_csa.csv (already extracted)
        crc_sovereignty_gate_loci_eqtl.csv (EUR+EAS results)
Output: crc_three_node_gate.csv

"""
from pathlib import Path

import pandas as pd, numpy as np

OUT = Path(__file__).resolve().parent

# ── Load ──────────────────────────────────────────────────────────────────────
eas = pd.read_csv(OUT / 'crc_sovereignty_gate_loci_eqtl.csv')
csa_raw = pd.read_csv(OUT / 'crc_pankb_csa.csv')

# Fix allele alignment: Pan-UKB beta_EUR sign ≠ FinnGen sign for some loci
# (ref/alt convention differs).  Use our FinnGen beta as anchor;
# flip CSA/EUR Pan-UKB if FinnGen and Pan-UKB EUR signs disagree.
df = eas[['rsid','chr','pos','beta','pval','beta_eas','p_eas','verdict','reason','colon_eqtl']].copy()
df = df.merge(csa_raw[['rsid','beta_CSA','se_CSA','pval_CSA','low_confidence_CSA']], on='rsid', how='left')

# Align CSA beta to FinnGen EUR direction (flip if needed, using EUR Pan-UKB sign as proxy)
csa_raw_eur = csa_raw[['rsid','beta_EUR']].copy()
df = df.merge(csa_raw_eur, on='rsid', how='left')
needs_flip = (~df['beta_EUR'].isna()) & (np.sign(df['beta_EUR']) != np.sign(df['beta']))
df.loc[needs_flip, 'beta_CSA'] = -df.loc[needs_flip, 'beta_CSA']
print(f'Allele-flipped {needs_flip.sum()} CSA betas to match FinnGen direction')

# ── CSA gate verdict ───────────────────────────────────────────────────────────
P_NOM  = 0.05   # nominal confirmation threshold (same as EAS rule)
P_REJ  = 0.05   # reject threshold (significantly opposite)

def csa_verdict(row):
    if pd.isna(row['beta_CSA']) or pd.isna(row['pval_CSA']):
        return 'CANNOT_ASSESS', 'absent_in_CSA'
    if str(row['low_confidence_CSA']).lower() == 'true':
        return 'CANNOT_ASSESS', 'low_confidence'
    b, p = row['beta_CSA'], row['pval_CSA']
    anchor = row['beta']  # FinnGen EUR direction
    same_dir = (b * anchor) > 0
    if not same_dir and p < P_REJ:
        return 'REJECT', 'direction_opposite_CSA'
    if same_dir and p < P_NOM:
        return 'TRANSFER', 'confirmed_concordant_CSA'
    return 'CANNOT_ASSESS', 'present_but_unconfirmed_CSA'

df[['csa_verdict','csa_reason']] = df.apply(csa_verdict, axis=1, result_type='expand')

# ── Federation-level status (separate from receiver-local verdicts) ───────────
def shared_status(row, threshold=2):
    reject_count = sum(v == 'REJECT' for v in (row['verdict'], row['csa_verdict']))
    if reject_count >= threshold:
        return reject_count, 'WITHHOLD'
    if reject_count:
        return reject_count, 'FLAG'
    return reject_count, 'RETAIN'

df[['reject_count_3node', 'shared_status_3node']] = df.apply(
    shared_status, axis=1, result_type='expand'
)

# ── Print summary ──────────────────────────────────────────────────────────────
print('\n=== CSA node verdict ===')
print(df['csa_verdict'].value_counts().to_string())
print('\n=== Shared status (m=2; local verdicts remain effective) ===')
print(df['shared_status_3node'].value_counts().to_string())

# CSA TRANSFER loci
csa_t = df[df['csa_verdict']=='TRANSFER'][['rsid','beta','beta_eas','beta_CSA','pval_CSA','verdict','colon_eqtl']]
print(f'\nCSA TRANSFER loci ({len(csa_t)}):')
print(csa_t.to_string())

df.to_csv(OUT / 'crc_three_node_gate.csv', index=False)
print('\nSaved: crc_three_node_gate.csv')
