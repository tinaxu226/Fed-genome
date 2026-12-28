"""
AFR receiver gate — Pan-UKB AFR stratum (n_cases = 64).

Receiver-local verdicts remain separate. Federation-level withholding requires
at least two local REJECT certificates on the same locus.
Data already extracted in crc_pankb_csa.csv.
"""
from pathlib import Path

import pandas as pd, numpy as np

OUT = Path(__file__).resolve().parent
df = pd.read_csv(OUT / 'crc_pankb_csa.csv')
eas = pd.read_csv(OUT / 'crc_sovereignty_gate_loci_eqtl.csv')
df = df.merge(eas[['rsid','beta','colon_eqtl']], on='rsid', how='left')

for c in ['beta_AFR','se_AFR','neglog10_pval_AFR']:
    df[c] = pd.to_numeric(df[c], errors='coerce')
df['pval_AFR'] = 10**(-df['neglog10_pval_AFR'])

# Align AFR beta to FinnGen EUR direction
flip = (~df['beta_EUR'].isna()) & (np.sign(df['beta_EUR']) != np.sign(df['beta']))
df.loc[flip, 'beta_AFR'] = -df.loc[flip, 'beta_AFR']
print(f'Allele-flipped {flip.sum()} AFR betas')

# Gate
P_NOM, P_REJ = 0.05, 0.05

def afr_verdict(row):
    if pd.isna(row['beta_AFR']) or pd.isna(row['pval_AFR']):
        return 'CANNOT_ASSESS', 'absent_in_AFR'
    if str(row['low_confidence_AFR']).lower() == 'true':
        return 'CANNOT_ASSESS', 'low_confidence'
    b, p, anchor = row['beta_AFR'], row['pval_AFR'], row['beta']
    same_dir = (b * anchor) > 0
    if not same_dir and p < P_REJ:
        return 'REJECT', 'direction_opposite_AFR'
    if same_dir and p < P_NOM:
        return 'TRANSFER', 'confirmed_concordant_AFR'
    return 'CANNOT_ASSESS', 'present_but_unconfirmed_AFR'

df[['afr_verdict','afr_reason']] = df.apply(afr_verdict, axis=1, result_type='expand')

print('\n=== AFR node ===')
print(df['afr_verdict'].value_counts().to_string())
print(f'\nAFR median SE: {df["se_AFR"].dropna().median():.3f}')
print(f'AFR low_conf True: {(df["low_confidence_AFR"]=="True").sum()}')

rej = df[df['afr_verdict']=='REJECT']
if len(rej):
    print('\n=== AFR REJECT loci ===')
    print(rej[['rsid','beta','beta_AFR','pval_AFR','verdict','colon_eqtl']].to_string())

tra = df[df['afr_verdict']=='TRANSFER']
if len(tra):
    print('\n=== AFR TRANSFER loci ===')
    print(tra[['rsid','beta','beta_AFR','pval_AFR','verdict','colon_eqtl']].to_string())

print('\n=== Sign concordance (EUR anchor vs AFR) ===')
valid = df[df['beta_AFR'].notna()]
conc = ((valid['beta_AFR'] * valid['beta']) > 0).sum()
print(f'{conc}/{len(valid)} sign concordant')

# Load CSA results for combined four-node
csa_col = pd.read_csv(OUT / 'crc_three_node_gate.csv')[['rsid','csa_verdict']]
df = df.merge(csa_col, on='rsid', how='left')

def shared_status(row, threshold=2):
    reject_count = sum(v == 'REJECT' for v in
                       (row['verdict'], row.get('csa_verdict', ''), row['afr_verdict']))
    if reject_count >= threshold:
        return reject_count, 'WITHHOLD'
    if reject_count:
        return reject_count, 'FLAG'
    return reject_count, 'RETAIN'

df[['reject_count_4node', 'shared_status_4node']] = df.apply(
    shared_status, axis=1, result_type='expand'
)

print('\n=== Shared status (EUR source; EAS + CSA + AFR receivers; m=2) ===')
print(df['shared_status_4node'].value_counts().to_string())

rej4 = df[df['shared_status_4node']=='WITHHOLD']
print(f'\nShared WITHHOLD loci ({len(rej4)}):')
print(rej4[['rsid','verdict','csa_verdict','afr_verdict','colon_eqtl']].to_string())

df.to_csv(OUT / 'crc_four_node_gate.csv', index=False)
print('\nSaved: crc_four_node_gate.csv')
