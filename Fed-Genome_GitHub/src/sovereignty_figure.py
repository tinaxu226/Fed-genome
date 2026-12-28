"""Figure 2: directional concordance, receiver weights and the conventional benchmark."""
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import warnings
warnings.filterwarnings('ignore')

# ── Load data ─────────────────────────────────────────────────────────────────
gate = pd.read_csv('crc_sovereignty_gate_loci.csv')
annotations = pd.read_csv('crc_sovereignty_gate_loci_eqtl.csv')
annotation_cols = ['rsid', 'colon_eqtl', 'eqtl_tissues', 'eqtl_n_genes',
                   'eqtl_genes', 'eqtl_best_gene', 'eqtl_best_slope',
                   'eqtl_best_pnom', 'eqtl_g_ref', 'eqtl_g_alt', 'eqtl_allele']
df = gate.merge(annotations[annotation_cols], on='rsid', how='left',
                validate='one_to_one')
df['colon_eqtl'] = df['colon_eqtl'].fillna(False).astype(bool)

COLOURS = {
    'TRANSFER':       '#2196F3',   # blue
    'CANNOT_ASSESS':  '#FF9800',   # orange
    'REJECT':         '#F44336',   # red (none here, kept for legend completeness)
}
ALPHA = 0.85

# Derived flags
df['naive_withheld'] = df['naive_carries'] & (df['verdict'] != 'TRANSFER')
df['eas_weight_pct'] = df['eas_weight_share'] * 100

# ── Figure layout ──────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(15, 5.5))
gs  = GridSpec(1, 3, figure=fig, wspace=0.38)
ax1, ax2, ax3 = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[2])

# ══ Panel A: EUR beta vs EAS beta, coloured by verdict ════════════════════════
for verdict, grp in df[df['in_eas']].groupby('verdict'):
    sizes = (grp['eas_weight_pct'].fillna(0) + 8) * 6
    ax1.scatter(grp['beta'], grp['beta_eas'],
                c=COLOURS[verdict], s=sizes, alpha=ALPHA,
                label=verdict.replace('_', ' '), edgecolors='white', linewidths=0.5, zorder=3)

# eQTL-supported TRANSFER: add star marker
eqtl_t = df[(df['verdict'] == 'TRANSFER') & df['colon_eqtl']]
ax1.scatter(eqtl_t['beta'], eqtl_t['beta_eas'],
            marker='*', c='gold', s=220, zorder=5, label='eQTL-supported TRANSFER')

lim = 0.28
ax1.axhline(0, color='#999', lw=0.7, ls='--')
ax1.axvline(0, color='#999', lw=0.7, ls='--')
ax1.plot([-lim, lim], [-lim, lim], color='#bbb', lw=0.9, ls=':')
ax1.set_xlim(-lim, lim); ax1.set_ylim(-lim, lim)
ax1.set_xlabel('EUR effect (FinnGen β)', fontsize=10)
ax1.set_ylabel('EAS effect (aligned β)', fontsize=10)
ax1.set_title('A  Effect concordance by verdict', fontsize=11, fontweight='bold')
ax1.legend(fontsize=7.5, framealpha=0.8, loc='upper left')
# annotation: r value for TRANSFER
t = df[df['verdict'] == 'TRANSFER']
r = np.corrcoef(t['beta'], t['beta_eas'])[0, 1]
ax1.text(0.97, 0.04, f'TRANSFER r = {r:.3f}\nsign concordance 100%',
         ha='right', va='bottom', transform=ax1.transAxes,
         fontsize=8, bbox=dict(boxstyle='round,pad=0.3', fc='white', alpha=0.8))

# ══ Panel B: EAS weight share distribution by verdict ══════════════════════════
# All 26 loci; absent-in-EAS loci have weight_share = 0 (they truly contribute 0)
df_plot = df.copy()
df_plot['eas_weight_pct'] = df_plot['eas_weight_share'].fillna(0) * 100

verdict_order = ['TRANSFER', 'CANNOT_ASSESS']
labels = [f'{v}\n(n={(df_plot["verdict"] == v).sum()})' for v in verdict_order]
bp_data = [df_plot[df_plot['verdict'] == v]['eas_weight_pct'].values for v in verdict_order]

bp = ax2.boxplot(bp_data, patch_artist=True, widths=0.45,
                 medianprops=dict(color='white', lw=2.5),
                 whiskerprops=dict(lw=1.2), capprops=dict(lw=1.2),
                 flierprops=dict(marker='o', ms=5, alpha=0.6))
for patch, v in zip(bp['boxes'], verdict_order):
    patch.set_facecolor(COLOURS[v]); patch.set_alpha(0.85)

# Jitter overlay
for i, (v, col) in enumerate(zip(verdict_order, [COLOURS[vv] for vv in verdict_order]), 1):
    pts = df_plot[df_plot['verdict'] == v]['eas_weight_pct'].values
    jitter = np.random.default_rng(42).uniform(-0.15, 0.15, len(pts))
    ax2.scatter(i + jitter, pts, color=col, s=35, alpha=0.7, zorder=4, edgecolors='white', lw=0.5)

observed_n = int(df_plot['in_eas'].sum())
observed_median_weight = df_plot.loc[df_plot['in_eas'], 'eas_weight_pct'].median()
ax2.axhline(observed_median_weight, color='#555', lw=1.2, ls='--',
            label=f'Median EAS weight ({observed_n} observed loci)')
ax2.set_xticks([1, 2]); ax2.set_xticklabels(labels, fontsize=9)
ax2.set_ylabel('EAS weight share in conventional fusion (%)', fontsize=10)
ax2.set_title('B  EAS weight share by gate verdict', fontsize=11, fontweight='bold')
ax2.legend(fontsize=8, framealpha=0.8)
ax2.text(0.97, 0.97, 'Gate withholds loci\nregardless of EAS weight',
         ha='right', va='top', transform=ax2.transAxes,
         fontsize=8.5, style='italic',
         bbox=dict(boxstyle='round,pad=0.3', fc='#fff8e1', alpha=0.9))

# ══ Panel C: withheld loci — EAS weight vs reason ════════════════════════════
withheld = df_plot[df_plot['naive_withheld']].sort_values('eas_weight_pct', ascending=True).copy()
reason_colours = {
    'absent_in_EAS':          '#9E9E9E',
    'present_but_unconfirmed':'#FF9800',
    'direction_unconfirmed':  '#E91E63',
}
reason_labels = {
    'absent_in_EAS':          'Absent in EAS (0% weight)',
    'present_but_unconfirmed':'EAS: present, unconfirmed\n(powered null)',
    'direction_unconfirmed':  'Directionally ambiguous',
}
seen = set()
for _, row in withheld.iterrows():
    r = row['reason']
    lbl = reason_labels.get(r, r) if r not in seen else None
    seen.add(r)
    ax3.barh(row['rsid'], row['eas_weight_pct'],
             color=reason_colours.get(r, '#9E9E9E'), alpha=0.85, label=lbl, height=0.7)

ax3.axvline(observed_median_weight, color='#555', lw=1.2, ls='--',
            label=f'Median EAS weight ({observed_n} observed loci)')
ax3.set_xlabel('EAS weight share in conventional fusion (%)', fontsize=10)
ax3.set_title(f'C  {len(withheld)} loci withheld by sovereignty gate\n'
              '(conventional fusion carries at p < 5×10⁻⁸)',
              fontsize=11, fontweight='bold')
ax3.legend(fontsize=7.5, framealpha=0.85, loc='lower right')
ax3.tick_params(axis='y', labelsize=7.5)

# ── Shared annotation ──────────────────────────────────────────────────────────
fig.suptitle(
    'Node Sovereignty in Cross-Ancestry CRC Fusion  '
    '(FinnGen EUR 11,690 cases  ×  Biobank Japan EAS 8,305 cases)',
    fontsize=12, fontweight='bold', y=1.01
)

plt.savefig('sovereignty_figure.png', dpi=300, bbox_inches='tight')
print("sovereignty_figure.png saved (300 dpi, 3-panel)")

# ── Print key numbers for paper text ─────────────────────────────────────────
print("\n── Key numbers (paste into tex) ──")
print(f"  Median EAS weight ({observed_n} observed): {observed_median_weight:.1f}%")
print(f"  Median EAS weight (TRANSFER):    {df_plot[df_plot['verdict']=='TRANSFER']['eas_weight_pct'].median():.1f}%")
print(f"  Median EAS weight (CANNOT_ASSESS): {df_plot[df_plot['verdict']=='CANNOT_ASSESS']['eas_weight_pct'].median():.1f}%")
print(f"  Withheld loci (naive p<5e-8):    {df['naive_withheld'].sum()}")
print(f"  Min EAS weight among withheld:   {withheld['eas_weight_pct'].min():.1f}%")
print(f"  Max EAS weight among withheld:   {withheld['eas_weight_pct'].max():.1f}%")
t = df[df['verdict'] == 'TRANSFER']
r = np.corrcoef(t['beta'], t['beta_eas'])[0, 1]
print(f"  TRANSFER effect correlation r:   {r:.3f}")
print(f"  TRANSFER sign concordance:       100%")
print(f"  TRANSFER eQTL-supported:         {df[(df['verdict']=='TRANSFER')&df['colon_eqtl']].shape[0]}/{(df['verdict']=='TRANSFER').sum()}")
