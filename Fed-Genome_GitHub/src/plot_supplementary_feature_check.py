"""Reproduce the feature comparison for Supplementary Figure S1."""
import numpy as np
import pandas as pd
import learned_gate_experiment_v3 as exp

raw = pd.read_csv(exp.INPUT)
data = exp.add_features(raw.loc[raw.evaluable])
loci = data.loc[data.recv_concordant]
saved = pd.read_csv(exp.OUT / 'fold_rules_v3.csv')
pred = pd.read_csv(exp.OUT / 'oof_predictions_v3.csv')
pred = pred.loc[pred.recv_concordant]
assert len(loci) == len(pred) == 109 and set(pred.decision_id) == set(loci.decision_id)
assert (pred.p_only_selected_verdict == pred.shallow_selected_verdict).all()
counts = np.zeros((len(exp.FEATURE_SPECS), len(exp.BUDGETS)), dtype=int)
supported = np.zeros_like(counts)
alone = 0
for chrom in range(1, 23):
    train = loci.loc[loci.chr != str(chrom)]
    weights = np.ones(len(train))
    for j, budget in enumerate(exp.BUDGETS):
        rules = [exp.fit_budget_rule(train, weights, {k: op}, budget)
                 for k, op in exp.FEATURE_SPECS.items()]
        def rank(r):
            n, t = r['train_admitted_weight'], r['train_confirmed_weight']
            return abs(n - budget * len(train)), -t, n - t
        winner = min(rules, key=rank)
        matched = saved.loc[(saved.held_chr == chrom) & (saved.coverage_budget == budget)]
        assert len(matched) == 2 and set(matched.model) == {'p_only', 'shallow'}
        assert (matched.feature == winner['feature']).all() and winner['feature'] == 'recv_logp'
        for key in ['threshold', 'train_weight', 'train_admitted_weight', 'train_confirmed_weight']:
            np.testing.assert_allclose(matched[key], winner[key], rtol=1e-10)
        ties = np.array([rank(r) == rank(winner) for r in rules])
        alone += int(ties.sum() == 1)
        counts[:, j] += ties
        supported[:, j] += np.array([int(r['train_confirmed_weight']) for r in rules])
print(counts, counts.sum(axis=1), 'sole first:', alone)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

labels = {
    'recv_logp': r'BBJ $-\log_{10} p$',
    'recv_abs_z': r'BBJ $|z|$',
    'recv_maf': 'BBJ minor allele frequency',
    'recv_info': 'BBJ imputation quality',
    'src_logp': r'FinnGen $-\log_{10} p$',
    'src_abs_beta': r'FinnGen $|\beta|$',
    'se_ratio_recv_src': 'BBJ / FinnGen SE ratio',
    'maf_divergence': 'Allele frequency divergence',
}
fig, ax = plt.subplots(figsize=(7.35, 3.32))
fig.subplots_adjust(left=.36, right=.855, top=.815, bottom=.02)
palette = LinearSegmentedColormap.from_list('support', ['#f4f8fa', '#b5deda', '#397f89', '#123a59'])
means = supported / 22
ax.imshow(means, cmap=palette, vmin=0, vmax=21, aspect='auto')
ax.set_yticks(range(8), [labels[k] for k in exp.FEATURE_SPECS])
ax.set_xticks(range(4), [f'{v:.0%}' for v in exp.BUDGETS])
ax.xaxis.tick_top()
ax.tick_params(length=0, pad=6, colors='#172e42', labelsize=10)
ax.set_title('Target admission rate in training', fontsize=11, weight='bold',
             pad=25, color='#153550')
ax.text(4.1, -.79, 'Top rank', ha='center', va='center', color='#153550', weight='bold')
for i in range(8):
    for j in range(4):
        ax.text(j, i, f'{means[i,j]:.1f}', ha='center', va='center',
                color='white' if means[i,j] >= 12 else '#132f45', fontsize=10)
    ax.text(4.1, i, f'{counts[i].sum()}/88', ha='center', va='center',
            color='#123a59' if counts[i].sum() else '#566b76',
            weight='bold' if counts[i].sum() else 'normal')
for edge in np.arange(.5, 7, 1):
    ax.axhline(edge, lw=1.6, color='white')
for edge in np.arange(.5, 3, 1):
    ax.axvline(edge, lw=1.6, color='white')
ax.spines[:].set_visible(False)
matplotlib.rcParams['pdf.fonttype'] = 42
fig.savefig(exp.HERE / 'fig_feature_check.pdf', bbox_inches='tight', pad_inches=.04)
