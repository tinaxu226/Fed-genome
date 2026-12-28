"""Export only derived summaries and categorical decisions. Never copy original GWAS files."""
from pathlib import Path
import csv, json, math
from collections import Counter
base=Path('derived')
base.mkdir(parents=True,exist_ok=True)
def read(src):
    with open(src,encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def write(target,headers,rows):
    with (base/target).open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f);w.writerow(headers.split());w.writerows(rows)
gate=read('crc_sovereignty_gate_loci.csv')
fusion=[x for x in gate if x['naive_carries']=='True']
miss=[x for x in fusion if x['verdict']=='CANNOT_ASSESS']
def proxy(rows):
    return sum(2*float(x['af_alt'])*(1-float(x['af_alt']))*float(x['beta'])**2 for x in rows)
share=100*proxy(miss)/proxy(fusion)
assert (len(gate),len(fusion),len(miss),round(share,1))==(26,23,11,43.8)
root='learned_gate_results_v3/'
cut=10**-float(next(r for r in read(root+'full_data_candidate_rules_v3.csv') if r['model']=='p_only')['threshold'])
def cal(x):
    return 'TRANSFER' if x['verdict']=='TRANSFER' and float(x['p_eas'])<=cut else 'CANNOT_ASSESS'
assert sum(cal(x)=='TRANSFER' for x in gate)==10
write('lead_decisions.csv','locus conventional_carries specified calibrated_full',[(x['rsid'],x['naive_carries'],x['verdict'],cal(x)) for x in gate])
oof=[x for x in read(root+'oof_predictions_v3.csv') if x['recv_concordant']=='True']
assert len(oof)==109 and all(x['p_only_selected_verdict']==x['shallow_selected_verdict'] for x in oof)
write('held_out.csv','locus held_out_chromosome TPMI_support specified calibrated',[(r['rsid'],r['chr'],r['outcome3']=='confirmed',r['fixed_verdict'],r['p_only_selected_verdict']) for r in oof])
cnt=Counter((r['fixed_verdict'],r['p_only_selected_verdict'],r['outcome3']=='confirmed') for r in oof)
rows=[]
for a in ['TRANSFER','CANNOT_ASSESS']:
    for b in ['TRANSFER','CANNOT_ASSESS']:
        rows.append([a,b,cnt[a,b,True],cnt[a,b,False]])
assert [r[2:] for r in rows]==[[19,9],[1,9],[0,0],[3,68]]
write('table_1.csv','specified calibrated with_TPMI_support without_TPMI_support',rows)
folds=[r for r in read(root+'fold_rules_v3.csv') if r['model']=='p_only' and r['selected_operating_point']=='True']
assert len(folds)==22
write('thresholds.csv','held_out_chromosome target_rate BBJ_p_threshold',[(x['held_chr'],x['coverage_budget'],10**-float(x['threshold'])) for x in folds]+[('none',float(next(r for r in read(root+'full_data_candidate_rules_v3.csv') if r['model']=='p_only')['coverage_budget']),cut)])
federation=read('crc_four_node_gate.csv')
# The current BBJ call comes from the rematched 26-lead table, never the legacy Pan extract.
bbj={r['rsid']:r['verdict'] for r in gate}
for r in federation:
    r['verdict']=bbj[r['rsid']]
    k=sum(r[c]=='REJECT' for c in ['verdict','csa_verdict','afr_verdict'])
    assert r['shared_status_4node']==('WITHHOLD' if k>=2 else 'FLAG' if k else 'RETAIN')
federation.sort(key=lambda r:(int(r['chr']),int(r['pos'])))
assert len(federation)==22
write('table_2B.csv','locus BBJ CSA AFR shared_action',[(x['rsid'],x['verdict'],x['csa_verdict'],x['afr_verdict'],x['shared_status_4node']) for x in federation])
cols="threshold BBJ TPMI CSA AFR"
write('figure_5.csv',cols,[[r[k] for k in cols.split()] for r in read('paper_assets_v3/receiver_sensitivity_counts.csv')])
with open('paper_assets_v3/audit_flags_4cohort.json',encoding='utf8') as f:
    audit=json.load(f)['flags']
write('audit.csv','locus flag source_to_receiver_ratio',[(r['rsid'],r['code'],r['detail'].get('source_weight_overshoot','')) for r in audit])
per=next(r for r in read(root+'permutation_summary_v3.csv') if r['model']=='p_only')
write('calibration_checks.csv','permutations observed_balanced_accuracy permutation_p heldout_disagreements',[(250,per['observed_balanced_accuracy'],per['permutation_p'],0)])
write('fusion_summary.csv','lead_loci conventional_carries without_BBJ_support proxy_share_percent',[(len(gate),len(fusion),len(miss),round(share,1))])
print('checked',share,cut,len(folds))

r=read('learning_set.csv')
assert len(r)==898
assert [sum(i[k]=='True' for i in r) for k in ('recv_found','recv_usable','evaluable')]==[206,181,174]
write('cohort_flow.csv','step count',[(key,n) for key,n in zip(['candidates','BBJ_found','BBJ_usable','joint_evaluable','concordant'],[len(r),206,181,174,len(oof)])])
allrows=read(root+'oof_predictions_v3.csv')
opp=[x for x in allrows if x['recv_concordant']=='False']
assert len(opp)==65 and sum(x['fixed_verdict']=='REJECT' for x in opp)==2
assert all(x['fixed_verdict']==x['p_only_selected_verdict'] for x in opp)
assert len(folds)==22 and len({x['held_chr'] for x in folds})==22
flex=[x for x in read(root+'fold_rules_v3.csv') if x['model']=='shallow']
assert len(flex)==88 and all(x['feature']=='recv_logp' for x in flex)
write('feature_check.csv','held_out_chromosome budget selected_feature',[(x['held_chr'],x['coverage_budget'],x['feature']) for x in flex])
write('table_2A.csv','TRANSFER CANNOT_ASSESS REJECT shared_action',
      [(t,3-t-k,k,'WITHHOLD' if k>=2 else 'FLAG' if k else 'RETAIN') for k in range(4) for t in range(3-k,-1,-1)])
