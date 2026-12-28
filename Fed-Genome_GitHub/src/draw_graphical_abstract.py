"""Render from the adjacent derived tables; run with python draw_graphical_abstract.py [outfile.pdf]."""
from pathlib import Path
import sys, csv
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
mpl.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans'})
root=Path(__file__).resolve().parent
root = Path(sys.argv[2]) if len(sys.argv)>2 else root.parent / 'data'
def data(name):
    with (root/(name+'.csv')).open(encoding='utf8') as f:return list(csv.DictReader(f))
leads=[x for x in data('lead_decisions') if x['conventional_carries']=='True']
n=sum(x['specified']=='TRANSFER' for x in leads)
share=data('fusion_summary')[0]['proxy_share_percent']
out=data('held_out')
conflict,=[r for r in data('table_2B') if r['shared_action']=='WITHHOLD']
audit=data('audit')
fig=plt.figure(figsize=(16,6.4))
a=fig.add_axes((0,0,1,1),xlim=(0,1600),ylim=(640,0))
a.set_axis_off()
ink='#112F45';teal='#007268';warm='#B64725';mute='#456175'
def bar(x,y,w,h,col):a.add_patch(Rectangle((x,y),w,h,color=col,lw=0))
def t(x,y,s,size=17,c=ink,b=False,ha='left'):a.text(x,y,s,fontsize=size,color=c,fontweight='bold' if b else 'normal',va='center',ha=ha)
bar(0,0,1600,115,ink)
t(38,40,'Fed-Genome   /   Which European effects can enter another population’s PRS?',25,'white',True)
t(39,85,'Cross-ancestry polygenic risk scores (PRS) for colorectal cancer',18,'#C2E8E5')
for x in (523,1080):bar(x,144,2,316,'#CBDBE0')
for x,s in [(38,'01   Check local evidence'),(553,'02   Calibrate admission'),(1110,'03   Decide on sharing')]:t(x,165,s,20,ink,True)
t(38,215,f'Conventional fusion: {len(leads)} loci',18)
for i in range(len(leads)):bar(39+(i%12)*37,254+int(i/12)*37,30,30,teal if i<n else warm)
t(38,362,f'{n} met Biobank Japan (BBJ) criteria.',16,teal,True)
t(38,403,f'{len(leads)-n} lacked sufficient BBJ support:',16,warm,True)
t(38,440,f'{share}% of the source-score variance proxy.',15)
t(553,215,f'BBJ admissions across {len(out)} held-out loci',17)
for y,key in [(255,'specified'),(322,'calibrated')]:
    row=[r for r in out if r[key]=='TRANSFER']
    k=sum(r['TPMI_support']=='True' for r in row)
    t(553,y+21,key.title(),16)
    for x,m,c in ((694,k,teal),(694+k*8,len(row)-k,warm)):
        bar(x,y,m*8,42,c);t(x+m*4,y+21,str(m),17,'white',True,'center')
    t(1013,y+21,str(len(row)),17,ink,True)
for y,c,s in [(403,teal,'With TPMI support'),(440,warm,'Without TPMI support')]:
    bar(554,y-10,20,20,c);t(588,y,s,16)
t(1110,215,'European effect at '+conflict['locus'],17)
for i,(k,s) in enumerate([('BBJ','Japan'),('CSA','South Asian'),('AFR','African')]):
    y=272+i*48;v=conflict[k]
    t(1110,y,s,17);t(1552,y,v,17,teal if v=='TRANSFER' else warm,True,'right')
t(1110,421,'Two matching rejections stop',16,ink,True)
t(1110,453,'federation-wide sharing.',16,ink,True)
bar(0,493,1600,147,'#E5F3F1')
t(39,537,'Post-gate audit procedure flags findings for further human review.',21,teal,True)
assert sum(x['flag']=='effect_magnitude_mismatch' for x in audit)==3
assert any(x['locus']==conflict['locus'] and x['flag']=='corroboration_not_independent' for x in audit)
t(39,592,'Review scoring weights at three admitted loci and the shared Pan-UK Biobank source of the two rejections.',18)
fig.savefig(sys.argv[1] if len(sys.argv)>1 else 'Graphical_Abstract.pdf')
print(mpl.__version__)
