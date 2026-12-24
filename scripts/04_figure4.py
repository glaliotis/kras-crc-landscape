"""Draw Figure 4: response rates by regimen and hazard ratios of the randomized trials."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
plt.rcParams.update({'font.family':'Liberation Sans','font.size':7.5,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.linewidth':.6,'axes.edgecolor':'#52514e','xtick.labelsize':7,'xtick.major.width':.6})
B,O,A_,INK,MU='#2a78d6','#eb6834','#1baf7a','#0b0b0b','#52514e'

number = lambda x: float(x) if x else None
rows, group = [], None
for x in csv.DictReader(open(ROOT / 'data' / 'figure4_response_rates.csv', encoding='utf-8')):
    if x['group'] != group:
        group = x['group']
        rows.append(('h', group, A_ if 'chemotherapy' in group else O if 'antibody' in group else B))
    rows.append((x['regimen'], x['trial'], int(x['n']), float(x['orr_percent']), number(x['ci_low']), number(x['ci_high']),
                 x['median_pfs_months'], ('R' if x['randomized_arm'] == 'yes' else '') + ('C' if x['source_type'] == 'congress abstract' else '')))
HR, last = [], None
for x in csv.DictReader(open(ROOT / 'data' / 'figure4_hazard_ratios.csv', encoding='utf-8')):
    HR.append(('' if x['trial'] == last else x['trial'], x['endpoint'], x['medians_months'], float(x['hr']), float(x['ci_low']),
               float(x['ci_high']), x['p'], 'C' if x['source_type'] == 'congress abstract' else 'P'))
    last = x['trial']
fig=plt.figure(figsize=(7.0,7.3)); W=.255; X=lambda v:{-1.42:.008,-.72:.268,-.02:.512,-.36:.405,1.13:.858,1.31:.963}.get(v,v); FX=lambda v:(X(v)-.53)/W; ax=fig.add_axes([.53,.36,W,.595]); y=0; col=B
T=lambda x,y,s,**k: ax.text(FX(x),y,s,transform=ax.get_yaxis_transform(),va='center',**k)
for r in rows:
    if r[0]=='h': 
        col=r[2]; y+=.35 if y else 0; T(-1.42,y,r[1],fontweight='bold',color={B:'#1f5fae',O:'#b8481b',A_:'#0f7a53'}[col],fontsize=7.5); y+=1; continue
    reg,tr,n,o,lo,hi,pfs,st=r
    T(-1.42,y,reg,fontsize=7); T(-.72,y,tr,fontsize=7,color=MU); T(-.02,y,str(n),fontsize=7,ha='right')
    if lo is not None: ax.plot([lo,hi],[y,y],color=col,lw=1.1)
    ax.plot(o,y,'D' if 'R' in st else 'o',color=col,mfc='white' if 'C' in st else col,ms=4.8,mew=1.1)
    T(1.13,y,f'{o:g}'+('' if lo is None else f' ({lo:g}–{hi:g})'),fontsize=7,ha='center'); T(1.31,y,pfs,fontsize=7,ha='center'); y+=1
for x,s,h in((-1.42,'Regimen','left'),(-.72,'Trial','left'),(-.02,'n','right'),(1.13,'ORR, % (95% CI)','center'),(1.31,'mPFS, mo','center')): T(x,-1.05,s,fontsize=7,fontweight='bold',ha=h)
ax.set_ylim(y-.4,-1.6); ax.set_xlim(0,85); ax.set_yticks([]); ax.set_xticks([0,20,40,60,80]); ax.grid(axis='x',color='#e1e0d9',lw=.5); ax.set_axisbelow(True); ax.set_xlabel('Objective response rate, % (95% CI)',fontsize=7.5)
from matplotlib.lines import Line2D
fig.legend([Line2D([],[],marker='o',lw=0,color=INK,ms=4.8),Line2D([],[],marker='D',lw=0,color=INK,ms=4.8),Line2D([],[],marker='o',lw=0,color=INK,mfc='white',ms=4.8)],['Single-arm or non-randomized cohort','Arm of a randomized phase 3 trial','Open symbol: congress abstract only'],ncols=3,frameon=False,fontsize=7,loc='center',bbox_to_anchor=(.5,.298),columnspacing=1.6,handletextpad=.3)
fig.text(.008,.978,'A',fontsize=10.5,fontweight='bold'); fig.text(.032,.98,'Objective response rate by regimen (not a head-to-head comparison)',fontsize=7.5,color=MU)
# B
bx=fig.add_axes([.53,.055,W,.175]); H=HR
U=lambda x,y,s,**k: bx.text(FX(x),y,s,transform=bx.get_yaxis_transform(),va='center',fontsize=7,**k)
sub={0:'sotorasib 960 mg + panitumumab',2:'adagrasib + cetuximab'}; sub2={0:'vs trifluridine–tipiracil or regorafenib; n = 107',2:'vs FOLFIRI or mFOLFOX6 ± anti-VEGF therapy; n = 461'}
for i,(t,e,m,h,l,u,p,s) in enumerate(H):
    if t: U(-1.42,i,t+' ('+sub[i]+')',fontweight='bold'); U(-1.42,i+.62,sub2[i],color=MU)
    U(-.36,i,e,ha='right'); U(-.02,i,m,ha='right'); bx.plot([l,u],[i,i],color=O,lw=1.2); bx.plot(h,i,'D',color=O,mfc='white' if s=='C' else O,ms=5,mew=1.1); U(1.13,i,f'{h:.2f} ({l:.2f}–{u:.2f})',ha='center'); U(1.31,i,p,ha='center')
bx.axvline(1,color=MU,lw=.7,ls=(0,(3,2))); bx.set_xscale('log'); bx.set_xlim(.25,1.6); bx.set_xticks([.25,.5,1,1.5],['0.25','0.5','1','1.5']); bx.minorticks_off(); bx.set_yticks([]); bx.set_ylim(3.8,-1.2); bx.set_xlabel('Hazard ratio (<1 favors KRAS-targeted arm)',fontsize=7.5)
for x,s,h in((-1.42,'Randomized phase 3 trial','left'),(-.36,'Endpoint','right'),(-.02,'Median, mo','right'),(1.13,'HR (95% CI)','center'),(1.31,'P','center')): U(x,-.85,s,fontweight='bold',ha=h)
fig.text(.008,.255,'B',fontsize=10.5,fontweight='bold'); fig.text(.032,.257,'Randomized evidence in KRAS G12C-mutated metastatic CRC',fontsize=7.5,color=MU)
OUT=ROOT/'figures'; OUT.mkdir(exist_ok=True)
fig.savefig(OUT/'Figure 4.pdf'); fig.savefig(OUT/'Figure 4.png',dpi=600)
