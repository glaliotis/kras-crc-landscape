"""Draw Figure 2: KRAS spectrum, codons, frequency by cohort and co-mutation."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

from kras_cohorts import (LABELS, ROOT, SELECTED, associations, codon_counts, load_samples,
                          populations, to_patients, variant_counts, wilson as w)

patients = to_patients(load_samples())
pops = populations(patients)
P8, MSS = pops['8 unselected cohorts'], pops['MSS and TMB <10 mutations/Mb']

plt.rcParams.update({'font.family':'Liberation Sans','font.size':7.5,'axes.labelsize':7.5,'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':7,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'axes.edgecolor':'#52514e','xtick.color':'#52514e','ytick.color':'#0b0b0b','xtick.major.width':.6,'ytick.major.width':.6})
B,O,A_,RD,MU,INK='#2a78d6','#eb6834','#1baf7a','#e34948','#898781','#0b0b0b'
fig=plt.figure(figsize=(7.0,6.9)); gs=GridSpec(2,2,figure=fig,height_ratios=[1.12,1],width_ratios=[1,1],hspace=.36,wspace=.52,left=.128,right=.975,top=.955,bottom=.075)
def L(ax,l,t,dx=-.2): 
    ax.text(dx,1.045,l,transform=ax.transAxes,fontsize=10.5,fontweight='bold',va='bottom'); ax.set_title(t,loc='left',fontsize=7.5,color='#52514e',pad=6)
nk,c=variant_counts(P8); N=len(P8)
# A
ax=fig.add_subplot(gs[0,0]); vs=[v for v,_ in sorted(c.items(),key=lambda x:(-x[1],x[0])) if c[v]>=6]
col=lambda v:O if v=='G12C' else (A_ if v[:4] in('A146','K117') else B)
for i,v in enumerate(vs):
    m,a,b=w(c[v],nk); ax.barh(i,m,color=col(v),height=.68); ax.plot([a,b],[i,i],color=INK,lw=.7)
    ax.text(b+.7,i,f'{m:.1f} ({c[v]})',va='center',fontsize=7)
ax.set_yticks(range(len(vs)),vs); ax.set_ylim(len(vs)-.4,-.6); ax.set_xlim(0,42); ax.set_xlabel(f'Patients with KRAS-mutant CRC, % (n = {nk})')
h=[plt.Rectangle((0,0),1,1,color=x) for x in(O,A_,B)]; ax.legend(h,['G12C (approved targeted regimen)','Exon 4 (A146, K117)','Other variants'],frameon=False,loc='lower right',bbox_to_anchor=(1.03,.05),handlelength=1)
L(ax,'A','KRAS variant spectrum, % (number of patients)')
# B
ax=fig.add_subplot(gs[0,1]); cd=codon_counts(P8)
labs=list(cd); vals=list(cd.values())
for i,(l,v) in enumerate(zip(labs,vals)):
    m,a,b=w(v,nk); m2,a2,b2=w(v,N)
    ax.barh(i-.19,m,height=.34,color=B); ax.plot([a,b],[i-.19]*2,color=INK,lw=.7); ax.barh(i+.19,m2,height=.34,color='#b7b5ad'); ax.plot([a2,b2],[i+.19]*2,color=INK,lw=.7)
    ax.text(b+1.2,i-.19,f'{m:.1f}',va='center',fontsize=7); ax.text(b2+1.2,i+.19,f'{m2:.1f}',va='center',fontsize=7)
ax.set_yticks(range(6),labs); ax.set_ylim(5.6,-.6); ax.set_xlim(0,76); ax.set_xlabel('Patients, %')
ax.legend([plt.Rectangle((0,0),1,1,color=x) for x in(B,'#b7b5ad')],[f'Of KRAS-mutant CRC (n = {nk})',f'Of all sequenced CRC (n = {N:,})'],frameon=False,loc='lower right',handlelength=1)
L(ax,'B','Mutated codon, by denominator',-.3)
# C
ax=fig.add_subplot(gs[1,0]); r=[]
nm={s:l.replace(' (Firehose Legacy)','') for s,l in LABELS.items() if s not in SELECTED}
for s,l in nm.items(): x=P8[P8.study==s]; r.append((l,int(x['mut KRAS'].sum()),len(x)))
r.sort(key=lambda t:t[1]/t[2]); r.append(('Pooled',int(P8['mut KRAS'].sum()),N))
for i,(l,kk,n) in enumerate(r):
    m,a,b=w(kk,n); cc=INK if l=='Pooled' else B; ax.plot([a,b],[i,i],color=cc,lw=1); ax.plot(m,i,'D' if l=='Pooled' else 'o',color=cc,ms=5 if l=='Pooled' else 4.5); ax.text(70.5,i,f'{kk}/{n:,}',va='center',ha='left',fontsize=7)
ax.axhline(len(r)-1.5,color='#c3c2b7',lw=.6); ax.set_yticks(range(len(r)),[x[0] for x in r]); ax.set_ylim(len(r)-.4,-.6); ax.set_xlim(10,70); ax.set_xticks([10,20,30,40,50,60,70]); ax.grid(axis='x',color='#e1e0d9',lw=.5); ax.set_axisbelow(True); ax.set_xlabel('Patients with a KRAS mutation, % (95% CI)')
L(ax,'C','KRAS mutation frequency by cohort',-.2)
# D
ax=fig.add_subplot(gs[1,1]); t1=associations(P8,patients).set_index('gene'); t2=associations(MSS,patients).set_index('gene'); g=['APC','PIK3CA','SMAD4','PTEN','TP53','AKT1','KEAP1','STK11','AKT2','AKT3','NRAS','BRAF V600E']
LO=-8.2
def mk(i,r,q,c,dy,mfc):
    lo=max(r.ci_low,LO); ax.plot([lo,min(r.ci_high,6)],[i+dy]*2,color=c,lw=1); 
    if r.ci_low<LO: ax.plot(LO,i+dy,'<',color=c,ms=3.5)
    ax.plot(r.log2_or,i+dy,'o' if dy<0 else 's',color=c,ms=4.2,mfc=mfc if q>=.05 else c)
for i,x in enumerate(g): mk(i,t1.loc[x],t1.loc[x].q,B,-.17,'white'); mk(i,t2.loc[x],t2.loc[x].q,O,.17,'white')
ax.axvline(0,color='#52514e',lw=.7,ls=(0,(3,2))); ax.set_yticks(range(len(g)),g); [z.set_style('italic') for z in ax.get_yticklabels()]; ax.set_ylim(len(g)-.4,-.6); ax.set_xlim(-8.6,6.1); ax.set_xticks([-8,-6,-4,-2,0,2,4,6],['−8','−6','−4','−2','0','2','4','6']); ax.grid(axis='x',color='#e1e0d9',lw=.5); ax.set_axisbelow(True)
ax.set_xlabel('log$_2$ odds ratio with KRAS mutation (95% CI)'); 
from matplotlib.lines import Line2D
ax.legend([Line2D([],[],marker='o',color=B,ms=4.2,lw=1),Line2D([],[],marker='s',color=O,ms=4.2,lw=1),Line2D([],[],marker='o',color=INK,mfc='white',ms=4.2,lw=0)],[f'All ({N:,} patients)',f'MSS, TMB <10 ({len(MSS):,})','Open: $q$ ≥ 0.05'],frameon=False,loc='upper left',bbox_to_anchor=(-.02,1.0),handlelength=1.3,labelspacing=.3)
L(ax,'D','Co-occurrence with KRAS mutation',-.3)
OUT=ROOT/'figures'; OUT.mkdir(exist_ok=True)
fig.savefig(OUT/'Figure 2.pdf'); fig.savefig(OUT/'Figure 2.png',dpi=600)
