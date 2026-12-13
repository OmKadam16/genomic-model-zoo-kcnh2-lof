"""Figures for the model card, drawn only from results/*.json and release/kcnh2_scores.csv (test rows)."""
import json, csv, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
BLUE,ORANGE,GREY,INK,SUB='#257de0','#f47230','#9c9c9c','#191919','#666666'
plt.rcParams.update({'font.size':10,'axes.edgecolor':'#cccccc','axes.labelcolor':SUB,'xtick.color':SUB,'ytick.color':SUB,'text.color':INK,
                     'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':140})
T=json.load(open('results/test_results.json')); P=json.load(open('results/pas_holdout.json')); B=json.load(open('results/posthoc_baselines.json'))
O='docs/figures/'
# 1 AUROC vs baselines (test set)
names=['THIS MODEL (frozen)','AlphaMissense','ESM-1v (5-model mean LLR, zero-shot)','ESM-2 3B (LLR, zero-shot)','ESM-2 650M (LLR, zero-shot)','BLOSUM62 (negated)','Hydrophobicity change (|delta|)']
lab=['This\nmodel','Alpha-\nMissense','ESM-1v\nzero-shot','ESM-2 3B\nzero-shot','ESM-2 650M\nzero-shot','BLOSUM62','Hydro-\nphobicity']
col=[BLUE,ORANGE]+[GREY]*5
fig,ax=plt.subplots(1,2,figsize=(12,4.3),gridspec_kw={'width_ratios':[1.1,1]})
a=ax[0]; v=[B[n]['auroc'] for n in names]; a.bar(range(7),v,color=col,width=.62)
for i,x in enumerate(v): a.text(i,x+.01,f'{x:.3f}',ha='center',fontsize=9)
a.set_xticks(range(7)); a.set_xticklabels(lab,fontsize=7); a.set_ylim(.4,.92); a.set_ylabel('AUROC, abnormal trafficking (<58% WT)')
a.set_title(f'Locked test: {T["n_test"]:,} variants, {T["n_blocks"]} unseen residue blocks',fontsize=10,loc='left',color=INK)
b=ax[1]; rows=names[1:]; y=np.arange(len(rows))[::-1]
for yi,n in zip(y,rows):
    d=B[n]['model_minus']; lo,hi=B[n]['ci95']; c=ORANGE if n=='AlphaMissense' else GREY
    b.plot([lo,hi],[yi,yi],color=c,lw=2); b.plot(d,yi,'o',color=c,ms=7,mec='white',mew=1.5)
b.axvline(0,color='#999',lw=1); b.set_yticks(y); b.set_yticklabels(['AlphaMissense (pre-registered)','ESM-1v zero-shot','ESM-2 3B zero-shot','ESM-2 650M zero-shot','BLOSUM62','Hydrophobicity change'],fontsize=8)
b.set_xlabel('This model minus predictor (AUROC), block-bootstrap 95% CI'); b.set_xscale('symlog',linthresh=.1); b.set_xticks([0,.05,.1,.2,.3]); b.set_xticklabels(['0','.05','.1','.2','.3'])
b.set_title('Difference; every CI sits above zero',fontsize=10,loc='left',color=INK)
fig.text(.01,.01,'Orange = the pre-registered comparison (win, CI lower bound +0.002). Grey = post-hoc, not pre-registered. We trained on this assay and the baselines did not, so the comparison favours us.',fontsize=7.5,color=SUB)
fig.tight_layout(rect=[0,.04,1,1]); fig.savefig(O+'auroc_vs_baselines.png'); plt.close()
# 2 reliability on test
p=[];y=[]
for r in csv.DictReader(open('release/kcnh2_scores.csv')):
    if r['split']=='test': p.append(float(r['p_abnormal_trafficking'])); y.append(float(r['measured_trafficking_pct_wt'])<58)
p=np.array(p);y=np.array(y,float); assert len(p)==T['n_test'] and abs(y.mean()-T['abnormal_rate'])<1e-9
edges=[0,.05,.1,.15,.2,.3,.4,.5,.6,.7,.8,.9,1.0001]; fig,ax=plt.subplots(1,2,figsize=(10,4.2),gridspec_kw={'width_ratios':[1.2,1]})
a=ax[0]; a.plot([0,1],[0,1],color='#bbb',lw=1,ls='--')
for lo,hi in zip(edges[:-1],edges[1:]):
    m=(p>=lo)&(p<hi); n=m.sum()
    if n<15: continue
    q=y[m].mean(); z=1.96; c=(q+z*z/2/n)/(1+z*z/n); h=z*np.sqrt(q*(1-q)/n+z*z/4/n/n)/(1+z*z/n)
    a.plot([p[m].mean()]*2,[c-h,c+h],color=BLUE,lw=1.5); a.plot(p[m].mean(),q,'o',color=BLUE,ms=6,mec='white',mew=1.2)
a.set_xlabel('Predicted probability of abnormal trafficking'); a.set_ylabel('Observed fraction abnormal'); a.set_xlim(0,1); a.set_ylim(0,1)
c=T['calibration']; a.set_title(f'Reliability on locked test (bins with n>=15, Wilson 95%)',fontsize=10,loc='left',color=INK)
a.text(.52,.08,f'slope {c["model"]["slope"]:.2f} (bar 0.85-1.15: MISSED)\nECE {c["model"]["ece"]:.3f} (bar <=0.05: pass)\nBrier {c["model"]["brier"]:.3f} vs AlphaMissense recal. {c["alphamissense_recalibrated"]["brier"]:.3f}',fontsize=8,color=INK)
b=ax[1]; b.hist(p,bins=40,color=GREY); b.set_yscale('log'); b.set_xlabel('Predicted probability'); b.set_ylabel('Variants (log)'); b.set_title('Most test variants score low',fontsize=10,loc='left',color=INK)
fig.tight_layout(); fig.savefig(O+'calibration_test.png'); plt.close()
# 3 evidence categories
cats=T['categories']; fig,a=plt.subplots(figsize=(8,3.8)); cc=['#b33c00','#e0652a',ORANGE,GREY,'#6fa3d9',BLUE]
for i,k in enumerate(cats):
    a.barh(i,k['observed_abnormal_rate'],color=cc[i],height=.6); a.text(k['observed_abnormal_rate']+.01,i,f"{k['observed_abnormal_rate']:.0%}  (n={k['n']:,})",va='center',fontsize=9)
a.set_yticks(range(len(cats))); a.set_yticklabels([k['name'] for k in cats],fontsize=8.5); a.invert_yaxis(); a.set_xlim(0,1.15)
a.set_xlabel('Observed fraction abnormal on the locked test'); a.set_title('What each evidence category meant on held-out variants (descriptive)',fontsize=10,loc='left',color=INK)
fig.tight_layout(); fig.savefig(O+'evidence_categories.png'); plt.close()
# 4 ranking holds, calibration does not transfer
fig,ax=plt.subplots(1,2,figsize=(10,4)); a=ax[0]
sets=[('Locked test\n(all, n=4,394)',T['auroc_model'],T['auroc_alphamissense']),('Locked test\nlow-noise (n=2,433)',T['lownoise']['auroc_model'],T['lownoise']['auroc_alphamissense']),('PAS domain\nheld out (n=2,256)',P['auroc_model'],P['auroc_alphamissense'])]
for i,(l,m,am) in enumerate(sets):
    a.bar(i-.19,m,.36,color=BLUE,label='This model' if i==0 else None); a.bar(i+.19,am,.36,color=ORANGE,label='AlphaMissense' if i==0 else None)
    a.text(i-.19,m+.01,f'{m:.3f}',ha='center',fontsize=8.5); a.text(i+.19,am+.01,f'{am:.3f}',ha='center',fontsize=8.5)
a.set_xticks(range(3)); a.set_xticklabels([s[0] for s in sets],fontsize=8.5); a.set_ylim(.5,1); a.set_ylabel('AUROC'); a.legend(frameon=False,fontsize=8.5,loc='upper left'); a.set_title('Ranking holds in an unseen domain',fontsize=10,loc='left',color=INK)
b=ax[1]; lab2=['Slope (ideal 1)','ECE (lower better)']; tv=[c['model']['slope'],c['model']['ece']]; pv=[P['model_slope'],P['model_ece']]
for i in range(2):
    b.bar(i-.19,tv[i],.36,color=BLUE,label='Locked test' if i==0 else None); b.bar(i+.19,pv[i],.36,color='#6fa3d9',hatch='///',edgecolor='white',label='PAS held out' if i==0 else None)
    b.text(i-.19,tv[i]+.03,f'{tv[i]:.2f}',ha='center',fontsize=9); b.text(i+.19,pv[i]+.03,f'{pv[i]:.2f}',ha='center',fontsize=9)
b.axhline(1,color='#bbb',lw=1,ls='--'); b.set_xticks(range(2)); b.set_xticklabels(lab2); b.legend(frameon=False,fontsize=8.5); b.set_title('...but calibration does not transfer',fontsize=10,loc='left',color=INK)
fig.tight_layout(); fig.savefig(O+'unseen_domain.png'); plt.close(); print('ok')
