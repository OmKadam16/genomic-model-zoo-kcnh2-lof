"""Exploratory: do scores separate ClinVar pathogenic/likely pathogenic from benign/likely benign KCNH2 missense variants?
Honest scores only: out-of-fold p for train/val variants, frozen-model p for test and never-measured variants. Buffer variants excluded (no out-of-sample score)."""
import csv, glob, numpy as np, json
from sklearn.metrics import roc_auc_score
AA="ACDEFGHIKLMNPQRSTVWY"; ix={a:i for i,a in enumerate(AA)}
A3={'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V'}
seq=''.join(l.strip() for l in open('features/KCNH2_Q12809.fasta') if not l.startswith('>'))
rel={(int(r['pos']),r['ref'],r['alt']):r for r in csv.DictReader(open('release/kcnh2_scores.csv'))}
oof={(int(r['pos']),r['ref'],r['alt']):float(r['p_oof']) for r in csv.DictReader(open('results/oof_v3.csv'))}
am={r['protein_variant']:float(r['am_pathogenicity']) for r in csv.DictReader(open('/mnt/user-data/uploads/Downloads/AF-Q12809-F1-aa-substitutions.csv'))}
E=[np.load(f'features/esm/esm1v_t33_650M_UR90S_{i}__logp.npy') for i in range(1,6)]
P={'PLP':{'Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'},'BLB':{'Benign','Likely benign','Benign/Likely benign'}}
rows=[]; skipped=0
for r in csv.DictReader(open('data/kcnh2_clinvar_missense.tsv'),delimiter='\t'):
    lab=1 if r['class'] in P['PLP'] else 0 if r['class'] in P['BLB'] else None
    if lab is None: continue
    try: a,b=A3[r['ref']],A3[r['alt']]
    except KeyError: skipped+=1; continue
    p=int(r['pos'])
    if seq[p-1]!=a or (p,a,b) not in rel: skipped+=1; continue
    split=rel[(p,a,b)]['split']
    if split=='buffer': continue
    ours=oof[(p,a,b)] if split in('train','val') else float(rel[(p,a,b)]['p_abnormal_trafficking'])
    meas=rel[(p,a,b)]['measured_trafficking_pct_wt']
    rows.append(dict(y=lab,split=split,ours=ours,am=am.get(f'{a}{p}{b}',np.nan),esm1v=-np.mean([e[p-1,ix[b]]-e[p-1,ix[a]] for e in E]),assay=-float(meas) if meas!='' else np.nan,review=r['review']))
y=np.array([r['y'] for r in rows]); print(f'ClinVar KCNH2 missense with an honest score: n={len(y)} (pathogenic/likely pathogenic {y.sum()}, benign/likely benign {(1-y).sum()}); skipped {skipped}')
from collections import Counter; print('by split:',dict(Counter(r['split'] for r in rows)))
rng=np.random.default_rng(1); res={}
def auc_ci(v,mask):
    yy=y[mask]; vv=v[mask]; a=roc_auc_score(yy,vv); bs=[]
    for _ in range(2000):
        i=rng.integers(0,len(yy),len(yy))
        if yy[i].min()!=yy[i].max(): bs.append(roc_auc_score(yy[i],vv[i]))
    return a,np.percentile(bs,[2.5,97.5]),len(yy)
for name in ('ours','am','esm1v','assay'):
    v=np.array([r[name] for r in rows],float); m=~np.isnan(v)
    a,ci,n=auc_ci(v,m); res[name]=dict(auroc=float(a),ci95=[float(c) for c in ci],n=int(n),n_benign=int((1-y[m]).sum())); print(f'{name:8s} AUROC {a:.3f}  95% CI [{ci[0]:.3f}, {ci[1]:.3f}]  n={n} (benign {int((1-y[m]).sum())})')
# same variants for all three predictors, so the comparison is paired
m=~np.isnan(np.array([r['am'] for r in rows]))
for name in ('ours','am','esm1v'):
    v=np.array([r[name] for r in rows],float); print(f'  common set n={m.sum()}: {name:6s} AUROC {roc_auc_score(y[m],v[m]):.3f}')
json.dump(res,open('results/clinvar_concordance.json','w'),indent=1)
