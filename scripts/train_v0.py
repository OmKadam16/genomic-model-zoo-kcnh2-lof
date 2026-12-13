"""First supervised KCNH2 model. Train blocks only for fitting/CV; validation reported once. NEVER opens test rows."""
import numpy as np, csv, re, glob, sys
from sklearn.decomposition import PCA
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score
AA="ACDEFGHIKLMNPQRSTVWY"; ix={a:i for i,a in enumerate(AA)}
A3={'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V'}
feat_dir, scores, splits, am_csv = sys.argv[1:5]
seq=''.join(l.strip() for l in open('features/KCNH2_Q12809.fasta') if not l.startswith('>'))
F={f.split('/')[-1][:-4]:np.load(f) for f in glob.glob(feat_dir+'/*.npy')}
keys=['esm2_t33_650M_UR50D','esm2_t36_3B_UR50D']+[f'esm1v_t33_650M_UR90S_{i}' for i in range(1,6)]
sp={(int(r['pos']),r['ref'],r['alt']):r['split'] for r in csv.DictReader(open(splits))}
am={r['protein_variant']:float(r['am_pathogenicity']) for r in csv.DictReader(open(am_csv))}
# position-level context: PCA of hidden states (unsupervised, fit on all 1159 positions, no labels)
H=np.concatenate([PCA(12,random_state=0).fit_transform(F[k+'__hidden'].astype(np.float32)) for k in ('esm2_t33_650M_UR50D','esm2_t36_3B_UR50D')],1)
L1=np.mean([F[k+'__logp'] for k in keys[2:]],0)             # esm1v mean log-probs
ent=-(np.exp(L1)*L1).sum(1)                                  # per-position entropy (conservation proxy)
def smooth(v,w): return np.convolve(v,np.ones(w)/w,mode='same')
ent_s=smooth(ent,7)
HYD=dict(zip("ACDEFGHIKLMNPQRSTVWY",[1.8,2.5,-3.5,-3.5,2.8,-.4,-3.2,4.5,-3.9,3.8,1.9,-3.5,-1.6,-3.5,-4.5,-.8,-.7,4.2,-.9,-1.3]))
VOL=dict(zip("ACDEFGHIKLMNPQRSTVWY",[88.6,108.5,111.1,138.4,189.9,60.1,153.2,166.7,168.6,166.7,162.9,114.1,112.7,143.8,173.4,89,116.1,140,227.8,193.6]))
def feats(p,a,b,use_am=True):
    i=p-1
    llrs=[F[k+'__logp'][i,ix[b]]-F[k+'__logp'][i,ix[a]] for k in keys]
    x=llrs+[np.mean(llrs[2:]),ent[i],ent_s[i],HYD[b]-HYD[a],VOL[b]-VOL[a],HYD[a],VOL[a],HYD[b],VOL[b],b=='P',a=='G',p/len(seq)]
    x+=list(H[i])
    if use_am: x.append(am.get(f'{a}{p}{b}',np.nan))
    return x
rows=[]
for r in csv.DictReader(open(scores)):
    m=re.match(r'p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$',r['hgvs_pro'])
    if not m or m.group(3)=='Ter' or m.group(1)==m.group(3): continue
    p=int(m.group(2)); a,b=A3[m.group(1)],A3[m.group(3)]; s=sp[(p,a,b)]
    if s in('train','val'): rows.append((s,p,a,b,float(r['score'])))
for use_am in (False,True):
    Xall=np.array([feats(p,a,b,use_am) for s,p,a,b,_ in rows],float); yall=np.array([r[4]<58 for r in rows]).astype(int)
    S=np.array([r[0] for r in rows]); P=np.array([r[1] for r in rows])
    tr=S=='train'; va=S=='val'; grp=(P[tr]-1)//20
    mk=lambda: HistGradientBoostingClassifier(max_depth=3,learning_rate=0.05,max_iter=300,l2_regularization=1.0,min_samples_leaf=40,random_state=0)
    oof=np.zeros(tr.sum())
    for a_,b_ in GroupKFold(5).split(Xall[tr],yall[tr],grp):
        oof[b_]=mk().fit(Xall[tr][a_],yall[tr][a_]).predict_proba(Xall[tr][b_])[:,1]
    m=mk().fit(Xall[tr],yall[tr]); pv=m.predict_proba(Xall[va])[:,1]
    amv=Xall[va][:,-1] if use_am else None
    print(f'features{" + AlphaMissense" if use_am else " (ESM only, no AM)"}: block-CV AUROC on train={roc_auc_score(yall[tr],oof):.3f}  VALIDATION AUROC={roc_auc_score(yall[va],pv):.3f} (n={va.sum()}, abnormal={yall[va].mean():.2f})')
    if use_am:
        ok=~np.isnan(amv); print(f'   AlphaMissense alone on validation: {roc_auc_score(yall[va][ok],amv[ok]):.3f} (n={ok.sum()})')
        okt=~np.isnan(Xall[tr][:,-1]); print(f'   AlphaMissense alone on train blocks: {roc_auc_score(yall[tr][okt],Xall[tr][okt,-1]):.3f}')
        np.save('runs/oof_train_v0.npy',oof)
