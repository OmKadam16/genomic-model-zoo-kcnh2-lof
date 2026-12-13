"""KCNH2 v1: richer label-free features (structure, position intolerance, BLOSUM, neighbours), ensemble.
Selection metric = block-grouped 5-fold CV over train+val (n~9.4k). NEVER opens test rows or buffer labels."""
import numpy as np, csv, re, glob, sys, json
from sklearn.decomposition import PCA
from sklearn.ensemble import HistGradientBoostingClassifier as HGC, HistGradientBoostingRegressor as HGR
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.impute import SimpleImputer
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score
from Bio.Align import substitution_matrices
feat_dir, scores, splits, am_csv, pdb = sys.argv[1:6]
AA="ACDEFGHIKLMNPQRSTVWY"; ix={a:i for i,a in enumerate(AA)}
A3={'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V'}
seq=''.join(l.strip() for l in open('features/KCNH2_Q12809.fasta') if not l.startswith('>')); N=len(seq)
F={f.split('/')[-1][:-4]:np.load(f) for f in glob.glob(feat_dir+'/*.npy')}
keys=['esm2_t33_650M_UR50D','esm2_t36_3B_UR50D']+[f'esm1v_t33_650M_UR90S_{i}' for i in range(1,6)]
B62=substitution_matrices.load('BLOSUM62')
sp={(int(r['pos']),r['ref'],r['alt']):r['split'] for r in csv.DictReader(open(splits))}
am={r['protein_variant']:float(r['am_pathogenicity']) for r in csv.DictReader(open(am_csv))}
# ---- structure (AlphaFold monomer): CB coords, pLDDT
cb=np.full((N,3),np.nan); plddt=np.zeros(N); ca=np.zeros((N,3))
for l in open(pdb):
    if l.startswith('ATOM'):
        n=l[12:16].strip(); i=int(l[22:26])-1
        xyz=[float(l[30:38]),float(l[38:46]),float(l[46:54])]
        if n=='CA': ca[i]=xyz; plddt[i]=float(l[60:66])
        if n=='CB': cb[i]=xyz
cb=np.where(np.isnan(cb),ca,cb)
D=np.linalg.norm(cb[:,None]-cb[None],axis=-1)
def cnt(r): return ((D<r)&(np.abs(np.arange(N)[:,None]-np.arange(N)[None])>2)).sum(1)
n8,n10,n12=cnt(8),cnt(10),cnt(12)
com=ca.mean(0); rg=np.linalg.norm(ca-com,axis=1)
# ---- ESM-derived position features (label-free)
L1=np.mean([F[k+'__logp'] for k in keys[2:]],0)
L2=(F[keys[0]+'__logp']+F[keys[1]+'__logp'])/2
wt=np.array([ix[c] for c in seq])
ent=-(np.exp(L1)*L1).sum(1)
llr1=L1-L1[np.arange(N),wt][:,None]           # (N,20) LLR for every alt, esm1v mean
llr2=L2-L2[np.arange(N),wt][:,None]
intol1=-(llr1.sum(1)-0)/19; intol2=-(llr2.sum(1))/19  # mean destabilisation over alts
mask=(D<10)&(np.arange(N)[:,None]!=np.arange(N)[None])
def nbr_mean(v): return (mask*v[None]).sum(1)/np.maximum(mask.sum(1),1)
def smooth(v,w): return np.convolve(v,np.ones(w)/w,mode='same')
pos_feats=np.column_stack([ent,smooth(ent,7),smooth(ent,21),intol1,smooth(intol1,5),smooth(intol1,15),nbr_mean(intol1),nbr_mean(ent),
    n8,n10,n12,plddt,nbr_mean(plddt),rg,intol2,nbr_mean(intol2),np.arange(1,N+1)/N])
H=np.concatenate([PCA(12,random_state=0).fit_transform(F[k+'__hidden'].astype(np.float32)) for k in ('esm2_t33_650M_UR50D','esm2_t36_3B_UR50D')],1)
HYD=dict(zip(AA,[1.8,2.5,-3.5,-3.5,2.8,-.4,-3.2,4.5,-3.9,3.8,1.9,-3.5,-1.6,-3.5,-4.5,-.8,-.7,4.2,-.9,-1.3]))
VOL=dict(zip(AA,[88.6,108.5,111.1,138.4,189.9,60.1,153.2,166.7,168.6,166.7,162.9,114.1,112.7,143.8,173.4,89,116.1,140,227.8,193.6]))
CHG=dict(zip(AA,[0,0,-1,-1,0,0,.5,0,1,0,0,0,0,0,1,0,0,0,0,0]))
def feats(p,a,b):
    i=p-1
    l=[F[k+'__logp'][i,ix[b]]-F[k+'__logp'][i,ix[a]] for k in keys]
    rank1=(llr1[i]<llr1[i,ix[b]]).sum()          # how bad is alt vs the other 19 at this position
    x=l+[np.mean(l[2:]),np.std(l[2:]),rank1,B62[a][b],HYD[b]-HYD[a],VOL[b]-VOL[a],CHG[b]-CHG[a],HYD[a],VOL[a],HYD[b],VOL[b],b=='P',a=='G',a=='P',b=='G',
         ]+list(pos_feats[i])+list(H[i])
    return x
rows=[]
for r in csv.DictReader(open(scores)):
    m=re.match(r'p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$',r['hgvs_pro'])
    if not m or m.group(3)=='Ter' or m.group(1)==m.group(3): continue
    p=int(m.group(2)); a,b=A3[m.group(1)],A3[m.group(3)]; s=sp[(p,a,b)]
    if s in('train','val'): rows.append((s,p,a,b,float(r['score']),am.get(f'{a}{p}{b}',np.nan)))
X=np.array([feats(p,a,b) for _,p,a,b,_,_ in rows],float); sc=np.array([r[4] for r in rows]); y=(sc<58).astype(int)
S=np.array([r[0] for r in rows]); P=np.array([r[1] for r in rows]); AM=np.array([r[5] for r in rows]); G=(P-1)//20
print('features',X.shape[1],'variants',len(y),'abnormal',y.mean().round(3))
def gbc(**k): return lambda: HGC(max_depth=k.get('d',3),learning_rate=k.get('lr',0.04),max_iter=k.get('it',400),l2_regularization=2.0,min_samples_leaf=k.get('leaf',40),random_state=k.get('seed',0))
def gbr(): return HGR(max_depth=3,learning_rate=0.04,max_iter=400,l2_regularization=2.0,min_samples_leaf=40,random_state=0)
def lr(): return make_pipeline(SimpleImputer(),StandardScaler(),LogisticRegression(C=0.05,max_iter=2000))
def cvpred(mk,kind='clf',idx=None,Xs=None):
    Xs=X if Xs is None else Xs; o=np.zeros(len(y)); folds=list(GroupKFold(5).split(Xs,y,G))
    for a_,b_ in folds:
        m=mk().fit(Xs[a_],y[a_] if kind=='clf' else np.clip(sc[a_],0,150))
        o[b_]=m.predict_proba(Xs[b_])[:,1] if kind=='clf' else -m.predict(Xs[b_])
    return o,folds
def rk(v): return v.argsort().argsort()/len(v)
res={}
nbase=len(keys)+2+1                                        # esm-only core for ablation
res['gbm']=cvpred(gbc())[0]; print('GBM clf        CV AUROC',round(roc_auc_score(y,res['gbm']),4))
res['gbm_d4']=cvpred(gbc(d=4,lr=0.03,it=500,leaf=60))[0]; print('GBM clf depth4 CV AUROC',round(roc_auc_score(y,res['gbm_d4']),4))
res['reg']=cvpred(gbr,'reg')[0]; print('GBM regression CV AUROC',round(roc_auc_score(y,res['reg']),4))
res['lr']=cvpred(lr)[0]; print('Logistic       CV AUROC',round(roc_auc_score(y,res['lr']),4))
ens=np.mean([rk(res[k]) for k in res],0); print('ENSEMBLE (rank mean) CV AUROC',round(roc_auc_score(y,ens),4))
ok=~np.isnan(AM); print('AlphaMissense  CV-set AUROC',round(roc_auc_score(y[ok],AM[ok]),4),'n',ok.sum())
# paired bootstrap over blocks: ensemble minus AM
rng=np.random.default_rng(0); blocks=np.unique(G[ok]); diffs=[]
idxb={b:np.where((G==b)&ok)[0] for b in blocks}
for _ in range(500):
    pick=np.concatenate([idxb[b] for b in rng.choice(blocks,len(blocks))])
    if y[pick].min()==y[pick].max(): continue
    diffs.append(roc_auc_score(y[pick],ens[pick])-roc_auc_score(y[pick],AM[pick]))
print('paired diff (ens - AM) block-bootstrap: mean %.4f  95%% CI [%.4f, %.4f]'%(np.mean(diffs),*np.percentile(diffs,[2.5,97.5])))
lown=ok&(np.array([0])==0)
np.save('runs/oof_v1_ens.npy',ens); np.save('runs/oof_v1_y.npy',y)
# train-only fit -> validation (continuity with v0)
tr=S=='train'; va=S=='val'
pv=[HGC(max_depth=3,learning_rate=0.04,max_iter=400,l2_regularization=2.0,min_samples_leaf=40,random_state=0).fit(X[tr],y[tr]).predict_proba(X[va])[:,1],
    -HGR(max_depth=3,learning_rate=0.04,max_iter=400,l2_regularization=2.0,min_samples_leaf=40,random_state=0).fit(X[tr],np.clip(sc[tr],0,150)).predict(X[va]),
    lr().fit(X[tr],y[tr]).predict_proba(X[va])[:,1]]
pe=np.mean([rk(v) for v in pv],0); okv=ok[va]
print('train->validation: ensemble AUROC %.4f | AM %.4f (n=%d)'%(roc_auc_score(y[va],pe),roc_auc_score(y[va][okv],AM[va][okv]),va.sum()))
