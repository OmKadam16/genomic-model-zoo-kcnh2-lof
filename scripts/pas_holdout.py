"""Secondary: PAS-domain held-out run (residues 1-135), run once. Train on non-test labels outside PAS, its 10-residue
and 12 A buffer; evaluate on non-test labelled variants inside PAS. Never opens test rows."""
import sys
src=open('scripts/train_v1.py').read().split('def gbc')[0]
exec(compile(src,'train_v1_head','exec'))
import json
def gbc_(): return HGC(max_depth=3,learning_rate=0.04,max_iter=400,l2_regularization=2.0,min_samples_leaf=40,random_state=0)
def gbr_(): return HGR(max_depth=3,learning_rate=0.04,max_iter=400,l2_regularization=2.0,min_samples_leaf=40,random_state=0)
def lr_(): return make_pipeline(SimpleImputer(),StandardScaler(),LogisticRegression(C=0.05,max_iter=2000))
def logit(p): p=np.clip(p,1e-4,1-1e-4); return np.log(p/(1-p))
def base_fit(Xa,ya,sa): return gbc_().fit(Xa,ya),lr_().fit(Xa,ya),gbr_().fit(Xa,np.clip(sa,0,150))
def base_pred(ms,Xb): g,l,r=ms; return np.column_stack([logit(g.predict_proba(Xb)[:,1]),logit(l.predict_proba(Xb)[:,1]),-r.predict(Xb)/50])
PAS=135; pas_res=np.arange(PAS)
near=(D[:,pas_res]<12).any(1)|(np.arange(N)<PAS+10)       # residues unusable for training
allr=[]
for r in csv.DictReader(open(scores)):
    m=re.match(r'p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$',r['hgvs_pro'])
    if not m or m.group(3)=='Ter' or m.group(1)==m.group(3): continue
    p=int(m.group(2)); a,b=A3[m.group(1)],A3[m.group(3)]; s=sp[(p,a,b)]
    if s!='test': allr.append((p,a,b,float(r['score']),am.get(f'{a}{p}{b}',np.nan)))
Xa=np.array([feats(p,a,b) for p,a,b,_,_ in allr],float); pa_=np.array([r[0] for r in allr]); sa_=np.array([r[3] for r in allr]); ya_=(sa_<58).astype(int); aa_=np.array([r[4] for r in allr])
tr=~near[pa_-1]; ev=pa_<=PAS
print(f'train variants (outside PAS + buffers): {tr.sum()}  held-out PAS variants: {ev.sum()} (abnormal {ya_[ev].mean():.3f}, test rows excluded)')
Xt,yt,st_,Gt=Xa[tr],ya_[tr],sa_[tr],(pa_[tr]-1)//20
Z=np.zeros((len(yt),3))
for a_,b_ in GroupKFold(5).split(Xt,yt,Gt): Z[b_]=base_pred(base_fit(Xt[a_],yt[a_],st_[a_]),Xt[b_])
stack=LogisticRegression(C=1e3,max_iter=2000).fit(Z,yt); ms=base_fit(Xt,yt,st_)
pm=stack.predict_proba(base_pred(ms,Xa[ev]))[:,1]; Y=ya_[ev]; A=aa_[ev]; ok=~np.isnan(A)
okt=~np.isnan(aa_[tr]); cal=LogisticRegression(C=1e3,max_iter=2000).fit(aa_[tr][okt][:,None],yt[okt]); pa=cal.predict_proba(np.where(ok,A,0.5)[:,None])[:,1]
Y,pm,pa=Y[ok],pm[ok],pa[ok]; Gev=((pa_[ev]-1)//20)[ok]
def ece(p,t,k=10):
    q=np.quantile(p,np.linspace(0,1,k+1)); i=np.clip(np.searchsorted(q,p,side='right')-1,0,k-1)
    return sum(abs(p[i==j].mean()-t[i==j].mean())*(i==j).mean() for j in range(k) if (i==j).any())
def slope(p,t): mm=LogisticRegression(C=1e6,max_iter=2000).fit(logit(p)[:,None],t); return float(mm.coef_[0,0])
brier=lambda p,t:float(np.mean((p-t)**2))
rng=np.random.default_rng(20261208); blocks=np.unique(Gev); idx={b:np.where(Gev==b)[0] for b in blocks}; d=[]
for _ in range(2000):
    pick=np.concatenate([idx[b] for b in rng.choice(blocks,len(blocks))])
    if Y[pick].min()!=Y[pick].max(): d.append(roc_auc_score(Y[pick],pm[pick])-roc_auc_score(Y[pick],pa[pick]))
res=dict(n_train=int(tr.sum()),n_heldout=int(ok.sum()),n_blocks=int(len(blocks)),abnormal_rate=float(Y.mean()),auroc_model=float(roc_auc_score(Y,pm)),auroc_alphamissense=float(roc_auc_score(Y,pa)),
         diff_block_ci95=[float(v) for v in np.percentile(d,[2.5,97.5])],model_slope=slope(pm,Y),model_ece=float(ece(pm,Y)),model_brier=brier(pm,Y),am_ece=float(ece(pa,Y)),am_brier=brier(pa,Y))
res['diff']=res['auroc_model']-res['auroc_alphamissense']
print(json.dumps(res,indent=1)); json.dump(res,open('results/pas_holdout.json','w'),indent=1)
