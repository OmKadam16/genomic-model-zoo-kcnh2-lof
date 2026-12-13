"""v2 = v1 features + leakage-safe far-neighbour LABEL features (labels from train-fold residues outside the
held-out block's 10-residue / 12 A buffer). Reuses v1 feature code. NEVER opens test rows or buffer labels."""
import sys
src=open('scripts/train_v1.py').read().split('def gbc')[0]
exec(compile(src,'train_v1_head','exec'))
CLS={a:c for c,s in enumerate(['AVILMC','FWY','STNQ','DE','KRH','G','P']) for a in s}
ALTC=np.array([CLS[r[3]] for r in rows])
resid=P-1; blk_of_res=np.arange(N)//20
# exclusion set per block: residues within 10 of the block or within 12 A of any residue in it
EX=np.zeros((N//20+1,N),bool)
for b in range(N//20+1):
    rs=np.where(blk_of_res==b)[0]
    if len(rs)==0: continue
    seqnear=(np.abs(np.arange(N)[:,None]-rs[None])<=10).any(1)
    d3=(D[:,rs]<12).any(1)
    EX[b]=seqnear|d3
def label_feats(train_idx, target_idx):
    """features for target rows using labels of train rows only; returns (len(target),4)"""
    ab=np.zeros(N); cn=np.zeros(N); abc=np.zeros((7,N)); cnc=np.zeros((7,N)); sm=np.zeros(N)
    for k in train_idx:
        j=resid[k]; ab[j]+=y[k]; cn[j]+=1; abc[ALTC[k],j]+=y[k]; cnc[ALTC[k],j]+=1; sm[j]+=min(sc[k],150)/100
    out=np.zeros((len(target_idx),5))
    for t,k in enumerate(target_idx):
        i=resid[k]; allow=~EX[G[k]]
        w=np.exp(-D[i]/8.0)*allow
        wc=w*cn; s=wc.sum()
        out[t,0]=(w*ab).sum()/s if s>0 else np.nan
        out[t,1]=(w*sm).sum()/s if s>0 else np.nan
        wc2=w*cnc[ALTC[k]]; s2=wc2.sum()
        out[t,2]=(w*abc[ALTC[k]]).sum()/s2 if s2>0 else np.nan
        ws=np.exp(-np.abs(np.arange(N)-i)/25.0)*allow; ss=(ws*cn).sum()
        out[t,3]=(ws*ab).sum()/ss if ss>0 else np.nan
        out[t,4]=s                                   # how much labelled evidence was available
    return out
def gbc_(): return HGC(max_depth=3,learning_rate=0.04,max_iter=400,l2_regularization=2.0,min_samples_leaf=40,random_state=0)
def gbr_(): return HGR(max_depth=3,learning_rate=0.04,max_iter=400,l2_regularization=2.0,min_samples_leaf=40,random_state=0)
def lr_(): return make_pipeline(SimpleImputer(),StandardScaler(),LogisticRegression(C=0.05,max_iter=2000))
def rk(v): return v.argsort().argsort()/len(v)
folds=list(GroupKFold(5).split(X,y,G))
oof={m:{k:np.zeros(len(y)) for k in ('gbm','reg','lr')} for m in ('v1','v2')}
for a_,b_ in folds:
    LFa=label_feats(a_,a_); LFb=label_feats(a_,b_)
    for m,(Xa,Xb) in {'v1':(X[a_],X[b_]),'v2':(np.hstack([X[a_],LFa]),np.hstack([X[b_],LFb]))}.items():
        oof[m]['gbm'][b_]=gbc_().fit(Xa,y[a_]).predict_proba(Xb)[:,1]
        oof[m]['reg'][b_]=-gbr_().fit(Xa,np.clip(sc[a_],0,150)).predict(Xb)
        oof[m]['lr'][b_]=lr_().fit(Xa,y[a_]).predict_proba(Xb)[:,1]
    print('fold done',flush=True)
ok=~np.isnan(AM); rng=np.random.default_rng(0); blocks=np.unique(G[ok]); idxb={b:np.where((G==b)&ok)[0] for b in blocks}
for m in ('v1','v2'):
    ens=np.mean([rk(v) for v in oof[m].values()],0)
    parts={k:round(roc_auc_score(y,v),4) for k,v in oof[m].items()}
    diffs=[]
    for _ in range(500):
        pick=np.concatenate([idxb[b] for b in rng.choice(blocks,len(blocks))])
        diffs.append(roc_auc_score(y[pick],ens[pick])-roc_auc_score(y[pick],AM[pick]))
    print(m,parts,'ENSEMBLE',round(roc_auc_score(y,ens),4),'diff vs AM %.4f CI [%.4f, %.4f]'%(np.mean(diffs),*np.percentile(diffs,[2.5,97.5])))
    np.save(f'runs/oof_{m}_ens.npy',ens)
