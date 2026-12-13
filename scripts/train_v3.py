"""v3 = v1 features, stacked into calibrated probabilities. Block-CV over train+val for OOF + calibration metrics;
final base models refit on train+val+buffer (buffer labels allowed now: choices are final). NEVER opens test rows."""
import sys, joblib
src=open('scripts/train_v1.py').read().split('def gbc')[0]
exec(compile(src,'train_v1_head','exec'))
def gbc_(): return HGC(max_depth=3,learning_rate=0.04,max_iter=400,l2_regularization=2.0,min_samples_leaf=40,random_state=0)
def gbr_(): return HGR(max_depth=3,learning_rate=0.04,max_iter=400,l2_regularization=2.0,min_samples_leaf=40,random_state=0)
def lr_(): return make_pipeline(SimpleImputer(),StandardScaler(),LogisticRegression(C=0.05,max_iter=2000))
def logit(p): p=np.clip(p,1e-4,1-1e-4); return np.log(p/(1-p))
def base_fit(Xa,ya,sa): return gbc_().fit(Xa,ya),lr_().fit(Xa,ya),gbr_().fit(Xa,np.clip(sa,0,150))
def base_pred(ms,Xb): g,l,r=ms; return np.column_stack([logit(g.predict_proba(Xb)[:,1]),logit(l.predict_proba(Xb)[:,1]),-r.predict(Xb)/50])
# 1) out-of-fold base predictions over train+val, grouped by 20-residue block
Z=np.zeros((len(y),3))
for a_,b_ in GroupKFold(5).split(X,y,G): Z[b_]=base_pred(base_fit(X[a_],y[a_],sc[a_]),X[b_])
# 2) calibrated probability by stacking (logistic regression), evaluated with nested block CV
def nested(feat):
    o=np.zeros(len(y))
    for a_,b_ in GroupKFold(5).split(feat,y,G): o[b_]=LogisticRegression(C=1e3,max_iter=2000).fit(feat[a_],y[a_]).predict_proba(feat[b_])[:,1]
    return o
ok=~np.isnan(AM); pm=nested(Z)
amf=np.where(ok,AM,np.nanmean(AM))[:,None]; pa=nested(amf)
def ece(p,t,k=10):
    q=np.quantile(p,np.linspace(0,1,k+1)); i=np.clip(np.searchsorted(q,p,side='right')-1,0,k-1)
    return sum(abs(p[i==j].mean()-t[i==j].mean())*(i==j).mean() for j in range(k) if (i==j).any())
def slope(p,t): m=LogisticRegression(C=1e6,max_iter=2000).fit(logit(p)[:,None],t); return m.coef_[0,0],m.intercept_[0]
brier=lambda p,t:float(np.mean((p-t)**2))
def metrics(p,t): s,i=slope(p,t); return dict(auroc=roc_auc_score(t,p),brier=brier(p,t),ece=ece(p,t),slope=s,intercept=i)
print('STACKED MODEL  ',{k:round(v,4) for k,v in metrics(pm,y).items()})
print('AlphaMissense (recalibrated same way)',{k:round(v,4) for k,v in metrics(pa,y).items()})
rng=np.random.default_rng(20261208); blocks=np.unique(G); idx={b:np.where(G==b)[0] for b in blocks}; B=1000
da,db,ds,de=[],[],[],[]
for _ in range(B):
    pick=np.concatenate([idx[b] for b in rng.choice(blocks,len(blocks))])
    da.append(roc_auc_score(y[pick],pm[pick])-roc_auc_score(y[pick],pa[pick])); db.append(brier(pm[pick],y[pick])-brier(pa[pick],y[pick]))
    ds.append(slope(pm[pick],y[pick])[0]); de.append(ece(pm[pick],y[pick]))
ci=lambda v:'%.4f [%.4f, %.4f]'%(np.mean(v),*np.percentile(v,[2.5,97.5]))
print('AUROC diff (model-AM):',ci(da)); print('Brier diff (model-AM, negative = model better):',ci(db))
print('model calibration slope:',ci(ds),' ECE:',ci(de))
# 3) evidence categories (fixed a priori) and observed abnormal rate
cats=[('abnormal strong p>=0.90',pm>=0.9),('abnormal moderate 0.70-0.90',(pm>=0.7)&(pm<0.9)),('abnormal supporting 0.50-0.70',(pm>=0.5)&(pm<0.7)),
      ('indeterminate 0.30-0.50',(pm>=0.3)&(pm<0.5)),('normal supporting 0.15-0.30',(pm>=0.15)&(pm<0.3)),('normal strong p<0.15',pm<0.15)]
for n,m in cats: print(f'  {n:34s} n={m.sum():5d}  observed abnormal rate={y[m].mean() if m.any() else float("nan"):.3f}')
# 4) stacker + final base models on train+val+buffer
stack=LogisticRegression(C=1e3,max_iter=2000).fit(Z,y); print('stacker weights (gbm, logreg, regression):',stack.coef_.round(3),stack.intercept_.round(3))
brows=[]
for r in csv.DictReader(open(scores)):
    m=re.match(r'p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$',r['hgvs_pro'])
    if not m or m.group(3)=='Ter' or m.group(1)==m.group(3): continue
    p=int(m.group(2)); a,b=A3[m.group(1)],A3[m.group(3)]
    if sp[(p,a,b)]=='buffer': brows.append((p,a,b,float(r['score'])))
Xb=np.array([feats(p,a,b) for p,a,b,_ in brows],float); sb=np.array([r[3] for r in brows]); yb=(sb<58).astype(int)
Xf=np.vstack([X,Xb]); yf=np.concatenate([y,yb]); sf=np.concatenate([sc,sb])
final=base_fit(Xf,yf,sf)
joblib.dump({'base':final,'stack':stack,'n_train':len(yf),'seq_sha256':__import__('hashlib').sha256(seq.encode()).hexdigest()},'runs/final_v3.pkl')
print('final base models fit on',len(yf),'labelled non-test variants (train+val+buffer)')
with open('results/oof_v3.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['pos','ref','alt','split','abnormal','p_oof','alphamissense'])
    for (s,p,a,b,_,_),yy,pp,aa in zip(rows,y,pm,AM): w.writerow([p,a,b,s,int(yy),round(float(pp),5),'' if np.isnan(aa) else aa])
print('wrote results/oof_v3.csv (out-of-fold calibrated probabilities, train+val)')
