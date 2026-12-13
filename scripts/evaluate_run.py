"""ONE-SHOT test evaluation. Verifies every hash in splits/FROZEN.txt first; refuses to run twice.
usage: python scripts/evaluate_run.py FEAT_DIR SCORES_CSV SPLITS_CSV AM_CSV PDB [--dry]
--dry swaps the 'test' rows for 'val' rows (code-path check only; NOT a result) and writes nothing."""
import sys, os, json, hashlib, joblib
dry='--dry' in sys.argv; sys.argv=[a for a in sys.argv if a!='--dry']
for line in open('splits/FROZEN.txt'):
    if line.startswith('#') or not line.strip(): continue
    h,path=line.split(None,1); path=path.strip()
    assert hashlib.sha256(open(path,'rb').read()).hexdigest()==h, f'FROZEN hash mismatch: {path}'
print('all frozen hashes verified')
if not dry: assert not os.path.exists('results/test_results.json'), 'test already evaluated; the test is opened once'
src=open('scripts/train_v1.py').read().split('def gbc')[0]
exec(compile(src,'train_v1_head','exec'))
from scipy.stats import spearmanr, norm
def logit(p): p=np.clip(p,1e-4,1-1e-4); return np.log(p/(1-p))
art=joblib.load('models/final_v3.pkl'); g,l,r=art['base']
def predict(Xb): Z=np.column_stack([logit(g.predict_proba(Xb)[:,1]),logit(l.predict_proba(Xb)[:,1]),-r.predict(Xb)/50]); return art['stack'].predict_proba(Z)[:,1]
# AlphaMissense calibrator fitted on NON-test labels only (train+val rows already in X,y,AM)
okt=~np.isnan(AM); amcal=LogisticRegression(C=1e3,max_iter=2000).fit(AM[okt][:,None],y[okt])
which='val' if dry else 'test'
T=[]
for rr in csv.DictReader(open(scores)):
    m=re.match(r'p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$',rr['hgvs_pro'])
    if not m or m.group(3)=='Ter' or m.group(1)==m.group(3): continue
    p=int(m.group(2)); a,b=A3[m.group(1)],A3[m.group(3)]
    if sp[(p,a,b)]==which: T.append((p,a,b,float(rr['score']),float(rr['se']) if rr['se'] not in('','NA') else np.nan,am.get(f'{a}{p}{b}',np.nan)))
Xt=np.array([feats(p,a,b) for p,a,b,_,_,_ in T],float); st=np.array([t[3] for t in T]); se=np.array([t[4] for t in T]); yt=(st<58).astype(int)
amt=np.array([t[5] for t in T]); Gt=(np.array([t[0] for t in T])-1)//20; pm=predict(Xt); ok=~np.isnan(amt); pa=amcal.predict_proba(np.where(ok,amt,0.5)[:,None])[:,1]
def delong(y_,a_,b_):
    pos=y_==1; m,n=pos.sum(),(~pos).sum()
    def comp(s):
        P,N_=s[pos],s[~pos]; v10=np.array([(x>N_).mean()+0.5*(x==N_).mean() for x in P]); v01=np.array([(P>x).mean()+0.5*(P==x).mean() for x in N_]); return v10,v01
    a10,a01=comp(a_); b10,b01=comp(b_); d=a10.mean()-b10.mean()
    s10=np.cov(np.vstack([a10,b10])); s01=np.cov(np.vstack([a01,b01])); S=(s10/m+s01/n); var=S[0,0]+S[1,1]-2*S[0,1]
    return d,d/np.sqrt(var),2*(1-norm.cdf(abs(d/np.sqrt(var))))
def ece(p,t,k=10):
    q=np.quantile(p,np.linspace(0,1,k+1)); i=np.clip(np.searchsorted(q,p,side='right')-1,0,k-1)
    return sum(abs(p[i==j].mean()-t[i==j].mean())*(i==j).mean() for j in range(k) if (i==j).any())
def slope(p,t): mm=LogisticRegression(C=1e6,max_iter=2000).fit(logit(p)[:,None],t); return float(mm.coef_[0,0]),float(mm.intercept_[0])
brier=lambda p,t:float(np.mean((p-t)**2))
Y,PM,PA,GG,SE=yt[ok],pm[ok],pa[ok],Gt[ok],se[ok]
res={'which':which,'n_test':int(len(yt)),'n_with_AM':int(ok.sum()),'abnormal_rate':float(Y.mean()),'n_blocks':int(len(np.unique(GG)))}
res['auroc_model']=float(roc_auc_score(Y,PM)); res['auroc_alphamissense']=float(roc_auc_score(Y,PA)); res['diff']=res['auroc_model']-res['auroc_alphamissense']
rng=np.random.default_rng(20261208); blocks=np.unique(GG); idx={b:np.where(GG==b)[0] for b in blocks}; diffs=[];bd=[]
for _ in range(2000):
    pick=np.concatenate([idx[b] for b in rng.choice(blocks,len(blocks))])
    if Y[pick].min()==Y[pick].max(): continue
    diffs.append(roc_auc_score(Y[pick],PM[pick])-roc_auc_score(Y[pick],PA[pick])); bd.append(brier(PM[pick],Y[pick])-brier(PA[pick],Y[pick]))
res['diff_block_ci95']=[float(v) for v in np.percentile(diffs,[2.5,97.5])]; res['brier_diff_block_ci95']=[float(v) for v in np.percentile(bd,[2.5,97.5])]
d,z,pv=delong(Y,PM,PA); res['delong']={'diff':float(d),'z':float(z),'p':float(pv)}
ln=SE<=15; res['lownoise']={'n':int(ln.sum()),'auroc_model':float(roc_auc_score(Y[ln],PM[ln])),'auroc_alphamissense':float(roc_auc_score(Y[ln],PA[ln]))}
res['lownoise']['diff']=res['lownoise']['auroc_model']-res['lownoise']['auroc_alphamissense']
res['spearman_model_vs_trafficking']=float(spearmanr(-PM,st[ok])[0]); res['spearman_alphamissense_vs_trafficking']=float(spearmanr(-PA,st[ok])[0])
s,i=slope(PM,Y); sa,ia=slope(PA,Y)
res['calibration']={'model':{'slope':s,'intercept':i,'ece':float(ece(PM,Y)),'brier':brier(PM,Y)},'alphamissense_recalibrated':{'slope':sa,'intercept':ia,'ece':float(ece(PA,Y)),'brier':brier(PA,Y)}}
cats=[('abnormal strong p>=0.90',PM>=0.9),('abnormal moderate 0.70-0.90',(PM>=0.7)&(PM<0.9)),('abnormal supporting 0.50-0.70',(PM>=0.5)&(PM<0.7)),('indeterminate 0.30-0.50',(PM>=0.3)&(PM<0.5)),('normal supporting 0.15-0.30',(PM>=0.15)&(PM<0.3)),('normal strong p<0.15',PM<0.15)]
res['categories']=[{'name':n,'n':int(m.sum()),'observed_abnormal_rate':float(Y[m].mean()) if m.any() else None} for n,m in cats]
lo=res['diff_block_ci95'][0]; df=res['diff']
cal_ok=(0.85<=s<=1.15) and res['calibration']['model']['ece']<=0.05 and res['brier_diff_block_ci95'][1]<0
if df>=0.04 and lo>0 and res['lownoise']['diff']>=0: out='STRONG WIN'
elif df>=0.025 and lo>0 and res['lownoise']['diff']>=0: out='WIN'
elif df>=0.025: out='POSITIVE, NOT SHOWN (CI includes zero or low-noise subset worse)'
elif df>-0.025: out='TIE'
else: out='LOSS'
res['verdict_auroc']=out; res['calibration_pass']=bool(cal_ok)
print(json.dumps(res,indent=1))
if dry: print('DRY RUN on validation rows: code-path check only, nothing written'); sys.exit()
json.dump(res,open('results/test_results.json','w'),indent=1); print('wrote results/test_results.json')
