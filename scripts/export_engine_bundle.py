"""Export the frozen v3 model + every lookup table the Rust engine needs into release/kcnh2_bundle.json.
usage: python scripts/export_engine_bundle.py FEAT_DIR SCORES_CSV SPLITS_CSV AM_CSV PDB"""
import sys, joblib, json, hashlib
src=open('scripts/train_v1.py').read().split('def gbc')[0]
exec(compile(src,'train_v1_head','exec'))
art=joblib.load('models/final_v3.pkl'); g,l,r=art['base']
def trees(m):
    out=[]
    for it in m._predictors:
        n=it[0].nodes
        assert not n['is_categorical'].any()
        out.append(dict(feature=n['feature_idx'].astype(int).tolist(),threshold=[float(v) for v in n['num_threshold']],left=n['left'].astype(int).tolist(),
                        right=n['right'].astype(int).tolist(),value=[float(v) for v in n['value']],missing_left=n['missing_go_to_left'].astype(int).tolist(),
                        is_leaf=n['is_leaf'].astype(int).tolist()))
    return dict(baseline=float(m._baseline_prediction.ravel()[0]),trees=out)
imp,sc_,lg=l.steps[0][1],l.steps[1][1],l.steps[2][1]
def f32(a): return [float(v) for v in np.asarray(a,np.float32).ravel()]
bundle=dict(
  name='kcnh2_lof_v3',seq=seq,seq_sha256=art['seq_sha256'],aa=AA,n_train=int(art['n_train']),
  model_keys=keys,                       # 2 ESM-2 + 5 ESM-1v; indices 2..6 are the ESM-1v members
  logp=[f32(F[k+'__logp']) for k in keys],   # each N x 20, float32 values, row-major
  pos_feats=[float(v) for v in pos_feats.ravel()], n_pos_feats=int(pos_feats.shape[1]),
  hidden_pca=[float(v) for v in H.ravel()], n_hidden_pca=int(H.shape[1]),
  blosum62=[float(B62[a][b]) for a in AA for b in AA],
  hyd=[HYD[a] for a in AA],vol=[VOL[a] for a in AA],chg=[CHG[a] for a in AA],
  gbm=trees(g),regressor=trees(r),
  logreg=dict(impute=[float(v) for v in imp.statistics_],mean=[float(v) for v in sc_.mean_],scale=[float(v) for v in sc_.scale_],coef=[float(v) for v in lg.coef_.ravel()],intercept=float(lg.intercept_[0])),
  stack=dict(coef=[float(v) for v in art['stack'].coef_.ravel()],intercept=float(art['stack'].intercept_[0])),
  n_features=int(X.shape[1]),
  categories=[['abnormal_strong',0.9],['abnormal_moderate',0.7],['abnormal_supporting',0.5],['indeterminate',0.3],['normal_supporting',0.15],['normal_strong',0.0]],
)
json.dump(bundle,open('release/kcnh2_bundle.json','w'),separators=(',',':'))
print('wrote release/kcnh2_bundle.json',len(open('release/kcnh2_bundle.json','rb').read())//1024,'KB; trees',len(bundle['gbm']['trees']),len(bundle['regressor']['trees']))
# Python check: traverse exported trees and compare with sklearn on all train/val rows (X)
def run(tb,Xm):
    out=np.full(len(Xm),tb['baseline'])
    for t in tb['trees']:
        f,th,L,R,v,ml,lf=[np.array(t[k]) for k in('feature','threshold','left','right','value','missing_left','is_leaf')]
        for i,x in enumerate(Xm):
            n=0
            while not lf[n]:
                xv=x[f[n]]; n=(L[n] if ml[n] else R[n]) if np.isnan(xv) else (L[n] if xv<=th[n] else R[n])
            out[i]+=v[n]
    return out
sub=X[:300]
a=1/(1+np.exp(-run(bundle['gbm'],sub))); b=g.predict_proba(sub)[:,1]; c=run(bundle['regressor'],sub); d=r.predict(sub)
print('python-export check: gbm max|diff|',np.abs(a-b).max(),' regressor max|diff|',np.abs(c-d).max())
z=(sub-np.array(bundle['logreg']['mean']))/np.array(bundle['logreg']['scale']); pl=1/(1+np.exp(-(z@np.array(bundle['logreg']['coef'])+bundle['logreg']['intercept'])))
print(' logreg max|diff|',np.abs(pl-l.predict_proba(sub)[:,1]).max())
