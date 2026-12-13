"""How much does more training data help? v1 features, block-CV, train on a fraction of the training blocks."""
import sys
src=open('scripts/train_v1.py').read().split('def gbc')[0]
exec(compile(src,'head','exec'))
def lr_(): return make_pipeline(SimpleImputer(),StandardScaler(),LogisticRegression(C=0.05,max_iter=2000))
def rk(v): return v.argsort().argsort()/len(v)
rng=np.random.default_rng(1)
for frac in (0.25,0.5,0.75,1.0):
    res=[]
    for rep in range(3 if frac<1 else 1):
        o=np.zeros(len(y))
        for a_,b_ in GroupKFold(5).split(X,y,G):
            bl=np.unique(G[a_]); keep=rng.choice(bl,max(2,int(len(bl)*frac)),replace=False); a2=a_[np.isin(G[a_],keep)]
            p1=HGC(max_depth=3,learning_rate=0.04,max_iter=400,l2_regularization=2.0,min_samples_leaf=40,random_state=0).fit(X[a2],y[a2]).predict_proba(X[b_])[:,1]
            p2=lr_().fit(X[a2],y[a2]).predict_proba(X[b_])[:,1]
            o[b_]=rk(p1)+rk(p2)
        res.append(roc_auc_score(y,o))
    print(f'train fraction {frac:.2f} (~{int(len(y)*0.8*frac)} variants): CV AUROC {np.mean(res):.4f}',flush=True)
