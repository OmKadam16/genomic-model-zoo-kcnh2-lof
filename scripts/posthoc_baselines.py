"""POST-HOC, exploratory (not pre-registered): other predictors on the same 4,394 test variants after the one-shot test.
Does not change the frozen model. Only predictors computable from files we have (no network): AlphaMissense, ESM-1v, ESM-2, BLOSUM62, hydrophobicity."""
import sys, joblib, json
src=open('scripts/train_v1.py').read().split('def gbc')[0]
exec(compile(src,'train_v1_head','exec'))
def logit(p): p=np.clip(p,1e-4,1-1e-4); return np.log(p/(1-p))
art=joblib.load('models/final_v3.pkl'); g,l,r=art['base']
T=[]
for rr in csv.DictReader(open(scores)):
    m=re.match(r'p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$',rr['hgvs_pro'])
    if not m or m.group(3)=='Ter' or m.group(1)==m.group(3): continue
    p=int(m.group(2)); a,b=A3[m.group(1)],A3[m.group(3)]
    if sp[(p,a,b)]=='test': T.append((p,a,b,float(rr['score']),float(rr['se']) if rr['se'] not in('','NA') else np.nan,am.get(f'{a}{p}{b}',np.nan)))
Xt=np.array([feats(p,a,b) for p,a,b,*_ in T],float); y_=np.array([t[3]<58 for t in T]).astype(int); se=np.array([t[4] for t in T]); G_=(np.array([t[0] for t in T])-1)//20
Z=np.column_stack([logit(g.predict_proba(Xt)[:,1]),logit(l.predict_proba(Xt)[:,1]),-r.predict(Xt)/50]); S={'THIS MODEL (frozen)':art['stack'].predict_proba(Z)[:,1]}
llr=lambda k,p,a,b: F[k+'__logp'][p-1,ix[b]]-F[k+'__logp'][p-1,ix[a]]
S['AlphaMissense']=np.array([t[5] for t in T])
S['ESM-1v (5-model mean LLR, zero-shot)']=-np.array([np.mean([llr(k,p,a,b) for k in keys[2:]]) for p,a,b,*_ in T])
S['ESM-2 3B (LLR, zero-shot)']=-np.array([llr(keys[1],p,a,b) for p,a,b,*_ in T])
S['ESM-2 650M (LLR, zero-shot)']=-np.array([llr(keys[0],p,a,b) for p,a,b,*_ in T])
S['BLOSUM62 (negated)']=-np.array([B62[a][b] for p,a,b,*_ in T],float)
H=dict(zip("ACDEFGHIKLMNPQRSTVWY",[1.8,2.5,-3.5,-3.5,2.8,-.4,-3.2,4.5,-3.9,3.8,1.9,-3.5,-1.6,-3.5,-4.5,-.8,-.7,4.2,-.9,-1.3]))
S['Hydrophobicity change (|delta|)']=np.array([abs(H[b]-H[a]) for p,a,b,*_ in T])
ok=~np.isnan(S['AlphaMissense']); y=y_[ok]; Gk=G_[ok]; ln=(se[ok]<=15)
rng=np.random.default_rng(20261208); blocks=np.unique(Gk); idx={b:np.where(Gk==b)[0] for b in blocks}
picks=[np.concatenate([idx[b] for b in rng.choice(blocks,len(blocks))]) for _ in range(1000)]
out={}; m=S['THIS MODEL (frozen)'][ok]
print(f'{"predictor":40s} AUROC   low-noise  model minus predictor [block CI]')
for k,v in S.items():
    v=v[ok]; a=roc_auc_score(y,v); aln=roc_auc_score(y[ln],v[ln])
    if k.startswith('THIS'): print(f'{k:40s} {a:.3f}   {aln:.3f}'); out[k]=dict(auroc=a,lownoise=aln); continue
    d=[roc_auc_score(y[pk],m[pk])-roc_auc_score(y[pk],v[pk]) for pk in picks if y[pk].min()!=y[pk].max()]
    print(f'{k:40s} {a:.3f}   {aln:.3f}      {a and (roc_auc_score(y,m)-a):+.3f} [{np.percentile(d,2.5):+.3f}, {np.percentile(d,97.5):+.3f}]')
    out[k]=dict(auroc=a,lownoise=aln,model_minus=roc_auc_score(y,m)-a,ci95=[float(np.percentile(d,2.5)),float(np.percentile(d,97.5))])
json.dump(out,open('results/posthoc_baselines.json','w'),indent=1)
