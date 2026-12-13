"""Score every KCNH2 missense variant (1,159 x 19) with the frozen model. Flags which variants were in training."""
import sys, joblib
src=open('scripts/train_v1.py').read().split('def gbc')[0]
exec(compile(src,'train_v1_head','exec'))
def logit(p): p=np.clip(p,1e-4,1-1e-4); return np.log(p/(1-p))
art=joblib.load('models/final_v3.pkl'); g,l,r=art['base']
meas={}
for rr in csv.DictReader(open(scores)):
    m=re.match(r'p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$',rr['hgvs_pro'])
    if m and m.group(3)!='Ter' and m.group(1)!=m.group(3): meas[(int(m.group(2)),A3[m.group(1)],A3[m.group(3)])]=float(rr['score'])
V=[(i+1,seq[i],b) for i in range(N) for b in AA if b!=seq[i]]
Xv=np.array([feats(p,a,b) for p,a,b in V],float)
Z=np.column_stack([logit(g.predict_proba(Xv)[:,1]),logit(l.predict_proba(Xv)[:,1]),-r.predict(Xv)/50]); p=art['stack'].predict_proba(Z)[:,1]
def cat(x): return ('abnormal_strong' if x>=.9 else 'abnormal_moderate' if x>=.7 else 'abnormal_supporting' if x>=.5 else 'indeterminate' if x>=.3 else 'normal_supporting' if x>=.15 else 'normal_strong')
with open('release/kcnh2_scores.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['pos','ref','alt','p_abnormal_trafficking','evidence_category','split','in_training','measured_trafficking_pct_wt'])
    for (pp,a,b),x in zip(V,p):
        s=sp.get((pp,a,b),'unmeasured'); w.writerow([pp,a,b,round(float(x),4),cat(x),s,int(s in('train','val','buffer')),meas.get((pp,a,b),'')])
print(len(V),'variants scored; in_training', sum(sp.get((pp,a,b))in('train','val','buffer') for pp,a,b in V))
