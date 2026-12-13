"""Unrounded Python reference for the Rust parity test: scores every KCNH2 missense with the frozen model.
usage: python scripts/make_parity_reference.py <same 5 args as export_engine_bundle.py> -> release/parity_reference.csv"""
import sys, csv, joblib
src=open('scripts/train_v1.py').read().split('def gbc')[0]
exec(compile(src,'train_v1_head','exec'))
art=joblib.load('models/final_v3.pkl'); g,l,r=art['base']; st=art['stack']
cat={(x['pos'],x['alt']):x['evidence_category'] for x in csv.DictReader(open('release/kcnh2_scores.csv'))}
vs=[(i+1,AA[j]) for i in range(len(seq)) for j in range(20) if AA[j]!=seq[i]]
Xa=np.array([feats(p,seq[p-1],a) for p,a in vs],float)
pg=np.clip(g.predict_proba(Xa)[:,1],1e-4,1-1e-4); pl=np.clip(l.predict_proba(Xa)[:,1],1e-4,1-1e-4); rg=r.predict(Xa)
p=st.predict_proba(np.column_stack([np.log(pg/(1-pg)),np.log(pl/(1-pl)),-rg/50]))[:,1]
w=csv.writer(open('release/parity_reference.csv','w')); w.writerow(['pos','ref','alt','p_unrounded','evidence_category'])
for (pos,a),pp in zip(vs,p): w.writerow([pos,seq[pos-1],a,repr(float(pp)),cat[(str(pos),a)]])
print('wrote',len(vs),'rows')
