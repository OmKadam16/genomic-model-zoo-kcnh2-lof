"""AlphaMissense baseline on NON-TEST variants only (never opens test rows)."""
import csv, re, sys
import numpy as np
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
AA3 = {'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V'}
scores, am_csv, splits = sys.argv[1:4]
sp = {}
for r in csv.DictReader(open(splits)): sp[(int(r['pos']), r['ref'], r['alt'])] = r['split']
am = {r['protein_variant']: float(r['am_pathogenicity']) for r in csv.DictReader(open(am_csv))}
X = []
for r in csv.DictReader(open(scores)):
    m = re.match(r'p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$', r['hgvs_pro'])
    if not m or m.group(3) in ('Ter',) or m.group(1) == m.group(3): continue
    k = (int(m.group(2)), AA3[m.group(1)], AA3[m.group(3)])
    s = sp[k]
    if s == 'test': continue                     # never read test rows
    a = am.get(f'{k[1]}{k[0]}{k[2]}')
    if a is None: continue
    X.append((s, float(r['score']), float(r['se']) if r['se'] not in ('', 'NA') else np.nan, a))
for name, sel in [('train+val', lambda s: s in ('train', 'val')), ('train+val+buffer', lambda s: True)]:
    d = np.array([(sc, se, a) for s, sc, se, a in X if sel(s)])
    y = (d[:, 0] < 58).astype(int)
    print(f'{name}: n={len(d)} abnormal(<58% WT)={y.mean():.3f}  AUROC(AM)={roc_auc_score(y, d[:,2]):.3f}  Spearman(AM, trafficking)={spearmanr(d[:,2], d[:,0])[0]:.3f}')
    ok = d[:, 1] <= 15
    print(f'   low-noise subset SE<=15: n={ok.sum()} AUROC(AM)={roc_auc_score(y[ok], d[ok,2]):.3f}')
