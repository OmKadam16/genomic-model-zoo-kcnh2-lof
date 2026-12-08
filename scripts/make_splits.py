"""Block split with spatial buffer for KCNH2 (spec 001). Deterministic; writes split map + sha256.
Usage: python scripts/make_splits.py SCORES_CSV AF_PDB OUT_DIR
Test blocks are fixed by SEED before any model sees the data."""
import csv, re, sys, hashlib, json, random
import numpy as np

SEED = 20261208; BLOCK = 20; SEQ_BUF = 10; DIST_BUF = 12.0
AA3 = {'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I',
       'Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V'}

def read_pdb(path):
    seq, cb = {}, {}
    for l in open(path):
        if l.startswith('ATOM'):
            name, res, i = l[12:16].strip(), l[17:20], int(l[22:26])
            xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            if name == 'CA': seq[i] = AA3.get(res.title(), 'X'); cb.setdefault(i, xyz)
            if name == 'CB' or (name == 'CA' and res == 'GLY'): cb[i] = xyz
    return seq, cb

def main(scores, pdb, out):
    seq, cb = read_pdb(pdb); L = max(seq)
    rows = []
    for r in csv.DictReader(open(scores)):
        m = re.match(r'p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})$', r['hgvs_pro'])
        if not m or m.group(1) == m.group(3) or m.group(3) == 'Ter': continue
        ref, pos, alt = AA3[m.group(1)], int(m.group(2)), AA3[m.group(3)]
        rows.append((pos, ref, alt, float(r['score']), float(r['se']) if r['se'] not in ('', 'NA') else float('nan')))
    mism = sum(1 for p, a, _, _, _ in rows if seq.get(p) != a)
    nb = (L + BLOCK - 1) // BLOCK; ids = list(range(nb)); random.Random(SEED).shuffle(ids)
    nt, nv = round(0.2 * nb), round(0.1 * nb)
    blk = {b: 'test' for b in ids[:nt]} | {b: 'val' for b in ids[nt:nt+nv]} | {b: 'train' for b in ids[nt+nv:]}
    res_split = {p: blk[(p - 1) // BLOCK] for p in range(1, L + 1)}
    test_res = [p for p, s in res_split.items() if s == 'test']
    buf = set()
    for p in range(1, L + 1):
        if res_split[p] == 'test': continue
        if any(abs(p - t) <= SEQ_BUF for t in test_res): buf.add(p); continue
        if p in cb and any(t in cb and np.linalg.norm(cb[p] - cb[t]) < DIST_BUF for t in test_res): buf.add(p)
    lines = ['pos,ref,alt,split']
    for pos, ref, alt, _, _ in sorted(rows):
        s = res_split[pos]; s = 'buffer' if (s != 'test' and pos in buf) else s
        lines.append(f'{pos},{ref},{alt},{s}')
    body = '\n'.join(lines) + '\n'
    h = hashlib.sha256(body.encode()).hexdigest()
    import os; os.makedirs(out, exist_ok=True)
    open(f'{out}/variant_splits.csv', 'w').write(body)
    json.dump({'seed': SEED, 'block': BLOCK, 'seq_buffer': SEQ_BUF, 'dist_buffer_A': DIST_BUF,
               'blocks': {str(b): s for b, s in sorted(blk.items())}, 'variant_splits_sha256': h,
               'n_missense': len(rows), 'ref_mismatches_vs_AF_model': mism,
               'counts': {k: lines.count(k) for k in []}}, open(f'{out}/split_manifest.json', 'w'), indent=1)
    from collections import Counter
    c = Counter(l.split(',')[3] for l in lines[1:])
    print('missense', len(rows), 'ref mismatches', mism, dict(c), 'sha256', h)

if __name__ == '__main__': main(*sys.argv[1:4])
