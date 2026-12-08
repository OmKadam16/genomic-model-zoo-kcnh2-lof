"""Masked-marginal features for every position of KCNH2 from several ESM models (runs on a GPU).

For each model and each position i, mask residue i inside a <=1022-residue window centred on i
(KCNH2 is 1,159 aa, longer than the 1,022-residue limit), and save the log-probabilities of all 20 amino acids
plus the last-layer hidden state at the masked position. LLR(ref->alt) = logp[alt] - logp[ref] is derived later.
No labels are used here, so this file is safe to share between train, validation and test.

  python scripts/esm_features.py --fasta features/KCNH2_Q12809.fasta --out out/kcnh2_esm_features.npz \
      --models facebook/esm2_t33_650M_UR50D facebook/esm2_t36_3B_UR50D facebook/esm1v_t33_650M_UR90S_1 ...
"""
import argparse, hashlib, json, time
import numpy as np, torch

ALPHABET = ['<cls>', '<pad>', '<eos>', '<unk>', 'L', 'A', 'G', 'V', 'S', 'E', 'R', 'T', 'I', 'D', 'P', 'K', 'Q', 'N',
            'F', 'Y', 'M', 'H', 'W', 'C', 'X', 'B', 'U', 'Z', 'O', '.', '-', '<null_1>', '<mask>']
TOK = {t: i for i, t in enumerate(ALPHABET)}
AA = list("ACDEFGHIKLMNPQRSTVWY")
AA_IDS = [TOK[a] for a in AA]
MAXRES = 1022


def window(i, L):
    start = min(max(i - MAXRES // 2, 0), max(L - MAXRES, 0))
    return start, min(start + MAXRES, L)


@torch.no_grad()
def run_model(model, seq, device, bs=8, keep_hidden=True):
    L = len(seq); ids = [TOK[c] for c in seq]
    logp = np.zeros((L, 20), np.float32); hid = None
    for b0 in range(0, L, bs):
        batch, masks = [], []
        for i in range(b0, min(b0 + bs, L)):
            s, e = window(i, L)
            t = [TOK['<cls>']] + ids[s:e] + [TOK['<eos>']]
            m = i - s + 1; t[m] = TOK['<mask>']
            batch.append(t); masks.append(m)
        n = max(len(t) for t in batch)
        x = torch.full((len(batch), n), TOK['<pad>'], dtype=torch.long)
        for k, t in enumerate(batch): x[k, :len(t)] = torch.tensor(t)
        x = x.to(device)
        out = model(input_ids=x, attention_mask=(x != TOK['<pad>']).long(), output_hidden_states=keep_hidden)
        lg = torch.log_softmax(out.logits.float(), -1)
        for k, m in enumerate(masks):
            logp[b0 + k] = lg[k, m, AA_IDS].cpu().numpy()
            if keep_hidden:
                h = out.hidden_states[-1][k, m].float().cpu().numpy()
                if hid is None: hid = np.zeros((L, h.shape[0]), np.float16)
                hid[b0 + k] = h
    return logp, hid


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--fasta', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--models', nargs='+', required=True)
    ap.add_argument('--hidden-for', nargs='*', default=['esm2_t33_650M_UR50D', 'esm2_t36_3B_UR50D'])
    ap.add_argument('--bs', type=int, default=8)
    a = ap.parse_args()
    from transformers import EsmForMaskedLM
    seq = ''.join(l.strip() for l in open(a.fasta) if not l.startswith('>'))
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    arrays, manifest = {}, {'seq_sha256': hashlib.sha256(seq.encode()).hexdigest(), 'length': len(seq),
                            'device': dev, 'torch': torch.__version__, 'models': {}}
    for name in a.models:
        t0 = time.time()
        m = EsmForMaskedLM.from_pretrained(name, torch_dtype=torch.float16 if dev == 'cuda' else torch.float32)
        m = m.to(dev).eval()
        key = name.rstrip('/').split('/')[-1]
        logp, hid = run_model(m, seq, dev, a.bs, keep_hidden=any(h in key for h in a.hidden_for))
        arrays[f'{key}__logp'] = logp
        if hid is not None: arrays[f'{key}__hidden'] = hid
        manifest['models'][key] = {'seconds': round(time.time() - t0, 1), 'hidden': None if hid is None else hid.shape[1]}
        print(key, manifest['models'][key], flush=True)
        del m; torch.cuda.empty_cache() if dev == 'cuda' else None
    np.savez_compressed(a.out, **arrays)
    json.dump(manifest, open(a.out.replace('.npz', '.manifest.json'), 'w'), indent=1)

if __name__ == '__main__': main()
