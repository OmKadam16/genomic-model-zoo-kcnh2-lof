"""AUROC confidence-interval half-width (Hanley-McNeil) for planning test-set size."""
import math, sys

def hm_se(auc, n_pos, n_neg):
    q1 = auc / (2 - auc); q2 = 2 * auc**2 / (1 + auc)
    v = (auc*(1-auc) + (n_pos-1)*(q1-auc**2) + (n_neg-1)*(q2-auc**2)) / (n_pos*n_neg)
    return math.sqrt(v)

if __name__ == "__main__":
    print("AUC=0.88; half-width of 95% CI (single AUROC)")
    for n in (88, 250, 500, 1000, 3000):
        for prev in (0.2, 0.35, 0.5):
            npos = round(n*prev); nneg = n-npos
            print(f"n={n:5d} prev={prev:.2f}  +/-{1.96*hm_se(0.88,npos,nneg):.3f}")
