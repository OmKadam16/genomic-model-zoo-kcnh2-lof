//! KCNH2 trafficking-loss engine. Loads the exported bundle (trees, logistic head, stacker, ESM log-prob tables and
//! position tables) and scores any KCNH2 missense variant exactly as the Python pipeline does (see `scripts/train_v3.py`).
use anyhow::{bail, Context, Result};
use serde::Deserialize;
use std::fs;
use std::path::Path;

pub const N_FEATURES: usize = 63;

#[derive(Deserialize)]
struct Tree {
    feature: Vec<i64>,
    threshold: Vec<f64>,
    left: Vec<i64>,
    right: Vec<i64>,
    value: Vec<f64>,
    missing_left: Vec<i64>,
    is_leaf: Vec<i64>,
}

#[derive(Deserialize)]
struct Trees {
    baseline: f64,
    trees: Vec<Tree>,
}

impl Trees {
    fn raw(&self, x: &[f64]) -> f64 {
        let mut s = self.baseline;
        for t in &self.trees {
            let mut n = 0usize;
            while t.is_leaf[n] == 0 {
                let xv = x[t.feature[n] as usize];
                let go_left = if xv.is_nan() { t.missing_left[n] != 0 } else { xv <= t.threshold[n] };
                n = if go_left { t.left[n] } else { t.right[n] } as usize;
            }
            s += t.value[n];
        }
        s
    }
}

#[derive(Deserialize)]
struct LogReg {
    impute: Vec<f64>,
    mean: Vec<f64>,
    scale: Vec<f64>,
    coef: Vec<f64>,
    intercept: f64,
}

#[derive(Deserialize)]
struct Stack {
    coef: Vec<f64>,
    intercept: f64,
}

#[derive(Deserialize)]
struct Bundle {
    name: String,
    seq: String,
    seq_sha256: String,
    aa: String,
    n_train: u64,
    logp: Vec<Vec<f64>>,
    pos_feats: Vec<f64>,
    n_pos_feats: usize,
    hidden_pca: Vec<f64>,
    n_hidden_pca: usize,
    blosum62: Vec<f64>,
    hyd: Vec<f64>,
    vol: Vec<f64>,
    chg: Vec<f64>,
    gbm: Trees,
    regressor: Trees,
    logreg: LogReg,
    stack: Stack,
    n_features: usize,
}

#[derive(Clone, Debug)]
pub struct Score {
    pub pos: usize,
    pub reference: char,
    pub alt: char,
    pub p_abnormal: f64,
    pub category: &'static str,
    pub p_gbm: f64,
    pub p_logreg: f64,
    pub regression: f64,
}

pub struct Engine {
    b: Bundle,
    n: usize,
    aa: Vec<char>,
    seq: Vec<char>,
    logp: Vec<Vec<f32>>,
    llr1: Vec<f32>, // n x 20: ESM-1v mean log-prob minus the wild-type one, every alt
}

fn sigmoid(x: f64) -> f64 {
    1.0 / (1.0 + (-x).exp())
}
fn logit(p: f64) -> f64 {
    let p = p.clamp(1e-4, 1.0 - 1e-4);
    (p / (1.0 - p)).ln()
}

pub fn category(p: f64) -> &'static str {
    if p >= 0.9 {
        "abnormal_strong"
    } else if p >= 0.7 {
        "abnormal_moderate"
    } else if p >= 0.5 {
        "abnormal_supporting"
    } else if p >= 0.3 {
        "indeterminate"
    } else if p >= 0.15 {
        "normal_supporting"
    } else {
        "normal_strong"
    }
}

const THREE: [(&str, char); 20] = [
    ("Ala", 'A'), ("Arg", 'R'), ("Asn", 'N'), ("Asp", 'D'), ("Cys", 'C'), ("Gln", 'Q'), ("Glu", 'E'), ("Gly", 'G'), ("His", 'H'), ("Ile", 'I'),
    ("Leu", 'L'), ("Lys", 'K'), ("Met", 'M'), ("Phe", 'F'), ("Pro", 'P'), ("Ser", 'S'), ("Thr", 'T'), ("Trp", 'W'), ("Tyr", 'Y'), ("Val", 'V'),
];

fn one_letter(tok: &str) -> Option<char> {
    if tok.chars().count() == 1 {
        let c = tok.chars().next()?.to_ascii_uppercase();
        return if "ACDEFGHIKLMNPQRSTVWY".contains(c) { Some(c) } else { None };
    }
    THREE.iter().find(|(t, _)| t.eq_ignore_ascii_case(tok)).map(|(_, c)| *c)
}

/// Parse "R56Q", "p.Arg56Gln", "KCNH2:p.R56Q" into (ref, position, alt).
pub fn parse_variant(s: &str) -> Result<(char, usize, char)> {
    let mut t = s.trim();
    if let Some(i) = t.find(':') {
        t = &t[i + 1..];
    }
    let t = t.strip_prefix("p.").unwrap_or(t);
    let d0 = t.find(|c: char| c.is_ascii_digit()).context("no position digits")?;
    let d1 = t[d0..].find(|c: char| !c.is_ascii_digit()).map(|i| i + d0).unwrap_or(t.len());
    let (r, pos, a) = (&t[..d0], &t[d0..d1], &t[d1..]);
    let reference = one_letter(r).with_context(|| format!("unknown reference amino acid '{r}'"))?;
    let alt = one_letter(a).with_context(|| format!("unknown or unsupported alternate amino acid '{a}' (missense only)"))?;
    Ok((reference, pos.parse::<usize>()?, alt))
}

impl Engine {
    pub fn load(path: &Path) -> Result<Self> {
        let b: Bundle = serde_json::from_slice(&fs::read(path).with_context(|| format!("reading {}", path.display()))?)?;
        let aa: Vec<char> = b.aa.chars().collect();
        let seq: Vec<char> = b.seq.chars().collect();
        let n = seq.len();
        if aa.len() != 20 || b.logp.len() != 7 || b.logp.iter().any(|v| v.len() != n * 20) || b.n_features != N_FEATURES
            || b.pos_feats.len() != n * b.n_pos_feats || b.hidden_pca.len() != n * b.n_hidden_pca || b.blosum62.len() != 400
            || b.n_pos_feats + b.n_hidden_pca + 22 != N_FEATURES
        {
            bail!("bundle {} has unexpected shapes", b.name);
        }
        let logp: Vec<Vec<f32>> = b.logp.iter().map(|v| v.iter().map(|&x| x as f32).collect()).collect();
        // mean of the five ESM-1v members (float32, sequential sum like numpy for 5 elements)
        let mut llr1 = vec![0f32; n * 20];
        for i in 0..n {
            let mut l1 = [0f32; 20];
            for j in 0..20 {
                let mut s = logp[2][i * 20 + j];
                for k in 3..7 {
                    s += logp[k][i * 20 + j];
                }
                l1[j] = s / 5.0f32;
            }
            let w = aa.iter().position(|&c| c == seq[i]).context("sequence has a non-standard residue")?;
            for j in 0..20 {
                llr1[i * 20 + j] = l1[j] - l1[w];
            }
        }
        Ok(Engine { b, n, aa, seq, logp, llr1 })
    }

    pub fn len(&self) -> usize {
        self.n
    }
    pub fn seq_sha256(&self) -> &str {
        &self.b.seq_sha256
    }
    pub fn name(&self) -> &str {
        &self.b.name
    }
    pub fn n_train(&self) -> u64 {
        self.b.n_train
    }
    pub fn residue(&self, pos: usize) -> Option<char> {
        if pos >= 1 && pos <= self.n { Some(self.seq[pos - 1]) } else { None }
    }
    fn idx(&self, c: char) -> usize {
        self.aa.iter().position(|&x| x == c).unwrap()
    }

    pub fn features(&self, pos: usize, alt: char) -> [f64; N_FEATURES] {
        let i = pos - 1;
        let (a, b) = (self.idx(self.seq[i]), self.idx(alt));
        let mut l = [0f32; 7];
        for k in 0..7 {
            l[k] = self.logp[k][i * 20 + b] - self.logp[k][i * 20 + a];
        }
        // mean and population std of the five ESM-1v LLRs in float32 (numpy semantics)
        let mut s = l[2];
        for k in 3..7 {
            s += l[k];
        }
        let mean = s / 5.0f32;
        let mut ss = 0f32;
        for k in 2..7 {
            let d = l[k] - mean;
            ss += d * d;
        }
        let std = (ss / 5.0f32).sqrt();
        let rank1 = (0..20).filter(|&j| self.llr1[i * 20 + j] < self.llr1[i * 20 + b]).count() as f64;
        let mut x = [0f64; N_FEATURES];
        let mut c = 0;
        let mut push = |v: f64, x: &mut [f64; N_FEATURES]| {
            x[c] = v;
            c += 1;
        };
        for k in 0..7 {
            push(l[k] as f64, &mut x);
        }
        push(mean as f64, &mut x);
        push(std as f64, &mut x);
        push(rank1, &mut x);
        push(self.b.blosum62[a * 20 + b], &mut x);
        push(self.b.hyd[b] - self.b.hyd[a], &mut x);
        push(self.b.vol[b] - self.b.vol[a], &mut x);
        push(self.b.chg[b] - self.b.chg[a], &mut x);
        push(self.b.hyd[a], &mut x);
        push(self.b.vol[a], &mut x);
        push(self.b.hyd[b], &mut x);
        push(self.b.vol[b], &mut x);
        let (ra, ab) = (self.seq[i], alt);
        push((ab == 'P') as u8 as f64, &mut x);
        push((ra == 'G') as u8 as f64, &mut x);
        push((ra == 'P') as u8 as f64, &mut x);
        push((ab == 'G') as u8 as f64, &mut x);
        for k in 0..self.b.n_pos_feats {
            push(self.b.pos_feats[i * self.b.n_pos_feats + k], &mut x);
        }
        for k in 0..self.b.n_hidden_pca {
            push(self.b.hidden_pca[i * self.b.n_hidden_pca + k], &mut x);
        }
        debug_assert_eq!(c, N_FEATURES);
        x
    }

    pub fn score(&self, pos: usize, alt: char) -> Result<Score> {
        let reference = self.residue(pos).with_context(|| format!("position {pos} is outside 1..{}", self.n))?;
        if !self.aa.contains(&alt) || alt == reference {
            bail!("alternate amino acid must be one of the 19 other residues");
        }
        let x = self.features(pos, alt);
        let p_gbm = sigmoid(self.b.gbm.raw(&x));
        let reg = self.b.regressor.raw(&x);
        let lr = &self.b.logreg;
        let mut z = lr.intercept;
        for k in 0..N_FEATURES {
            let v = if x[k].is_nan() { lr.impute[k] } else { x[k] };
            z += (v - lr.mean[k]) / lr.scale[k] * lr.coef[k];
        }
        let p_lr = sigmoid(z);
        let st = &self.b.stack;
        let s = logit(p_gbm) * st.coef[0] + logit(p_lr) * st.coef[1] + (-reg / 50.0) * st.coef[2] + st.intercept;
        let p = sigmoid(s);
        Ok(Score { pos, reference, alt, p_abnormal: p, category: category(p), p_gbm, p_logreg: p_lr, regression: reg })
    }

    pub fn all_variants(&self) -> Vec<(usize, char)> {
        let mut v = Vec::with_capacity(self.n * 19);
        for i in 0..self.n {
            for &a in &self.aa {
                if a != self.seq[i] {
                    v.push((i + 1, a));
                }
            }
        }
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn parses_formats() {
        assert_eq!(parse_variant("R56Q").unwrap(), ('R', 56, 'Q'));
        assert_eq!(parse_variant("p.Arg56Gln").unwrap(), ('R', 56, 'Q'));
        assert_eq!(parse_variant("KCNH2:p.R56Q").unwrap(), ('R', 56, 'Q'));
        assert_eq!(parse_variant(" p.Arg56gln ").unwrap(), ('R', 56, 'Q'));
    }
    #[test]
    fn rejects_bad_input() {
        assert!(parse_variant("R56*").is_err());
        assert!(parse_variant("R56Ter").is_err());
        assert!(parse_variant("Arg").is_err());
        assert!(parse_variant("56Q").is_err());
        assert!(parse_variant("R56").is_err());
    }
    #[test]
    fn categories() {
        assert_eq!(category(0.95), "abnormal_strong");
        assert_eq!(category(0.5), "abnormal_supporting");
        assert_eq!(category(0.0), "normal_strong");
    }
}
