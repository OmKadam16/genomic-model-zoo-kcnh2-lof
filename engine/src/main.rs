use anyhow::{bail, Result};
use clap::{Parser, Subcommand};
use kcnh2_engine::{parse_variant, Engine};
use serde_json::json;
use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

#[derive(Parser)]
#[command(name = "kcnh2-engine", about = "KCNH2 trafficking-loss model, Rust engine (research use only)")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Score variants such as R56Q, p.Arg56Gln, KCNH2:p.R56Q (comma separated). Prints a JSON array.
    Score {
        #[arg(long)]
        bundle: PathBuf,
        #[arg(long)]
        variants: String,
    },
    /// All 19 substitutions at one position.
    Position {
        #[arg(long)]
        bundle: PathBuf,
        #[arg(long)]
        pos: usize,
    },
    /// Score all 22,021 missense variants into a CSV.
    Table {
        #[arg(long)]
        bundle: PathBuf,
        #[arg(long)]
        out: PathBuf,
    },
    /// Compare with the unrounded Python reference (pos,ref,alt,p). Exits non-zero beyond --tol.
    Parity {
        #[arg(long)]
        bundle: PathBuf,
        #[arg(long)]
        reference: PathBuf,
        #[arg(long, default_value_t = 1e-6)]
        tol: f64,
    },
    /// Print the 63 features for one variant (debugging / parity).
    Features {
        #[arg(long)]
        bundle: PathBuf,
        #[arg(long)]
        variant: String,
    },
    /// Bundle information.
    Info {
        #[arg(long)]
        bundle: PathBuf,
    },
}

fn main() -> Result<()> {
    match Cli::parse().cmd {
        Cmd::Features { bundle, variant } => {
            let e = Engine::load(&bundle)?;
            let (_, pos, a) = parse_variant(&variant)?;
            println!("{}", serde_json::to_string(&e.features(pos, a).to_vec())?);
        }
        Cmd::Info { bundle } => {
            let e = Engine::load(&bundle)?;
            println!("{}", json!({"model": e.name(), "residues": e.len(), "seq_sha256": e.seq_sha256(), "n_train_variants": e.n_train()}));
        }
        Cmd::Score { bundle, variants } => {
            let e = Engine::load(&bundle)?;
            let mut out = vec![];
            for v in variants.split(',').filter(|s| !s.trim().is_empty()) {
                let r = parse_variant(v).and_then(|(r, pos, a)| {
                    let s = e.score(pos, a)?;
                    if s.reference != r {
                        bail!("reference residue at position {pos} is {} in UniProt Q12809, not {r}", s.reference);
                    }
                    Ok(s)
                });
                out.push(match r {
                    Ok(s) => json!({"variant": format!("{}{}{}", s.reference, s.pos, s.alt), "p_abnormal_trafficking": (s.p_abnormal * 1e4).round() / 1e4,
                        "evidence_category": s.category}),
                    Err(err) => json!({"variant": v.trim(), "error": err.to_string()}),
                });
            }
            println!("{}", serde_json::to_string(&out)?);
        }
        Cmd::Position { bundle, pos } => {
            let e = Engine::load(&bundle)?;
            let Some(r) = e.residue(pos) else { bail!("position {pos} is outside 1..{}", e.len()) };
            let mut out = vec![];
            for (p, a) in e.all_variants().into_iter().filter(|(p, _)| *p == pos) {
                let s = e.score(p, a)?;
                out.push(json!({"variant": format!("{r}{p}{a}"), "p_abnormal_trafficking": (s.p_abnormal * 1e4).round() / 1e4, "evidence_category": s.category}));
            }
            println!("{}", serde_json::to_string(&out)?);
        }
        Cmd::Table { bundle, out } => {
            let t = Instant::now();
            let e = Engine::load(&bundle)?;
            let load = t.elapsed();
            let t = Instant::now();
            let mut f = std::io::BufWriter::new(fs::File::create(&out)?);
            writeln!(f, "pos,ref,alt,p_abnormal_trafficking,evidence_category")?;
            let vs = e.all_variants();
            for (p, a) in &vs {
                let s = e.score(*p, *a)?;
                writeln!(f, "{},{},{},{:.4},{}", p, s.reference, a, s.p_abnormal, s.category)?;
            }
            eprintln!("loaded bundle in {:?}; scored {} variants in {:?}", load, vs.len(), t.elapsed());
        }
        Cmd::Parity { bundle, reference, tol } => {
            let e = Engine::load(&bundle)?;
            let (mut n, mut worst, mut bad, mut cat_diff) = (0usize, 0f64, 0usize, 0usize);
            for line in fs::read_to_string(&reference)?.lines().skip(1) {
                let c: Vec<&str> = line.split(',').collect();
                let (pos, alt, want): (usize, char, f64) = (c[0].parse()?, c[2].chars().next().unwrap(), c[3].parse()?);
                let want_cat = c.get(4).copied();
                let s = e.score(pos, alt)?;
                let d = (s.p_abnormal - want).abs();
                n += 1;
                worst = worst.max(d);
                if d > tol {
                    bad += 1;
                }
                if want_cat.map_or(kcnh2_engine::category(want), |x| x) != s.category {
                    cat_diff += 1;
                }
            }
            println!("{}", json!({"variants": n, "max_abs_diff": worst, "above_tolerance": bad, "tolerance": tol, "category_disagreements": cat_diff}));
            if bad > 0 {
                std::process::exit(1);
            }
        }
    }
    Ok(())
}
