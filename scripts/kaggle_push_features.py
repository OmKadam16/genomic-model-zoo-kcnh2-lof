"""Push the ESM feature job to Kaggle (private GPU kernel) and optionally fetch the output.

  python scripts/kaggle_push_features.py            # push and wait, then download to runs/esm_features/
  python scripts/kaggle_push_features.py --no-wait  # push and return
  python scripts/kaggle_push_features.py --fetch    # download output of the last push

Needs the Kaggle CLI logged in (~/.kaggle/kaggle.json or KAGGLE_USERNAME/KAGGLE_KEY).
The job embeds scripts/esm_features.py and the KCNH2 FASTA, so Kaggle needs no GitHub access.
"""
import argparse, json, subprocess, sys, time, os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
NAME = "kcnh2-esm-features"
MODELS = ["facebook/esm2_t33_650M_UR50D", "facebook/esm2_t36_3B_UR50D"] + \
         [f"facebook/esm1v_t33_650M_UR90S_{i}" for i in range(1, 6)]

def sh(*c, check=True):
    r = subprocess.run(c, cwd=ROOT, capture_output=True, text=True)
    if check and r.returncode: sys.exit(f"failed: {' '.join(c)}\n{r.stdout}\n{r.stderr}")
    return r.stdout.strip()

def username():
    u = os.environ.get("KAGGLE_USERNAME")
    if u: return u
    p = Path.home() / ".kaggle" / "kaggle.json"
    return json.loads(p.read_text())["username"]

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--no-wait", action="store_true"); ap.add_argument("--fetch", action="store_true")
    a = ap.parse_args(); kernel = f"{username()}/{NAME}"; out = ROOT / "runs" / "esm_features"
    if not a.fetch:
        build = ROOT / "build" / "kaggle" / NAME; build.mkdir(parents=True, exist_ok=True)
        code = (ROOT / "scripts" / "esm_features.py").read_text()
        fasta = (ROOT / "features" / "KCNH2_Q12809.fasta").read_text()
        run = ("import subprocess, sys, pathlib\n"
               f"pathlib.Path('/kaggle/working/esm_features.py').write_text({code!r})\n"
               f"pathlib.Path('/kaggle/working/KCNH2_Q12809.fasta').write_text({fasta!r})\n"
               "pathlib.Path('/kaggle/working/out').mkdir(exist_ok=True)\n"
               "subprocess.run(['nvidia-smi'], check=False)\n"
               f"subprocess.run([sys.executable, '/kaggle/working/esm_features.py', '--fasta', '/kaggle/working/KCNH2_Q12809.fasta', "
               f"'--out', '/kaggle/working/out/kcnh2_esm_features.npz', '--models'] + {MODELS!r}, check=True)\n")
        (build / "run.py").write_text(run)
        (build / "kernel-metadata.json").write_text(json.dumps({
            "id": kernel, "title": NAME, "code_file": "run.py", "language": "python", "kernel_type": "script",
            "is_private": True, "enable_gpu": True, "enable_internet": True,
            "dataset_sources": [], "competition_sources": [], "kernel_sources": []}, indent=2))
        print(sh("kaggle", "kernels", "push", "-p", str(build)))
        if a.no_wait: return
        while True:
            time.sleep(60); st = sh("kaggle", "kernels", "status", kernel, check=False).lower(); print(time.strftime("%H:%M"), st)
            if "complete" in st: break
            if "error" in st or "cancel" in st: sys.exit(f"Kaggle run failed: https://www.kaggle.com/code/{kernel}")
    out.mkdir(parents=True, exist_ok=True)
    print(sh("kaggle", "kernels", "output", kernel, "-p", str(out)))

if __name__ == "__main__": main()
