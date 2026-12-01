"""Run one registered disease-comparison analysis."""
import argparse
import os
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
STAGES = {
    "mast": ("01_mast_signatures.R",),
    "mouse-enrichment": ("02_mouse_enrichment.R",),
    "mouse-scores": ("03_mouse_scores.R",),
    "gwas": ("05_gwas.R",),
    "human-prepare": ("human_donor_models.R", "prepare"),
    "human-fit": ("human_donor_models.R", "fit"),
    "human-diagnostics": ("human_fit_diagnostics.R",),
    "human-transfer": ("04_human_transfer.R",),
    "prioritize": ("06_prioritize.R",),
}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=STAGES)
    parser.add_argument("--inputs", type=Path, required=True, help="Directory of local study aggregates and GEO files.")
    parser.add_argument("--out", type=Path, default=Path("disease-results"))
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    env = os.environ.copy()
    env.update(ATLAS_DISEASE_INPUT=str(args.inputs.resolve()),
               ATLAS_DISEASE_OUTPUT=str(args.out.resolve()), LC_ALL="C", LANG="en_US.UTF-8")
    subprocess.run([args.rscript, "--vanilla", *STAGES[args.stage]], cwd=HERE, env=env, check=True)
