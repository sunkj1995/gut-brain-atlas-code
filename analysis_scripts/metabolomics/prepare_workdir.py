"""Create an analysis directory from the supplied mouse data and frozen annotations."""
import argparse
import hashlib
from pathlib import Path
import shutil

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("work_dir", type=Path, help="New directory for inputs and outputs")
args = parser.parse_args()
here = Path(__file__).resolve().parent
work = args.work_dir.resolve()
if work.exists() and any(work.iterdir()):
    parser.error("Choose a new or empty directory.")
inputs = here / "inputs"
rank_file = "frozen_MAST_SPF_minus_GF_ranks.tsv.gz"
rank_parts = [Path("results") / (rank_file + suffix) for suffix in (".part01", ".part02")]
present = [(inputs / "rna_pathways" / part).is_file() for part in rank_parts]
if any(present) and not all(present):
    parser.error("The split RNA rank table requires both .part01 and .part02.")

work.mkdir(parents=True, exist_ok=True)
stage_names = {"abundance": "metabolite_rerun/inputs", "rna_pathways": "transcriptome_rerun"}
for item in inputs.iterdir():
    target = work / stage_names.get(item.name, item.name)
    if item.is_dir():
        shutil.copytree(item, target)
    else:
        shutil.copy2(item, target)
(work / "sensitivity").mkdir()
# The complete ranked table is split so the individual files can also be uploaded in a browser.
if all(present):
    staged_rna = work / "transcriptome_rerun"
    table = staged_rna / "results" / rank_file
    with table.open("xb") as output:
        for part in rank_parts:
            with (staged_rna / part).open("rb") as source:
                shutil.copyfileobj(source, output)
    with table.open("rb") as source:
        checksum = hashlib.sha256(source.read()).hexdigest()
    if checksum != "4b78eb998a9e577ccad1de7624c797b8585fcd96474f209bc846103862567d2b":
        raise ValueError("The RNA rank table does not match the release checksum.")
    for part in rank_parts:
        (staged_rna / part).unlink()
print(work)
