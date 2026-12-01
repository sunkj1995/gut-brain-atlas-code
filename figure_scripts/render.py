"""Render the data panels for the seven main and ten Extended Data figures."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import pymupdf

HERE = Path(__file__).resolve().parent
JOBS = (
    "figure1", "figure2a.R", "figure2b.R", "figure2c.R", "figure2d", "figure2ef",
    "figure3", "figure4", "figure4g", "figure5", "figure6", "figure7",
    "extended1", "layout_ed2_3", "extended4_7", "extended8", "extended9",
    "extended10", "lineages_ed4_6_7", "layout_ed7_8", "layout_ed4_7",
)

def place(page, path, box):
    with pymupdf.open(path) as source:
        page.show_pdf_page(pymupdf.Rect(box), source, 0)

def collect(work, output, panel_a=None):
    # Place only original author artwork or vector layers rendered from plot_data.
    fig = pymupdf.open(work/"figure1/numerical_panels.pdf")
    if panel_a:
        with pymupdf.open(panel_a) as source:
            if len(source) != 1 or source[0].rect.height > fig[0].rect.height * .53:
                raise ValueError("Supply the standalone Figure 1a author schematic only.")
            box = pymupdf.Rect(0, 0, fig[0].rect.width, source[0].rect.height)
            fig[0].show_pdf_page(box, source, 0, overlay=False)
    fig.save(output/("Figure1.pdf" if panel_a else "Figure1b-g.pdf"))
    fig.close()
    fig = pymupdf.open()
    page = fig.new_page(width=510.236, height=664.333)
    parts = (
        ("a", "figure2a/work/panels/PDF/panel_a.pdf", (0, 3, 510, 171)),
        ("b", "figure2b/output/pdf/Fig2D_TRADE_TI_regional_lineage_landscape.pdf", (0, 179, 300, 332)),
        ("c", "figure2c/source_redraw/Fig2F_membership_corrected.pdf", (306, 178, 510, 334)),
        ("d", "figure2d/Figure2d.pdf", (0, 350, 235, 514)),
        ("e", "figure2ef/panel_e.pdf", (239, 352, 510, 514)),
        ("f", "figure2ef/panel_f.pdf", (0, 519, 510.236, 664.333)),
    )
    for letter, field, rect in parts:
        place(page, work/field, rect)
        page.insert_text((rect[0]+3, rect[1]+8),letter,fontname="hebo",fontsize=8)
    fig.save(output/"Figure2.pdf")
    fig.close()
    fig = pymupdf.open(work/"figure4/Figure4a-f.pdf")
    place(fig[0],work/"figure4g/Figure4g.pdf",(278,570,510.236,731))
    fig.save(output/"Figure4.pdf")
    fig.close()
    single = {"Figure3":"figure3/Figure_03","Figure5":"figure5/Figure_05",
              "Figure6":"figure6/Figure_06","Figure7":"figure7/Figure_07",
              "Extended_Data_Figure1":"extended1/ED1a-d",
              "Extended_Data_Figure8":"layout_ed7_8/Extended_Data_Figure_08",
              "Extended_Data_Figure9":"extended9/ED9_artwork",
              "Extended_Data_Figure10":"extended10/Extended_Data_Figure_10"}
    for i in range(2,8):
        folder="layout_ed2_3" if i<4 else "layout_ed4_7"
        single[f"Extended_Data_Figure{i}"]=f"{folder}/Extended_Data_Figure_{i:02d}"
    for name, filename in single.items():
        shutil.copyfile(work/(filename+".pdf"), output/(name+".pdf"))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--panel-1a",type=Path,help="Optional standalone author schematic PDF")
    args=p.parse_args()
    dest=args.output.resolve()
    if dest.is_relative_to(HERE):
        p.error("Choose an output directory outside the figure code and its inputs.")
    dest.mkdir(parents=True,exist_ok=True)
    work=dest/"panels"
    for job in JOBS:
        r=job.endswith(".R")
        name=job[:-2] if r else job
        folder=work/name
        folder.mkdir(parents=True,exist_ok=True)
        env=dict(os.environ, ATLAS_FIGURE_OUTPUT=str(folder), MPLBACKEND="Agg",
                 FIG2_SOURCE_DIR=str(HERE/"plot_data/Figure2"),
                 FIG2_OUTPUT_DIR=str(folder), PYTHONDONTWRITEBYTECODE="1")
        exe=args.rscript if r else sys.executable
        script=HERE/(job if r else job+".py")
        subprocess.run([exe,str(script)],env=env,cwd=folder,check=True)
    collect(work,dest,args.panel_1a)
    print("Rendered seven main and ten Extended Data figure files in",dest)

if __name__=="__main__":
    main()

