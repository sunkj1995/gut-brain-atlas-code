"""Reproduce atlas quality checks and the manual annotation release from retained records."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent

def qc(path, out):
    data=pd.read_csv(path,sep="\t",usecols=["barcode","sample_id","canonical_animal_id","assay_modality","condition","nFeature_RNA","percent.mito"])
    if data.isna().any().any() or data.barcode.duplicated().any():
        raise ValueError("Incomplete QC records or duplicated barcodes")
    strata=["assay_modality","condition","canonical_animal_id","sample_id"]
    data["passes_thresholds"]=(data.nFeature_RNA>=501)&(data["percent.mito"]<25)
    libraries=data.groupby(strata,as_index=False).agg(profiles=("barcode","size"),passing=("passes_thresholds","sum"),
          min_detected_genes=("nFeature_RNA","min"),max_mito_percent=("percent.mito","max"))
    libraries.to_csv(out,sep="\t",index=False)
    counts=data.assay_modality.value_counts().to_dict()
    if len(libraries)!=102 or data.sample_id.nunique()!=102 or data.canonical_animal_id.nunique()!=12 or counts!={"scRNA":608145,"snRNA":377341} or not data.passes_thresholds.all():
        raise ValueError("Retained profiles or library coverage differ from the atlas")
    print(f"{len(data):,} unique profiles in {len(libraries)} libraries passed both recorded QC thresholds.")

def annotate(path,out):
    columns=["barcode","tissue_or_region","assay_modality","celltype_major_v1_2_1","annotation_cluster_v1_2_1","analysis_label_v1_2_1"]
    data=pd.read_csv(path,sep="\t",usecols=columns)
    if len(data)!=985486 or data.barcode.isna().any() or data.barcode.duplicated().any():
        raise ValueError("Input does not match the frozen retained-barcode universe")
    neuronal=data.assay_modality.eq("snRNA") & data.celltype_major_v1_2_1.eq("Neuron")
    other=data.assay_modality.eq("scRNA") & data.celltype_major_v1_2_1.notna() & data.celltype_major_v1_2_1.ne("Neuron")
    labels=pd.read_csv(HERE/"neuronal_cluster_labels.tsv",sep="\t").set_index("cluster_key",verify_integrity=True)
    selected=data.loc[neuronal].copy()
    old=selected.annotation_cluster_v1_2_1.map(labels.old_cell_type)
    sizes=selected.annotation_cluster_v1_2_1.value_counts().reindex(labels.index)
    if len(labels)!=130 or not sizes.eq(labels.n_nuclei).all() or not old.eq(selected.analysis_label_v1_2_1).all():
        raise ValueError("Stable cluster membership, counts or original labels differ from the adjudication table")
    data["cell_type"]=data.analysis_label_v1_2_1
    data.loc[neuronal,"cell_type"]=selected.annotation_cluster_v1_2_1.map(labels.final_cell_type)
    active=data.loc[neuronal|other,["barcode","tissue_or_region","assay_modality","cell_type"]]
    if len(active)!=871782 or active.isna().any().any():raise ValueError("Incomplete annotation coverage")
    active.to_csv(out,sep="\t",index=False)
    print(f"Reconstructed {len(active):,} annotations in the two modality-specific analysis populations.")

def embedding(path,display,labels):
    left=pd.read_csv(path,sep="\t").set_index("cell_barcode")
    right=pd.read_csv(display,sep="\t").set_index("cell_barcode")
    if not left.index.is_unique or not right.index.is_unique or len(left)!=29784 or set(left.index)!=set(right.index):
        raise ValueError("Displayed barcode sets differ")
    right=right.reindex(left.index)
    if not np.allclose(left[["UMAP_1","UMAP_2"]],right[["UMAP_1","UMAP_2"]],rtol=0,atol=1e-10):
        raise ValueError("Displayed UMAP coordinates differ")
    if not left.assay_modality.eq(right.assay_modality).all():raise ValueError("Display modality differs")
    print("Verified all 29,784 plotted barcodes, coordinates and assay modalities.")
    if labels:
        cols=["barcode","annotation_cluster_v1_2_1","analysis_label_v1_2_1","celltype_major_v1_2_1"]
        md=pd.read_csv(labels,sep="\t",usecols=cols).set_index("barcode").loc[left.index]
        if not md.celltype_major_v1_2_1.eq(left.celltype_major_v1_2_1).all():raise ValueError("Frozen major classes differ")
        groups=md.celltype_major_v1_2_1.replace({"Fibroblast":"Fibroblast/Pericyte/SMC","Monocyte/Macrophage/DC":"Other myeloid"})
        groups=groups.mask(md.analysis_label_v1_2_1.eq("Schwann"),"Peripheral glia")
        decisions=pd.read_csv(HERE/"neuronal_cluster_labels.tsv",sep="\t")
        cga=decisions.loc[decisions.final_cell_type.eq("Cga+ neuroendocrine cells"),"cluster_key"]
        groups=groups.mask(md.annotation_cluster_v1_2_1.isin(cga),"Neuroendocrine")
        if not groups.eq(right.proposed_display_class).all():raise ValueError("Final display classes differ")
        print("Reproduced all final panel d display classes from the frozen records and curated labels.")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest="stage",required=True)
    for name in ["qc","annotate","verify-embedding"]:
        mode=sub.add_parser(name)
        mode.add_argument("input",type=Path)
        mode.add_argument("display" if name=="verify-embedding" else "output",type=Path)
        if name=="verify-embedding":mode.add_argument("--labels",type=Path,help="Full retained-barcode annotation metadata")
    args=parser.parse_args()
    if args.stage=="verify-embedding":embedding(args.input,args.display,args.labels)
    elif args.stage=="qc":qc(args.input,args.output)
    else:annotate(args.input,args.output)

