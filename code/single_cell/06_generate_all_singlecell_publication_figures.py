# -*- coding: utf-8 -*-
"""
Generate all selected single-cell publication figures as separate files.

The script uses the processed H5AD for saved UMAP coordinates and
cell-level descriptive expression. It uses the current donor-aware CSV tables
for every patient-level inferential plot. It does not reopen the 1.2-GB raw H5,
repeat preprocessing, or recompute UMAP.

Outputs
-------
publication_singlecell_figures/
    main/
    supplementary/
    figure_manifest.csv
    README.txt

Each plot is saved as 600-dpi PNG and PDF.

Run
---
conda activate il17rb_sc
python -m pip install anndata numpy pandas scipy matplotlib statsmodels
python 06_generate_all_singlecell_publication_figures.py
"""
from __future__ import annotations

import json, platform, re, sys
from pathlib import Path
from typing import Sequence

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
import scipy
import statsmodels
import statsmodels.api as sm

BASE = Path.cwd()
H5ADS = [BASE/"figs_sc"/"adata_processed2.h5ad", BASE/"adata_processed(1).h5ad", BASE/"adata_processed.h5ad", BASE/"adata_processed_1.h5ad"]
METAS = [BASE/"GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz", BASE/"GSE178341_crc10x_full_c295v4_submit_metatables.csv"]
CLUSTERS = [BASE/"GSE178341_crc10x_full_c295v4_submit_cluster.csv.gz", BASE/"GSE178341_crc10x_full_c295v4_submit_cluster.csv"]
TDIR = BASE/"results_sc_revision"/"tables"
FILES = {
    "ct": TDIR/"03_donor_celltype_IL17RB_summary.csv",
    "pool": TDIR/"03_donor_celltype_IL17RB_with_pooled_nonepithelial.csv",
    "loc_test": TDIR/"03_IL17RB_celltype_localization_tests.csv",
    "paired_test": TDIR/"03_paired_tumor_normal_epithelial_IL17RB_tests.csv",
    "mol_test": TDIR/"03_tumor_epithelial_IL17RB_MMR_site_tests.csv",
    "tuft": TDIR/"03_tumor_tuft_module_scores.csv",
    "tuft_test": TDIR/"03_tuft_validation_tests.csv",
    "modules": TDIR/"03_tumor_patient_epithelial_module_scores.csv",
    "hl_test": TDIR/"03_IL17RB_high_low_module_tests.csv",
    "cont": TDIR/"04_continuous_IL17RB_module_associations.csv",
}
OUT = BASE/"publication_singlecell_figures"
MAIN, SUPP, LOGS = OUT/"main", OUT/"supplementary", OUT/"logs"
STRICT_COLON = True
RECTAL_REGEX = r"rectosigmoid|rectum|rectal"
MIN_CELLS = 20
MIN_PAIRED_EPI = 50
DPI = 600
SEED = 20260802
CELL_TYPES = ["Epi","B","Mast","Myeloid","Plasma","Strom","TNKILC"]
CELL_LABEL = {"Epi":"Epithelial","B":"B cells","Mast":"Mast cells","Myeloid":"Myeloid","Plasma":"Plasma cells","Strom":"Stromal","TNKILC":"T/NK/ILC"}
FULL_GENES = ["IL17A","IL17B","IL17C","IL17D","IL17F","IL17RA","IL17RB","IL17RC","IL17RD","IL17RE"]
SMALL_GENES = ["IL17A","IL17F","IL17RB"]
MODULES = ["Tuft","Epithelial_differentiation","Proliferation","EMT_mesenchymal","Interferon_response","Inflammatory_chemokine"]
MOD_LABEL = {"Tuft":"Tuft-cell module","Epithelial_differentiation":"Epithelial differentiation","Proliferation":"Proliferation","EMT_mesenchymal":"EMT/mesenchymal","Interferon_response":"Interferon response","Inflammatory_chemokine":"Inflammatory/chemokine"}

plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"axes.titlesize":12,"axes.labelsize":11,"xtick.labelsize":9,"ytick.labelsize":9,"legend.fontsize":8,"axes.linewidth":0.9,"pdf.fonttype":42,"ps.fonttype":42})


def first(paths, label):
    found = [p for p in paths if p.exists()]
    if not found: raise FileNotFoundError(f"Missing {label}: {[p.name for p in paths]}")
    return found[0]

def required(path):
    if not path.exists(): raise FileNotFoundError(f"Missing current-analysis table: {path}")
    return path

def dense(x): return np.asarray(x.toarray() if sparse.issparse(x) else x)

def ptxt(x):
    try: x=float(x)
    except Exception: return "NA"
    if not np.isfinite(x): return "NA"
    return f"{x:.2e}" if x < .001 else f"{x:.3f}"

def stem(s): return re.sub(r"_+","_",re.sub(r"[^A-Za-z0-9._-]+","_",s)).strip("_")

def save(fig, folder, name, desc, source, manifest):
    name=stem(name); png=folder/f"{name}.png"; pdf=folder/f"{name}.pdf"
    fig.savefig(png,dpi=DPI,bbox_inches="tight",facecolor="white")
    fig.savefig(pdf,bbox_inches="tight",facecolor="white")
    manifest.append({"folder":folder.name,"figure":name,"description":desc,"source":source,"png":str(png.relative_to(OUT)),"pdf":str(pdf.relative_to(OUT))})
    print("saved", png)

def clean_umap(ax):
    ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2"); ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect("equal",adjustable="datalim")

def categorical_umap(coords, cats, title, legend_title, size=.22, alpha=.34, ncol=1, figsize=(7.2,5.8)):
    fig,ax=plt.subplots(figsize=figsize)
    cats=cats.fillna("Missing").astype(str)
    for c in cats.value_counts().index:
        m=cats.eq(c).to_numpy(); ax.scatter(coords[m,0],coords[m,1],s=size,alpha=alpha,linewidths=0,rasterized=True,label=f"{c} (n={m.sum():,})")
    clean_umap(ax); ax.set_title(title)
    ax.legend(title=legend_title,loc="center left",bbox_to_anchor=(1.01,.5),frameon=False,markerscale=8,ncol=ncol)
    fig.tight_layout(); return fig

def identify_genes(adata, genes):
    names=pd.Index(adata.var_names.astype(str)); found=[]; idx=[]; missing=[]
    symbol_cols=[c for c in ["gene_symbols","gene_symbol","symbol","name","feature_name"] if c in adata.var.columns]
    for g in genes:
        hit=np.flatnonzero(names==g)
        if not len(hit):
            for c in symbol_cols:
                hit=np.flatnonzero(adata.var[c].astype(str).to_numpy()==g)
                if len(hit): break
        if not len(hit): hit=np.flatnonzero(names.str.match(rf"^{re.escape(g)}(?:-\d+)?$"))
        if len(hit): found.append(g); idx.append(int(hit[0]))
        else: missing.append(g)
    return found,idx,missing

def expression_from_h5ad(adata, genes):
    if adata.raw is not None:
        rn=pd.Index(adata.raw.var_names.astype(str)); found=[g for g in genes if g in rn]
        if found:
            x=dense(adata.raw[:,found].X).astype(float)
            return found,np.maximum(x,0),"processed H5AD adata.raw",[g for g in genes if g not in found]
    found,idx,missing=identify_genes(adata,genes)
    if not found: raise KeyError("Requested genes absent from processed H5AD")
    sub=adata[:,idx].to_memory()
    for layer in ["log1p","lognorm","normalized","counts"]:
        if layer in sub.layers:
            x=dense(sub.layers[layer]).astype(float)
            return found,(np.log1p(np.maximum(x,0)) if layer=="counts" else np.maximum(x,0)),f"processed H5AD layer {layer}",missing
    x=dense(sub.X).astype(float)
    if np.nanmin(x)>=0: return found,np.maximum(x,0),"processed H5AD non-negative X",missing
    mc=next((c for c in ["mean","means"] if c in adata.var.columns),None); sc=next((c for c in ["std","stds"] if c in adata.var.columns),None)
    if mc is None or sc is None: raise ValueError("Scaled H5AD lacks raw/log-normalized data and stored mean/std")
    means=adata.var.iloc[idx][mc].astype(float).to_numpy(); stds=adata.var.iloc[idx][sc].astype(float).to_numpy()
    return found,np.maximum(x*stds[None,:]+means[None,:],0),f"reconstructed from scaled X using {mc}/{sc}",missing

def h5ad_annotations(adata,meta_path,cluster_path):
    if "X_umap" not in adata.obsm: raise KeyError('processed H5AD lacks obsm["X_umap"]')
    coords=np.asarray(adata.obsm["X_umap"]); ids=pd.Index(adata.obs_names.astype(str),name="cellID")
    meta=pd.read_csv(meta_path,compression="infer",dtype=str,low_memory=False,encoding="utf-8-sig").set_index("cellID")
    clu=pd.read_csv(cluster_path,compression="infer",dtype=str,low_memory=False,encoding="utf-8-sig").set_index("sampleID")
    if len(ids.difference(meta.index)) or len(ids.difference(clu.index)): raise ValueError("H5AD barcodes do not fully match current metadata")
    meta=meta.reindex(ids); clu=clu.reindex(ids); a=pd.DataFrame(index=ids)
    a["PID"]=meta["PID"].astype(str); a["tissue"]=meta["SPECIMEN_TYPE"].map({"T":"Tumor","N":"Normal"})
    a["histology"]=meta["HistologicTypeSimple"].fillna("Missing").astype(str); a["site_detail"]=meta["TissueSite_detailed"].fillna("").astype(str)
    a["cell_type"]=clu["clTopLevel"].astype(str); a["subcluster"]=clu["cl295v11SubShort"].astype(str)
    a["strict_colon"]=~a["site_detail"].str.contains(RECTAL_REGEX,case=False,regex=True)
    return a,coords

def detection_umap(coords,det):
    fig,ax=plt.subplots(figsize=(7,5.8))
    for status,label,size,alpha in [(False,"Not detected",.22,.09),(True,"Detected",.48,.60)]:
        m=det==status; ax.scatter(coords[m,0],coords[m,1],s=size,alpha=alpha,linewidths=0,rasterized=True,label=f"{label} (n={m.sum():,})")
    clean_umap(ax); ax.set_title(r"$\it{IL17RB}$ detection across the single-cell landscape")
    ax.legend(loc="center left",bbox_to_anchor=(1.01,.5),frameon=False,markerscale=8); fig.tight_layout(); return fig

def continuous_umap(coords,x):
    pos=x[x>0]; vmax=float(np.percentile(pos,99.5)) if len(pos) else 1.; z=np.clip(x,0,max(vmax,np.finfo(float).eps)); order=np.argsort(z)
    fig,ax=plt.subplots(figsize=(6.6,5.8)); sca=ax.scatter(coords[order,0],coords[order,1],c=z[order],s=.4,alpha=.60,linewidths=0,rasterized=True)
    clean_umap(ax); ax.set_title(r"$\it{IL17RB}$ expression across the single-cell landscape")
    cb=fig.colorbar(sca,ax=ax,fraction=.046,pad=.04); cb.set_label("Reconstructed normalized expression"); fig.tight_layout(); return fig

def dotplot(expr,genes,groups,title,compact=False):
    rows=[]; groups=groups.astype(str)
    for g in CELL_TYPES:
        m=groups.eq(g).to_numpy()
        if not m.any(): continue
        for j,gene in enumerate(genes):
            v=expr[m,j]; rows.append((g,gene,float(v.mean()),float((v>0).mean()*100)))
    d=pd.DataFrame(rows,columns=["group","gene","mean","pct"]); xm={g:i for i,g in enumerate(genes)}; ym={g:i for i,g in enumerate(CELL_TYPES)}
    fig,ax=plt.subplots(figsize=((5 if compact else max(7.5,.72*len(genes)+3)),5))
    sca=ax.scatter(d.gene.map(xm),d.group.map(ym),s=12+d.pct*(5 if compact else 7),c=d["mean"],alpha=.82,linewidths=.3)
    ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes,rotation=45,ha="right"); ax.set_yticks(range(len(CELL_TYPES))); ax.set_yticklabels([CELL_LABEL[g] for g in CELL_TYPES])
    ax.set_xlabel("Gene"); ax.set_ylabel("Major cell compartment"); ax.set_title(title); ax.grid(True,linewidth=.35,alpha=.35)
    cb=fig.colorbar(sca,ax=ax,fraction=.035,pad=.03); cb.set_label("Mean reconstructed expression")
    vals=[1,5,10,20]; handles=[ax.scatter([],[],s=12+v*(5 if compact else 7),alpha=.82) for v in vals]
    ax.legend(handles,[f"{v}%" for v in vals],title="Cells detected",loc="upper left",bbox_to_anchor=(1.12,1),frameon=False); fig.tight_layout(); return fig

def jitter(n,c,rng): return rng.normal(c,.055,n)

def boxstrip(groups,labels,ylabel,title,annotation="",figsize=(6,5)):
    rng=np.random.default_rng(SEED); fig,ax=plt.subplots(figsize=figsize); ax.boxplot(groups,showfliers=False,medianprops={"linewidth":1.5})
    for i,v in enumerate(groups,1):
        v=np.asarray(v,float); v=v[np.isfinite(v)]; ax.scatter(jitter(len(v),i,rng),v,s=20,alpha=.72,linewidths=0)
    ax.set_xticks(range(1,len(labels)+1)); ax.set_xticklabels(labels); ax.set_ylabel(ylabel); ax.set_title(title)
    if annotation: ax.text(.98,.98,annotation,transform=ax.transAxes,ha="right",va="top")
    fig.tight_layout(); return fig

def paired(data,cat,value,left,right,leftlab,rightlab,ylabel,title,annotation=""):
    w=data.pivot_table(index="PID",columns=cat,values=value,aggfunc="first")[[left,right]].dropna(); fig,ax=plt.subplots(figsize=(5.6,5.2))
    for _,r in w.iterrows(): ax.plot([0,1],[r[left],r[right]],marker="o",markersize=4,linewidth=.8,alpha=.40)
    ax.boxplot([w[left],w[right]],positions=[0,1],widths=.34,showfliers=False,medianprops={"linewidth":1.5}); ax.set_xticks([0,1]); ax.set_xticklabels([leftlab,rightlab]); ax.set_ylabel(ylabel); ax.set_title(title)
    ax.text(.02,.98,f"n = {len(w)} paired patients",transform=ax.transAxes,ha="left",va="top")
    if annotation: ax.text(.98,.98,annotation,transform=ax.transAxes,ha="right",va="top")
    fig.tight_layout(); return fig

def test_annotation(df,metric,contains=None):
    x=df[df.metric.astype(str).eq(metric)]
    if contains and "analysis" in x: x=x[x.analysis.astype(str).str.contains(contains,case=False,regex=False)]
    if x.empty: return ""
    r=x.iloc[0]; parts=[]
    for c in ["n_pairs","n_a"]:
        if c in r.index and pd.notna(r[c]): parts.append(f"n = {int(r[c])}"); break
    if "adjusted_p_BH" in r.index and pd.notna(r.adjusted_p_BH): parts.append(f"BH q = {ptxt(r.adjusted_p_BH)}")
    return "\n".join(parts)

def regression_ci(x,y,grid):
    m=sm.OLS(y,sm.add_constant(x,has_constant="add")).fit(); f=m.get_prediction(sm.add_constant(grid,has_constant="add")).summary_frame(alpha=.05)
    return f["mean"].to_numpy(),f["mean_ci_lower"].to_numpy(),f["mean_ci_upper"].to_numpy()


def main():
    for p in [OUT,MAIN,SUPP,LOGS]: p.mkdir(parents=True,exist_ok=True)
    manifest=[]; h5=first(H5ADS,"processed H5AD"); meta=first(METAS,"metadata"); clu=first(CLUSTERS,"cluster table")
    tab={k:pd.read_csv(required(v)) for k,v in FILES.items()};
    if "PID" not in tab["modules"].columns: tab["modules"]=tab["modules"].rename(columns={tab["modules"].columns[0]:"PID"})
    adata=ad.read_h5ad(h5,backed="r"); ann,coords=h5ad_annotations(adata,meta,clu); keep=ann.strict_colon.to_numpy(bool) if STRICT_COLON else np.ones(adata.n_obs,bool)
    ann=ann.loc[keep].copy(); coords=coords[keep]
    genes,expr,expr_source,missing=expression_from_h5ad(adata,sorted(set(FULL_GENES+SMALL_GENES))); expr=expr[keep]; gcol={g:i for i,g in enumerate(genes)}
    ilx=expr[:,gcol["IL17RB"]]; det=ilx>np.finfo(float).eps

    # Main descriptive plots from the processed H5AD and metadata
    figs=[
        (categorical_umap(coords,ann.cell_type,"Major cell-type compartments","Cell type",figsize=(7.4,5.8)),"01_major_cell_type_UMAP","Major-cell-type UMAP","processed H5AD UMAP + current annotations"),
        (categorical_umap(coords,ann.tissue,"Tumour and adjacent-normal cells","Tissue",figsize=(7,5.8)),"02_tumour_vs_normal_UMAP","Tumour-versus-normal UMAP","processed H5AD UMAP + current metadata"),
        (detection_umap(coords,det),"03_IL17RB_detection_UMAP","IL17RB detection UMAP","processed H5AD reconstructed expression"),
        (dotplot(expr[:,[gcol[g] for g in FULL_GENES if g in gcol]],[g for g in FULL_GENES if g in gcol],ann.cell_type,"IL-17 family expression across major cell compartments"),"04_IL17_family_major_cell_type_dotplot","IL-17-family dot plot",expr_source),
    ]
    for fig,name,desc,src in figs: save(fig,MAIN,name,desc,src,manifest); plt.close(fig)

    # MAIN 05: patient-level compartments
    d=tab["ct"][(tab["ct"].tissue=="Tumor") & tab["ct"].clTopLevel.isin(CELL_TYPES) & (tab["ct"].n_cells>=MIN_CELLS)]
    groups=[d.loc[d.clTopLevel==c,"IL17RB_log2CPM"].dropna().to_numpy(float) for c in CELL_TYPES]
    fig=boxstrip(groups,[CELL_LABEL[c] for c in CELL_TYPES],r"$\it{IL17RB}$ log$_2$(CPM + 1)",r"Patient-level $\it{IL17RB}$ expression across tumour cell compartments",figsize=(9,5.5)); fig.axes[0].tick_params(axis="x",rotation=30); fig.tight_layout()
    save(fig,MAIN,"05_patient_level_IL17RB_across_compartments","Patient-level IL17RB across tumour cell compartments","current donor-aware table",manifest); plt.close(fig)

    # MAIN 06-08 paired analyses
    d=tab["pool"][(tab["pool"].tissue=="Tumor") & tab["pool"].clTopLevel.isin(["Epi","Pooled_non_epithelial"]) & (tab["pool"].n_cells>=MIN_CELLS)]
    fig=paired(d,"clTopLevel","IL17RB_log2CPM","Epi","Pooled_non_epithelial","Epithelial","Pooled non-epithelial",r"$\it{IL17RB}$ log$_2$(CPM + 1)",r"Donor-aware epithelial enrichment of $\it{IL17RB}$",test_annotation(tab["loc_test"],"IL17RB_log2CPM","pooled non-epithelial")); save(fig,MAIN,"06_donor_aware_epithelial_enrichment","Donor-aware epithelial enrichment","current donor-aware tables",manifest); plt.close(fig)
    d=tab["ct"][(tab["ct"].clTopLevel=="Epi") & (tab["ct"].n_cells>=MIN_PAIRED_EPI)]
    fig=paired(d,"tissue","IL17RB_log2CPM","Tumor","Normal","Tumour","Adjacent normal",r"$\it{IL17RB}$ log$_2$(CPM + 1)",r"Paired tumour–normal epithelial $\it{IL17RB}$ expression",test_annotation(tab["paired_test"],"IL17RB_log2CPM")); save(fig,MAIN,"07_paired_tumour_normal_epithelial_expression","Paired tumour-normal expression","current donor-aware tables",manifest); plt.close(fig)
    d=tab["tuft"][(tab["tuft"].tissue=="Tumor") & (tab["tuft"].n_cells>=MIN_CELLS)]
    fig=paired(d,"tuft_status","IL17RB_log2CPM","cE10_Tuft","Other_epithelial","cE10 tuft","Other epithelial",r"$\it{IL17RB}$ log$_2$(CPM + 1)",r"$\it{IL17RB}$ enrichment in the independently annotated tuft cluster",test_annotation(tab["tuft_test"],"IL17RB_log2CPM")); save(fig,MAIN,"08_tuft_cluster_validation","Tuft-cluster validation","current donor-aware tuft tables",manifest); plt.close(fig)

    # SUPP descriptive panels
    fig=categorical_umap(coords,ann.subcluster,"Published fine subcluster annotations","Subcluster",size=.18,alpha=.30,ncol=3,figsize=(12.5,7.5)); save(fig,SUPP,"S01_fine_subcluster_UMAP","Fine-subcluster UMAP","processed H5AD UMAP + current annotations",manifest); plt.close(fig)
    fig=categorical_umap(coords,ann.histology,"Histological categories in the single-cell atlas","Histology",figsize=(8.5,6)); save(fig,SUPP,"S02_histological_category_UMAP","Histological-category UMAP","processed H5AD UMAP + current metadata",manifest); plt.close(fig)
    sg=[g for g in SMALL_GENES if g in gcol]; fig=dotplot(expr[:,[gcol[g] for g in sg]],sg,ann.cell_type,"Selected IL-17-family genes across major cell compartments",compact=True); save(fig,SUPP,"S03_selected_IL17_family_dotplot","Compact IL17A/IL17F/IL17RB dot plot",expr_source,manifest); plt.close(fig)
    fig=continuous_umap(coords,ilx); save(fig,SUPP,"S04_IL17RB_continuous_expression_UMAP","Continuous IL17RB-expression UMAP",expr_source,manifest); plt.close(fig)
    d=tab["ct"][(tab["ct"].clTopLevel=="Epi") & (tab["ct"].n_cells>=MIN_PAIRED_EPI)]
    fig=paired(d,"tissue","IL17RB_positive_percent","Tumor","Normal","Tumour","Adjacent normal",r"$\it{IL17RB}$-detected epithelial cells (%)",r"Paired tumour–normal epithelial $\it{IL17RB}$ detection",test_annotation(tab["paired_test"],"IL17RB_positive_percent")); save(fig,SUPP,"S05_paired_tumour_normal_IL17RB_positive_fraction","Paired positive-cell fraction","current donor-aware tables",manifest); plt.close(fig)

    # SUPP individual high/low module plots
    for i,m in enumerate(MODULES,1):
        d=tab["modules"][["IL17RB_group",m]].dropna(); lo=d.loc[d.IL17RB_group=="Low",m].to_numpy(float); hi=d.loc[d.IL17RB_group=="High",m].to_numpy(float)
        t=tab["hl_test"][tab["hl_test"].module==m]; annote=f"BH q = {ptxt(t.iloc[0].adjusted_p_BH)}" if not t.empty else ""
        fig=boxstrip([lo,hi],["Low","High"],"Module z-score",MOD_LABEL[m],annote,(5.2,4.8)); save(fig,SUPP,f"S06_{i:02d}_high_low_{m}",f"High-vs-low {MOD_LABEL[m]}","current patient-level module tables",manifest); plt.close(fig)

    # SUPP individual continuous module plots
    for i,m in enumerate(MODULES,1):
        d=tab["modules"][["IL17RB_log2CPM",m]].dropna().astype(float); x=d.IL17RB_log2CPM.to_numpy(); y=d[m].to_numpy(); grid=np.linspace(x.min(),x.max(),200); mean,low,high=regression_ci(x,y,grid)
        r=tab["cont"][tab["cont"].module==m].iloc[0]; text=f"Spearman ρ = {r.spearman_rho:.2f}\nBH q = {ptxt(r.spearman_q_BH)}\nAdjusted slope = {r.adjusted_slope_per_1_log2CPM:.2f}\nAdjusted BH q = {ptxt(r.adjusted_q_BH)}"
        fig,ax=plt.subplots(figsize=(5.3,4.8)); ax.scatter(x,y,s=24,alpha=.75,linewidths=0); ax.plot(grid,mean,linewidth=1.5); ax.fill_between(grid,low,high,alpha=.18); ax.set_xlabel(r"$\it{IL17RB}$ log$_2$(CPM + 1)"); ax.set_ylabel("Module score"); ax.set_title(MOD_LABEL[m]); ax.text(.03,.97,text,transform=ax.transAxes,ha="left",va="top"); fig.tight_layout()
        save(fig,SUPP,f"S07_{i:02d}_continuous_{m}",f"Continuous association with {MOD_LABEL[m]}","current script-04 association table",manifest); plt.close(fig)

    # SUPP MMR/site sensitivity plots
    specs=[("MMRStatus",["MMRd","MMRp"],"IL17RB_log2CPM","Tumour epithelial IL17RB expression by MMR status",r"$\it{IL17RB}$ log$_2$(CPM + 1)","S08_01_MMR_expression","MMR"),("MMRStatus",["MMRd","MMRp"],"IL17RB_positive_percent","Tumour epithelial IL17RB detection by MMR status",r"$\it{IL17RB}$-detected epithelial cells (%)","S08_02_MMR_positive_fraction","MMR"),("site",["left","right"],"IL17RB_log2CPM","Tumour epithelial IL17RB expression by tumour side",r"$\it{IL17RB}$ log$_2$(CPM + 1)","S08_03_tumour_side_expression","side"),("site",["left","right"],"IL17RB_positive_percent","Tumour epithelial IL17RB detection by tumour side",r"$\it{IL17RB}$-detected epithelial cells (%)","S08_04_tumour_side_positive_fraction","side")]
    epi=tab["ct"][(tab["ct"].tissue=="Tumor") & (tab["ct"].clTopLevel=="Epi")]
    for col,order,metric,title,ylabel,name,key in specs:
        groups=[epi.loc[epi[col]==g,metric].dropna().to_numpy(float) for g in order]; test=tab["mol_test"][(tab["mol_test"].metric==metric) & tab["mol_test"].analysis.astype(str).str.contains(key,case=False,regex=False)]; note=f"BH q = {ptxt(test.iloc[0].adjusted_p_BH)}" if not test.empty else ""
        fig=boxstrip(groups,order,ylabel,title,note,(5.3,4.8)); save(fig,SUPP,name,title,"current donor-aware sensitivity tables",manifest); plt.close(fig)

    pd.DataFrame(manifest).to_csv(OUT/"figure_manifest.csv",index=False)
    readme=f"""SINGLE-CELL PUBLICATION FIGURES\n================================\n\nMAIN: 8 separate figures.\nSUPPLEMENTARY: descriptive UMAP/dot plots, paired positive fraction, six high/low module plots, six continuous module plots, and four MMR/site sensitivity plots.\n\nThe raw H5 is not reopened and PCA, neighbours and UMAP are not recomputed.
The processed H5AD supplies saved UMAP coordinates and descriptive expression.\nPatient-level inferential plots use the donor-aware result tables.\n\nExpression source: {expr_source}\nMissing requested genes: {', '.join(missing) if missing else 'None'}\nStrict colon filter: {STRICT_COLON}; exclusion regex: {RECTAL_REGEX}\nOutputs: 600-dpi PNG and PDF.\n"""
    (OUT/"README.txt").write_text(readme,encoding="utf-8")
    info={"script":Path(__file__).name,"raw_h5_opened":False,"umap_recomputed":False,"processed_h5ad":h5.name,"n_h5ad_cells":int(adata.n_obs),"n_visualized_cells":int(len(ann)),"n_visualized_patients":int(ann.PID.nunique()),"expression_source":expr_source,"missing_genes":missing,"software":{"python":sys.version,"platform":platform.platform(),"anndata":ad.__version__,"numpy":np.__version__,"pandas":pd.__version__,"scipy":scipy.__version__,"statsmodels":statsmodels.__version__,"matplotlib":matplotlib.__version__}}
    (LOGS/"06_run_manifest.json").write_text(json.dumps(info,indent=2),encoding="utf-8")
    if getattr(adata,"file",None) is not None: adata.file.close()
    print("\nCompleted. Main:",MAIN,"\nSupplementary:",SUPP,"\nRaw H5 not opened or reprocessed.")

if __name__=="__main__":
    main()
