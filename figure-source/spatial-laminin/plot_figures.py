"""Render the five main figures from the accompanying tables."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D

INK, MUTED, GRID = "#253640", "#536976", "#dce4e7"
TEAL, RUST, PALE = "#216c70", "#a45030", "#ccd6db"
GROUP = {"OA":"#71828d", "Hyp":"#426c87", "SCO":"#a95736"}
ORDER = list(GROUP)
PMC = ["Peritubular_compartment", "Author_PMC_state"]
plt.rcParams.update({"font.family":"sans-serif", "font.sans-serif":["Arial","DejaVu Sans"],
    "font.size":8.5, "axes.labelsize":8.4, "xtick.labelsize":8, "ytick.labelsize":8,
    "axes.spines.top":False, "axes.spines.right":False, "axes.edgecolor":MUTED,
    "axes.linewidth":0.7, "xtick.color":INK, "ytick.color":INK, "text.color":INK,
    "axes.labelcolor":INK, "pdf.fonttype":42, "svg.fonttype":"none", "legend.frameon":False})


def label(fig, x, y, letter, title):
    fig.text(x, y, letter.lower(), va="top", fontsize=12, weight="bold")
    fig.text(x+.041, y-.003, title, va="top", fontsize=9.7)


def dotkey(color, label_text, marker="o", filled=True):
    return Line2D([], [], ls="", marker=marker, color=color, markeredgewidth=1,
                  markerfacecolor=color if filled else "white", markersize=5, label=label_text)


def horizontal_grid(ax):
    ax.grid(axis="y", color=GRID, linewidth=.65)
    ax.set_axisbelow(True)


def save(fig, out, name):
    fig.savefig(out/f"{name}.pdf", dpi=450, metadata={"Creator":None,"Producer":None,"CreationDate":None})
    fig.savefig(out/f"{name}.tif", dpi=600, facecolor="white", format="tiff", pil_kwargs={"compression":"tiff_lzw"})
    plt.close(fig)


def cells(data, out):
    ref = pd.read_csv(data/"reference_cells.tsv", sep="\t")
    scores = pd.read_csv(data/"myoid_scores.tsv", sep="\t")
    effects = pd.read_csv(data/"myoid_transcripts.tsv", sep="\t")
    outer = plt.figure(figsize=(7.15, 8.05))
    fig, section = outer.subfigures(2, 1, height_ratios=[5.25, 2.8], hspace=0)
    label(fig,.03,.985,"A","Cell populations in adult reference testes")
    label(fig,.53,.985,"B",r"$\mathit{LAMB2}$ expression in the same cells")
    fig.text(.071,.938,"GSE149512  ·  26,005 cells from 5 men with OA",fontsize=8,color=MUTED)
    fig.text(.571,.938,"Normalised transcript abundance",fontsize=8,color=MUTED)
    a = fig.add_axes([.054,.56,.405,.35])
    b = fig.add_axes([.554,.56,.405,.35],sharex=a,sharey=a)
    ref = ref.sort_values("LAMB2_log1p_CP10K")
    umap = ["UMAP1","UMAP2"]
    def scatter(ax, frame, **style):
        return ax.scatter(*frame[umap].to_numpy().T, linewidths=0, rasterized=True, **style)
    target = {"Peritubular_myoid":TEAL,"Interstitial_stromal":RUST}
    scatter(a, ref[~ref.cell_type.isin(target)], c=PALE, s=2.1)
    for cell_type, color in target.items():
        scatter(a, ref[ref.cell_type.eq(cell_type)], c=color, s=3.2)
    expr = "LAMB2_log1p_CP10K"
    scatter(b, ref[ref[expr].eq(0)], c="#e2e6e8", s=2.0)
    positives = ref[ref[expr].gt(0)]
    cmap = LinearSegmentedColormap.from_list("expression",["#facb83","#ce722e","#9a3124","#541b34"])
    norm = Normalize(0, 3.5)
    im = scatter(b, positives, c=positives[expr], cmap=cmap, norm=norm, s=3.7)
    for ax in [a,b]:
        ax.set_aspect("equal",adjustable="box")
        ax.spines[:].set_visible(False)
        ax.tick_params(left=False,bottom=False,labelleft=False,labelbottom=False)
    a.legend(handles=[dotkey(TEAL,"Peritubular myoid"),dotkey(RUST,"Interstitial"),
                      dotkey(PALE,"Other")],loc="upper center",bbox_to_anchor=(.5,-.02),
             ncol=3, fontsize=7.1, handletextpad=.2, columnspacing=.5, borderaxespad=0)
    cb = fig.colorbar(im,cax=fig.add_axes([.614,.525,.26,.014]),orientation="horizontal")
    cb.set_ticks([0,1,2,3.5]);cb.set_label("log(1 + counts per 10,000)",labelpad=0,fontsize=7.4)
    cb.ax.tick_params(labelsize=7, pad=1, length=2)
    label(fig,.03,.435,"C","Laminin-interaction scores by donor")
    label(fig,.53,.435,"D","Transcripts in peritubular cells")
    fig.text(.071,.391,"GSE153947  ·  3 OA and 3 cryptozoospermic donors",fontsize=7.8,color=MUTED)
    fig.text(.571,.391,"Cryptozoospermia versus OA",fontsize=8,color=MUTED)
    c = fig.add_axes([.116,.113,.345,.239])
    for group,origin,col in [("OA",0,GROUP["OA"]),("Crypto",2,TEAL)]:
        d = scores[scores.group.eq(group)].pivot(index="donor",columns="compartment",values="score")
        for j,(_,row) in enumerate(d.iterrows()):
            x = origin+np.array([0.,.74]) + (j-1)*.048
            c.plot(x,row[PMC].to_numpy(float),lw=1.2,marker="o",ms=4.3,
                   color=col,alpha=.87,zorder=3)
    c.axhline(0,color=MUTED,lw=.7,ls=(0,(3,3)))
    horizontal_grid(c); c.set_yticks([-.75,0,.75]);c.set_ylim(-.88,.88)
    c.set_xlim(-.24,3); c.set_ylabel("Standardised score")
    c.set_xticks([0,.74,2,2.74],["Both","PMC","Both","PMC"])
    c.text(.19,-.32,"OA",ha="center",transform=c.transAxes,color=GROUP["OA"],fontsize=8)
    c.text(.81,-.32,"Cryptozoospermia",ha="center",transform=c.transAxes,color=TEAL,fontsize=8)
    d = fig.add_axes([.644,.113,.30,.239])
    d.axvline(0,color=MUTED,lw=.7,ls=(0,(3,3)))
    for j,gene in enumerate(["LAMB2","LAMC3","HSPG2"]):
        for k,comp in enumerate(PMC):
            e = effects[(effects.gene.eq(gene)) & (effects.compartment.eq(comp))].iloc[0]
            y = 2-j + (.13 if k==0 else -.13)
            col,marker = (MUTED,"o") if k==0 else (TEAL,"s")
            d.hlines(y,e["CI.L"],e["CI.R"],color=col,lw=1.3)
            d.plot(e.logFC,y,marker=marker,ms=4.7,mec=col,mfc="white" if k==0 else col)
    d.set_yticks([2,1,0],["LAMB2","LAMC3","HSPG2"],fontstyle="italic")
    d.set_ylim(-.52,2.55);d.set_xlim(-.09,2.16);d.set_xticks([0,1,2])
    d.spines["left"].set_visible(False);d.tick_params(axis="y",length=0)
    d.set_xlabel(r"RNA $\log_2$ fold change (95% CI)")
    d.legend(handles=[dotkey(MUTED,"Both states",filled=False),dotkey(TEAL,"Original PMC","s")],
             fontsize=7.1,ncol=2,loc="lower center",bbox_to_anchor=(.48,-.48),
             handletextpad=.2,columnspacing=.8)
    spatial_panels(section, data)
    save(outer,out,"Figure_1")


def protein(data, out):
    men = pd.read_csv(data/"tissue_proteins.tsv",sep="\t")
    external = pd.read_csv(data/"published_proteins.tsv",sep="\t")
    outer = plt.figure(figsize=(7.15,6.85))
    fig, deletion = outer.subfigures(2, 1, height_ratios=[5.05, 1.8], hspace=0)
    men["date"] = pd.to_datetime(men.date.astype(str), format="%d%m%Y")
    early = men.groupby("group").date.min().to_dict()
    for i,(gene,xleft) in enumerate(zip(["LAMB2","LAMA4","LAMC3"],[.035,.363,.685])):
        label(fig,xleft,.981,"ABC"[i],{"LAMB2":"Laminin β2","LAMA4":"Laminin α4","LAMC3":"Laminin γ3"}[gene])
        ax = fig.add_axes([xleft+.052,.727,.228,.184])
        for pos,g in enumerate(ORDER):
            group = men[men.group.eq(g)].sort_values("donor")
            vals = group[gene+"_log2"]
            for offset,(_,r) in zip(np.linspace(-.17,.17,len(group)),group.iterrows()):
                ax.scatter(pos+offset,r[gene+"_log2"],s=20,marker="o" if r.date==early[g] else "s",
                           c=GROUP[g],lw=.35,edgecolors="white",zorder=3)
            ax.hlines(vals.mean(),pos-.24,pos+.24,color=INK,lw=1.45,zorder=4)
        horizontal_grid(ax);ax.set_xticks([0,1,2],ORDER);ax.set_xlim(-.5,2.5)
        ax.yaxis.set_major_locator(plt.MaxNLocator(4,integer=True))
        if i==0:ax.set_ylabel(r"$\log_2$ protein signal")
    fig.text(.085,.65,"Nine men per group. Circles and squares mark the earlier and later acquisition dates within each group.",
             fontsize=7.8,color=MUTED)
    label(fig,.035,.59,"D","Two laminin chains measured in each man")
    label(fig,.625,.59,"E","Independent testis proteome")
    fig.text(.075,.54,"Whole testis  ·  27 men  ·  one line per man",fontsize=7.8,color=MUTED)
    fig.text(.663,.54,"5 NOA and 5 OA  ·  published ratios",fontsize=7.8,color=MUTED)
    d = fig.add_axes([.095,.19,.445,.30])
    center = men[men.group.eq("OA")][["LAMC3_log2","LAMB2_log2"]].mean().to_numpy()
    d.axhline(0,color=MUTED,lw=.7,ls=(0,(3,3)))
    for k,g in enumerate(ORDER):
        group = men[men.group.eq(g)].sort_values("donor")
        for j,(_,r) in enumerate(group.iterrows()):
            xx = np.array([0,.72]) + k*1.68 + (j-4)*.012
            vals = r[["LAMC3_log2","LAMB2_log2"]].to_numpy(float)-center
            d.plot(xx,vals,color=GROUP[g],lw=.85,alpha=.80,marker="o" if r.date==early[g] else "s",
                   ms=3.3,markeredgewidth=.25,markeredgecolor="white")
    horizontal_grid(d);d.yaxis.set_major_locator(plt.MaxNLocator(5,integer=True))
    d.set_xlim(-.30,4.4);d.set_xticks([j*1.68+i for j in range(3) for i in [0,.72]],["γ3","β2"]*3)
    d.set_ylabel(r"$\log_2$ signal relative to OA mean")
    for j,g in enumerate(ORDER):
        d.text(j*1.68+.36,-.21,g,ha="center",transform=d.get_xaxis_transform(),color=GROUP[g])
    e = fig.add_axes([.715,.19,.225,.30])
    e.axvline(1,color=MUTED,lw=.7,ls=(0,(3,3)))
    for j,r in external.reset_index(drop=True).iterrows():
        y=5-j; color=RUST if r.gene=="LAMB2" else MUTED
        e.hlines(y,1,r.NOA_OA_ratio,color=color,linewidth=1.05)
        e.scatter(r.NOA_OA_ratio,y,s=27,c=color,edgecolors="white",lw=.4,zorder=3)
        e.annotate(f"{r.NOA_OA_ratio:.2f}",(r.NOA_OA_ratio,y),xytext=(4,0),textcoords="offset points",
                   va="center",fontsize=7.3,color=color)
    protein_labels = {"LAMB2": "Laminin β2", "LAMA1": "Laminin α1", "LAMA5": "Laminin α5",
                      "LAMC1": "Laminin γ1", "NID1": "Nidogen-1", "NID2": "Nidogen-2"}
    e.set_yticks(range(5, -1, -1), [protein_labels[gene] for gene in external.gene])
    e.tick_params(axis="y", length=0)
    e.set_ylim(-.6,5.6);e.set_xlim(.85,4.32);e.set_xticks([1,2,3,4])
    e.spines["left"].set_visible(False);e.set_xlabel("NOA/OA abundance ratio")
    deletion_panel(deletion, data)
    save(outer,out,"Figure_4")


def read(data, name):
    return pd.read_csv(data / (name + ".tsv"), sep="\t")


def spatial_panels(fig, data):
    beads = pd.read_csv(data / "spatial_beads.tsv.gz", sep="\t")
    rates = read(data, "spatial_standardised")
    shades = [TEAL, "#b85c22", "#503978"]
    for k, (name, group) in enumerate(beads.groupby("array")):
        left = .025 + .315*k
        label(fig, left,.967, "ef"[k], "Healthy testis, array " + name[-1])
        fig.text(left+.042,.837, f"{len(group):,} capture sites", fontsize=8, color=MUTED)
        ax = fig.add_axes([left+.01,.23,.28,.57])
        ax.scatter(group.x,group.y,s=.35,c="#d9e0e2",lw=0,rasterized=True)
        b, g = group.LAMB2.gt(0), group.LAMC3.gt(0)
        for selection, color, size in zip([b & ~g, g & ~b, b & g],shades,[2.1,3.3,5.8]):
            frame = group[selection]
            ax.scatter(frame.x,frame.y,s=size,c=color,lw=0,rasterized=True)
        ax.set(xlim=(730,5470),ylim=(730,5470),aspect="equal")
        ax.set_axis_off()
    legend=[dotkey(shades[0],r"$\mathit{LAMB2}$"),dotkey(shades[1],r"$\mathit{LAMC3}$"),dotkey(shades[2],"Both")]
    fig.legend(handles=legend,loc="lower center",bbox_to_anchor=(.316,.087),
               fontsize=7.8,ncol=3,handletextpad=.24,columnspacing=1.1)
    label(fig,.658,.967,"g",r"Detection by $\mathit{MYH11}$ status")
    fig.text(.7,.837,"Adjusted for capture depth",fontsize=8,color=MUTED)
    a=fig.add_axes([.755,.33,.209,.37])
    plot = rates[rates.marker.eq("MYH11")]
    for j,(array,gene) in enumerate([("Puck5","LAMB2"),("Puck6","LAMB2"),("Puck5","LAMC3"),("Puck6","LAMC3")]):
        pair=plot[(plot.array==array)&(plot.gene==gene)].sort_values("marker_detected")
        values=100*pair.standardised_fraction.to_numpy()
        col=shades[0] if gene=="LAMB2" else shades[1]
        a.plot(values,[3-j]*2,lw=1.5,color=col)
        a.scatter(values,[3-j]*2,s=27,facecolors=["white",col],edgecolors=col,zorder=3,linewidths=1)
    a.set(xlim=(0,5),ylim=(-.45,3.45),xlabel="Sites with transcript (%)")
    a.set_xticks([0,2,4]);a.set_yticks([3,2,1,0],[r"$\mathit{LAMB2}$  5","6",r"$\mathit{LAMC3}$  5","6"],fontsize=7.3)
    a.tick_params(axis="y",length=0);a.spines["left"].set_visible(False)
    fig.legend(handles=[dotkey(MUTED,"Absent",filled=False),dotkey(MUTED,"Present")],
               loc="lower center",bbox_to_anchor=(.843,.087),ncol=2,fontsize=7.4,handletextpad=.2,columnspacing=.6)
    fig.text(.033,.041,"Dots in e and f are capture sites on the original tissue coordinates. Both maps use the same scale.",fontsize=7.6,color=MUTED)


def deletion_panel(fig,data):
    stats=read(data,"protein_contrast_checks").set_index("contrast")
    drops=read(data,"protein_leave_one_out")
    label(fig,.035,.971,"f","Difference in the within-man β2–γ3 signal")
    fig.text(.077,.785,"Full sample and after omitting each man in turn", fontsize=8,color=MUTED)
    ax=fig.add_axes([.21,.30,.43,.43])
    ax.axvline(0,ls=(0,(3,3)),color=MUTED,lw=.7)
    for j,g in enumerate(["Hyp","SCO"]):
        contrast=g+"-OA";r=stats.loc[contrast];y=1-j;col=GROUP[g]
        vals=drops[drops.contrast.eq(contrast)].difference
        ax.hlines(y+.13,r.ci_low,r.ci_high,color=col,lw=1.7)
        ax.scatter(r.difference,y+.13,marker="D",s=35,c=col,zorder=3)
        ax.scatter(vals,np.full(len(vals),y-.18),marker="|",s=34,lw=1.05,color=MUTED)
        fig.text(.699,.607-j*.218,f"{r.difference:.2f}  ({r.ci_low:.2f} to {r.ci_high:.2f})",fontsize=8.2,color=col)
    ax.set_yticks([1,0],["Hyp − OA","SCO − OA"])
    ax.set_ylim(-.46,1.50);ax.set_xlim(-.06,1.42);ax.set_xticks([0,.5,1])
    ax.set_xlabel(r"Difference ($\log_2$ units)",labelpad=1)
    ax.tick_params(axis="y",length=0);ax.spines["left"].set_visible(False)
    fig.text(.699,.797,"Full estimate (95% CI)",fontsize=8.1)
    fig.text(.077,.055,"Diamond and line, group estimate and 95% CI. Each short tick, estimate after one participant is omitted.",fontsize=7.5,color=MUTED)


COHORTS=["GSE4797","GSE145467","GSE9210","GSE108886"]
CATEGORIES=["Laminin chains","Collagens","Integrin receptors","Matrix partners"]
PROGRAMS=["GOCC_BASEMENT_MEMBRANE","REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION",
          "REACTOME_COLLAGEN_FORMATION","REACTOME_LAMININ_INTERACTIONS",
          "REACTOME_INTEGRIN_CELL_SURFACE_INTERACTIONS","REACTOME_DEGRADATION_OF_THE_EXTRACELLULAR_MATRIX"]
TITLES=["Basement membrane","Matrix organisation","Collagen formation","Laminin interactions","Integrin interactions","Matrix degradation"]


def interval(ax,row,y,col,marker="o",hollow=False):
    ax.hlines(y,row.CI_low,row.CI_high,color=col,lw=1.3)
    ax.scatter(row.effect,y,marker=marker,s=27,edgecolors=col,facecolors="white" if hollow else col,zorder=4,linewidths=1.1)


def biopsy(data,out):
    fixed=read(data,"Figure_2_bulk_scores").set_index("cohort")
    common=read(data,"common_member_scores")
    common=common[common.program.eq(PROGRAMS[3])].set_index("cohort")
    members=read(data,"Table_S36_all_30_member_evidence")
    counts=members[members.status.eq("EVALUATED")].groupby(["comparison","molecular_group"]).size().unstack(fill_value=0)
    assert counts.loc[COHORTS].sum(axis=1).tolist()==[29,30,9,28]
    fig=plt.figure(figsize=(7.15,3.8))
    label(fig,.026,.967,"a","Biopsy score differences");label(fig,.585,.967,"b","Genes measured in each study")
    cond=["JS2 − JS10  (5 / 12)","Impaired − normal  (10 / 10)","NOA − OA  (47 / 11)","NOA − OA  (8 / 3)"]
    ax=fig.add_axes([.26,.25,.265,.575]);bx=fig.add_axes([.637,.25,.307,.575])
    colors=[TEAL,"#936440","#465b81","#795375"]
    ax.axvline(0,lw=.8,color=MUTED,ls=(0,(3,3)))
    for j,c in enumerate(COHORTS):
        y=3-j
        interval(ax,fixed.loc[c],y+.14,TEAL);interval(ax,common.loc[c],y-.14,RUST,"s",True)
        ax.text(-.08,y+.10,c,transform=ax.get_yaxis_transform(),ha="right",fontsize=8.1,weight="bold")
        ax.text(-.08,y-.20,cond[j],transform=ax.get_yaxis_transform(),ha="right",fontsize=7.3,color=MUTED)
        for k,cat in enumerate(CATEGORIES):
            n=counts.loc[c,cat]
            bx.text(k,y,str(n),ha="center",va="center",weight="bold" if n else "normal",color=colors[k],fontsize=10)
        bx.text(4.0,y,str(counts.loc[c].sum()),ha="center",va="center",fontsize=9,color=INK)
    ax.set(ylim=(-.5,3.5),xlim=(-.06,2.52),xlabel="Score difference (95% CI)");ax.set_xticks([0,1,2])
    bx.set(xlim=(-.5,4.5),ylim=(-.5,3.5))
    for k,lab in enumerate(["Laminin","Collagen","Integrin","Partner","Total"]):
        bx.text(k,3.62,lab,ha="center",va="bottom",rotation=35,fontsize=7.5,color=INK)
    for j in range(3):bx.axhline(j+.5,color=GRID,lw=.75)
    bx.axvline(3.48,lw=.8,color=GRID)
    bx.axis("off");ax.spines["left"].set_visible(False);ax.set_yticks([])
    fig.legend(handles=[dotkey(TEAL,"Available members"),dotkey(RUST,"Same eight genes","s",False)],
               loc="lower center",bbox_to_anchor=(.30,.047),ncol=2,fontsize=7.7,columnspacing=1.1)
    fig.text(.618,.103,"Full panel: 11 laminin chains, 8 collagens,",fontsize=7.4,color=MUTED)
    fig.text(.618,.060,"8 integrin receptors and 3 matrix partners.",fontsize=7.4,color=MUTED)
    save(fig,out,"Figure_2")


def programs(data,out):
    tissue=read(data,"ffpe_program_effects");matrix=read(data,"matrix_program_effects").set_index("program")
    fig=plt.figure(figsize=(7.15,5.65))
    label(fig,.025,.98,"a","Whole-testis proteins");label(fig,.597,.98,"b","Isolated matrix proteins")
    a=fig.add_axes([.24,.577,.275,.32]);b=fig.add_axes([.64,.577,.305,.32])
    for ax in [a,b]:
        ax.axvline(0,color=MUTED,lw=.8,ls=(0,(3,3)));ax.set_ylim(-.5,5.5)
        ax.spines["left"].set_visible(False);ax.tick_params(axis="y",length=0);ax.set_xlabel("Score difference (95% CI)")
    for j,prog in enumerate(PROGRAMS):
        y=5-j
        for off,g,marker in [(+.13,"Hyp","o"),(-.13,"SCO","s")]:
            row=tissue[tissue.program.eq(prog)&tissue.contrast.eq(g+"_minus_OA")].iloc[0]
            interval(a,row,y+off,GROUP[g],marker)
        interval(b,matrix.loc[prog],y,TEAL)
        a.axhline(y-.5,color=GRID,lw=.43,zorder=-2);b.axhline(y-.5,color=GRID,lw=.43,zorder=-2)
    a.set_yticks(range(5,-1,-1),TITLES,fontsize=7.9);b.set_yticks([])
    a.set_xticks([0,1,2]);b.set_xticks([-1,0,1]);a.set_xlim(-.5,2.25);b.set_xlim(-1.65,1.65)
    fig.legend(handles=[dotkey(GROUP["Hyp"],"Hyp − OA"),dotkey(GROUP["SCO"],"SCO − OA","s")],
               loc="center",bbox_to_anchor=(.361,.461),fontsize=7.5,ncol=2,handletextpad=.25,columnspacing=1)
    fig.text(.641,.455,"Retrieval-negative minus retrieval-positive",fontsize=7.4,color=MUTED)
    label(fig,.025,.405,"c","Laminin scores by histology");label(fig,.597,.405,"d","Laminin scores by retrieval")
    c=fig.add_axes([.153,.107,.32,.22]);d=fig.add_axes([.668,.107,.235,.22])
    sources=[(c,"ffpe_donor_scores",ORDER,["OA","Hyp","SCO"],list(GROUP.values())),
             (d,"matrix_donor_scores",["SRpos","SRneg"],["Positive","Negative"],[MUTED,TEAL])]
    for ax,src,groups,labels,cols in sources:
        vals=read(data,src)
        for i,(g,col) in enumerate(zip(groups,cols)):
            sub=vals[vals.group.eq(g)][PROGRAMS[3]].to_numpy()
            ax.scatter(i+np.linspace(-.14,.14,len(sub)),sub,s=22,color=col,zorder=3,edgecolors="white",lw=.4)
            ax.hlines(sub.mean(),i-.24,i+.24,color=INK,lw=1.4)
        ax.set_xticks(range(len(groups)),labels);ax.set_xlim(-.5,len(groups)-.5)
        ax.set_ylabel("Standardised score");ax.set_ylim(-1.45,2.58);ax.set_yticks([-1,0,1,2]);horizontal_grid(ax)
    fig.text(.153,.024,"One point per man, 9 in each group.",fontsize=7.5,color=MUTED)
    fig.text(.646,.024,"One point per man, 5 in each group.",fontsize=7.5,color=MUTED)
    save(fig,out,"Figure_3")


def member_grid(data,out):
    members=read(data,"Table_S36_all_30_member_evidence")
    cols=COHORTS+["Peritubular","Original_PMC","Interstitial","FFPE_Hyp","FFPE_SCO","Isolated_ECM"]
    gene_order=members[["gene","molecular_group","reference_source"]].drop_duplicates()
    assert len(members)==300 and len(gene_order)==30
    fig=plt.figure(figsize=(7.15,8.0))
    ax=fig.add_axes([.21,.137,.565,.702])
    xpositions=[0,1,2,3,4.45,5.45,6.45,7.9,8.9,9.9]
    srcnames={"Interstitial_stromal":"Interstitial","Peritubular_myoid":"Peritubular myoid"}
    for j,row in enumerate(gene_order.itertuples()):
        gene=row.gene;y=29-j
        focus=gene in ["LAMB2","LAMC3"]
        ax.text(-.78,y,gene,va="center",ha="right",fontsize=8.0,style="italic",weight="bold" if focus else "normal")
        ax.text(10.70,y,srcnames.get(row.reference_source,row.reference_source),va="center",fontsize=7.5,weight="bold" if focus else "normal")
        group=members[members.gene.eq(gene)].set_index("comparison")
        for x,key in zip(xpositions,cols):
            r=group.loc[key]
            if r.status!="EVALUATED":
                ax.plot(x,y,ls="",marker="x",ms=3.8,mew=.8,color="#819099")
            else:
                col=TEAL if r.effect>=0 else RUST
                ax.plot(x,y,ls="",marker="^" if r.effect>=0 else "v",ms=5.2,mew=.8,
                        mec=col,mfc=col if r.FDR<.05 else "white")
    for bound in [18.5,10.5,2.5]:ax.axhline(bound,xmin=-.27,xmax=1.32,color=GRID,lw=.85,clip_on=False)
    for x in [3.72,7.18]:ax.axvline(x,color=GRID,lw=.8)
    for y,name in [(24,"Laminin chains"),(14.5,"Collagens"),(6.5,"Integrins"),(1,"Partners")]:
        ax.text(-2.57,y,name,va="center",ha="center",rotation=90,fontsize=7.5,color=MUTED)
    top=["JS2−JS10","Impaired−normal","NOA−OA (9210)","NOA−OA (108886)","Combined myoid","Original myoid","Interstitial","Hyp−OA","SCO−OA","Retrieval−/+"]
    for x,lab in zip(xpositions,top):ax.text(x,29.95,lab,rotation=55,va="bottom",ha="left",fontsize=7.4,rotation_mode="anchor")
    for x,lab in [(1.5,"Biopsy transcripts"),(5.45,"Cell transcripts"),(8.9,"Protein")]:
        ax.text(x,35.0,lab,va="center",ha="center",fontsize=8.8,weight="bold")
    ax.text(10.7,31.85,"Highest reference\nexpression",va="bottom",ha="left",fontsize=7.8)
    ax.set(xlim=(-.43,10.37),ylim=(-.67,29.65));ax.axis("off")
    fig.legend(handles=[dotkey(TEAL,"Higher","^"),dotkey(RUST,"Lower","v"),
                        dotkey(MUTED,"FDR < 0.05","o"),dotkey(MUTED,"FDR ≥ 0.05","o",False),
                        Line2D([],[],marker="x",color="#819099",ls="",ms=5,label="Not evaluated")],
               loc="center",bbox_to_anchor=(.51,.065),ncol=5,fontsize=7.3,handletextpad=.22,columnspacing=.7)
    save(fig,out,"Figure_5")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    parser.add_argument("--output",type=Path,default=Path("figures"))
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    for render in [cells,biopsy,programs,protein,member_grid]:
        render(args.data,args.output)
