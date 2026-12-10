"""Compare transcript and protein effect estimates from three distinct human cohorts."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from plot_figures import INK, MUTED, GRID, TEAL, RUST, save


def draw(data, output):
    full = pd.read_csv(data/"Table_S36_all_30_member_evidence.tsv",sep="\t").set_index(["comparison","gene"])
    published = pd.read_csv(data/"published_proteins.tsv",sep="\t").set_index("gene")
    fig=plt.figure(figsize=(18/2.54,12.5/2.54))
    fig.text(.04,.947,"Two laminin transcripts rise together in myoid cells.",fontsize=14.1,weight="bold",va="top")
    fig.text(.04,.878,"β2 protein is higher in two independent testis cohorts.",fontsize=13,va="top")
    ax=fig.add_axes([.47,.226,.462,.452])
    ax.axvline(0,ls=(0,(3,3)),color=MUTED,lw=1.1)
    for y in [1.5,.5]:ax.axhline(y,xmin=0,xmax=1,color=GRID,lw=.8)
    for y,key in [(2,"Original_PMC"),(1,"FFPE_SCO")]:
        for gene,off,col,marker in [("LAMB2",.145,TEAL,"o"),("LAMC3",-.145,RUST,"s")]:
            row=full.loc[(key,gene)]
            ax.hlines(y+off,row.CI_low,row.CI_high,color=col,lw=1.4)
            ax.scatter(row.effect,y+off,c=col,marker=marker,s=42,zorder=4)
            ax.annotate(f"{row.effect:+.2f}",(row.CI_high,y+off),xytext=(4,0),textcoords="offset points",va="center",fontsize=9.1,color=col)
    effect=np.log2(published.loc["LAMB2","NOA_OA_ratio"])
    ax.scatter(effect,0,c=TEAL,s=45);ax.annotate(f"{effect:+.2f}",(effect,0),xytext=(5,0),textcoords="offset points",va="center",fontsize=9.1,color=TEAL)
    ax.set(xlim=(-.63,2.53),ylim=(-.4,2.45));ax.set_yticks([]);ax.spines["left"].set_visible(False)
    ax.set_xticks([-.5,0,.5,1,1.5,2]);ax.tick_params(labelsize=9)
    ax.set_xlabel(r"Difference from obstructive azoospermia ($\log_2$)",fontsize=9.5)
    for y,name,detail in [(2,"Peritubular myoid transcripts","Cryptozoospermia\n3 men versus 3 controls"),
                          (1,"Whole-testis proteins","Sertoli-cell-only histology\n9 men versus 9 controls"),
                          (0,"Independent testis proteome","Non-obstructive azoospermia\n5 men versus 5 controls")]:
        pos=fig.transFigure.inverted().transform(ax.transData.transform((0,y)))[1]
        fig.text(.045,pos+.034,name,fontsize=10.7,weight="bold")
        fig.text(.045,pos+.017,detail,fontsize=9.3,color=MUTED,va="top",linespacing=1.15)
    handles=[Line2D([],[],ls="",marker=m,ms=7,color=c,label=l) for m,c,l in [("o",TEAL,"Laminin β2"),("s",RUST,"Laminin γ3")]]
    fig.legend(handles=handles,loc="center",bbox_to_anchor=(.687,.755),ncol=2,fontsize=10,handletextpad=.22,columnspacing=1)
    fig.text(.045,.059,"Lines show 95% confidence intervals. The independent study reported a group ratio for β2.",fontsize=8.8,color=MUTED)
    output.mkdir(exist_ok=True,parents=True);save(fig,output,"Graphical_abstract")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data",type=Path,default=Path(__file__).resolve().parent/"data")
    ap.add_argument("--output",type=Path,default=Path("figures"))
    args=ap.parse_args();draw(args.data,args.output)
