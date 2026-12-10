"""Rebuild README figures from versioned validation tables (Python + matplotlib)."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"svg.fonttype":"none","svg.hashsalt":"trypits-readme-v2",
                     "figure.facecolor":"white","savefig.facecolor":"white","text.color":"#142A3E"})
NAVY="#142A3E"; BLUE="#176B9B"; ORANGE="#C56A22"; TEAL="#07877D"; GRAY="#536678"; LIGHT="#E8F0F6"
def save(fig,name):
    path = OUT/(name+".svg")
    fig.savefig(path,bbox_inches="tight",pad_inches=.12,metadata={"Date":None})
    path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines())+"\n")
    plt.close(fig)
def box(ax,x,y,w,h,title,detail,fill,edge=None):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.025,rounding_size=.12",
                                facecolor=fill,edgecolor=edge or fill,linewidth=1.2))
    ax.text(x+.2,y+h-.24,title,fontsize=14,weight="bold",va="top",color=NAVY)
    ax.text(x+.2,y+h-.70,detail,fontsize=11,va="top",color=GRAY,linespacing=1.45)
def arrow(ax,a,b,color=GRAY):
    ax.add_patch(FancyArrowPatch(a,b,arrowstyle="-|>",mutation_scale=16,linewidth=1.5,color=color,
                                 connectionstyle="arc3",shrinkA=3,shrinkB=3))

fig,ax=plt.subplots(figsize=(12,7.5)); ax.set_xlim(0,12); ax.set_ylim(0,8); ax.axis("off")
ax.text(.15,7.77,"A length-aware ITS1 workflow",fontsize=24,weight="bold",va="top")
ax.text(.15,7.22,"One library • two complementary evidence paths • one fragment count",fontsize=13,color=GRAY,va="top")
box(ax,.15,5.62,3.55,1.05,"01  Paired-end reads","FASTQ + primer metadata",LIGHT)
box(ax,4.15,5.62,3.65,1.05,"02  fastp","Quality control + overlap", "#DDEDEA")
box(ax,8.25,5.62,3.6,1.05,"QC evidence","Insert size + unknown bin", "#E4F0EC")
arrow(ax,(3.7,6.15),(4.15,6.15)); arrow(ax,(7.8,6.15),(8.25,6.15),TEAL)
# branch diagram: stylized orientation, schematic not to scale.
for x,title,detail,col,soft in [
    (.15,"03A  Merged evidence","Overlapping mates; both primer ends",BLUE,"#E0EFF8"),
    (6.15,"03B  Partial evidence","Unmerged R1 + forward orphans",ORANGE,"#FCEDE1")]:
    box(ax,x,2.98,5.7,1.60,title,detail,soft,col)
    ax.plot([x+.3,x+5.35],[3.30,3.30],color="#B8C4CF",lw=4,solid_capstyle="round")
    ax.add_patch(Rectangle((x+.3,3.17),.15,.26,color=TEAL))
    ax.add_patch(Rectangle((x+5.2,3.17),.15,.26,color=TEAL))
    end1=x+3.25 if x<1 else x+2.13
    start2=x+2.42 if x<1 else x+3.43
    arrow(ax,(x+.40,3.43),(end1,3.43),col); arrow(ax,(x+5.19,3.17),(start2,3.17),col)
arrow(ax,(5.15,5.62),(3.0,4.58),BLUE); arrow(ax,(6.85,5.62),(9.0,4.58),ORANGE)
ax.text(3.0,2.65,"Cutadapt  →  VSEARCH",ha="center",weight="bold",fontsize=13,color=BLUE)
ax.text(9.0,2.65,"Cutadapt  →  VSEARCH",ha="center",weight="bold",fontsize=13,color=ORANGE)
ax.text(3.0,2.32,"Full primer-bounded variants",ha="center",fontsize=11,color=GRAY)
ax.text(9.0,2.32,"Partial R1 variants (not full haplotypes)",ha="center",fontsize=11,color=GRAY)
arrow(ax,(3,2.15),(4.4,1.65),BLUE); arrow(ax,(9,2.15),(7.6,1.65),ORANGE)
box(ax,.15,.4,7.65,1.2,"04  Local BLAST + evidence review","Versioned references • near-best taxa • uncertainty flags", "#E7F0F4")
box(ax,8.25,.4,3.6,1.2,"05  Results","HTML report + TSV + FASTA", "#E0EDE6",TEAL)
arrow(ax,(7.8,1.0),(8.25,1.0),TEAL)
ax.text(.15,.04,"Schematic, not to scale. Insert length informs QC; sequence similarity and reference evidence inform candidate taxonomy.",fontsize=10,color=GRAY)
save(fig,"workflow")

def rows(path):
    with open(ROOT/"docs"/"validation"/path,newline="") as fh:
        return list(csv.DictReader(fh,delimiter="\t"))
real=[r for r in rows("aits_taxon_counts.tsv") if r["taxon"].startswith("Trypanosoma ")]
mock=[r for r in rows("mock_taxon_counts.tsv") if r["sample"]=="mock"]
fig,axs=plt.subplots(1,2,figsize=(12,4.8),gridspec_kw={"width_ratios":[1.03,1.0]})
fig.subplots_adjust(top=.65,bottom=.24,wspace=.62,left=.19,right=.97)
fig.text(.025,.96,"Non-overlap recovery retains informative ITS1 fragments",fontsize=21,weight="bold",va="top")
fig.text(.025,.88,"Candidate-assigned counts from versioned pilot tables • separate real data and simulated evidence",fontsize=11.5,color=GRAY,va="top")
for ax,rr,labs,title,xmax in [
    (axs[0],real,["K8 / T. godfreyi","K2 / T. congolense"],"A  Original-study SRA reads",5350),
    (axs[1],mock,["T. congolense","T. godfreyi","T. vivax","Trypanozoon"],"B  Simulated holdout challenge",122)]:
    a=[int(r["merged_fragments"]) for r in rr]; b=[int(r["partial_fragments"]) for r in rr]
    y=list(range(len(rr)))
    ax.barh(y,a,color=BLUE,height=.53,label="Merged")
    ax.barh(y,b,left=a,color=ORANGE,height=.53,label="Partial")
    for j,(m,p) in enumerate(zip(a,b)):
        ax.text(m+p+xmax*.017,j,f"{m+p:,}",va="center",weight="bold",fontsize=11,color=NAVY)
        if m and m/xmax>.17: ax.text(m/2,j,f"{m:,}",va="center",ha="center",color="white",fontsize=10)
        if p and p/xmax>.17: ax.text(m+p/2,j,f"{p:,}",va="center",ha="center",color="white",fontsize=10)
    ax.set_yticks(y,labs); ax.invert_yaxis(); ax.set_xlim(0,xmax)
    ax.set_title(title,loc="left",fontsize=13,weight="bold",pad=12)
    ax.set_xlabel("Assigned fragments"); ax.set_axisbelow(True); ax.grid(axis="x",color="#E2E8EF",lw=.7)
    ax.spines[["top","right","left"]].set_visible(False); ax.spines["bottom"].set_color("#A8B8C6")
    ax.tick_params(axis="y",length=0,labelsize=11); ax.tick_params(axis="x",labelsize=10)
fig.legend(*axs[0].get_legend_handles_labels(),loc="upper center",bbox_to_anchor=(.5,.83),ncol=2,frameon=False)
fig.text(.025,.115,"A: K8 = SRR7780684 (5,530 raw pairs); K2 = SRR7780713 (5,271 raw pairs). Labels are candidates, not confirmed infections.",fontsize=10,color=GRAY)
fig.text(.025,.065,"B: 100 input pairs per target; exact parent accessions excluded. Thresholds tuned on this challenge; not independent accuracy.",fontsize=10,color=GRAY)
save(fig,"validation")

# Raw fastp insert-size bands, from the original pilot's histogram bins.
import numpy as np
from matplotlib.colors import PowerNorm
qc=rows("qc.tsv")+rows("aits_qc.tsv")
bins=rows("insert_size_pilot.tsv")
matrix=np.zeros((len(qc),512))
ix={r["sample"]:i for i,r in enumerate(qc)}
for r in bins:
    n=int(qc[ix[r["sample"]]]["insert_size_evaluated_pairs"])
    matrix[ix[r["sample"]],int(r["length_bin"])]=100*int(r["count"])/n if n else 0
fig,ax=plt.subplots(figsize=(12,5.4))
fig.subplots_adjust(left=.17,right=.76,top=.73,bottom=.24)
fig.text(.035,.95,"Sample-specific insert-size fingerprints",fontsize=22,weight="bold",va="top")
fig.text(.035,.88,"Observed fastp pilot histograms • computational bands, not electrophoresis",fontsize=12,color=GRAY,va="top")
im=ax.imshow(matrix,aspect="auto",interpolation="nearest",extent=(-.5,511.5,len(qc)-.5,-.5),
             cmap="Blues",norm=PowerNorm(gamma=.35,vmin=0,vmax=max(1,matrix.max())))
ax.set_yticks(range(len(qc)),[r["sample"].split("_")[0] for r in qc])
ax.set_xlabel("Overlap-inferred raw insert size (bp)")
ax.set_xlim(0,511); ax.set_xticks([0,56,100,200,300,400,500])
ax.axvline(56,color=ORANGE,ls="--",lw=1.2)
for i,r in enumerate(qc):
    n=int(r["insert_size_evaluated_pairs"]); u=int(r["unknown_insert_pairs"])
    ax.text(520,i,f"{n:,}  |  {u/n:.0%} unknown" if n else "0  |  n/a",va="center",fontsize=10,color=GRAY)
ax.text(520,-.85,"Evaluated pairs | unknown",fontsize=10,weight="bold",color=NAVY)
cax=fig.add_axes([.2,.155,.46,.027]); c=fig.colorbar(im,cax=cax,orientation="horizontal")
c.set_label("% of evaluated pairs per 1-bp bin (nonlinear color scale)",fontsize=10)
fig.text(.035,.012,"Unknown includes non-overlap and estimates ≥512 bp; histogram uses fastp thread-0 sampling. No species is assigned by band.",fontsize=10,color=GRAY)
save(fig,"insert_size_bands")
