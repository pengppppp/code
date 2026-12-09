import os
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

FIG="output/figures"; os.makedirs(FIG,exist_ok=True)
plt.rcParams.update({"font.family":"Arial","font.size":8,"figure.dpi":300,"savefig.dpi":500,
                     "pdf.fonttype":42,"ps.fonttype":42})

fig,ax=plt.subplots(figsize=(6.6,6.3))
ax.set_xlim(1.72,9.62); ax.set_ylim(1.60,15.30); ax.axis("off")

BOX_W=4.6; CX=4.4          # main boxes centred at x=4.4, width 4.6 (left edge 2.1, right 6.7)
EX_X=8.3; EX_W=2.4         # exclusion boxes centred at x=8.3 (left edge 7.1, clear of main box edge 6.7)
MAIN_FC="#EAF2FA"; MAIN_EC="#4472C4"
KEY_FC="#FDEDED"; KEY_EC="#D64545"
JADER_FC="#FFF7E6"; JADER_EC="#E69F00"
EX_FC="#F5F5F5"; EX_EC="#9E9E9E"

def box(y,h,text,fc=MAIN_FC,ec=MAIN_EC,fs=8):
    ax.add_patch(FancyBboxPatch((CX-BOX_W/2,y-h/2),BOX_W,h,boxstyle="round,pad=0.03,rounding_size=0.15",
                 fc=fc,ec=ec,lw=1.1))
    lines=text.split("\n")
    if len(lines)==2:
        ax.text(CX,y+0.13,lines[0],ha="center",va="center",fontsize=fs,color="#1a1a1a")
        ax.text(CX,y-0.23,lines[1],ha="center",va="center",fontsize=fs+0.5,fontweight="bold",color="#1a1a1a")
    else:
        ax.text(CX,y,text,ha="center",va="center",fontsize=fs,color="#1a1a1a")

def exbox(y,h,text):
    ax.add_patch(FancyBboxPatch((EX_X-EX_W/2,y-h/2),EX_W,h,boxstyle="round,pad=0.03,rounding_size=0.12",
                 fc=EX_FC,ec=EX_EC,lw=0.9))
    ax.text(EX_X,y,text,ha="center",va="center",fontsize=7,color="#555555")

def varrow(y0,y1):
    ax.add_patch(FancyArrowPatch((CX,y0),(CX,y1),arrowstyle="-|>",mutation_scale=12,lw=1.0,color="#444444"))

def exarrow(y_from,y_to):
    ax.add_patch(FancyArrowPatch((CX+BOX_W/2,y_from),(EX_X-EX_W/2,y_to),
                 arrowstyle="-|>",mutation_scale=10,lw=0.8,color="#9E9E9E",linestyle=(0,(3,2))))

# ---- main flow ----
box(14.6,1.1,"FAERS ASCII quarterly archives\n2004 Q1 \u2013 2026 Q3")
varrow(14.0,13.2)
box(12.9,1.1,"Case-level de-duplication\n21,054,159 reports")
exbox(12.9,0.9,"Event date missing\n12,514,867 (59.4%)")
exarrow(12.9,12.9)
varrow(12.3,11.6)
box(11.2,1.1,"Reports with valid event date\n8,539,292")
exbox(11.2,0.9,"Outside 2013 Q1\u20132026 Q3\n2,368,182 (11.2%)")
exarrow(11.2,11.2)
varrow(10.6,9.9)
box(9.5,1.15,"Primary analysis window (2013 Q1 \u2013 2026 Q3)\n6,171,110 reports",fc=KEY_FC,ec=KEY_EC)
varrow(8.9,8.2)
box(7.8,1.1,"15 FDA-approved small-molecule ADCs\n32,434 suspect-role drug\u2013report records")
varrow(7.2,6.5)
box(6.1,1.1,"Renal/electrolyte/metabolic phenotype reports\n2,704 drug\u2013report records (8.3%)")
varrow(5.5,4.9)
box(4.3,1.7,"Tier 1 (all 15): descriptive + crude ROR\nTier 2 (13): adjusted AKI/hyperglycaemia models\nTier 3 (9): four-axis phenotype modelling",fs=7.5)
exbox(4.3,0.9,"Tier 2 excluded (<100 records)\nPIV, TELI, LONC")
exarrow(4.3,4.3)
varrow(3.4,2.7)
box(2.3,1.1,"Cross-database triangulation\nJADER 792,722 reports; 6 ADCs matched",fc=JADER_FC,ec=JADER_EC)

fig.savefig(os.path.join(FIG,"Figure_1.png"),bbox_inches="tight",pad_inches=0.08)
fig.savefig(os.path.join(FIG,"Figure_1.pdf"),bbox_inches="tight",pad_inches=0.08)
plt.close(fig)
print("Figure 1 flow saved")
