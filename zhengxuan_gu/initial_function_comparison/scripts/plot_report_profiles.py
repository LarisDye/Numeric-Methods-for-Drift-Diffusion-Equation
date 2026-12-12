"""从已有预测重建报告中的初值和早期局部解对照图。"""
from pathlib import Path
import argparse
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

def read_rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))

def curve(ax, rows, field, **style):
    rows = sorted(rows, key=lambda r: float(r["x"]))
    ax.plot([float(r["x"]) for r in rows], [float(r[field]) for r in rows], **style)

def main():
    module = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=module / "results")
    parser.add_argument("--output", type=Path, default=module / "results/figures/report_profiles.png")
    args = parser.parse_args()
    for parent in ("Microsoft Word.app", "Microsoft PowerPoint.app"):
        fonts = Path("/Applications") / parent / "Contents/Resources/DFonts"
        if (fonts / "times.ttf").is_file():
            font_manager.fontManager.addfont(str(fonts / "times.ttf"))
            break
    plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman","DejaVu Serif"], "font.size": 10,
                        "axes.spines.top": False,"axes.spines.right":False, "axes.linewidth":.65})
    fig, (a,b)=plt.subplots(1,2,figsize=(6.55,2.05))
    styles=[("baseline","Baseline","#26364b","-"),("center","Central peak","#19736b","-"),
            ("near","Near boundary","#805523","--"),("compact","Compact peak","#8b446e",":")]
    rows=read_rows(args.results/"reference/initial_grids.csv")
    for case,label,color,ls in styles:
        curve(a,[r for r in rows if r["case"]==case and r["N"]=="128"],"initial",label=label,c=color,ls=ls,lw=1.6)
    a.set(xlim=(0,1),ylim=(-.005,.48),xlabel="Position x",ylabel="Initial value")
    a.legend(loc="upper right",fontsize=7.6,frameon=False,handlelength=1.6, labelspacing=.2)
    ref=read_rows(args.results/"reference/profiles.csv")
    pred=read_rows(args.results/"pinn/profiles.csv")
    def region(rows):
        return [r for r in rows if r["case"]=="center" and float(r["t"])==1/32 and float(r["x"])<=.25]
    curve(b,region(ref),"reference",c="#26364b",lw=1.7,label="Reference")
    curve(b,region([r for r in pred if r["seed"]=="7"]),"prediction",c="#a54e30",lw=1.4,marker="o",ms=2.5,label="PINN")
    b.axhline(0,color="#68717c",lw=.65,ls="--")
    b.set(xlim=(0,.25),xlabel="Position x",ylabel="Solution at t = 1/32")
    b.legend(loc="upper left",fontsize=8,frameon=False)
    for ax in (a,b):
        ax.tick_params(length=3,width=.65,pad=2)
        ax.grid(axis="y",c="#e5e8e9",lw=.55)
    fig.subplots_adjust(left=.09,right=.956,top=.96,bottom=.23,wspace=.42)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(args.output,dpi=280)
    plt.close(fig)
if __name__=="__main__":
    main()
