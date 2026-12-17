"""Reproduce the comparison graphic and data using compare_risks.py.

Run python3 plot_gains.py with NumPy, SciPy and Matplotlib. The vertical
axis measures the percentage reduction in mean squared prediction error
relative to the better endpoint. Each estimator includes the shared
component 1/(K-1). These are limiting calculations, not simulated RMSE.
"""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt, font_manager

from compare_risks import Model

designs = [
    (9, 2, "#BC4D1A", "-", 1.85),
    (20, 2, "#234A85", (0,(4.5,2.0)), 1.6),
    (20, 3, "#72558D", (0,(1.0,1.75)), 1.75),
    (20, 4, "#00655D", "-", 1.85),
]


def data():
    r = np.r_[np.linspace(0,1,201), np.linspace(1,10,901)[1:]]
    plot_data = {}
    for J,K,*_ in designs:
        model = Model(J,K)
        gain = model.gain(r)
        # Check the other integration formula at every plotted value.
        direct = model.gain(r,direct=True)
        err = np.max(np.abs(gain-direct))
        if err > 1.e-9:
            raise ArithmeticError(f'Inconsistent calculations: {J}, {K}')
        print(f'J={J:2d} K={K}  max discrepancy in percentage points {err:.3g}')
        print(f'  At r = 0, .5, 1, 2, 10: {gain[[0,100,200,300,-1]]}')
        plot_data[J,K] = gain
    header = "r," + ",".join(f"gain_pct_J{j}_K{k}" for j,k in plot_data)
    np.savetxt("gains.csv", np.column_stack((r,*plot_data.values())),
               fmt="%.10f", delimiter=",", header=header, comments="")
    return r,plot_data


def plot(r, values):
    face = "Cormorant Garamond"
    try:
        font_manager.findfont(face, fallback_to_default=False)
    except ValueError:
        face = "DejaVu Serif"
    ink = "#1C2A30"
    mpl.rcParams.update({
        "font.family":face, "font.size":10, "pdf.fonttype":42, "axes.linewidth":.65,
        "axes.edgecolor":"#8A999F", "axes.axisbelow":True, "text.color":ink,
        "xtick.color":ink, "ytick.color":ink, "axes.labelcolor":ink,
        "axes.spines.top":False, "axes.spines.right":False, "xtick.major.size":3,
        "ytick.major.size":0, "lines.solid_capstyle":"round", "lines.dash_capstyle":"round"
    })
    fig = plt.figure(figsize=(6.4,3.5))
    left = fig.add_axes([.103,.267,.393,.610])
    right = fig.add_axes([.583,.267,.393,.610])
    for i,ax in enumerate([left,right]):
        lo,hi = (0,1) if i == 0 else (1,10)
        ax.set_title(["A.  Relative to common weights","B.  Relative to separate weights"][i],
                     fontsize=11.7 if face=="Cormorant Garamond" else 9.2, weight="bold", pad=8)
        ax.set_xlim(lo,hi)
        ax.set_ylim(-16,38)
        ax.set_yticks([-10,0,10,20,30])
        if i==0:
            ax.set_xticks([0,.25,.5,.75,1],["0","0.25","0.50","0.75","1"])
        else:
            ax.set_xticks([1,2,4,6,8,10])
        ax.tick_params(axis="y",pad=4,labelsize=10.5)
        ax.tick_params(axis="x",pad=3,labelsize=10.5)
        ax.grid(axis="y",lw=.5,color="#DDE3E7")
        ax.axhline(0,lw=.90,color="#6B7B80")
        mask = (r>=lo)&(r<=hi)
        for j,k,color,style,lw in designs:
            ax.plot(r[mask],values[j,k][mask],color=color,lw=lw,ls=style,
                    zorder=4,label=f"{j} donors, {k} outcomes")
    left.set_ylabel("Reduction in mean squared error (%)",fontsize=10.6 if face=="Cormorant Garamond" else 8.5,weight="bold",labelpad=5)
    fig.text(.54,.147,"Genuine differences relative to estimation noise  (B/N)",
             fontsize=11.1 if face=="Cormorant Garamond" else 9.5,weight="bold", ha="center",va="center")
    handles,labels=left.get_legend_handles_labels()
    fig.legend(handles,labels,loc="center",bbox_to_anchor=(.533,.071),ncol=2,frameon=False,
               fontsize=10.5 if face=="Cormorant Garamond" else 8.8,
               borderaxespad=0,borderpad=0,handlelength=2.65,handletextpad=.6,columnspacing=4,labelspacing=.12)
    fig.savefig("gains.pdf",metadata={"Title":"Gains over common and separate weights by number of donors and outcomes"})
    fig.savefig("gains.png",dpi=240)
    plt.close(fig)

if __name__ == "__main__":
    plot(*data())

