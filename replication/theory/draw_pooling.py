"""Draw the schematic in Section 2. Run with Python 3 and Matplotlib."""
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt, font_manager

font = "Cormorant Garamond"
try:
    font_manager.findfont(font, fallback_to_default=False)
except ValueError:
    font = "DejaVu Serif"
mpl.rcParams.update({"font.family":font, "pdf.fonttype":42, "mathtext.fontset":"stix"})
ink = "#182428"
teal = "#00596b"
width = 6.56
fig = plt.figure(figsize=(width, width*258.4/798.4))
ax = fig.add_axes([0,0,1,1])
ax.set(xlim=(0,1),ylim=(0,1))
ax.axis("off")
def label(x,y,words,sz=11,weight="normal",color=ink):
    ax.text(x,y,words,ha="center",va="center",linespacing=1.0,
            fontsize=sz if font == "Cormorant Garamond" else .87 * sz,
            fontweight=weight,color=color)
xs = [.158,.50,.842]
ax.annotate("", xy=(.977,.456),xytext=(.02,.456),
            arrowprops=dict(arrowstyle="->",color="#567478", lw=1.0, mutation_scale=10))
ax.scatter(xs,[.456]*3,s=35,c=teal,zorder=4,edgecolors="white",linewidth=.7)
for x,title,description,penalty in zip(
    xs, ["Separate weights","Partial pooling","Common weights"],
    ["Each outcome has its\nown donor weights.",
     "I pull each donor’s weights\ntoward their average.",
     "All outcomes use the\nsame donor weights."],
    [r"$\lambda=0$",r"$0<\lambda<\infty$",r"$\lambda=\infty$"]):
    label(x,.88,title,12.5,"bold",teal)
    label(x,.667,description,11.4,"semibold")
    label(x,.305,penalty,12)
label(.5,.09,"I average the fits, giving more weight to those that predict better.",11.5,"bold")
fig.savefig("figure1_partial_pooling_family.pdf",metadata={"Title":"Pooling donor weights across outcomes"})
fig.savefig("figure1_partial_pooling_family.png",dpi=480)

