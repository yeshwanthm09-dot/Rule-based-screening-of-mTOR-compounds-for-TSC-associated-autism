import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

BLUE = "#257de0"
ORANGE = "#f47230"
AQUA = "#00b894"
GREY = "#c9c9c9"
TEXT = "#191919"
SOFT = "#666666"

plt.rcParams["font.family"] = "DejaVu Sans"
os.makedirs("figures", exist_ok=True)
figure, axes = plt.subplots(figsize=(10.5, 4.0))
axes.set_xlim(0, 10.5)
axes.set_ylim(0, 4.0)
axes.axis("off")

def box(x, y, w, h, title, body, edge, fill="#ffffff"):
axes.add_patch(Rectangle((x, y), w, h, facecolor=fill, edgecolor=edge,
linewidth=1.4, zorder=2))
axes.text(x + w / 2.0, y + h - 0.26, title, ha="center", va="top",
fontsize=9.5, fontweight="bold", color=TEXT, zorder=3)
axes.text(x + w / 2.0, y + h - 0.60, body, ha="center", va="top",
fontsize=8.0, color=SOFT, zorder=3, linespacing=1.45)


def arrow(x1, y1, x2, y2, color=SOFT):
    axes.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
mutation_scale=11, color=color,
linewidth=1.2, zorder=1))


box(0.15, 2.40, 2.25, 1.45, "ChEMBL_37",
"6,501 mTOR IC50\n39,508 PI3K IC50\n400 assay records", GREY)
box(0.15, 0.80, 2.25, 1.35, "Curated facts",
"19 pathway tuples\nTSC1/TSC2 to mTOR\ncontrol compound sets", GREY)
box(2.95, 1.35, 2.05, 2.0, "Working memory",
"ground facts for\none compound:\npotency, properties,\nassay provenance", BLUE)
box(5.55, 2.40, 2.15, 1.45, "Rule base",
"R1-R11 as\nindependent\nif-then rules", ORANGE)
box(5.55, 0.80, 2.15, 1.35, "Inference engine",
"forward chaining\nto fixpoint,\nmax 10 passes", ORANGE)
box(8.25, 1.35, 2.1, 2.0, "Decision + trace",
"PRIORITISED /\nEXCLUDED /\nINSUFFICIENT,\nwith the rule and\nrecord that caused it", AQUA)
arrow(2.42, 3.10, 2.93, 2.75)
arrow(2.42, 1.45, 2.93, 1.95)
arrow(5.02, 2.35, 5.53, 1.75)
arrow(7.72, 1.45, 8.23, 1.95)
arrow(7.72, 3.10, 8.23, 2.75)
axes.add_patch(FancyArrowPatch((6.62, 2.17), (6.62, 2.38), arrowstyle="<|-|>",
mutation_scale=10, color=SOFT, linewidth=1.1))
axes.plot([6.62, 6.62], [0.78, 0.45], color=GREY, linewidth=1.0, zorder=0)
axes.plot([6.62, 3.97], [0.45, 0.45], color=GREY, linewidth=1.0, zorder=0)
axes.add_patch(FancyArrowPatch((3.97, 0.45), (3.97, 1.33), arrowstyle="-|>",
 mutation_scale=11, color=GREY, linewidth=1.0, zorder=0))
axes.text(5.30, 0.33, "derived facts are asserted back into working memory until no rule fires",
ha="center", va="top", fontsize=7.6, color=SOFT, style="italic")
figure.tight_layout()
figure.savefig("figures/figure0_architecture.png", dpi=200,
facecolor="white", bbox_inches="tight")
print("wrote figures/figure0_architecture.png")
