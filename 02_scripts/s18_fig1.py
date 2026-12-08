import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

fig, ax = plt.subplots(figsize=(6.6, 4.3), dpi=400)
ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")

def box(x, y, w, h, text, fc="#EEF3F8", ec="#2166AC", fs=8.0, bold=False, tc="black"):
    ax.add_patch(FancyBboxPatch((x-w/2, y-h/2), w, h,
                 boxstyle="round,pad=0.10,rounding_size=0.15", fc=fc, ec=ec, lw=0.9))
    ax.text(x, y, text, ha="center", va="center", fontsize=fs,
            fontweight="bold" if bold else "normal", linespacing=1.5, color=tc)

def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                 mutation_scale=9, lw=0.9, color="#333333", shrinkA=1, shrinkB=1))

def side(x, y, lines):
    ax.text(x, y, "\n".join(lines), ha="left", va="center", fontsize=6.6,
            color="#8A4B00", linespacing=1.55)
    ax.plot([x-0.30, x-0.06], [y, y], lw=0.6, color="#B07A3B", ls=(0, (2, 1.5)))

cx = 3.25
box(cx, 9.05, 3.5, 0.80, "Records identified\n(n = 312)", fc="#FFFFFF", bold=True)
box(cx, 7.25, 3.5, 0.80, "PDAC studies\n(n = 303)")
box(cx, 5.45, 3.5, 0.80, "Reconstructable score reported\n(n = 169)")
box(cx, 3.65, 3.5, 0.80, "Evaluable in \u22652 independent\ncohorts (n = 125)", fc="#DCE9F3", bold=True)
box(cx, 1.50, 3.9, 0.95, "125 signatures \u00d7 571\nsignature\u2013cohort pairs\n(72,454 patient-instances)",
    fc="#B2182B", ec="#B2182B", fs=7.0, tc="white")

for y1, y2 in [(9.05, 7.25), (7.25, 5.45), (5.45, 3.65), (3.65, 1.50)]:
    arrow(cx, y1-0.42, cx, y2+0.45)

side(5.35, 8.15, ["Excluded (n = 9)", "non-pancreatic cancer (8)", "+ pan-cancer signature (1)"])
side(5.35, 6.35, ["Excluded (n = 134)", "no individual gene coefficients", "(template or gene list only)"])
side(5.35, 4.55, ["Excluded (n = 44)", "genes not measurable on", "available platforms", "(mostly lncRNA signatures)"])

ax.text(0.10, 0.30, "Independent cohorts: TCGA-PAAD, E-MTAB-6134, GSE183795, GSE62452, GSE57495, GSE85916\n"
                    "GSE28735 excluded (first 90 samples overlap GSE62452)",
        fontsize=6.0, color="#444444", linespacing=1.6)

plt.savefig("03_figures/Fig1_flow.png", bbox_inches="tight", facecolor="white")
plt.savefig("03_figures/Fig1_flow.pdf", bbox_inches="tight", facecolor="white")
print("saved")
