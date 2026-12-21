"""论文插图，只读 结果/*.json。用法：python3 make_figs.py"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); R = HERE + "/结果/"; OUT = HERE + "/../论文/figs/"
os.makedirs(OUT, exist_ok=True)
INK, MUTED, GRID = "#191919", "#666666", "#dddddd"
SER = ["#257de0", "#f47230", "#00b894", "#f2a600"]          # 分类色槽 1–4，固定顺序
DASH = ["-", (0, (5, 2)), (0, (1, 1.5)), (0, (6, 2, 1, 2))]  # 黑白打印时的第二编码
plt.rcParams.update({"font.size": 8.5, "font.family": "serif", "mathtext.fontset": "cm", "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "text.color": INK,
                     "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
                     "grid.color": GRID, "grid.linewidth": 0.5, "lines.linewidth": 1.6, "pdf.fonttype": 42})
C = json.load(open(R+"constants.json")); Minf, cB, a1 = float(C["Minf"]), float(C["cB"]), abs(float(C["a1"]))

# ---------------------------------------------------------------- 图 1：缩放坐标下的阶跃响应与 Airy 波前
sh = json.load(open(R+"shapes.json")); x = np.array(sh["x"]); G = np.array(sh["G"])
orders = ["4", "16", "128", "4096"]
fig, axs = plt.subplots(1, 2, figsize=(6.5, 2.7), gridspec_kw=dict(width_ratios=[1.55, 1]))
for ax in axs:
    ax.axhline(1, color=GRID, lw=0.6)
    for k, n in enumerate(orders):
        ax.plot(x, sh["y"][n], color=SER[k], ls=DASH[k], lw=1.3, label=rf"$n={n}$")
    ax.plot(x, G, color="#b4b4b4", lw=3.0, zorder=0, solid_capstyle="round", label=r"$G(x)$")
    ax.set_xlabel(r"$x=(t-D_n)/\lambda_n$")
axs[0].set_xlim(-4, 12); axs[0].set_ylim(-0.05, 1.33); axs[0].set_ylabel(r"$y_n(t)$")
axs[0].set_title("(a) step responses in scaled time", fontsize=8.5, loc="left")
axs[0].legend(frameon=False, loc="lower right", handlelength=3.2, borderaxespad=0.3, ncol=2, columnspacing=1.2)
axs[1].set_xlim(1.2, 4.6); axs[1].set_ylim(1.0, 1.3)
axs[1].axhline(Minf, color=MUTED, lw=0.7, ls=(0, (2, 2))); axs[1].axvline(a1, color=MUTED, lw=0.7, ls=(0, (2, 2)))
axs[1].annotate(r"$M_\infty\approx1.2744$", (4.55, Minf), xytext=(0, 3), textcoords="offset points", ha="right", color=MUTED)
axs[1].annotate(r"$|a_1|$", (a1, 1.0), xytext=(3, 3), textcoords="offset points", color=MUTED)
axs[1].set_title("(b) near the peak", fontsize=8.5, loc="left")
fig.tight_layout(w_pad=1.6)
fig.savefig(OUT + "fig_front.pdf"); plt.close(fig)

# ---------------------------------------------------------------- 图 2：超调随阶数（a）与二阶节级联的三分法（b）
bw = json.load(open(R+"butterworth.json")); cas = json.load(open(R+"cascade.json"))
fig, axs = plt.subplots(1, 2, figsize=(6.5, 2.7))
ax = axs[0]
n = np.array([r["n"] for r in bw], float); ov = 100*(np.array([r["peak"] for r in bw]) - 1)
nn = np.logspace(np.log10(6), np.log10(4096), 200)
ax.semilogx(nn, 100*(Minf - 1 - cB*nn**(-2/3)), color=MUTED, lw=0.9, ls=(0, (2, 2)))
ax.semilogx(n, ov, color=SER[0], lw=0, marker="o", ms=3.2, mec="white", mew=0.5)
ax.axhline(100*(Minf-1), color=INK, lw=0.7); ax.axhline(8.949, color=MUTED, lw=0.7, ls=(0, (5, 2)))
ax.annotate(r"limit $%.3f\%%$" % (100*(Minf-1)), (2, 100*(Minf-1)), xytext=(0, 3), textcoords="offset points", color=INK)
ax.annotate(r"Gibbs value $8.95\%$", (4096, 8.949), xytext=(0, 3), textcoords="offset points", ha="right", color=MUTED)
ax.annotate(r"conjectured asymptote (4)", (30, 100*(Minf-1-cB*30**(-2/3))), xytext=(6, -12), textcoords="offset points", color=MUTED)
ax.set_xlim(1.6, 6000); ax.set_ylim(0, 31); ax.set_xlabel(r"order $n$"); ax.set_ylabel(r"overshoot (%)")
ax.set_title("(a) Butterworth filter of order $n$", fontsize=8.5, loc="left"); ax.grid(True, which="major", axis="y")
ax = axs[1]
series = [("z068", r"$\zeta=0.68$"), ("bw2", r"$\zeta=1/\sqrt{2}$"), ("z072", r"$\zeta=0.72$"), ("z080", r"$\zeta=0.80$")]
for k, (key, lab) in enumerate(series):
    m = np.array([r["m"] for r in cas[key]], float); o = 100*(np.array([r["max"] for r in cas[key]]) - 1)
    ax.semilogx(m, o, color=SER[k], ls=DASH[k], lw=1.3, marker="o", ms=2.6, mec="white", mew=0.4, label=lab)
ax.axhline(100*(Minf-1), color=INK, lw=0.7)
ax.annotate(r"$%.3f\%%$ ($\zeta=1/\sqrt{2}$)" % (100*(Minf-1)), (4096, 100*(Minf-1)), xytext=(0, 3), textcoords="offset points", ha="right", color=INK)
ax.set_xlim(3.4, 6000); ax.set_ylim(0, 45); ax.set_xlabel(r"number of stages $m$")
ax.set_title(r"(b) cascade of $m$ stages $1/(s^2+2\zeta s+1)$", fontsize=8.5, loc="left"); ax.grid(True, which="major", axis="y")
# 四条线末端分得开，直接标注，不用图例
for (xy, off, ha), (key, lab) in zip([((128, 40.5), (6, -3), "left"), ((700, 22.1), (0, -14), "left"), ((900, 10.3), (0, 6), "left"), ((16, 1.7), (0, 5), "left")], series):
    ax.annotate(lab, xy, xytext=off, textcoords="offset points", ha=ha, color=INK)
fig.tight_layout(w_pad=1.8)
fig.savefig(OUT + "fig_overshoot.pdf"); plt.close(fig)
print("figs written")
