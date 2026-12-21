"""由 结果/*.json 生成 ../论文/numbers.tex 与 ../论文/tables/*.tex，并核对正文里的定性论断。
用法：python3 paper_numbers.py [--strict]   （--strict 时任何论断不成立即非零退出）"""
import json, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); R = HERE + "/结果/"; P = HERE + "/../论文/"
C = json.load(open(R+"constants.json")); BW = json.load(open(R+"butterworth.json"))
CAS = json.load(open(R+"cascade.json")); VAL = json.load(open(R+"validate.json"))
Minf, cB, c2, a1 = float(C["Minf"]), float(C["cB"]), float(C["c2"]), float(C["a1"])
bad = []
def claim(ok, text):
    print(("  ok  " if ok else "  FAIL") + " " + text)
    if not ok: bad.append(text)

bw = {r["n"]: r for r in BW}; ns = sorted(bw)
peaks = [bw[n]["peak"] for n in ns]
claim(all(b > a for a, b in zip(peaks, peaks[1:])), "M_n 随 n 单调增（表内各阶）")
claim(all(p < Minf for p in peaks), "各阶 M_n 都低于极限 M_inf")
gap = {n: (Minf - bw[n]["peak"])*n**(2/3) for n in ns}
claim(abs(gap[4096] - cB) < 5e-4 and all(gap[b] > gap[a] for a, b in zip(ns, ns[1:])), "缩放后的差距单调趋近 c_B=%.5f（n=4096 时 %.5f）" % (cB, gap[4096]))
claim(abs(bw[4096]["xpeak"] - abs(a1)) < 0.01, "缩放后的峰值位置趋近 |a1|（n=4096 时 %.4f）" % bw[4096]["xpeak"])
for n, ref in [(2, 4.32), (3, 8.15), (4, 10.83), (5, 12.78), (10, 17.77)]:
    claim(abs(100*(bw[n]["peak"]-1) - ref) < 0.006, "n=%d 的超调 %.2f%% 与手册值 %.2f%% 一致" % (n, 100*(bw[n]["peak"]-1), ref))
sup = [bw[n]["supdist"] for n in ns if bw[n]["supdist"] is not None]
claim(all(b < a for a, b in zip(sup, sup[1:])), "窗口内采样偏差 max|y_n-G| 随 n 单调减")
import math
slope = math.log(sup[-1]/sup[-2])/math.log(2)
claim(-0.25 < slope < -0.15, "窗口内采样偏差的局部衰减指数约 -1/5（最后一段 %.3f）" % slope)
ab = max(v["maxdiff"] for v in VAL["AB"]); dens = max(v["maxdiff"] for v in VAL["density"])
trn = max(v["maxdiff"] for v in VAL["trunc"])
claim(ab < 1e-12 and dens < 1e-13 and trn < 1e-11, "两种算法互校 %.1e (<1e-12)，采样密度对照 %.1e (<1e-13)，截断对照 %.1e (<1e-11)" % (ab, dens, trn))
cas = {k: {r["m"]: r for r in v} for k, v in CAS.items()}
for k in ["bw2", "bw3"]:
    seq = [cas[k][m]["max"] for m in sorted(cas[k])]
    claim(all(b > a for a, b in zip(seq, seq[1:])) and seq[-1] < Minf, "%s 级联超调单调增且低于极限" % k)
    claim(max(-cas[k][m]["min"] for m in cas[k]) < 1e-6, "%s 级联无下冲" % k)
g2 = {m: (Minf - cas["bw2"][m]["max"])*m**(1/3) for m in cas["bw2"]}
claim(g2[1024] < g2[4096] < c2, "bw2 缩放差距 %.4f (m=4096) 自下方趋近 c_2=%.4f" % (g2[4096], c2))
nm = [-cas["nmp"][m]["min"] for m in sorted(cas["nmp"]) if m >= 16]
claim(all(b > a for a, b in zip(nm, nm[1:])) and nm[-1] < Minf-1 and cas["nmp"][4096]["max"]-1 < 1e-5, "nmp 级联下冲单调增（m>=16）、超调趋于 0")
claim(cas["z080"][4096]["max"]-1 < 1e-6 and cas["z072"][4096]["max"] < cas["z072"][128]["max"], "zeta=0.80、0.72 的超调最终下降")
zs = max(CAS["z072scan"], key=lambda r: r["max"])
claim(sorted(r["m"] for r in CAS["z072scan"]) == list(range(100, 141)) and 100 < zs["m"] < 140, "zeta=0.72 的超调在 m=%d 处最大（%.4f%%），扫描区间 100–140 的内点" % (zs["m"], 100*(zs["max"]-1)))
wid = max(v["maxdiff"] for v in VAL["widen"])
claim(wid < 1e-12, "搜峰窗口加宽后极值不变（最大变化 %.1e）" % wid)
z68 = [cas["z068"][m]["max"] for m in sorted(cas["z068"])]
claim(all(b > a for a, b in zip(z68, z68[1:])), "zeta=0.68 的超调持续增长")

def pct(x, d=2): return ("%." + str(d) + "f") % (100*x)
N = {
 "NumAone": "%.5f" % a1, "NumAoneAbs": "%.5f" % abs(a1), "NumMinf": "%.8f\\ldots" % (math.floor(Minf*1e8)/1e8), "NumMinfShort": "%.5f" % Minf,
 "NumOvershootPct": "%.3f" % (100*(Minf-1)), "NumCB": "%.4f" % cB, "NumCtwo": "%.4f" % c2, "NumNmax": "%d" % ns[-1],
 "NumGmin": "%.4f\\ldots" % (math.floor(float(C["Gmin"])*1e4)/1e4),
 "NumRipplePct": "%.1f" % (100*(Minf-float(C["Gmin"]))), "NumGibbsRatio": "%.2f" % ((Minf-1)/0.0894898722),
 "NumTrunc": "$10^{-11}$",
 "NumZpeak": pct(zs["max"]-1, 1), "NumZpeakM": "%d" % zs["m"], "NumGapA": "%.3f" % g2[64], "NumGapB": "%.3f" % g2[4096],
 "NumValidate": "$10^{-12}$", "NumDens": "$10^{-13}$", "NumWiden": "$10^{-12}$", "NumSupSlope": "%.2f" % slope,
}
os.makedirs(P+"tables", exist_ok=True)
with open(P+"numbers.tex", "w") as f:
    f.write("% 由 计算/paper_numbers.py 生成，勿手改\n")
    for k, v in N.items(): f.write("\\newcommand{\\%s}{%s}\n" % (k, v))
os.makedirs(P+"tables", exist_ok=True)
with open(P+"tables/tab_bw.tex", "w") as f:
    f.write("% 由 计算/paper_numbers.py 生成\n\\begin{table}[t]\\centering\n\\caption{Butterworth filter of order $n$: overshoot $M_n-1$, scaled peak position $(t_n-D_n)/\\lambda_n$, scaled gap $(M_\\infty-M_n)\\,n^{2/3}$, and the maximum of $\\lvert y_n(D_n+\\lambda_nx)-G(x)\\rvert$ over $1841$ equally spaced points of the window $-6\\le x\\le40$. Finite-order entries are the numerical values found by the search of Section~\\ref{sec:num}. In the last row the first two entries are the limits of Corollary~\\ref{cor:bw}; the third, marked $^\\ast$, is the conjectured constant $c_B$ of \\eqref{eq:rateB}, which is not proved. A dash means that the window error was not computed. Rows $n\\le64$ by method B, the others by method A.}\\label{tab:bw}\n")
    f.write("\\begin{tabular}{rcccc}\\toprule\n$n$ & overshoot (\\%) & $(t_n-D_n)/\\lambda_n$ & $(M_\\infty-M_n)\\,n^{2/3}$ & window error\\\\\\midrule\n")
    for n in [2,3,4,5,6,8,10,16,32,64,128,256,512,1024,2048,4096]:
        r = bw[n]; f.write("%d & %s & %.4f & %.4f & %s\\\\\n" % (n, pct(r["peak"]-1, 3), r["xpeak"], gap[n], ("%.3f" % r["supdist"]) if r["supdist"] is not None else "--"))
    f.write("\\midrule\n$\\infty$ & %.3f & %.4f & %.4f$^\\ast$ & 0\\\\\\bottomrule\n\\end{tabular}\\end{table}\n" % (100*(Minf-1), abs(a1), cB))
with open(P+"tables/tab_cas.tex", "w") as f:
    f.write("% 由 计算/paper_numbers.py 生成\n\\begin{table}[t]\\centering\n\\caption{Cascades of $m$ identical stages. Overshoot (\\%) for second- and third-order Butterworth stages, and for second-order stages with $\\zeta=0.80$, $0.72$, $0.68$; undershoot (\\%) for the non-minimum-phase stage $(1-s)/((1+s)(s^2+\\sqrt2s+1))$, for which $\\beta<0$. Entries $0.00$ are rounded; for $\\zeta=0.68$ the overshoot grows exponentially; it was computed up to $m=128$ and is listed up to $m=64$.}\\label{tab:cas}\n")
    f.write("\\begin{tabular}{rcccccc}\\toprule\n & \\multicolumn{2}{c}{Theorem 2, $\\beta>0$} & Thm.~2, $\\beta<0$ & \\multicolumn{2}{c}{Proposition 1} & Prop.~2\\\\\n$m$ & $H_2$ & $H_3$ & undershoot & $\\zeta=0.80$ & $\\zeta=0.72$ & $\\zeta=0.68$\\\\\\midrule\n")
    for m in [4, 16, 64, 256, 1024, 4096]:
        z = pct(cas["z068"][m]["max"]-1) if m in cas["z068"] else "--"
        f.write("%d & %s & %s & %s & %s & %s & %s\\\\\n" % (m, pct(cas["bw2"][m]["max"]-1), pct(cas["bw3"][m]["max"]-1), pct(-cas["nmp"][m]["min"]), pct(cas["z080"][m]["max"]-1), pct(cas["z072"][m]["max"]-1), z))
    L = "%.2f" % (100*(Minf-1))
    f.write("\\midrule\n$\\infty$ & %s & %s & %s & 0 & 0 & $\\infty$\\\\\\bottomrule\n\\end{tabular}\\end{table}\n" % (L, L, L))
print("写出 numbers.tex、tab_bw.tex、tab_cas.tex；不成立的论断 %d 条" % len(bad))
if bad and "--strict" in sys.argv: sys.exit(1)
