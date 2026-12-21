"""论文引用的全部数值。用法：python3 -u run_all.py [validate|bw|cascade|shapes]（不带参数则全跑，约半分钟）。
写 结果/validate.json、butterworth.json、cascade.json、shapes.json。"""
import numpy as np, json, time, sys, os
WHAT = sys.argv[1:] or ["validate", "bw", "cascade", "shapes"]
from core import *
t0 = time.time(); R = os.path.dirname(os.path.abspath(__file__)) + "/结果/"
r2 = np.sqrt(2)
cases = [  # 名称, Gamma(s), tau, 时间尺度函数
 ("bw2",     lambda s: 1/(s*s+r2*s+1),                      r2,   lambda m: (m*r2)**(1/3)),
 ("bw3",     lambda s: 1/((s+1)*(s*s+s+1)),                 2.0,  lambda m: (m*1.0)**(1/3)),
 ("nmp",     lambda s: (1-s)/((1+s)*(s*s+r2*s+1)),          r2+2, lambda m: (m*(2-r2))**(1/3)),
 ("z080",    lambda s: 1/(s*s+1.6*s+1),                     1.6,  lambda m: np.sqrt(0.56*m)),
 ("z072",    lambda s: 1/(s*s+1.44*s+1),                    1.44, lambda m: np.sqrt(0.0736*m)),
 ("z068",    lambda s: 1/(s*s+1.36*s+1),                    1.36, lambda m: np.sqrt(m)),
]
# ---------- 1. 互校 ----------
val = dict(AB=[], density=[])
if 'validate' not in WHAT: val = None
for n in ([8, 16, 32, 64, 96] if val else []):      # 方法 A 对方法 B
    D, lam = bw_scales(n); ts = D + lam*np.linspace(-2, 12, 29)
    e = float(np.max(np.abs(bw_freq(n)(ts) - bw_residue(n, ts))))
    val["AB"].append(dict(n=n, maxdiff=e)); print("A-B  n=%d  %.2e" % (n, e))
for n in ([128, 1024] if val else []):              # 方法 A：每周期 32 点对 256 点
    D, lam = bw_scales(n); ts = D + lam*np.linspace(-2, 40, 43)
    e = float(np.max(np.abs(bw_freq(n)(ts) - bw_freq(n, 256)(ts))))
    val["density"].append(dict(n=n, maxdiff=e)); print("32-256  n=%d  %.2e" % (n, e))
for name, gam, tau, scale in (cases if val else []):  # 截断阈值 1e-10 对 1e-14：表 2 的全部环节
    for m in [4, 16, 64, 256]:
        sc = max(scale(m), 1.0); ts = m*tau + sc*np.linspace(-4, 12, 33)
        e = float(np.max(np.abs(cascade_freq(gam, m, ts[-1])(ts) - cascade_freq(gam, m, ts[-1], tol=1e-14)(ts))))
        val.setdefault("trunc", []).append(dict(name=name, m=m, maxdiff=e)); print("trunc  %s m=%d  %.2e" % (name, m, e))
for name, gam, tau, scale in (cases if val else []):  # 搜峰窗口加宽：左端到 t=0，右端加倍
    for m in [16, 256]:
        D, sc = m*tau, max(scale(m), 1.0)
        tlo, thi = max(0.0, D-12*sc), D+30*sc; thi2 = D+60*sc
        F, F2 = cascade_freq(gam, m, thi), cascade_freq(gam, m, thi2)   # 各用各的频率网格
        e = max(abs(peak(F, tlo, thi, n0=1501)[0] - peak(F2, 0.0, thi2, n0=6001)[0]),
                abs(min(peak(F, tlo, thi, n0=1501, sign=-1)[0], 0.0) - peak(F2, 0.0, thi2, n0=6001, sign=-1)[0]))   # y(0)=0 计入下确界
        val.setdefault("widen", []).append(dict(name=name, m=m, maxdiff=float(e))); print("widen  %s m=%d  %.2e" % (name, m, e))
if val: json.dump(val, open(R+"validate.json", "w"), indent=1)
# ---------- 2. Butterworth ----------
rows = []
for n in ([2,3,4,5,6,7,8,9,10,12,16,24,32,48,64,128,256,512,1024,2048,4096] if 'bw' in WHAT else []):
    D, lam = bw_scales(n)
    if n <= 64:
        f = lambda xs: bw_residue(n, D + lam*np.asarray(xs)); method = "B"; supd = None
        Mn, xp = peak(f, 0.5, 6, n0=221)
    else:
        F = bw_freq(n); f = lambda xs: F(D + lam*np.asarray(xs)); method = "A"
        Mn, xp = peak(f, 0.5, 6, n0=441)
        xs = np.linspace(-6, 40, 1841); supd = float(np.max(np.abs(f(xs) - G(xs))))
    rows.append(dict(n=n, method=method, peak=float(Mn), xpeak=float(xp), tpeak=float(D+lam*xp), D=float(D), lam=float(lam), supdist=supd))
    print("n=%5d %s  超调=%.6f  x_p=%.5f  gap*n^(2/3)=%.5f  sup|y-G|=%s  [%.0fs]" % (n, method, Mn-1, xp, (MINF-Mn)*n**(2/3), supd, time.time()-t0))
if rows: json.dump(rows, open(R+"butterworth.json", "w"), indent=1)
# ---------- 3. 相同环节级联（cases 在文件开头定义） ----------
cas = {}
for name, gam, tau, scale in (cases if 'cascade' in WHAT else []):
    cas[name] = []
    for m in [4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096]:   # m<4 时截断频率过大，不用方法 A
        if name == "z068" and m > 128: continue
        D, sc = m*tau, max(scale(m), 1.0)
        tlo, thi = max(0.0, D-12*sc), D+30*sc
        F = cascade_freq(gam, m, thi)
        mx, tx = peak(F, tlo, thi, n0=1501)
        mn, tn = peak(F, tlo, thi, n0=1501, sign=-1)
        if mn > 0: mn, tn = 0.0, 0.0     # y(0)=0 计入下确界
        cas[name].append(dict(m=m, max=float(mx), tmax=float(tx), min=float(mn), tmin=float(tn)))
        print("%s m=%5d  max-1=%.6f  min=%.6f  [%.0fs]" % (name, m, mx-1, mn, time.time()-t0))
if cas:   # zeta=0.72 的超调在哪个 m 最大：逐个整数扫描
    _, gam, tau, scale = [c for c in cases if c[0] == "z072"][0]; cas["z072scan"] = []
    for m in range(100, 141):
        D, sc = m*tau, max(scale(m), 1.0); F = cascade_freq(gam, m, D+30*sc)
        cas["z072scan"].append(dict(m=m, max=float(peak(F, max(0.0, D-12*sc), D+30*sc, n0=1501)[0])))
    b = max(cas["z072scan"], key=lambda r: r["max"]); print("z072 最大超调 %.5f%% 在 m=%d" % (100*(b["max"]-1), b["m"]))
if cas: json.dump(cas, open(R+"cascade.json", "w"), indent=1)
# ---------- 4. 图 1 用的波形：缩放坐标 x 下的阶跃响应 ----------
if "shapes" in WHAT:
    xs = np.linspace(-4, 12, 1601); sh = dict(x=xs.tolist(), G=G(xs).tolist(), y={})
    for n in [4, 16, 128, 4096]:
        D, lam = bw_scales(n); ts = D + lam*xs
        if n <= 64:
            y = np.zeros_like(xs); pos = ts > 0; y[pos] = bw_residue(n, ts[pos])
        else:
            y = bw_freq(n)(ts)
        sh["y"][str(n)] = y.tolist(); print("shape n=%d  max=%.5f  [%.0fs]" % (n, y.max(), time.time()-t0))
    json.dump(sh, open(R+"shapes.json", "w"))
