"""阶跃响应的两种独立算法与 Airy 极限波形。

方法 A（频域积分）：y(t) = 1/2 + (1/pi) int_0^inf Im[H(jw) e^{jwt}] / w dw，中点法，截断到 W。
被积函数是 w 的偶函数且在 W 处已衰减到 1e-10，中点法的精度靠 validate 里的对照检验，每个振荡周期 32 点已足够（validate 里与 256 点对照）。
方法 B（留数和，mpmath 高精度）：只用于单极点的 Butterworth 滤波器，y(t) = 1 + sum_k e^{p_k t} / (p_k B'(p_k))。
"""
import numpy as np, mpmath as mp
from scipy.special import airy
from scipy.integrate import solve_ivp, quad

A1 = -2.3381074104597670385      # Ai 的第一个零点
MINF = 1.2743520591376754204     # int_{a1}^inf Ai

def G(x):
    """G(x) = int_{-x}^inf Ai(v) dv。"""
    x = np.atleast_1d(np.asarray(x, float)); out = np.empty_like(x); p = x >= 0
    if p.any():     # x>=0：解 G'=w, w'=v, v'=-x w（w=Ai(-x)），初值 G(0)=1/3
        ai, aip = airy(0.0)[:2]
        sol = solve_ivp(lambda t, u: [u[1], u[2], -t*u[1]], [0.0, max(float(x[p].max()), 1.0)], [1/3, ai, -aip],
                        method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
        out[p] = sol.sol(x[p])[0]
    for i in np.nonzero(~p)[0]:   # x<0：尾积分 int_{|x|}^inf Ai，被积函数为正，无相消
        out[i] = quad(lambda v: airy(v)[0], -x[i], np.inf, epsabs=1e-15, epsrel=1e-12)[0]
    return out

def bw_poles(n):
    k = np.arange(1, n+1)
    return np.exp(1j*np.pi*(2*k+n-1)/(2*n))

def bw_scales(n):
    """D_n = 1/sin(pi/2n)（零频群时延），lambda_n = sin(3pi/2n)^(-1/3)。"""
    return 1/np.sin(np.pi/(2*n)), np.sin(3*np.pi/(2*n))**(-1/3)

class FreqStep:
    """方法 A。Hfun(w) 返回 H(jw)（向量化）；W 为截断频率，M 为中点数。"""
    def __init__(self, Hfun, W, M):
        self.w = (np.arange(M)+0.5)*W/M; self.dw = W/M; self.H = Hfun(self.w)
    def __call__(self, ts):
        return np.array([0.5 + self.dw/np.pi*np.sum((self.H*np.exp(1j*self.w*t)).imag/self.w) for t in np.atleast_1d(ts)])

def bw_freq(n, pts_per_cycle=32):
    p = bw_poles(n)
    def Hfun(w):
        logH = np.zeros(len(w), complex)
        for pk in p: logH -= np.log(1 - 1j*w/pk)
        return np.exp(logH)
    W = 10.0**(10.0/n)                             # 截断处 |H| <= W^-n = 1e-10
    tmax = bw_scales(n)[0] + 45*bw_scales(n)[1]
    M = int(np.ceil(max(4000, pts_per_cycle*tmax*W/(2*np.pi))))
    return FreqStep(Hfun, W, M)

def bw_residue(n, ts, dps=None):
    """方法 B。"""
    mp.mp.dps = dps or (60 + 2*n)
    p = [mp.e**(1j*mp.pi*(2*k+n-1)/(2*n)) for k in range(1, n+1)]
    res = []
    for i in range(n):
        d = mp.mpf(1)
        for j in range(n):
            if j != i: d *= (p[i]-p[j])
        res.append(1/(d*p[i]))
    return np.array([float(mp.re(1 + sum(r*mp.e**(pk*mp.mpf(float(t))) for r, pk in zip(res, p)))) for t in np.atleast_1d(ts)])

def peak(f, lo, hi, n0=1201, refine=3, sign=+1):
    """在 [lo,hi] 上找 sign*f 的最大值（网格加逐级细化）。返回 (值, 位置)。"""
    for _ in range(refine+1):
        xs = np.linspace(lo, hi, n0); ys = sign*f(xs); i = int(ys.argmax())
        lo, hi = xs[max(i-1, 0)], xs[min(i+1, n0-1)]; n0 = 201
    return sign*ys[i], xs[i]

def cascade_freq(gam, m, thi, pts_per_cycle=32, tol=1e-10):
    """Gamma(s)^m 的方法 A。截断频率取 |Gamma(jw)|^m 最后一次不小于 tol 的位置。"""
    ws = np.logspace(-4, 5, 9001); mag = m*np.log(np.abs(gam(1j*ws)))
    W = 1.05*ws[np.nonzero(mag >= np.log(tol))[0][-1]]
    M = int(np.ceil(max(4000, pts_per_cycle*thi*W/(2*np.pi))))
    return FreqStep(lambda w: gam(1j*w)**m, W, M)
