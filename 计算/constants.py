"""高精度常数：Airy 第一零点 a1、极限峰值 M_inf = int_{a1}^inf Ai、速率常数。写 结果/constants.json。"""
import mpmath as mp, json
mp.mp.dps = 40
a1 = mp.airyaizero(1)
Minf = mp.mpf(1)/3 + mp.quad(mp.airyai, [a1, 0])
dAi = mp.airyai(a1, derivative=1)
cB = 2*mp.mpf(3)**(mp.mpf(5)/3)/25*(mp.pi/2)**(mp.mpf(2)/3)*dAi          # Butterworth: M_inf - M_n ~ cB n^{-2/3}
c2 = mp.mpf(1)/2/mp.mpf(2)**(mp.mpf(2)/3)*abs(a1)*dAi                   # (s^2+sqrt2 s+1)^{-m}: ~ c2 m^{-1/3}
tp = abs(a1)*(2/(3*mp.pi))**(mp.mpf(1)/3)                               # t_p - 2n/pi ~ tp n^{1/3}
a2 = mp.airyaizero(2)
Gmin = mp.mpf(1)/3 + mp.quad(mp.airyai, [a2, a1, 0])                    # G 在 [|a1|, inf) 上的最小值 G(|a2|)
out = dict(a1=mp.nstr(a1, 20), Minf=mp.nstr(Minf, 20), overshoot_pct=mp.nstr(100*(Minf-1), 8),
           dAi_a1=mp.nstr(dAi, 15), cB=mp.nstr(cB, 8), c2=mp.nstr(c2, 8), tp_coeff=mp.nstr(tp, 8), a2=mp.nstr(a2, 12), Gmin=mp.nstr(Gmin, 10))
print(out); json.dump(out, open(__file__.rsplit("/", 1)[0] + "/结果/constants.json", "w"), indent=1)
