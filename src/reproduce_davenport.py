"""Reproduce the SN 1987A crossing counts of Davenport et al. 2022 (GCNS, 331,312 stars, r_med distances)."""
import sys, json
import numpy as np, pandas as pd
sys.path.insert(0, 'src')
import ellipsoid as E

g = pd.read_csv('data/gcns.csv')
d1 = g.dist_50.values * 1000 * E.LY_PER_PC
omc = E.one_minus_cos(g.ra.values, g.dec.values)
D = E.SN_DIST_KPC * 1000 * E.LY_PER_PC
dl = E.delay_ly(d1, omc, D)
d2D = E.d2_minus_D_ly(d1, omc, D)
paper = dict(seen=192489, not_seen=138823, inside=25817, on_0p1=134, per_year=734, crossed_since_mid2014=5658)

def counts(T_year):
    T = T_year - E.SN_JYEAR
    return dict(seen=int((d2D <= T).sum()), not_seen=int((d2D > T).sum()), inside=int((dl < T).sum()),
                on_0p1=int((np.abs(dl - T) < 0.1).sum()))
# The paper says "at time of writing (mid 2022)"; scan the date.
rows = []
for ty in np.arange(2022.0, 2022.80, 0.05):
    c = counts(ty); c['date'] = round(ty, 2); rows.append(c)
df = pd.DataFrame(rows); print(df.to_string(index=False))
# date at which 'inside' matches the paper
ts = np.sort(dl) + E.SN_JYEAR
t_match = ts[paper['inside'] - 1]
print('date at which inside == 25,817: %.3f' % t_match)
c = counts(t_match)
rate = ((dl + E.SN_JYEAR > t_match - 5) & (dl + E.SN_JYEAR <= t_match + 5)).sum() / 10.0
crossed = ((dl + E.SN_JYEAR >= 2014.5) & (dl + E.SN_JYEAR <= t_match)).sum()
c.update(per_year=float(rate), crossed_since_mid2014=int(crossed), date=float(t_match))
print('ours :', c); print('paper:', paper)
# sensitivity to SN distance
for Dk in (50.0, 51.4, 52.8):
    dlx = E.delay_ly(d1, omc, Dk * 1000 * E.LY_PER_PC)
    print('D=%.1f kpc: inside at %.3f = %d' % (Dk, t_match, (dlx < t_match - E.SN_JYEAR).sum()))
json.dump(dict(ours=c, paper=paper), open('data/davenport_repro.json', 'w'), indent=1)
