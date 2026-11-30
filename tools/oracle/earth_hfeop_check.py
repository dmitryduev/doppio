#!/usr/bin/env python3
"""Why doppio-earth agrees with the HF-EOP working-group reference outputs (*.out) only to 0.006
print units instead of the 0.005 of pure print rounding.

A faithful Python port of J. Gipson's hfeop_xyu_mod.f (with its fundamental-argument polynomials
exactly as coded: Omega T^2 and T^3 coefficients swapped, Omega rate -6962890.2665 instead of
-6962890.5431, signs of the l' T^3 and T^4 terms flipped, single-precision Delta_T) reproduces the
.out files to 0.00500 (rounding only); the same evaluator with the IERS/ERFA arguments differs by
up to 0.0057. So the reference code's arguments are off by ~7e-7 rad (<= 8e-4 uas): harmless, but
it is the reference that deviates, not doppio. Prints both numbers; writes nothing.

Run: .venv/bin/python -I tools/oracle/earth_hfeop_check.py
"""
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import earth_models as em  # noqa: E402

HF = em.ROOT / ".notes/downloads/hfeop"
pi=3.1415926535897932; twopi=2*pi; spc=1296000.0; s2r=twopi/spc
def gmst(mjd_ut):
    T=(mjd_ut-51544.5)/36525.0
    co=[67310.54841, 3164400184.812866, 0.093104, -6.2e-6]; cot=[2442.0, -431815.18734]
    big=co[0]+math.fmod(cot[0]*T,1.0)*spc+cot[1]*T; big=math.fmod(big,spc)
    small=co[2]*T**2+co[3]*T**3
    g=math.fmod(big*15+small*15, spc)
    if g<0: g+=spc
    return math.fmod(g,spc)*s2r
def nut(mjd_tt, fixed):
    T=(mjd_tt-51544.5)/36525.0
    if fixed:
        co=[[485868.249036,1717915923.2178,31.8792,0.051635,-0.00024470],[1287104.793048,129596581.0481,-0.5532,0.000136,-0.00001149],[335779.526232,1739527262.8478,-12.7512,-0.001037,0.00000417],[1072260.703692,1602961601.2090,-6.3706,0.006593,-0.00003169],[450160.398036,-6962890.5431,7.4722,0.007702,-0.00005939]]
        cot=None
    else:
        co=[[485868.249036,1717915923.2178,31.8792,0.051635,-0.00024470],[1287104.79305,129596581.0481,-0.5532,-0.000136,0.00001149],[335779.526232,1739527262.8478,-12.7512,-0.001037,0.00000417],[1072260.70369,1602961601.2090,float(np.float32(-6.3706)),0.006593,-0.00003169],[450160.398036,-6962890.2665,0.007702,7.4722,-0.00005939]]
        cot=[[1326.0,-580076.722],[100.0,-3418.9519],[1342.0,295262.8478],[1237.0,-190398.791],[-5.0,-482890.2665]]
    out=[]
    for i in range(5):
        if cot: big=co[i][0]+math.fmod(cot[i][0]*T,1.0)*spc+cot[i][1]*T
        else: big=co[i][0]+co[i][1]*T
        big=math.fmod(big,spc)
        small=co[i][2]*T**2+co[i][3]*T**3+co[i][4]*T**4
        a=math.fmod(big+small,spc)
        if a<0:a+=spc
        out.append(math.fmod(a,spc)*s2r)
    return out
for model in ['2017a_astro', 'madzak', 'abn_comb_2012', 'fes2012']:
    mult,coef=em.read_hf_table(HF / f'models/{model}_xyu.txt')
    ref=[l for l in open(HF / f'software/{model}_xyu.out') if l.strip().startswith('58')]
    dT=float(np.float32(68.931118))
    for fixed in (False, True):
        mjd=58085.0; worst=0
        for l in ref:
            vals=[float(x) for x in l.split('|')[1].split()]
            tt=mjd+dT/86400.0
            ut=tt-dT/86400.0
            a=np.array([math.fmod(gmst(ut)+pi,twopi)]+nut(tt,fixed))
            ang=mult@a
            v=[float(np.sum(coef[:,2*k]*np.sin(ang)+coef[:,2*k+1]*np.cos(ang))) for k in range(4)]
            worst=max(worst,max(abs(x-y) for x,y in zip(v,vals)))
            mjd+=1.0/24.0
        print(model,'faithful port' if not fixed else 'IERS args', worst)
