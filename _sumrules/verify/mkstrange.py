"""Table of v*f(v,r) for a light but massive quark, r=m/M in [0.008,0.17] (Chebyshev in ln r)."""
import json, numpy as np
from multiprocessing import Pool
from mktables import cheb, fhh
if __name__ == '__main__':
    vs = cheb(26, .02, .995); lr = cheb(7, np.log(.008), np.log(.17)); T = {'sv': vs.tolist(), 'slr': lr.tolist(), 'st': {}}
    with Pool(2) as p:
        for J in 'PSVA': T['st'][J] = [p.map(fhh, [(J, v, float(np.exp(l))) for v in vs]) for l in lr]
    json.dump(T, open('strange.json', 'w'))
