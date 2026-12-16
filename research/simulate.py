"""Seeded method comparisons. Run from the repository root. Needs NumPy."""
import sys
import math
import json
from pathlib import Path
from statistics import NormalDist
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))


rng = np.random.default_rng(20261212)
N = 5000
reference = []


def table_sim(rho, contraction, calibrate=False):
    # n=(95,100,96). Orthogonal decomposition into 2 treatment contrasts
    # and 288 residual contrasts under the Gaussian reference model.
    d, df = 11, 288
    L = 1+(d-1)*rho
    counts = np.zeros(3)
    scores = []
    generator = np.random.default_rng(103+int(100*rho)) if calibrate else rng
    for _ in range(100 if calibrate else N//100):
        X = (math.sqrt(rho)*generator.normal(size=(100,df+2,1))
             +math.sqrt(1-rho)*generator.normal(size=(100,df+2,d)))
        X *= X
        ratio = contraction**2 * X[:,:2].sum(1) / X[:,2:].sum(1)
        # F(2,df) survival function
        sf = np.exp(-df/2*np.log1p(ratio))
        Z = np.array([NormalDist().inv_cdf(x) for x in sf.ravel()]).reshape(100,d)
        Z = Z.sum(1)/math.sqrt(d)
        scores.extend(Z)
        counts += [(Z>NormalDist().inv_cdf(.95)).sum(),
                   (Z>math.sqrt(2*L*math.log(20))).sum(),
                   (Z>math.sqrt(2*d*math.log(20))).sum()]
    if calibrate:
        reference.append(np.sort(scores))
        return
    return dict(rho=rho, scale=contraction, naive=counts[0]/N, bound=counts[1]/N, worst=counts[2]/N,
                grid=float((grid_p(scores)<=.05).mean()))


def grid_p(z):
    return np.max([(1+len(ref)-np.searchsorted(ref,z,side="left"))/(1+len(ref))
                   for ref in reference],axis=0)


if __name__ == "__main__":
    for r in (0,.3,.7):
        table_sim(r,1,True)
    data = dict(reps=N, seed=20261212, reference_per_rho=10000,
                balance=[table_sim(r,s) for s in (1,.5) for r in (0,.3,.7)],
                grid_p_example=float(grid_p(4.830559653344419)))
    print(json.dumps(data,indent=2))
    Path(__file__).with_name("simulation.json").write_text(json.dumps(data,indent=2)+"\n",encoding="utf8")
