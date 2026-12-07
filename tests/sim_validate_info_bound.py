"""Monte Carlo validation that the risk-table information bound is never
violated: simulate trials, fit a treatment-only Cox model exactly, build a
coarse risk table, and check I(beta_hat) <= I_max. Also reports tightness.

    python tests/sim_validate_info_bound.py [n_reps]
"""
import math
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
from risk_table_info_bound import info_upper_bound  # noqa: E402


def cox_fit(times, events, z):
    """Treatment-only Cox, continuous times (no ties). Returns beta, I."""
    order = sorted(range(len(times)), key=lambda i: times[i])
    beta = 0.0
    for _ in range(50):
        r1 = sum(z)
        r0 = len(z) - r1
        U = I = 0.0
        for i in order:
            if events[i]:
                q = r1 * math.exp(beta) / (r0 + r1 * math.exp(beta))
                U += z[i] - q
                I += q * (1 - q)
            if z[i]:
                r1 -= 1
            else:
                r0 -= 1
        step = U / I
        beta += step
        if abs(step) < 1e-12:
            break
    return beta, I


def one(rng, n1, n0, hr, lam, cens_rate, admin, grid):
    t, e, z = [], [], []
    for arm, n in ((1, n1), (0, n0)):
        for _ in range(n):
            ti = rng.expovariate(lam * (hr if arm else 1))
            ci = min(rng.expovariate(cens_rate) if cens_rate > 0 else 1e9,
                     rng.uniform(admin * 0.5, admin))
            t.append(min(ti, ci)); e.append(ti <= ci); z.append(arm)
    b, I = cox_fit(t, e, z)
    times = [g for g in grid if g < admin]
    r1 = [sum(1 for i in range(len(t)) if z[i] == 1 and t[i] >= g) for g in times]
    r0 = [sum(1 for i in range(len(t)) if z[i] == 0 and t[i] >= g) for g in times]
    D1 = sum(1 for i in range(len(t)) if z[i] == 1 and e[i])
    D0 = sum(1 for i in range(len(t)) if z[i] == 0 and e[i])
    Imax, _ = info_upper_bound(times, r1, r0, D1, D0, b, b)
    return I, Imax, D1 * D0 / (D1 + D0)


if __name__ == "__main__":
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    rng = random.Random(20261206)
    worst, ratios, gain = 0.0, [], []
    scen = [(100, 100, 0.6, 0.05, 0.01, 48), (150, 75, 0.5, 0.08, 0.0, 36),
            (60, 60, 1.0, 0.03, 0.02, 60), (200, 200, 0.4, 0.1, 0.0, 24)]
    viol = 0
    for k in range(reps):
        n1, n0, hr, lam, cr, adm = scen[k % len(scen)]
        I, Imax, basic = one(rng, n1, n0, hr, lam, cr, adm, list(range(0, 61, 3)))
        if I > Imax * (1 + 1e-9):
            viol += 1
        ratios.append(Imax / I); gain.append(basic / Imax)
    ratios.sort(); gain.sort()
    print(f"reps={reps} violations={viol}")
    print(f"I_max/I: min {ratios[0]:.4f} median {ratios[len(ratios)//2]:.4f} max {ratios[-1]:.4f}")
    print(f"basic(D1D0/D)/I_max: median {gain[len(gain)//2]:.4f} max {gain[-1]:.4f}")
    sys.exit(1 if viol else 0)
