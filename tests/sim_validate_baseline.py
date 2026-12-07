"""Null calibration of the Table-1 Stouffer test: simulate simple randomised
two-arm trials with 10 independent continuous baseline variables reported to
1 decimal, and 3 categorical variables; the combined p should be (at least
conservatively) uniform: share below 0.05 and 0.01 should not exceed nominal.

    python tests/sim_validate_baseline.py [n_trials]
"""
import os
import random
import statistics as st
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
import baseline_table_check as b  # noqa: E402

reps = int(sys.argv[1]) if len(sys.argv) > 1 else 500
n_cont = int(sys.argv[2]) if len(sys.argv) > 2 else 10
n_cat = int(sys.argv[3]) if len(sys.argv) > 3 else 3
rng = random.Random(7)
ps = []
for _ in range(reps):
    n = [rng.randint(30, 300)] * 2
    variables = []
    for v in range(n_cont):
        mu, sd = rng.uniform(20, 120), rng.uniform(2, 20)
        vals = []
        for j in range(2):
            x = [rng.gauss(mu, sd) for _ in range(n[j])]
            vals.append({"mean": f"{st.mean(x):.1f}", "sd": f"{st.stdev(x):.1f}"})
        variables.append({"name": f"v{v}", "type": "continuous", "values": vals})
    for v in range(n_cat):
        k = rng.randint(2, 4)
        probs = [rng.random() for _ in range(k)]
        s = sum(probs); probs = [p / s for p in probs]
        cnt = [[0] * 2 for _ in range(k)]
        for j in range(2):
            for _ in range(n[j]):
                u, c = rng.random(), 0
                while u > probs[c] and c < k - 1:
                    u -= probs[c]; c += 1
                cnt[c][j] += 1
        variables.append({"name": f"c{v}", "type": "categorical",
                          "levels": [{"level": str(i), "counts": cnt[i]} for i in range(k)]})
    f = [x for x in b.run({"n": n, "variables": variables}) if x.check == "B.t1.carlisle"][0]
    ps.append(f.p_value)
for a in (0.05, 0.01, 0.001):
    print(f"share p<{a}: {sum(p < a for p in ps)/reps:.4f}")
print(f"mean p {st.mean(ps):.3f} (uniform 0.5)")
