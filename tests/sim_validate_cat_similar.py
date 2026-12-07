"""Null check of B.t1.categorical_similar: simulate 2-arm trials with 8 binary
baseline variables under simple randomisation; the Fisher-combined exact
similarity p should be super-uniform (share below alpha <= alpha)."""
import os, random, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
import baseline_table_check as b
reps = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
rng = random.Random(11)
ps = []
for _ in range(reps):
    n = rng.choice([30, 60, 140, 314])
    vars_ = []
    for v in range(8):
        pr = rng.uniform(0.03, 0.6)
        c = [sum(rng.random() < pr for _ in range(n)) for _ in range(2)]
        vars_.append({"name": f"v{v}", "type": "categorical", "levels": [{"level": "y", "counts": c}]})
    fs = b.run({"arms": ["a", "b"], "n": [n, n], "variables": vars_})
    ps += [f.p_value for f in fs if f.check == "B.t1.categorical_similar"]
for a in (0.05, 0.01, 0.001):
    print(f"share p<{a}: {sum(p < a for p in ps)/len(ps):.4f}")
