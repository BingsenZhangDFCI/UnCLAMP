## Family-wise permutation test for the Ces2h group vs 34 metabolic traits

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats

GROUP_FILE = "Ces2h_groups.csv"
PHENO_FILE = "(6) Physiological_data.csv"
TARGET     = "rq cold/day"
N_PERM     = 5000
SEED       = 20261004
COL_NULL, COL_OBS = "#BDBDBD", "#F26B21"

pheno = pd.read_csv(PHENO_FILE)
grp = pd.read_csv(GROUP_FILE)[["mouse_id", "group"]]
d = pheno.merge(grp, left_on="Sample_ID1", right_on="mouse_id", how="left")
assert d.group.notna().all(), "some mice have no Ces2h group"

meta = ["channel", "Sample_ID", "Sample_ID1", "Mouse_name", "Plex", "age1", "Cage",
        "Rack", "Group", "index", "age", "mouse_id", "group"]
traits = [c for c in pheno.columns if c not in meta]          # 34 traits
high = (d.group == "High").to_numpy().astype(int)
old = (d.age == "old").to_numpy().astype(int)

Z = d[traits].apply(lambda c: (c - c.mean()) / c.std())
resid = Z - Z.groupby(old).transform("mean")                   # remove age-group means
masks = {t: resid[t].notna().to_numpy() for t in traits}
vals = {t: resid[t].to_numpy()[masks[t]] for t in traits}

def p_values(labels):
    """Two-sided t-test P (High vs Low) for every trait."""
    return {t: stats.ttest_ind(vals[t][labels[masks[t]] == 1],
                               vals[t][labels[masks[t]] == 0]).pvalue for t in traits}

observed = p_values(high)
p_obs = observed[TARGET]

# permutations (shuffle labels within each age group)
rng = np.random.default_rng(SEED)
min_p = np.empty(N_PERM)
min_trait = []
for i in range(N_PERM):
    h = high.copy()
    for a in (0, 1):
        idx = np.where(old == a)[0]
        h[idx] = rng.permutation(h[idx])
    pv = p_values(h)
    best = min(pv, key=pv.get)                 # trait with the smallest P in this permutation
    min_p[i] = pv[best]
    min_trait.append(best)

n_extreme = int(np.sum(min_p <= p_obs))
p_fwer = (n_extreme + 1) / (N_PERM + 1)
print(f"Observed P ({TARGET}) = {p_obs:.4f}")
print(f"{n_extreme} of {N_PERM:,} permutations as or more extreme; P(FWER) = {p_fwer:.3f}")
pd.DataFrame({"Permutation": np.arange(1, N_PERM + 1),
              "Smallest P among 34 traits": min_p,
              "-log10 smallest P": -np.log10(min_p),
              "Trait giving smallest P": min_trait}).to_csv("Ces2h_permutation_minP.csv", index=False)

# plot
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(figsize=(4.0, 2.6))

x = -np.log10(min_p); x_obs = -np.log10(p_obs)
bins = x_obs + 0.1 * np.arange(-40, 30)                        # 0.1-wide bins, edge at observed value
bins = bins[(bins >= 0) & (bins <= x.max() + 0.1)]
counts, edges, patches = ax.hist(x, bins=bins, color=COL_NULL, edgecolor="white", linewidth=0.3)
for patch, left in zip(patches, edges[:-1]):
    if left >= x_obs - 1e-9:
        patch.set_facecolor(COL_OBS); patch.set_alpha(0.6)

ax.axvline(x_obs, color=COL_OBS, lw=1)
ax.text(x_obs + 0.05, counts.max(),
        f"Observed RQ cold/day\nP = {p_obs:.4f}\nP (FWER) = {p_fwer:.3f}\n"
        f"({n_extreme} of {N_PERM:,} permutations as or more extreme)",
        color=COL_OBS, fontsize=6.5, va="top", ha="left")

ax.set_xlim(0, max(x.max(), x_obs) + 0.6)
ax.set_xlabel("−log$_{10}$(smallest P among 34 traits) in each permutation")
ax.set_ylabel("Number of permutations")

fig.savefig("Ces2h_permutation.pdf", bbox_inches="tight")
print("Saved Ces2h_permutation.pdf / .png and Ces2h_permutation_minP.csv")
