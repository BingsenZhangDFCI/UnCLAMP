## Ces2h abundance distribution
# Input(.xlsx): colA mouse ID. colB Ces2h abundance in log2(value/mean)
# Output: Ces2h_distribution.pdf; Ces2h_groups.csv
# Requires: pandas, numpy, scipy, scikit-learn, matplotlib, openpyxl

import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import norm
from sklearn.mixture import GaussianMixture

# settings
INFILE = sys.argv[1] if len(sys.argv) > 1 else "protein_level_1.xlsx"
BIN_WIDTH = 0.25
COL_LOW, COL_HIGH = "#3B3B9E", "#F26B21"   # navy (low), orange (high)

# load data
df = pd.read_excel(INFILE)
df.columns = ["mouse_id", "ces2h"]
x = df["ces2h"].to_numpy().reshape(-1, 1)

# fit 2-component GMM
gmm = GaussianMixture(n_components=2, n_init=20, random_state=0).fit(x)
means = gmm.means_.ravel()
sds = np.sqrt(gmm.covariances_.ravel())
weights = gmm.weights_
hi = int(np.argmax(means)); lo = 1 - hi

# assign each mouse
post_high = gmm.predict_proba(x)[:, hi]
df["post_high"] = post_high
df["group"] = np.where(post_high > 0.5, "High", "Low")

# boundary
grid = np.linspace(x.min(), x.max(), 20001).reshape(-1, 1)
p = gmm.predict_proba(grid)[:, hi]
boundary = float(grid[np.argmin(np.abs(p - 0.5))][0])

n_low = int((df.group == "Low").sum()); n_high = int((df.group == "High").sum())
bic = {k: GaussianMixture(k, n_init=20, random_state=0).fit(x).bic(x) for k in (1, 2, 3)}
print(f"Boundary = {boundary:.2f} log2 | Low n = {n_low} | High n = {n_high}")
print("BIC (1/2/3 components):", {k: round(v, 1) for k, v in bic.items()})
df.to_csv("Ces2h_groups.csv", index=False)

# plot
plt.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(figsize=(3.6, 2.4))

bins = np.arange(np.floor(x.min()) - 0.5, np.ceil(x.max()) + 0.5 + BIN_WIDTH, BIN_WIDTH)
ax.hist(df.loc[df.group == "Low", "ces2h"], bins=bins, color=COL_LOW, edgecolor="white", linewidth=0.3,
        label=f"Low Ces2h\n(n = {n_low})")
ax.hist(df.loc[df.group == "High", "ces2h"], bins=bins, color=COL_HIGH, edgecolor="white", linewidth=0.3,
        label=f"High Ces2h\n(n = {n_high})")

xx = np.linspace(-6.5, 3.5, 500)
scale = len(df) * BIN_WIDTH
ax.plot(xx, weights[lo] * norm.pdf(xx, means[lo], sds[lo]) * scale, color=COL_LOW, lw=1.2)
ax.plot(xx, weights[hi] * norm.pdf(xx, means[hi], sds[hi]) * scale, color=COL_HIGH, lw=1.2)

ax.set_xlim(-6.5, 3.5)
ymax = max(p.get_height() for p in ax.patches) * 1.15      # headroom for the boundary label
ax.set_ylim(0, ymax)
ax.set_yticks(np.arange(0, ymax, 5))
ax.axvline(boundary, color="black", ls="--", lw=0.8)
ax.text(boundary + 0.1, ax.get_ylim()[1], "GMM\nboundary", va="top", ha="left", fontsize=8)
ax.set_xlabel("Ces2h abundance log$_2$(value/mean)")
ax.set_ylabel("Number of mice")
ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0), handlelength=1.2)

fig.savefig("Ces2h_distribution.pdf", bbox_inches="tight")
print("Saved pdf and csv")