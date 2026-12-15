
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Test-set mutations and predictions
outliers = reg.iloc[test_idx].copy().reset_index(drop=True)

outliers["predicted_T"] = pred_time
outliers["error"] = outliers["predicted_T"] - outliers["T_exp"]
outliers["absolute_error"] = abs(outliers["error"])

# Approximate regions drawn in red
left = (
    outliers["T_exp"].between(38, 52) &
    outliers["predicted_T"].between(75, 100)
)

right = (
    outliers["T_exp"].between(100, 140) &
    outliers["predicted_T"].between(50, 85)
)

outliers["group"] = np.select(
    [left, right],
    ["Early predicted late", "Late predicted early"],
    default="Other"
)

selected = outliers[left | right].copy()

cols = [
    "mutation", "position", "TMD",
    "T_exp", "predicted_T", "error","absolute_error"
]

# Include ESM-2 score and structural data if present
for col in ["esm2_score", "IASD_status",
            "orientation_status", "delta_hydropathy",
            "delta_volume", "delta_helix_propensity"]:
    if col in selected.columns:
        cols.append(col)

print(selected[["group"] + cols].sort_values(
    ["group", "error"],
    ascending=[True, False]
).to_string(index=False))

selected.to_csv("holin_outliers_ESM2.csv", index=False)
###########################
import matplotlib.pyplot as plt

cols = ["esm2_score", "esmc_score", "T_exp"]

print(features[cols].corr(method="spearman"))

plt.figure(figsize=(7, 5))
plt.scatter(
    features["esm2_score"],
    features["esmc_score"],
    alpha=0.6
)
plt.xlabel("ESM-2 mutation score")
plt.ylabel("esmc mutation score")
plt.title("ESM-2 vs ProGen2")
plt.grid(alpha=0.3)
plt.show()

############################

from scipy.stats import spearmanr

 
for region, group in features.groupby("TMD"):

    subset = group[
        ["esmc_score","esmc_embedding_distance", "T_exp"]
    ].dropna()

    if len(subset) < 5:
        continue

    rho, p = spearmanr(
        subset["esmc_score"],
        subset["T_exp"]
    )

    print("esmc_score",
        f"{region:8s} | "
        f"N={len(subset):3d} | "
        f"rho={rho:+.3f} | "
        f"p={p:.4f}"
    )
    

 
for region, group in features.groupby("TMD"):

    subset = group[
        ["esmc_score","esmc_embedding_distance", "T_exp"]
    ].dropna()

    if len(subset) < 5:
        continue

    rho, p = spearmanr(
        subset["esmc_embedding_distance"],
        subset["T_exp"]
    )
    
    print("esmc_embedding_distance",
        f"{region:8s} | "
        f"N={len(subset):3d} | "
        f"rho={rho:+.3f} | "
        f"p={p:.4f}"
    )
            
############

import numpy as np
from scipy.stats import spearmanr

rng = np.random.default_rng(42)

for region in ["TMD1", "TMD2", "TMD3"]:

    df = features[features["TMD"] == region].copy()

    # Keep positions with multiple substitutions
    df = df.groupby("position").filter(
        lambda g: len(g) >= 2
    ).reset_index(drop=True)

    x = (
        df["esmc_embedding_distance"]
        - df.groupby("position")[
            "esmc_embedding_distance"
        ].transform("mean")
    ).to_numpy()

    y = (
        df["T_exp"]
        - df.groupby("position")["T_exp"].transform("mean")
    ).to_numpy()

    observed_rho = spearmanr(x, y).statistic

    groups = [
        g.index.to_numpy()
        for _, g in df.groupby("position")
    ]

    null_rho = []

    for _ in range(5000):
        y_perm = y.copy()

        for idx in groups:
            y_perm[idx] = rng.permutation(y[idx])

        null_rho.append(
            spearmanr(x, y_perm).statistic
        )

    null_rho = np.asarray(null_rho)

    p_value = (
        1 + np.sum(np.abs(null_rho) >= abs(observed_rho))
    ) / (len(null_rho) + 1)

    print(
        f"{region}: rho={observed_rho:.3f}, "
        f"permutation p={p_value:.5f}"
    )

