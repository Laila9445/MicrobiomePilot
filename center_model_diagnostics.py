
import pandas as pd
import numpy as np

metadata = pd.read_csv("data/sample_metadata.csv")

# Extract recruitment center from the notes column.
metadata["center"] = (
    metadata["notes"]
    .astype("string")
    .str.split("|")
    .str[0]
    .str.strip()
)

metadata["age_years"] = pd.to_numeric(
    metadata["age_years"], errors="coerce"
)

metadata["group"] = pd.Categorical(
    metadata["group"],
    categories=["Control", "Crohns", "Ulcerative_colitis"]
)

metadata["center"] = pd.Categorical(metadata["center"])
metadata["sex"] = pd.Categorical(metadata["sex"])

print("\n========== MODEL DESIGN DIAGNOSTICS ==========")

models = {
    "group_only": ["group"],
    "group_center": ["group", "center"],
    "group_center_age_sex": [
        "group", "center", "age_years", "sex"
    ]
}

for name, columns in models.items():
    data = metadata[columns].dropna().copy()

    design = pd.get_dummies(
        data,
        drop_first=True,
        dtype=float
    )

    design.insert(0, "Intercept", 1.0)

    matrix = design.to_numpy(dtype=float)

    rank = np.linalg.matrix_rank(matrix)
    n = matrix.shape[0]
    p = matrix.shape[1]

    print(f"\n{name}")
    print("Samples:", n)
    print("Design columns:", p)
    print("Matrix rank:", rank)
    print("Residual degrees of freedom:", n - rank)
    print("Full rank:", rank == p)
    print("Design columns:", list(design.columns))

print("\n========== CENTER x GROUP ==========")
print(pd.crosstab(metadata["center"], metadata["group"], margins=True))

print("\n========== AGE SUMMARY BY CENTER ==========")
print(
    metadata.groupby("center", observed=False)["age_years"]
    .agg(["count", "mean", "std", "median", "min", "max"])
    .round(2)
)

print("\n========== CENTER x GROUP x AGE ==========")
print(
    metadata.groupby(
        ["center", "group"],
        observed=False
    )["age_years"]
    .agg(["count", "mean", "median"])
    .round(2)
)

print("\n========== MISSING VALUES ==========")
print(
    metadata[["group", "center", "age_years", "sex"]]
    .isna()
    .sum()
)

print("\n========== DIAGNOSTIC COMPLETE ==========")
