
import re
import numpy as np
import pandas as pd
from aaindex import aaindex1

# Kyte-Doolittle hydropathy
HYDRO = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5,
    "C": 2.5, "Q": -3.5, "E": -3.5, "G": -0.4,
    "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9,
    "M": 1.9, "F": 2.8, "P": -1.6, "S": -0.8,
    "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2
}

# Approximate residue volumes (Angstrom^3)
VOLUME = {
    "A": 88.6, "R": 173.4, "N": 114.1, "D": 111.1,
    "C": 108.5, "Q": 143.8, "E": 138.4, "G": 60.1,
    "H": 153.2, "I": 166.7, "L": 166.7, "K": 168.6,
    "M": 162.9, "F": 189.9, "P": 112.7, "S": 89.0,
    "T": 116.1, "W": 227.8, "Y": 193.6, "V": 140.0
}

PONP800103 = {
	'-': 0.0, 'A': 2.63, 'C': 3.36, 'D': 2.29, 'E': 2.31,
 'F': 3.02, 'G': 2.55, 'H': 2.57, 'I': 3.08, 'K': 2.12,
 'L': 2.98, 'M': 3.18, 'N': 2.27, 'P': 2.46, 'Q': 2.45,
 'R': 2.45, 'S': 2.6, 'T': 2.55, 'V': 3.21, 'W': 2.85, 'Y': 2.79
 }
 
#aindex1 = aaindex1["PONP800103"].values
#print(aindex1)
 

 
# Approximate charge classes near neutral pH
# Histidine is treated separately
CHARGE = {aa: 0 for aa in HYDRO}
CHARGE.update({"D": -1, "E": -1, "K": 1, "R": 1})

AROMATIC = {"F", "W", "Y"}
POLAR = {"N", "Q", "S", "T"}

AA_PATTERN = r"([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])"

# Blue squares: Modified by IASD
iasd_modified = {
    "TMD1": {12, 14, 15, 23},
    "TMD3": {68, 69, 72, 75, 79}
}

# Red squares: Not modified by IASD
iasd_not_modified = {
    "TMD1": {13, 16, 17, 20, 21, 24, 27, 28},
    "TMD2": {45, 49, 51, 53, 54, 55, 57},
    "TMD3": {71, 74, 77, 78, 80, 81}
}

# Positions within the proposed lumen-facing arcs
lumen_face = {
    "TMD1": {11, 12, 14, 15, 18, 19, 22, 23, 25, 26, 29, 30, 32},
    "TMD3": {65, 68, 69, 72, 75, 76, 79, 83},
}

def get_orientation(row):

    region = str(row["TMD"]).strip()
    pos = int(row["position"])

    if pos in lumen_face.get(region, set()):
        return "Lumen-facing"

    return "Unresolved"

def get_IASD(row):

    region = str(row["TMD"]).strip()
    pos = int(row["position"])

    if pos in iasd_modified.get(region, set()):
        return "Modified"

    if pos in iasd_not_modified.get(region, set()):
        return "Not modified"

    return "Not tested"


def parse_single_mutation(name):
    matches = re.findall(AA_PATTERN, str(name).upper())

    if len(matches) != 1:
        raise ValueError(
            f"Expected exactly one substitution in: {name}"
        )

    wt, pos, mut = matches[0]
    return wt, int(pos), mut

hydro_a = aaindex1["PONP800101"].values 
#hydro_b = aaindex1["PONP800103"].values 
 
hydro_a = aaindex1["PONP800103"].values 
hydro_b = aaindex1["NOZY710101"].values 

def mutation_features(wt, pos, mut):

    features = {
        "position": pos,
        "wt_aa": wt,
        "mut_aa": mut,

        # Hydrophobicity
        "delta_hydropathy": HYDRO[mut] - HYDRO[wt],
        "abs_delta_hydropathy": abs(
            HYDRO[mut] - HYDRO[wt]
        ),

        # Electrostatics
        "delta_charge": CHARGE[mut] - CHARGE[wt],
        "histidine_change": int(mut == "H") - int(wt == "H"),

        # Steric packing
        "delta_volume": VOLUME[mut] - VOLUME[wt],

		"delta_tripeptide": PONP800103[mut] - PONP800103[wt],
        # Helix and flexibility proxies
        "delta_proline": int(mut == "P") - int(wt == "P"),
        "delta_glycine": int(mut == "G") - int(wt == "G"),
        
		"delta_test_1": hydro_a[mut] - hydro_a[wt], 
		"delta_test_2": hydro_b[mut] - hydro_b[wt], 
        

        # Side-chain categories
        "delta_aromatic": (
            int(mut in AROMATIC) - int(wt in AROMATIC)
        ),
        "delta_polar": (
            int(mut in POLAR) - int(wt in POLAR)
        ),
    }

    return features


def build_single_features(
    df,
    mutation_col,
    region_col=None,
    time_col=None,
    orientation_map=None,
    iasd_map=None,
    WT_TIME=59.4
):

    orientation_map = orientation_map or {}
    iasd_map = iasd_map or {}

    records = []

    for _, row in df.iterrows():
  
			
        wt, pos, mut = parse_single_mutation(row[mutation_col])
		
        features = mutation_features(wt, pos, mut)

        features["mutation"] = row[mutation_col]

        # Use observed region annotations if available
        features["TMD"] = (
            row[region_col]
            if region_col is not None
            else "Unknown"
        )

        # These must come from curated experimental data
        features["orientation"] = orientation_map.get(
            pos, "Unknown"
        )

        features["IASD"] = iasd_map.get(
            pos, "Unknown"
        )

        if time_col is not None:
            T = float(row[time_col])

            if not np.isfinite(T) or T <= 0:
                raise ValueError(
                    f"Invalid lysis time for {row[mutation_col]}"
                )

            features["T_exp"] = T
            features["y_log_ratio"] = np.log(T / WT_TIME)

        records.append(features)

    return pd.DataFrame(records, index=df.index)

    
    
df = pd.read_csv(
    "./data/Single_mutation_Lysis_time_data_for_JD.csv",
    na_values=["", "NA", "null", "N/A"]
)

df = df[2:]
df["lysis_time_numeric"] = pd.to_numeric(df["Mean lysis time"], errors="coerce")
df_regression = df[df["lysis_time_numeric"].notna()].copy()
df_unmeasured = df[df["lysis_time_numeric"].isna()].copy()



features = build_single_features(
    df_regression,
    mutation_col="AA change",
    region_col="Structure",
    time_col="lysis_time_numeric"
)

# Update existing feature columns
features["orientation"] = features.apply(
    get_orientation, axis=1
)

features["IASD"] = features.apply(
    get_IASD, axis=1
)



print("Total observations:", len(features))

print("\nMutations per region:")
print(features["TMD"].value_counts())

print("\nIASD annotations:")
print(features["IASD"].value_counts())

print("\nOrientation annotations:")
print(features["orientation"].value_counts())

print("\nMissing values:")
print(features.isna().sum())

print("\nDuplicate mutations:")
print(features["mutation"].duplicated().sum())

print("\nUnique residue positions:")
print(features["position"].nunique())



from holin_add_helix_features import add_helix_features

# Add the new descriptors
features_new = add_helix_features(features)

# Inspect results
new_cols = [
    "mutation",
    "delta_hydrophobic_moment",
    "helix_phase_sin",
    "helix_phase_cos",
    "delta_helix_propensity",
    "tmd_boundary_distance",
    "is_tmd"
]

print(features_new[new_cols].head(10))

# Save
features_new.to_csv(
    "holin_single_features_helix.csv",
    index=False
)

features = features_new


# Start with the existing feature DataFrame
features_new = features.copy()

chemical_groups = {
    "hydroxyl": {"S", "T", "Y"},
    "phenolic_OH": {"Y"},
    "amide": {"N", "Q"},
    "beta_branching": {"I", "V", "T"},
    "guanidinium": {"R"}
}

for name, aa_group in chemical_groups.items():

    features_new[f"delta_{name}"] = (
        features_new["mut_aa"].isin(aa_group).astype(int)
        - features_new["wt_aa"].isin(aa_group).astype(int)
    )

print(
    features_new[
        [
            "mutation",
            "delta_hydroxyl",
            "delta_phenolic_OH",
            "delta_amide",
            "delta_beta_branching",
            "delta_guanidinium"
        ]
    ].head(10)
)


features = features_new
features.to_csv("holin_single_features.csv", index=False)
 
 
# ESM2 #####################################################
import pandas as pd
import torch
from transformers import AutoTokenizer, AutoModelForMaskedLM

# Load our existing mutation features
#df = pd.read_csv("holin_single_features_helix.csv")

# Read the WT S105 sequence
with open("data/S105_WT.fasta") as file:
    seq = "".join(
        line.strip() for line in file
        if not line.startswith(">")
    ).upper()

assert len(seq) == 105, "Expected 105-aa S105 sequence"

# If labels use S107/S-gene numbering, offset = 2.
# If labels use S105 numbering, offset = 0.
OFFSET = 2

# Validate mutation numbering before scoring
for row in features.itertuples():
    idx = int(row.position) - 1 - OFFSET

    if not (0 <= idx < len(seq)) or seq[idx] != row.wt_aa:
        raise ValueError(f"Sequence numbering mismatch: {row.mutation}")

# Load pretrained ESM-2
model_name = "facebook/esm2_t6_8M_UR50D"

tokenizer = AutoTokenizer.from_pretrained(model_name)
model = AutoModelForMaskedLM.from_pretrained(model_name)
model.eval()

# Tokenize WT sequence once
input_ids = tokenizer(seq, return_tensors="pt")["input_ids"]

# Score every unique mutation position
position_logits = {}

with torch.no_grad():
    for pos in features["position"].unique():
        idx = int(pos) - 1 - OFFSET
        token_idx = idx + 1  # ESM-2 start token

        masked = input_ids.clone()
        masked[0, token_idx] = tokenizer.mask_token_id

        logits = model(masked).logits[0, token_idx]
        position_logits[int(pos)] = logits

# Compute mutation scores
def esm2_score(row):
    logits = position_logits[int(row["position"])]

    wt_id = tokenizer.convert_tokens_to_ids(row["wt_aa"])
    mut_id = tokenizer.convert_tokens_to_ids(row["mut_aa"])

    return (logits[mut_id] - logits[wt_id]).item()

features["esm2_score"] = features.apply(esm2_score, axis=1)

# Save updated feature table
features.to_csv("holin_features_ESM2.csv", index=False)

print(features[["mutation", "T_exp", "esm2_score"]].head(10))


#exec(open("nn.py").read())
features_ft = mutations[["mutation"]].copy()
features_ft["esmc_ft_score"] = (   features_ft["mutation"].map(scores_ft))
features_ft["esmc_ft_embedding_distance"] = (    features_ft["mutation"].map(distances_ft))
features_ft["esmc_ft_global"] = (    features_ft["mutation"].map(global_distances_ft))
features_ft["esmc_ft_global_context"] = (    features_ft["mutation"].map(context_distances_ft))
assert features_ft["mutation"].is_unique
assert not features_ft.isna().any().any()
for col in features_ft.columns:
    if col != "mutation":
        features[col] = features["mutation"].map(            features_ft.set_index("mutation")[col]        )


features["esmc_ft_L30_L2"] =  embedding_df_ft['esmc_ft_L30_L2'].to_numpy()
features["esmc_ft_L30_relative"] =  embedding_df_ft['esmc_ft_L30_relative'].to_numpy() 
