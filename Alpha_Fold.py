import json
from pathlib import Path

# Load mutant sequences
with open("data/mutant_sequences.json") as f:
    mutant_sequences = json.load(f)

known_mutants = set(reg["mutation"])

mutant_sequences = dict(
    sorted(
        mutant_sequences.items(),
        key=lambda x: (
            0 if x[0] == "WT"
            else 1 if x[0] in known_mutants
            else 2 if "_" in x[0]
            else 3
        )
    )
)

# Settings
batch_size = 30
seed = 42

output_dir = Path("output_alphafold")
output_dir.mkdir(exist_ok=True)

jobs = []

for mutation, sequence in mutant_sequences.items():

    job = {
        "name": f"Holin_{mutation}",
        "modelSeeds": [str(seed)],
        "sequences": [
            {
                "proteinChain": {
                    "sequence": sequence,
                    "count": 1
                }
            }
        ],
        "dialect": "alphafoldserver",
        "version": 1
    }

    jobs.append(job)

# Generate batch files
for i in range(0, len(jobs), batch_size):

    batch = jobs[i:i + batch_size]

    batch_number = i // batch_size + 1

    filename = output_dir / f"holin_batch_{batch_number:02d}.json"

    with open(filename, "w") as f:
        json.dump(batch, f, indent=4)

    print(f"{filename.name}: {len(batch)} jobs")

print(f"\nTotal jobs: {len(jobs)}")
print(f"Total batches: {len(range(0, len(jobs), batch_size))}")
# ####################################################

import json
import numpy as np
import matplotlib.pyplot as plt

with open("WT_holin_alphafold/fold_2026_11_18_12_12_full_data_0.json") as f:
    data = json.load(f)

pae = np.array(data["pae"])

plt.figure(figsize=(7, 6))
plt.imshow(pae, cmap="Greens_r", vmin=0, vmax=30)
plt.colorbar(label="Predicted aligned error (Å)")
plt.xlabel("Residue index")
plt.ylabel("Residue index")
plt.title("Holin AlphaFold PAE")
plt.show()
