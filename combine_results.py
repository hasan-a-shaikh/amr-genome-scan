"""
Project 4: AMR genome scan
Combines the AMRFinderPlus results for 4 bacterial genomes into one table
and draws a heatmap of resistance genes by antibiotic class.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

GENOMES = [
    "S_maltophilia_K279a",
    "P_aeruginosa_PAO1",
    "K_pneumoniae_HS11286",
    "E_coli_K12_MG1655",
]


def contig_types(fna_path):
    """Read the FASTA headers and label each sequence as chromosome or plasmid."""
    types = {}
    with open(fna_path) as f:
        for line in f:
            if line.startswith(">"):
                contig_id = line[1:].split()[0]
                types[contig_id] = "plasmid" if "plasmid" in line.lower() else "chromosome"
    return types


# 1. Load each genome's results and add whether each hit is on a chromosome or plasmid
frames = []
for genome in GENOMES:
    df = pd.read_csv(Path("results") / f"{genome}.tsv", sep="\t")
    df["Location"] = df["Contig id"].map(contig_types(Path("genomes") / f"{genome}.fna"))
    frames.append(df)

all_hits = pd.concat(frames, ignore_index=True)

# 2. Save a tidy summary table
keep = ["Name", "Element symbol", "Element name", "Type", "Class", "Subclass",
        "Method", "% Coverage of reference", "% Identity to reference", "Location"]
all_hits[keep].to_csv("amr_summary.csv", index=False)

# 3. Print some quick numbers
print("Hits per genome:")
print(all_hits.groupby("Name").size().reindex(GENOMES, fill_value=0), "\n")

print("Hits on chromosome vs plasmid:")
print(all_hits.groupby(["Name", "Location"]).size(), "\n")

print("Partial hits (gene not fully covered, worth checking):")
print(all_hits.loc[all_hits["Method"].str.startswith("PARTIAL"),
                   ["Name", "Element symbol", "% Coverage of reference"]], "\n")

# 4. Heatmap: number of AMR genes per antibiotic class for each genome
amr = all_hits[all_hits["Type"] == "AMR"]
matrix = pd.crosstab(amr["Name"], amr["Class"]).reindex(GENOMES, fill_value=0)

fig, ax = plt.subplots(figsize=(11, 4))
im = ax.imshow(matrix.values, cmap="Reds")

ax.set_xticks(range(len(matrix.columns)))
ax.set_xticklabels([c.title() for c in matrix.columns], rotation=45, ha="right")
ax.set_yticks(range(len(matrix.index)))
ax.set_yticklabels([name.replace("_", " ") for name in matrix.index])

for i in range(matrix.shape[0]):
    for j in range(matrix.shape[1]):
        value = matrix.values[i, j]
        if value > 0:
            colour = "white" if value > matrix.values.max() / 2 else "black"
            ax.text(j, i, value, ha="center", va="center", color=colour)

ax.set_title("AMR genes and mutations by antibiotic class (AMRFinderPlus)")
fig.colorbar(im, ax=ax, label="Number of hits")
plt.tight_layout()
plt.savefig("amr_heatmap.png", dpi=150)
print("Saved amr_summary.csv and amr_heatmap.png")
