# DH607 Assignment 01, Problem 14: more DNA = more genes?

import os
import urllib.request

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 9, "figure.dpi": 600, "savefig.dpi": 600,
                     "axes.grid": True, "grid.alpha": 0.3,
                     "axes.axisbelow": True})

SET1 = {"Eukaryote": "#e41a1c", "Prokaryote": "#377eb8", "Virus": "#4daf4a"}
SET2 = ["#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3", "#a6d854", "#ffd92f"]

BASE = "https://ftp.ncbi.nlm.nih.gov/genomes/GENOME_REPORTS/"


def get_report(f):
    if not os.path.exists(f):
        urllib.request.urlretrieve(BASE + f, f)
    # read everything as text: the reports use "-" for missing values
    return pd.read_csv(f, sep="\t", dtype=str, quoting=3, na_filter=False)


eukaryotes = get_report("eukaryotes.txt")
prokaryotes = get_report("prokaryotes.txt")
viruses = get_report("viruses.txt")

# the virus report stores size in Kb, the other two in Mb
viruses["Size (Mb)"] = pd.to_numeric(viruses["Size (Kb)"],
                                     errors="coerce") / 1000

eukaryotes["taxon"] = "Eukaryote"
prokaryotes["taxon"] = "Prokaryote"
viruses["taxon"] = "Virus"

KEEP_STATUS = ["Chromosome", "Complete Genome", "Scaffold"]

all_data = pd.concat([prokaryotes, viruses, eukaryotes], ignore_index=True)
data_filtered = all_data[all_data["Status"].isin(KEEP_STATUS)].copy()
data_filtered["Genes"] = pd.to_numeric(data_filtered["Genes"], errors="coerce")
data_filtered["Size (Mb)"] = pd.to_numeric(data_filtered["Size (Mb)"],
                                           errors="coerce")
data_filtered = data_filtered.dropna(subset=["Genes", "Size (Mb)"])
data_filtered = data_filtered[(data_filtered["Genes"] > 0)
                              & (data_filtered["Size (Mb)"] > 0)]

print("rows before filtering:", len(all_data))
print("rows after  filtering:", len(data_filtered))
print(data_filtered["taxon"].value_counts().sort_index().to_string())

# (a) distribution of the gene counts
print("\n(a) summary of Genes")
g = data_filtered["Genes"]
summary = pd.Series({"Min.": g.min(), "1st Qu.": g.quantile(0.25),
                     "Median": g.median(), "Mean": g.mean(),
                     "3rd Qu.": g.quantile(0.75), "Max.": g.max()})
print(summary.round(1).to_string())

fig, ax = plt.subplots(figsize=(7, 2.9))
lg = np.log10(data_filtered["Genes"])
bins = np.linspace(lg.min(), lg.max(), 61)
order = ["Eukaryote", "Prokaryote", "Virus"]
ax.hist([np.log10(data_filtered.loc[data_filtered["taxon"] == t, "Genes"])
         for t in order], bins=bins, stacked=True,
        color=[SET1[t] for t in order], label=order, alpha=0.85)
ax.set_xlabel(r"$\log_{10}$(number of genes)")
ax.set_ylabel("count")
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig("fig_hist.png")
plt.close(fig)

# (b) 99.5% quantile
percentile = 0.995
ngenes_995percentile = data_filtered["Genes"].quantile(percentile)
print("\n(b) 99.5% quantile of Genes")
print(f"{percentile:.1%}  {ngenes_995percentile:.2f}")

# (c) drop the top 0.5%
data_ultrafiltered = data_filtered[
    data_filtered["Genes"] < ngenes_995percentile]
print("\n(c) rows retained:", len(data_ultrafiltered),
      "  dropped:", len(data_filtered) - len(data_ultrafiltered))
print(data_ultrafiltered["taxon"].value_counts().sort_index().to_string())
print("largest gene counts that were dropped:")
dropped = data_filtered[data_filtered["Genes"] >= ngenes_995percentile]
print(dropped.nlargest(5, "Genes")[["#Organism/Name", "taxon", "Genes"]]
      .to_string(index=False))

# (d) genes vs genome size
fig, axes = plt.subplots(1, 3, figsize=(7, 3.0))
for ax, t in zip(axes, order):
    d = data_ultrafiltered[data_ultrafiltered["taxon"] == t]
    ax.scatter(d["Size (Mb)"], d["Genes"], s=0.2, alpha=0.3,
               color=SET1[t], edgecolors="none", rasterized=True)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_title(t)
    ax.set_xlabel("genome size (Mb)")
axes[0].set_ylabel("number of genes")
fig.tight_layout()
fig.savefig("fig_genes_vs_size.png")
plt.close(fig)

print("\n(d) log-log fit of genes on genome size, per taxon")
rows = []
for t in order:
    d = data_ultrafiltered[data_ultrafiltered["taxon"] == t]
    x, y = np.log10(d["Size (Mb)"]), np.log10(d["Genes"])
    rows.append({"taxon": t, "n": len(d),
                 "r": np.corrcoef(y, x)[0, 1],
                 "slope": np.polyfit(x, y, 1)[0],
                 "median_genes": d["Genes"].median(),
                 "median_size_Mb": d["Size (Mb)"].median(),
                 "median_genes_per_Mb": (d["Genes"] / d["Size (Mb)"]).median()})
print(pd.DataFrame(rows).round(3).to_string(index=False))

# (e) the two clouds in the eukaryotes
euk = data_ultrafiltered[data_ultrafiltered["taxon"] == "Eukaryote"]
groups = list(euk["Group"].value_counts().index)

fig, ax = plt.subplots(figsize=(6.2, 3.4))
for i, grp in enumerate(groups):
    d = euk[euk["Group"] == grp]
    ax.scatter(d["Size (Mb)"], d["Genes"], s=0.9, alpha=0.7,
               color=SET2[i % len(SET2)], label=grp, edgecolors="none")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlabel("genome size (Mb)")
ax.set_ylabel("number of genes")
ax.legend(frameon=False, markerscale=4, fontsize=7, loc="lower right")
fig.tight_layout()
fig.savefig("fig_eukaryotes.png")
plt.close(fig)

print("\n(e) eukaryotes by Group")
summ = (euk.groupby("Group")
        .apply(lambda d: pd.Series({
            "n": len(d),
            "median_size_Mb": d["Size (Mb)"].median(),
            "median_genes": d["Genes"].median(),
            "median_genes_per_Mb": (d["Genes"] / d["Size (Mb)"]).median()}),
               include_groups=False)
        .sort_values("median_size_Mb"))
print(summ.round(1).to_string())

print("\n(e) the low-lying band of eukaryotic entries (Genes < 100)")
band = euk[euk["Genes"] < 100]
print(band[["#Organism/Name", "Group", "Size (Mb)", "Genes",
            "Proteins"]].head(6).to_string(index=False))
print(band["Group"].value_counts().to_string())
