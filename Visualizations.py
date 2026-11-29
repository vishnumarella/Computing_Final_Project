# IMPORTS: Load libraries used for file handling, numerical operations,
# tabular data, configuration parsing, plotting, enrichment analysis,
# differential-expression modeling, and principal component analysis.
# DOCUMENTATION: RNA-seq downstream analysis
# This script starts from an existing gene-level count matrix and sample metadata.
# It performs differential expression with PyDESeq2, exports results, creates
# volcano/PCA/heatmap visualizations, and performs preranked GSEA with GSEApy.
# The upstream nf-core/rnaseq FASTQ processing is a separate workflow; this
# script does not perform read trimming, alignment, or read quantification.
#
# INPUTS:
#   - config.yaml: paths, sample/condition column names, thresholds, and outputs.
#   - Gene-count TSV: gene ID, gene symbol, then one raw-count column per sample.
#   - Metadata CSV: sample identifiers and their experimental condition.
#
# OUTPUTS:
#   - Complete and significant DEG tables (CSV), plus a complete Excel workbook.
#   - Volcano plot, PCA coordinates and plot, top-gene heatmap and gene list.
#   - Ranked genes, GSEA result tables, direction-specific pathway tables,
#     and enrichment plots.
# -------------------------------------------------------------------------
import os
import numpy as np
import pandas as pd
import yaml
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
import gseapy as gp
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from sklearn.decomposition import PCA
# ==========================================
# Matplotlib's Agg backend allows plots to be saved in non-interactive
# environments such as a remote server or HPC system without a display.
# Load Configuration
# ==========================================
with open("config.yaml", "r") as file:
# Read configuration settings from YAML. Create output directories if needed.
# Store the GSEA-specific configuration separately for convenient access.
    config = yaml.safe_load(file)
os.makedirs("results/figures", exist_ok=True)
os.makedirs("results/tables", exist_ok=True)
gsea_config = config["gsea"]
# ==========================================
# Load and Prepare Data
# ==========================================
counts_file = pd.read_csv(
# Read the gene-count matrix as a tab-separated file. This step loads data;
# it does not normalize or transform the count values.
    config["counts_file"],
    sep="\t"
)

metadata = pd.read_csv(config["metadata_file"])
# Load sample metadata, which associates each sample identifier with a
# biological condition such as Control or PCOS.

# Preserve gene IDs and gene symbols
# Treat the first column as the gene ID and the second as the gene symbol.
# Save the ID-to-symbol mapping before removing annotation from the count matrix.
gene_id_column = counts_file.columns[0]
gene_name_column = counts_file.columns[1]

gene_names = counts_file.set_index(gene_id_column)[
    gene_name_column
]

# Prepare raw count matrix
# Set gene IDs as row labels and remove the symbol column so the count
# matrix contains numeric sample counts only.
counts = counts_file.set_index(gene_id_column)

# Remove gene_name column from count matrix
counts = counts.drop(columns=[gene_name_column])

# Match sample columns to metadata
# Match count-matrix columns to the sample names in metadata. The check
# stops the run if metadata names a sample absent from the count matrix.
# Reordering ensures that the count columns follow the metadata sample order.
sample_names = metadata[config["sample_column"]].astype(str)

missing_samples = [
    sample for sample in sample_names
    if sample not in counts.columns
]

if missing_samples:
    raise ValueError(
        f"Samples missing from count matrix: {missing_samples}"
    )

counts = counts[sample_names.tolist()]

# Ensure gene IDs are strings
# Convert identifiers to strings for consistent matching. Transpose the
# matrix so samples are rows and genes are columns, as expected by PyDESeq2.
# Counts are rounded and cast to integers. This assumes the input contains
# raw count-like data, not TPM, FPKM, or another normalized expression measure.
counts.index = counts.index.astype(str)
gene_names.index = gene_names.index.astype(str)

# Convert counts to integers and transpose
counts = counts.round().astype(int).T

# Remove low-expression genes
# Low-count filtering: retain a gene only if at least min_samples samples
# have a count greater than or equal to min_count. Both values come from YAML.
# This removes genes with very little evidence of expression.
counts = counts.loc[
    :,
    (counts >= config["min_count"]).sum()
    >= config["min_samples"]
]

# Keep gene symbols for filtered genes
# Restrict the gene-symbol mapping to genes that survived count filtering.
gene_names = gene_names.reindex(counts.columns)

# Prepare metadata
# Set sample IDs as metadata index and align metadata rows with count rows.
# Convert the condition to a categorical variable with the configured control
# and treatment levels. The following check catches unexpected/missing labels.
metadata[config["sample_column"]] = metadata[
    config["sample_column"]
].astype(str)

metadata = metadata.set_index(config["sample_column"])
metadata = metadata.loc[counts.index]

metadata[config["condition_column"]] = pd.Categorical(
    metadata[config["condition_column"]],
    categories=[
        config["control"],
        config["treatment"]
    ]
)

if metadata[config["condition_column"]].isna().any():
    raise ValueError(
        "Some samples have missing or unexpected condition labels."
    )

print("Samples loaded:", len(counts))
# Print the number of samples and retained genes as run diagnostics.
print("Genes after filtering:", len(counts.columns))


# ==========================================
# Differential Expression Analysis
# ==========================================

dds = DeseqDataSet(
# Initialize the PyDESeq2 dataset. The design formula models expression
# as a function of condition only. No batch term is included in this design.
    counts=counts,
    metadata=metadata,
    design=f"~{config['condition_column']}"
)

dds.deseq2()
# Fit the DESeq2 model, estimating normalization size factors, dispersions,
# and condition effects from the count data.

stats = DeseqStats(
# Test the treatment-versus-control contrast. A positive log2 fold change
# means higher expression in treatment than control; a negative value means
# higher expression in control. alpha sets the significance level used by
# PyDESeq2 for adjusted-P-value filtering/reporting.
    dds,
    contrast=[
        config["condition_column"],
        config["treatment"],
        config["control"]
    ],
    alpha=config["alpha"]
)

stats.summary()
# Display a summary of the differential-expression model results.

# Extract differential expression results
# Copy the result table and make the gene ID an explicit column. Results
# include effect sizes and statistical measures such as Wald statistic,
# raw P-value, and adjusted P-value (padj), depending on PyDESeq2 output.
results = stats.results_df.copy()

results.index.name = "gene_id"
results = results.reset_index()

# Add mouse gene symbols
# Map each result's gene ID to the symbol saved from the original count
# matrix. IDs without a matching symbol remain missing.
results["gene_name"] = (
    results["gene_id"]
    .astype(str)
    .map(gene_names)
)

# Save all results
# Export the complete results table, including genes that are not significant.
results.to_csv(
    config["output_file"],
    index=False
)

# Identify significant DEGs
# Define significant DEGs using both criteria: padj below alpha AND the
# absolute log2 fold change at or above the configured threshold. The absolute
# value includes changes in either direction.
significant = results[
    (results["padj"] < config["alpha"]) &
    (
        results["log2FoldChange"].abs()
        >= config["log2fc_threshold"]
    )
].copy()

significant.to_csv(
    config["significant_output"],
    index=False
)

print("\nDifferential expression complete.")
# Report how many genes were tested and how many passed the DEG thresholds.
print("Genes analyzed:", len(results))
print("Significant DEGs:", len(significant))


# ==========================================
# Export Results to Excel
# ==========================================

results.to_excel(
# Export all differential-expression results to an Excel workbook.
    config["excel_output"],
    index=False,
    engine="openpyxl"
)

print("Excel file created:", config["excel_output"])


# ==========================================
# Volcano Plot
# ==========================================

volcano = results.dropna(
# Prepare volcano-plot data by removing rows without log2 fold change or
# adjusted P-value. Initialize every gene as not significant, then classify
# up/down genes using the same thresholds as the DEG table.
    subset=["log2FoldChange", "padj"]
).copy()

volcano["category"] = "Not significant"

volcano.loc[
    (volcano["padj"] < config["alpha"]) &
    (
        volcano["log2FoldChange"]
        >= config["log2fc_threshold"]
    ),
    "category"
] = "Upregulated"

volcano.loc[
    (volcano["padj"] < config["alpha"]) &
    (
        volcano["log2FoldChange"]
        <= -config["log2fc_threshold"]
    ),
    "category"
] = "Downregulated"

volcano["-log10(padj)"] = -np.log10(
# Convert adjusted P-values to -log10 scale so smaller P-values plot higher.
# Clipping prevents log10(0) if a value is numerically zero.
    volcano["padj"].clip(lower=1e-300)
)

plt.figure(figsize=(8, 6))
# Draw the volcano plot: x-axis is log2 fold change and y-axis is
# -log10 adjusted P-value. Positive fold changes indicate higher treatment
# expression; negative fold changes indicate higher control expression.

colors = {
    "Upregulated": "red",
    "Downregulated": "blue",
    "Not significant": "gray"
}

for category, color in colors.items():

    data = volcano[
        volcano["category"] == category
    ]

    plt.scatter(
        data["log2FoldChange"],
        data["-log10(padj)"],
        color=color,
        label=category,
        alpha=0.7,
        s=15
    )

plt.axhline(
# Add threshold guides: horizontal line at padj = alpha and vertical
# lines at positive and negative log2 fold-change cutoffs.
    -np.log10(config["alpha"]),
    linestyle="--",
    color="black"
)

plt.axvline(
    config["log2fc_threshold"],
    linestyle="--",
    color="black"
)

plt.axvline(
    -config["log2fc_threshold"],
    linestyle="--",
    color="black"
)

plt.xlabel("Log2 Fold Change (PCOS vs Control)")
# Label, format, and save the volcano plot using configured output settings.
plt.ylabel("-Log10 Adjusted P-value")
plt.title("Volcano Plot")

plt.legend()
plt.tight_layout()

plt.savefig(
    config["volcano"]["output"]["figure"],
    dpi=config["volcano"]["dpi"]
)

plt.show()
plt.close()

print("Volcano plot saved.")


# ==========================================
# VST Transformation
# ==========================================

dds.vst()
# Apply variance-stabilizing transformation (VST) to the fitted dataset.
# VST reduces the mean-dependent variance in count data and is used here for
# exploratory visualization (PCA and heatmap), not for the DESeq2 count model.

vst_counts = pd.DataFrame(
    dds.layers["vst_counts"],
    index=counts.index,
    columns=counts.columns
)


# ==========================================
# PCA summarizes major sources of variation across samples. The input has
# samples as rows and VST-transformed genes as features. The first components
# represent directions explaining the greatest variance in the transformed data.
# PCA Analysis
# ==========================================

pca_config = config["pca"]

pca = PCA(
    n_components=pca_config["components"]
)

coordinates = pca.fit_transform(vst_counts)

pca_results = pd.DataFrame(
# Store PC coordinates for each sample in a table indexed by sample ID.
    coordinates,
    index=counts.index,
    columns=["PC1", "PC2"]
)

pca_results.to_csv(
    pca_config["output"]["coordinates"]
)

plt.figure(figsize=(7, 5))
# Plot sample coordinates and group points by the condition recorded in
# metadata. Clustering by condition can indicate group-level expression
# differences; separated points may also reflect other sources of variation.

for condition in metadata[
    config["condition_column"]
].cat.categories:

    samples = metadata.index[
        metadata[config["condition_column"]] == condition
    ]

    plt.scatter(
        pca_results.loc[samples, "PC1"],
        pca_results.loc[samples, "PC2"],
        label=condition,
        s=70
    )

plt.xlabel(
# Add the percentage of total variance explained by PC1 and PC2 to the axes.
    f"PC1 ({pca.explained_variance_ratio_[0] * 100:.1f}%)"
)

plt.ylabel(
    f"PC2 ({pca.explained_variance_ratio_[1] * 100:.1f}%)"
)

plt.title("PCA of RNA-seq Samples")
# Add plot title/legend, save the PCA figure, and close it to release memory.
plt.legend()
plt.tight_layout()

plt.savefig(
    pca_config["output"]["figure"],
    dpi=pca_config["dpi"]
)

plt.show()
plt.close()

print("PCA analysis complete.")


# ==========================================
# Top 50 DEG Heatmap
# ==========================================

heatmap_config = config["heatmap"]
# Select the configured number of significant genes with the smallest
# adjusted P-values. This selects genes for visualization; it is not a new test.

# Select top significant genes by adjusted p-value
top_genes = significant.sort_values(
    "padj"
).head(
    heatmap_config["top_genes"]
).copy()

# Match gene IDs
# Standardize gene IDs and retain only IDs present in the VST matrix so
# the selected genes can be extracted safely.
vst_counts.columns = vst_counts.columns.astype(str)

top_genes["gene_id"] = (
    top_genes["gene_id"].astype(str)
)

top_gene_ids = [
    gene for gene in top_genes["gene_id"]
    if gene in vst_counts.columns
]

if not top_gene_ids:
    raise ValueError(
        "No significant genes available for the heatmap."
    )

# Extract expression values
# Extract VST values for selected genes and transpose so genes are rows
# and samples are columns in the heatmap matrix.
heatmap_data = vst_counts[top_gene_ids].T

# Row-wise Z-score normalization
# Calculate a Z-score separately for each gene across samples. Each row
# is centered at its own mean and scaled by its own standard deviation.
# Positive values mean relatively higher expression for that gene; negative
# values mean relatively lower expression. This emphasizes patterns across
# samples rather than comparing absolute expression between different genes.
heatmap_data = heatmap_data.sub(
    heatmap_data.mean(axis=1),
    axis=0
).div(
    heatmap_data.std(axis=1).replace(0, np.nan),
    axis=0
)

# Remove genes with undefined Z-scores
# Remove genes with undefined Z-scores (for example, zero variance rows).
# Update the gene list so it exactly matches genes displayed in the heatmap.
heatmap_data = heatmap_data.dropna()

# Save selected gene list
top_genes = top_genes[
    top_genes["gene_id"].isin(heatmap_data.index)
]

top_genes.to_csv(
    heatmap_config["output"]["genes"],
    index=False
)

# Generate heatmap without dendrograms
# Draw a heatmap without clustering dendrograms. Columns are samples,
# rows are genes, and the diverging color scale is centered at Z-score zero.
plt.figure(figsize=(10, 12))

sns.heatmap(
    heatmap_data,
    cmap="vlag",
    center=0,
    xticklabels=True,
    yticklabels=True
)

plt.xlabel("Samples")
plt.ylabel("Genes")

plt.title(
    "Top Differentially Expressed Genes (Z-score)"
)

plt.tight_layout()

plt.savefig(
    heatmap_config["output"]["figure"],
    dpi=heatmap_config["dpi"],
    bbox_inches="tight"
)

plt.show()
plt.close()

print("Heatmap analysis complete.")


# ==========================================
# PRERANKED GENE SET ENRICHMENT ANALYSIS (GSEA)
# GSEA tests whether members of a biological gene set accumulate toward one
# end of a ranked gene list. Unlike DEG-only enrichment, preranked GSEA uses
# the ranked statistics from the broader tested-gene set.
# For the treatment-versus-control contrast above, positive Wald statistics
# indicate treatment-enriched expression and negative values indicate control.
# Accordingly, positive NES is interpreted as PCOS/treatment-enriched and
# negative NES as Control-enriched when those are the configured groups.
# GSEA Analysis
# ==========================================

print("\nStarting GSEA analysis...")

# Prepare ranked genes
# Build the ranked list from gene symbols and PyDESeq2 Wald statistics.
# Convert statistics to numeric, trim symbols, and remove missing/blank rows.
# If a symbol occurs more than once, retain the entry with the largest
# absolute Wald statistic. Finally sort from the most positive to most
# negative statistic. The Wald statistic supplies both direction and strength
# of evidence for the preranked analysis.
ranking = results[["gene_name", "stat"]].copy()
ranking["stat"] = pd.to_numeric(ranking["stat"], errors="coerce")
ranking["gene_name"] = ranking["gene_name"].astype("string").str.strip()

ranking = ranking.dropna()
ranking = ranking[ranking["gene_name"] != ""]
ranking["_abs"] = ranking["stat"].abs()

ranking = (
    ranking.sort_values("_abs", ascending=False)
    .drop_duplicates("gene_name")
    .sort_values("stat", ascending=False)
)

ranking = ranking[["gene_name", "stat"]]

if ranking.empty:
    raise ValueError("No valid genes available for GSEA.")

ranking.to_csv(gsea_config["output"]["ranked_genes"], index=False)

print("Genes ranked:", len(ranking))


# Load Mouse Hallmark gene sets
# Download/load the mouse Hallmark gene-set collection from MSigDB.
# The database release is controlled by the YAML configuration. This Hallmark
# collection may differ from the gene-set collection used in the original paper.
print("Loading Hallmark gene sets...")

gene_sets = gp.Msigdb().get_gmt(
    category="mh.all",
    dbver=gsea_config["database_version"]
)


# Run GSEA
# Run preranked GSEA. min_size/max_size set eligible gene-set size limits;
# permutation_num sets the number of permutations; threads controls parallel
# processing; seed supports reproducibility. outdir=None keeps results in
# memory so this script can explicitly save the desired output files.
print("Running GSEA...")

gsea = gp.prerank(
    rnk=ranking,
    gene_sets=gene_sets,
    min_size=gsea_config["min_size"],
    max_size=gsea_config["max_size"],
    permutation_num=gsea_config["permutation_num"],
    threads=gsea_config["threads"],
    seed=gsea_config["seed"],
    outdir=None
)

# Save results
# Save the complete pathway-enrichment results in CSV and Excel formats.
gsea_results = gsea.res2d.copy()

gsea_results.to_csv(
    gsea_config["output"]["results"],
    index=False
)

gsea_results.to_excel(
    gsea_config["output"]["excel"],
    index=False
)

print("Pathways analyzed:", len(gsea_results))


# Separate significant pathways
# Filter pathways by the configured FDR q-value threshold. Split them by
# normalized enrichment score (NES): positive NES = enriched toward treatment;
# negative NES = enriched toward control. Enrichment direction describes the
# ranked gene-set pattern; it does not mean every pathway gene changes equally.
gsea_results["NES"] = pd.to_numeric(gsea_results["NES"], errors="coerce")
gsea_results["FDR q-val"] = pd.to_numeric(gsea_results["FDR q-val"], errors="coerce")

significant = gsea_results[
    gsea_results["FDR q-val"] < gsea_config["fdr_threshold"]
].dropna(subset=["NES"])

upregulated = significant[significant["NES"] > 0].sort_values("FDR q-val")
downregulated = significant[significant["NES"] < 0].sort_values("FDR q-val")

upregulated.to_csv(gsea_config["output"]["upregulated"], index=False)
downregulated.to_csv(gsea_config["output"]["downregulated"], index=False)

print("PCOS-enriched pathways:", len(upregulated))
print("Control-enriched pathways:", len(downregulated))


# Generate GSEA plots
# FIRST GSEA PLOTTING SECTION. It selects the top significant pathway in
# each enrichment direction and saves enrichment plots. A second plotting
# section follows in the supplied script; both are intentionally retained.
print("\nCreating GSEA plots...")

curve_directory = gsea_config["output"]["curves"]
os.makedirs(curve_directory, exist_ok=True)

pathways = []

if not downregulated.empty:
    pathways.append(downregulated.iloc[0]["Term"])

if not upregulated.empty:
    pathways.append(upregulated.iloc[0]["Term"])

for term in pathways:

    plt.close("all")

    gsea.plot(
        terms=term,
        show_ranking=True,
        figsize=(8, 6)
    )

    filename = "".join(
        c if c.isalnum() or c in "_-" else "_"
        for c in str(term)
    )

    plt.savefig(
        os.path.join(curve_directory, filename + "_GSEA.png"),
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    plt.close()

    print("Saved:", filename + "_GSEA.png")

# ==========================================
# SECOND GSEA PLOTTING SECTION. This repeats selection of the top pathway
# in each direction. Here the figure is explicitly obtained from the axes
# returned by GSEApy and saved directly. The duplicate plotting sections are
# preserved because the request is to document, not modify, the original code.
# Generate GSEA Plots
# ==========================================

print("\nCreating GSEA plots...")

curve_directory = gsea_config["output"]["curves"]
os.makedirs(curve_directory, exist_ok=True)

pathways = []

# Select the strongest Control-enriched pathway
if not downregulated.empty:
    pathways.append(downregulated.iloc[0]["Term"])

# Select the strongest PCOS-enriched pathway
if not upregulated.empty:
    pathways.append(upregulated.iloc[0]["Term"])

for term in pathways:

    print(f"Generating plot for: {term}")

    # Generate the GSEA plot
    axes = gsea.plot(
        terms=term,
        show_ranking=True,
        figsize=(8, 6)
    )

    # Get the actual figure returned by GSEApy
    if isinstance(axes, (list, tuple, np.ndarray)):
        fig = axes[0].get_figure()
    else:
        fig = axes.get_figure()

    # Create a safe filename
    filename = "".join(
        c if c.isalnum() or c in "_-" else "_"
        for c in str(term)
    )

    # Save the plot
    output_file = os.path.join(
        curve_directory,
        filename + "_GSEA.png"
    )

    fig.savefig(
        output_file,
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    plt.close(fig)

    print(f"Saved: {output_file}")

print("\nGSEA plots complete!")
# GSEA summary
# Print a final GSEA summary: total pathways, significant pathways in each
# direction, and the ten strongest pathways per direction by FDR q-value.
print("\n========== GSEA SUMMARY ==========")
print("Total pathways:", len(gsea_results))
print("PCOS-enriched pathways:", len(upregulated))
print("Control-enriched pathways:", len(downregulated))
print("\nTop PCOS-enriched pathways:")
print(upregulated[["Term", "NES", "FDR q-val"]].head(10).to_string(index=False))
print("\nTop Control-enriched pathways:")
print(downregulated[["Term", "NES", "FDR q-val"]].head(10).to_string(index=False))
print("\nGSEA analysis complete.")
