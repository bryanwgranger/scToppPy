# scToppPy

A Python wrapper for the ToppGene API that works with gene lists, pandas DataFrames, and scanpy AnnData objects.

## What it does

- Runs ToppGene enrichment from common single-cell and differential expression inputs
- Resolves gene symbols to Entrez IDs automatically before enrichment
- Returns enrichment as a pandas DataFrame by default
- Stores enrichment results in `adata.uns` when using AnnData input
- Supports dotplots and term-network visualizations
- Supports scoring ToppFun term gene sets with `scanpy.tl.score_genes`

Please note: The use of any data from ToppGene is governed by their [Terms of Use](https://toppgene.cchmc.org/navigation/termsofuse.jsp).

## Installation

```bash
git clone https://github.com/bryanwgranger/scToppPy.git
cd scToppPy
pip install -e .
```

## Quick start

```python
import sctopppy as stp

genes = ["TP53", "BRCA1", "EGFR", "MYC"]

# Default: returns pandas DataFrame
result_df = stp.toppfun(genes)
print(result_df.head())

# Optional: return raw JSON from the API
result_json = stp.toppfun(genes, return_json=True)
print(result_json.keys())
```

## AnnData workflow

```python
import scanpy as sc
import sctopppy as stp

adata = sc.datasets.pbmc68k_reduced()
sc.tl.rank_genes_groups(adata, groupby="bulk_labels", method="wilcoxon", use_raw=adata.raw is not None)

# Run enrichment for one group, return DataFrame, and store in adata.uns
enrichment_df = stp.toppfun(
    adata,
    group="Dendritic",
    group_key="rank_genes_groups",
    n_genes=50,
    key_added="toppFun_results_dendritic",
)

print(enrichment_df[["Category", "Name", "QValueBH"]].head())
print("Stored:", "toppFun_results_dendritic" in adata.uns)
```

## Score ToppFun terms on UMAP

If enrichment results are stored in `adata.uns`, you can score one term or multiple terms and plot the results on UMAP.

```python
import sctopppy as stp

# Score one term
single_mapping = stp.score_terms(
    adata,
    terms="MHC class II protein complex binding",
    uns_key="toppFun_results_dendritic",
)

# Score multiple terms
multi_mapping = stp.score_terms(
    adata,
    terms=[
        "MHC class II protein complex binding",
        "peptide antigen binding",
    ],
    uns_key="toppFun_results_dendritic",
)

# Plot on UMAP
stp.plot_term_scores_umap(adata, list(multi_mapping.values()), cmap="viridis")
```

## Main API

### Functions

- `toppfun(genes, return_json=False, key_added="toppFun_results", **kwargs)`
- `gene_lookup(genes, **kwargs)`
- `enrich_to_dataframe(genes, **kwargs)`
- `score_terms(adata, terms, uns_key="toppFun_results", **kwargs)`
- `plot_term_scores_umap(adata, score_names, **kwargs)`
- `plot_dotplot(enrichment_data, **kwargs)`
- `plot_term_network(enrichment_data, **kwargs)`

### Class

- `ToppFunAPI`

Includes method forms of the same functionality.

## Input notes

- Gene symbols are mapped to Entrez IDs before enrichment calls.
- For AnnData input, marker genes are read from `adata.uns["rank_genes_groups"]` by default.
- `key_added` controls where the enrichment DataFrame is stored in `adata.uns`.
- Set `key_added=None` to skip storing results in `adata.uns`.

## Example script

A complete scanpy example is available in [scanpy_pbmc68k_sctopppy_example.py](scanpy_pbmc68k_sctopppy_example.py).

It demonstrates:

- marker detection
- ToppFun enrichment
- dotplot generation
- term scoring with `score_terms`
- UMAP visualization with `plot_term_scores_umap`

## License

While scToppPy is shared with a MIT License, please understand the Terms of Use set by ToppGene, which can be found [here](https://toppgene.cchmc.org/navigation/termsofuse.jsp). Additionally, if data from ToppGene are used, please see the ToppGene citation notes [here](https://toppgene.cchmc.org/help/publications.jsp).
