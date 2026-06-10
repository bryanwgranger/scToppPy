"""scToppPy package exports."""

from .api import (
    ToppFunAPI,
    ToppGeneAPI,
    enrich_genes,
    enrich_to_dataframe,
    gene_lookup,
    lookup_genes,
    plot_term_scores_umap,
    score_terms,
    show_terms_notice,
    toppFun,
    toppfun,
)
from .plotting import plot_dotplot, plot_enrichment_summary, plot_term_network

__version__ = "0.1.0"

# Display one-time Terms of Use notice at package import.
show_terms_notice()

__all__ = [
    "ToppFunAPI",
    "ToppGeneAPI",
    "toppFun",
    "toppfun",
    "gene_lookup",
    "lookup_genes",
    "enrich_genes",
    "enrich_to_dataframe",
    "score_terms",
    "plot_term_scores_umap",
    "plot_dotplot",
    "plot_enrichment_summary",
    "plot_term_network",
]
