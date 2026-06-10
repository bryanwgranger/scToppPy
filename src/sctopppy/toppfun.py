"""Compatibility shim for the legacy toppfun module."""

from .api import (
    ToppFunAPI,
    ToppGeneAPI,
    enrich_genes,
    enrich_to_dataframe,
    gene_lookup,
    lookup_genes,
    plot_term_scores_umap,
    score_terms,
    toppFun,
    toppfun,
)
from .plotting import parse_enrichment_to_dataframe, plot_dotplot, plot_enrichment_summary, plot_term_network

__all__ = [
    "ToppFunAPI",
    "ToppGeneAPI",
    "gene_lookup",
    "lookup_genes",
    "toppFun",
    "toppfun",
    "enrich_genes",
    "enrich_to_dataframe",
    "score_terms",
    "plot_term_scores_umap",
    "parse_enrichment_to_dataframe",
    "plot_dotplot",
    "plot_enrichment_summary",
    "plot_term_network",
]