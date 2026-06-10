from src.sctopppy import (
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
from src.sctopppy.toppfun import ToppFunAPI as LegacyToppFunAPI


def test_canonical_and_legacy_classes_are_the_same_object():
    assert ToppFunAPI is ToppGeneAPI
    assert LegacyToppFunAPI is ToppFunAPI


def test_package_exports_include_new_and_legacy_names():
    import src.sctopppy as package

    assert "ToppFunAPI" in package.__all__
    assert "ToppGeneAPI" in package.__all__
    assert "toppFun" in package.__all__
    assert "toppfun" in package.__all__
    assert "gene_lookup" in package.__all__
    assert "score_terms" in package.__all__
    assert "plot_term_scores_umap" in package.__all__


def test_function_exports_are_callable():
    assert callable(gene_lookup)
    assert callable(lookup_genes)
    assert callable(toppFun)
    assert callable(toppfun)
    assert callable(enrich_genes)
    assert callable(enrich_to_dataframe)
    assert callable(score_terms)
    assert callable(plot_term_scores_umap)


def test_instance_exposes_new_and_legacy_methods():
    api = ToppFunAPI()

    assert callable(api.gene_lookup)
    assert callable(api.lookup_genes)
    assert callable(api.toppFun)
    assert callable(api.toppfun)
    assert callable(api.enrich_genes)
    assert callable(api.enrich_to_dataframe)
    assert callable(api.score_terms)
    assert callable(api.plot_term_scores_umap)