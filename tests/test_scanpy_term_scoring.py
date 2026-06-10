import pandas as pd

from src.sctopppy import ToppFunAPI


def test_score_terms_uses_genes_from_uns_and_creates_obs_scores(monkeypatch):
    api = ToppFunAPI()

    class MockAdata:
        def __init__(self):
            self.uns = {
                "toppFun_results": pd.DataFrame(
                    {
                        "Name": ["DNA damage response", "DNA damage response", "Cell cycle"],
                        "Genes": [["TP53", "BRCA1"], ["ATM", "BRCA1"], ["MKI67", "TOP2A"]],
                    }
                )
            }
            self.obs = pd.DataFrame(index=["c1", "c2", "c3"])

    calls = []

    def fake_score_genes(
        adata,
        gene_list,
        score_name,
        use_raw=None,
        ctrl_size=50,
        n_bins=25,
        random_state=0,
    ):
        calls.append((gene_list, score_name, use_raw, ctrl_size, n_bins, random_state))
        adata.obs[score_name] = 0.0

    import scanpy as sc

    monkeypatch.setattr(sc.tl, "score_genes", fake_score_genes)

    adata = MockAdata()
    mapping = api.score_terms(adata, terms=["DNA damage response", "Cell cycle"])

    assert mapping["DNA damage response"] == "toppfun_score_dna_damage_response"
    assert mapping["Cell cycle"] == "toppfun_score_cell_cycle"
    assert set(adata.obs.columns) == {
        "toppfun_score_dna_damage_response",
        "toppfun_score_cell_cycle",
    }

    first_genes = calls[0][0]
    assert first_genes == ["TP53", "BRCA1", "ATM"]


def test_plot_term_scores_umap_delegates_to_scanpy(monkeypatch):
    api = ToppFunAPI()

    class MockAdata:
        pass

    observed = {}

    def fake_umap(adata, color, **kwargs):
        observed["adata"] = adata
        observed["color"] = color
        observed["kwargs"] = kwargs
        return "ok"

    import scanpy as sc

    monkeypatch.setattr(sc.pl, "umap", fake_umap)

    adata = MockAdata()
    output = api.plot_term_scores_umap(adata, ["score_a", "score_b"], cmap="viridis")

    assert output == "ok"
    assert observed["adata"] is adata
    assert observed["color"] == ["score_a", "score_b"]
    assert observed["kwargs"]["cmap"] == "viridis"


def test_score_terms_handles_dict_gene_entries_and_filters_to_var_names(monkeypatch):
    api = ToppFunAPI()

    class MockAdata:
        def __init__(self):
            self.uns = {
                "toppFun_results": pd.DataFrame(
                    {
                        "Name": ["Antigen presentation"],
                        "Genes": [
                            [
                                {"Entrez": 3108, "Symbol": "HLA-DMA"},
                                {"Entrez": 3122, "Symbol": "HLA-DRA"},
                                {"Entrez": 999999, "Symbol": "NOT_IN_DATA"},
                            ]
                        ],
                    }
                )
            }
            self.obs = pd.DataFrame(index=["c1", "c2"])
            self.var_names = pd.Index(["HLA-DMA", "HLA-DRA", "CD74"])

    observed = {}

    def fake_score_genes(
        adata,
        gene_list,
        score_name,
        use_raw=None,
        ctrl_size=50,
        n_bins=25,
        random_state=0,
    ):
        observed["gene_list"] = gene_list
        adata.obs[score_name] = 1.0

    import scanpy as sc

    monkeypatch.setattr(sc.tl, "score_genes", fake_score_genes)

    adata = MockAdata()
    mapping = api.score_terms(adata, terms="Antigen presentation")

    assert mapping["Antigen presentation"] == "toppfun_score_antigen_presentation"
    assert observed["gene_list"] == ["HLA-DMA", "HLA-DRA"]
