import requests
import pytest

from src.sctopppy.api import ENRICH_URL, LOOKUP_URL
from src.sctopppy import ToppFunAPI


class FakeResponse:
    def __init__(self, data, status_error=None):
        self._data = data
        self._status_error = status_error

    def raise_for_status(self):
        if self._status_error is not None:
            raise self._status_error

    def json(self):
        return self._data


def test_gene_lookup_calls_lookup_endpoint_with_symbols_payload(monkeypatch):
    api = ToppFunAPI()
    observed = {}

    def fake_post(url, json):
        observed["url"] = url
        observed["json"] = json
        return FakeResponse({"Genes": [{"Symbol": "TP53", "Entrez": 7157}]})

    monkeypatch.setattr(api.session, "post", fake_post)

    result = api.gene_lookup(["TP53"])

    assert observed["url"] == LOOKUP_URL
    assert observed["json"] == {"Symbols": ["TP53"]}
    assert result["Genes"][0]["Entrez"] == 7157


def test_toppfun_calls_enrich_endpoint_with_symbols_payload(monkeypatch):
    api = ToppFunAPI()
    observed = []

    def fake_post(url, json):
        observed.append((url, json))
        if url == LOOKUP_URL:
            return FakeResponse(
                {
                    "Genes": [
                        {"OfficialSymbol": "TP53", "Entrez": 7157, "Submitted": "TP53"},
                        {"OfficialSymbol": "BRCA1", "Entrez": 672, "Submitted": "BRCA1"},
                    ]
                }
            )
        return FakeResponse({"Annotations": [{"ID": "GO:0003700"}]})

    monkeypatch.setattr(api.session, "post", fake_post)

    result = api.toppFun(["TP53", "BRCA1"], return_json=True)

    assert observed[0] == (LOOKUP_URL, {"Symbols": ["TP53", "BRCA1"]})
    assert observed[1] == (ENRICH_URL, {"Genes": [7157, 672]})
    assert result["Annotations"][0]["ID"] == "GO:0003700"


def test_lookup_and_enrich_aliases_delegate_to_canonical_methods(monkeypatch):
    api = ToppFunAPI()

    def fake_post(url, json):
        if url == LOOKUP_URL:
            return FakeResponse(
                {
                    "Genes": [
                        {
                            "OfficialSymbol": json["Symbols"][0],
                            "Entrez": 7157,
                            "Submitted": json["Symbols"][0],
                        }
                    ]
                }
            )
        if url == ENRICH_URL:
            return FakeResponse({"Annotations": [{"Name": "example"}]})
        raise AssertionError(f"Unexpected endpoint: {url}")

    monkeypatch.setattr(api.session, "post", fake_post)

    lookup = api.lookup_genes(["TP53"])
    enrich = api.enrich_genes(["TP53"])

    assert lookup["Genes"][0]["OfficialSymbol"] == "TP53"
    assert enrich["Annotations"][0]["Name"] == "example"


def test_toppfun_wraps_request_exception_with_context(monkeypatch):
    api = ToppFunAPI()

    def fake_post(url, json):
        return FakeResponse({}, status_error=requests.exceptions.HTTPError("boom"))

    monkeypatch.setattr(api.session, "post", fake_post)

    with pytest.raises(Exception, match="ToppGene lookup API request failed"):
        api.toppFun(["TP53"])


def test_toppfun_can_return_dataframe(monkeypatch):
    api = ToppFunAPI()

    def fake_post(url, json):
        if url == LOOKUP_URL:
            return FakeResponse(
                {
                    "Genes": [
                        {"OfficialSymbol": "TP53", "Entrez": 7157, "Submitted": "TP53"},
                        {"OfficialSymbol": "BRCA1", "Entrez": 672, "Submitted": "BRCA1"},
                    ]
                }
            )
        return FakeResponse(
            {
                "Annotations": [
                    {
                        "Category": "GeneOntologyBiologicalProcess",
                        "ID": "GO:0006977",
                        "Name": "DNA damage response",
                        "PValue": 1e-5,
                        "QValueBH": 2e-5,
                        "QValueFDRBH": 2e-5,
                        "QValueBonferroni": 4e-5,
                        "Genes": ["TP53", "BRCA1"],
                        "TotalGenes": 120,
                    }
                ]
            }
        )

    monkeypatch.setattr(api.session, "post", fake_post)

    result = api.toppFun(["TP53", "BRCA1"])

    assert list(result.columns) == [
        "Category",
        "ID",
        "Name",
        "PValue",
        "QValueBonferroni",
        "QValueBH",
        "QValueFDRBH",
        "Genes",
        "TotalGenes",
    ]
    assert len(result) == 1
    assert result.iloc[0]["Name"] == "DNA damage response"


def test_toppfun_stores_results_in_adata_uns(monkeypatch):
    api = ToppFunAPI()

    class MockAdata:
        def __init__(self):
            self.uns = {
                "rank_genes_groups": {
                    "names": {
                        "group1": ["TP53", "BRCA1", "EGFR"],
                    }
                }
            }

    adata = MockAdata()

    def fake_post(url, json):
        if url == LOOKUP_URL:
            return FakeResponse(
                {
                    "Genes": [
                        {"OfficialSymbol": "TP53", "Entrez": 7157, "Submitted": "TP53"},
                        {"OfficialSymbol": "BRCA1", "Entrez": 672, "Submitted": "BRCA1"},
                        {"OfficialSymbol": "EGFR", "Entrez": 1956, "Submitted": "EGFR"},
                    ]
                }
            )
        return FakeResponse(
            {
                "Annotations": [
                    {
                        "Category": "GeneOntologyBiologicalProcess",
                        "ID": "GO:0006977",
                        "Name": "DNA damage response",
                        "PValue": 1e-5,
                        "QValueBH": 2e-5,
                        "QValueFDRBH": 2e-5,
                        "QValueBonferroni": 4e-5,
                        "Genes": ["TP53", "BRCA1"],
                        "TotalGenes": 120,
                    }
                ]
            }
        )

    monkeypatch.setattr(api.session, "post", fake_post)

    result = api.toppFun(adata, group="group1", n_genes=3, key_added="toppFun_results")

    assert "toppFun_results" in adata.uns
    assert result.equals(adata.uns["toppFun_results"])
    assert len(adata.uns["toppFun_results"]) == 1
    assert adata.uns["toppFun_results"].iloc[0]["Name"] == "DNA damage response"
