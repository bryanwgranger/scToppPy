import pandas as pd
import pytest

from src.sctopppy import ToppFunAPI


def test_normalize_gene_list_filters_empty_values():
    api = ToppFunAPI()

    normalized = api._normalize_gene_input(["TP53", "", None, "BRCA1", "nan"])

    assert normalized == ["TP53", "BRCA1"]


def test_normalize_pandas_input_uses_requested_column_and_sorting():
    api = ToppFunAPI()
    df = pd.DataFrame(
        {
            "symbol": ["A", "B", "C"],
            "padj": [0.05, 0.001, 0.01],
        }
    )

    normalized = api._normalize_gene_input(df, gene_col="symbol", sort_by="padj", n_genes=2, ascending=True)

    assert normalized == ["B", "C"]


def test_normalize_dataframe_missing_gene_column_raises_value_error():
    api = ToppFunAPI()
    df = pd.DataFrame({"symbol": ["TP53"]})

    with pytest.raises(ValueError, match="Column 'missing' not found"):
        api._normalize_gene_input(df, gene_col="missing")