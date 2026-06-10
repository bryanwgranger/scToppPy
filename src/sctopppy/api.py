import ast
import re
from typing import Any, Dict, List, Optional, Union

import pandas as pd
import requests
import time
import warnings

TOPPGENE_BASE_URL = "https://toppgene.cchmc.org/API"
LOOKUP_URL = f"{TOPPGENE_BASE_URL}/lookup"
ENRICH_URL = f"{TOPPGENE_BASE_URL}/enrich"
TOPPGENE_TERMS_URL = "https://toppgene.cchmc.org/navigation/termsofuse.jsp"
TERMS_NOTICE = (
    "NOTE: scToppPy provides data via ToppGene. Any use of this data must adhere to\n"
    f"ToppGene's Terms of Use. Please visit {TOPPGENE_TERMS_URL}\n"
    "for more information."
)
_TERMS_NOTICE_SHOWN = False


def show_terms_notice(force: bool = False) -> None:
    """Show a one-time Terms of Use notice for ToppGene-backed data."""
    global _TERMS_NOTICE_SHOWN
    if _TERMS_NOTICE_SHOWN and not force:
        return
    warnings.warn(TERMS_NOTICE, UserWarning, stacklevel=2)
    _TERMS_NOTICE_SHOWN = True


class ToppFunAPI:
    """Client for the ToppGene/ToppFun API."""

    def __init__(self):
        self.session = requests.Session()
        self.session.headers.update({"Content-Type": "application/json"})

    def _extract_genes_from_scanpy(
        self,
        adata,
        group_key: str = "rank_genes_groups",
        group: Optional[str] = None,
        n_genes: int = 100,
    ) -> List[str]:
        if group_key not in adata.uns:
            raise ValueError(
                f"No '{group_key}' found in adata.uns. Run sc.tl.rank_genes_groups first."
            )

        rank_genes = adata.uns[group_key]

        if group is None:
            if hasattr(rank_genes["names"], "dtype"):
                group = rank_genes["names"].dtype.names[0]
            else:
                group = list(rank_genes["names"].keys())[0]

        genes = rank_genes["names"][group][:n_genes]
        return [str(gene) for gene in genes if str(gene) not in ["nan", "None"]]

    def _get_all_groups_from_scanpy(self, adata, group_key: str = "rank_genes_groups") -> List[str]:
        if group_key not in adata.uns:
            raise ValueError(
                f"No '{group_key}' found in adata.uns. Run sc.tl.rank_genes_groups first."
            )

        rank_genes = adata.uns[group_key]
        if isinstance(rank_genes["names"], dict):
            return list(rank_genes["names"].keys())
        return list(rank_genes["names"].dtype.names)

    def _extract_genes_from_pandas(
        self,
        df: pd.DataFrame,
        gene_col: Optional[str] = None,
        n_genes: int = 100,
        sort_by: Optional[str] = None,
        ascending: bool = False,
    ) -> List[str]:
        df_copy = df.copy()

        if sort_by and sort_by in df_copy.columns:
            df_copy = df_copy.sort_values(sort_by, ascending=ascending)

        if gene_col is None:
            genes = df_copy.index[:n_genes].tolist()
        else:
            if gene_col not in df_copy.columns:
                raise ValueError(f"Column '{gene_col}' not found in DataFrame")
            genes = df_copy[gene_col][:n_genes].tolist()

        return [str(gene) for gene in genes if str(gene) not in ["nan", "None", ""]]

    def _extract_genes_from_pydeseq2(
        self,
        pydeseq2_obj,
        n_genes: int = 100,
        padj_threshold: float = 0.05,
    ) -> List[str]:
        try:
            if hasattr(pydeseq2_obj, "results_df"):
                results_df = pydeseq2_obj.results_df
            elif hasattr(pydeseq2_obj, "to_df"):
                results_df = pydeseq2_obj.to_df()
            else:
                results_df = pydeseq2_obj

            sig_genes = results_df[results_df["padj"] < padj_threshold]
            sig_genes = sig_genes.reindex(
                sig_genes["log2FoldChange"].abs().sort_values(ascending=False).index
            )
            genes = sig_genes.index[:n_genes].tolist()
            return [str(gene) for gene in genes if str(gene) not in ["nan", "None", ""]]
        except Exception as exc:
            raise ValueError(f"Could not extract genes from PyDESeq2 object: {exc}") from exc

    def _normalize_gene_input(self, genes: Union[List[str], pd.DataFrame, Any], **kwargs) -> List[str]:
        if isinstance(genes, list):
            return [str(gene) for gene in genes if str(gene) not in ["nan", "None", ""]]

        if isinstance(genes, pd.DataFrame):
            return self._extract_genes_from_pandas(genes, **kwargs)

        if hasattr(genes, "uns"):
            return self._extract_genes_from_scanpy(genes, **kwargs)

        if hasattr(genes, "results_df") or hasattr(genes, "to_df"):
            return self._extract_genes_from_pydeseq2(genes, **kwargs)

        try:
            return [str(gene) for gene in genes if str(gene) not in ["nan", "None", ""]]
        except TypeError as exc:
            raise ValueError(f"Unsupported gene input type: {type(genes)}") from exc

    def gene_lookup(self, genes: Union[List[str], pd.DataFrame, Any], **kwargs) -> Dict[str, Any]:
        """Resolve input gene symbols through the ToppGene lookup endpoint."""
        gene_list = self._normalize_gene_input(genes, **kwargs)
        if not gene_list:
            raise ValueError("No valid genes found in input")

        try:
            response = self.session.post(LOOKUP_URL, json={"Symbols": gene_list})
            response.raise_for_status()
            return response.json()
        except requests.exceptions.RequestException as exc:
            raise Exception(f"ToppGene lookup API request failed: {exc}") from exc

    def lookup_genes(self, genes: Union[List[str], pd.DataFrame, Any], **kwargs) -> Dict[str, Any]:
        """Backward-compatible alias for gene_lookup."""
        return self.gene_lookup(genes, **kwargs)

    def _symbols_to_entrez_ids(self, genes: List[str]) -> List[int]:
        """Resolve gene symbols to Entrez IDs using the lookup endpoint."""
        lookup = self.gene_lookup(genes)
        entrez_ids: List[int] = []
        seen = set()
        for gene in lookup.get("Genes", []):
            entrez = gene.get("Entrez")
            if entrez is None:
                continue
            try:
                entrez_int = int(entrez)
            except (TypeError, ValueError):
                continue
            if entrez_int in seen:
                continue
            seen.add(entrez_int)
            entrez_ids.append(entrez_int)
        return entrez_ids

    def toppFun(
        self,
        genes: Union[List[str], pd.DataFrame, Any],
        return_json: bool = False,
        key_added: Optional[str] = "toppFun_results",
        **kwargs,
    ) -> Union[Dict[str, Any], pd.DataFrame]:
        """Run the main ToppFun enrichment query for a gene list.

        Parameters
        ----------
        genes
            Gene input in any supported format.
        return_json
            When True, return raw API JSON. When False (default), return a parsed DataFrame.
        key_added
            If `genes` is an AnnData object and this is not None, store parsed enrichment results
            in `genes.uns[key_added]`.
        """
        show_terms_notice()
        gene_list = self._normalize_gene_input(genes, **kwargs)
        if not gene_list:
            raise ValueError("No valid genes found in input")

        entrez_ids = self._symbols_to_entrez_ids(gene_list)
        if not entrez_ids:
            raise ValueError("No Entrez IDs could be resolved from input genes")

        try:
            response = self.session.post(ENRICH_URL, json={"Genes": entrez_ids})
            response.raise_for_status()
            payload = response.json()

            if hasattr(genes, "uns") and key_added is not None:
                from .plotting import parse_enrichment_to_dataframe

                genes.uns[key_added] = parse_enrichment_to_dataframe(payload)

            if return_json:
                return payload

            from .plotting import parse_enrichment_to_dataframe

            parsed = parse_enrichment_to_dataframe(payload)
            if not parsed.empty:
                return parsed

            warnings.warn(
                "No enrichment annotations found. This may be due to insufficient genes or lack of annotations."
            )
            return pd.DataFrame(
                columns=[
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
            )
        except requests.exceptions.RequestException as exc:
            raise Exception(f"ToppGene enrichment API request failed: {exc}") from exc

    def toppfun(
        self,
        genes: Union[List[str], pd.DataFrame, Any],
        return_json: bool = False,
        key_added: Optional[str] = "toppFun_results",
        **kwargs,
    ) -> Union[Dict[str, Any], pd.DataFrame]:
        """Lowercase alias for toppFun."""
        return self.toppFun(genes, return_json=return_json, key_added=key_added, **kwargs)

    def enrich_genes(self, genes: Union[List[str], pd.DataFrame, Any], **kwargs) -> Dict[str, Any]:
        """Backward-compatible alias for toppFun."""
        return self.toppFun(genes, return_json=True, key_added=None, **kwargs)

    def enrich_to_dataframe(self, genes: Union[List[str], pd.DataFrame, Any], **kwargs) -> pd.DataFrame:
        if hasattr(genes, "uns") and kwargs.get("group") is None:
            return self._enrich_all_groups_to_dataframe(genes, **kwargs)
        return self.toppFun(genes, return_json=False, **kwargs)

    def _enrich_all_groups_to_dataframe(self, adata, **kwargs) -> pd.DataFrame:
        group_key = kwargs.get("group_key", "rank_genes_groups")

        try:
            all_groups = self._get_all_groups_from_scanpy(adata, group_key)
        except ValueError as exc:
            raise ValueError(f"Cannot process all groups: {exc}") from exc

        if not all_groups:
            warnings.warn("No groups found in scanpy data.")
            return pd.DataFrame(
                columns=[
                    "Group",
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
            )

        all_results = []
        print(f"Processing {len(all_groups)} groups: {', '.join(all_groups)}")

        for index, group in enumerate(all_groups, start=1):
            print(f"Processing group {index}/{len(all_groups)}: {group}")
            group_kwargs = kwargs.copy()
            group_kwargs["group"] = group

            try:
                response = self.toppFun(adata, return_json=True, key_added=None, **group_kwargs)
                annotations = response.get("Annotations") or []
                for annotation in annotations:
                    all_results.append(
                        {
                            "Group": group,
                            "Category": annotation.get("Category", ""),
                            "ID": annotation.get("ID", ""),
                            "Name": annotation.get("Name", ""),
                            "PValue": annotation.get("PValue", None),
                            "QValueBonferroni": annotation.get("QValueBonferroni", None),
                            "QValueBH": annotation.get("QValueBH", None),
                            "QValueFDRBH": annotation.get("QValueFDRBH", None),
                            "Genes": annotation.get("Genes", []),
                            "TotalGenes": annotation.get("TotalGenes", 0),
                        }
                    )
                if not annotations:
                    warnings.warn(f"No enrichment results found for group '{group}'")
            except Exception as exc:
                warnings.warn(f"Error processing group '{group}': {exc}")
                continue

            if index < len(all_groups):
                print("  Waiting 1 second before next group...")
                time.sleep(1)

        if not all_results:
            warnings.warn("No enrichment results found for any group.")
            return pd.DataFrame(
                columns=[
                    "Group",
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
            )

        combined_df = pd.DataFrame(all_results)
        print(
            f"Combined results: {len(combined_df)} total enrichment terms across {len(all_groups)} groups"
        )
        return combined_df

    def _coerce_genes_value_to_list(self, value: Any) -> List[str]:
        def normalize_gene_item(item: Any) -> Optional[str]:
            if isinstance(item, dict):
                for key in ("Symbol", "OfficialSymbol", "Submitted"):
                    gene_symbol = item.get(key)
                    if gene_symbol:
                        return str(gene_symbol)
                return None

            if isinstance(item, str):
                text_item = item.strip()
                if not text_item:
                    return None
                if text_item.startswith("{") and text_item.endswith("}"):
                    try:
                        parsed_dict = ast.literal_eval(text_item)
                        if isinstance(parsed_dict, dict):
                            for key in ("Symbol", "OfficialSymbol", "Submitted"):
                                gene_symbol = parsed_dict.get(key)
                                if gene_symbol:
                                    return str(gene_symbol)
                    except (SyntaxError, ValueError):
                        pass
                return text_item

            if item is None:
                return None

            return str(item)

        if isinstance(value, list):
            genes = []
            for gene in value:
                normalized = normalize_gene_item(gene)
                if normalized:
                    genes.append(normalized)
            return genes

        if isinstance(value, str):
            text = value.strip()
            if not text:
                return []

            # Handle strings that look like Python list literals.
            if text.startswith("[") and text.endswith("]"):
                try:
                    parsed = ast.literal_eval(text)
                    if isinstance(parsed, list):
                        return [str(gene) for gene in parsed if str(gene)]
                except (SyntaxError, ValueError):
                    pass

            if "|" in text:
                return [part for part in (normalize_gene_item(p) for p in text.split("|")) if part]
            if "," in text:
                return [part for part in (normalize_gene_item(p) for p in text.split(",")) if part]

            normalized = normalize_gene_item(text)
            return [normalized] if normalized else []

        return []

    def score_terms(
        self,
        adata,
        terms: Union[str, List[str]],
        uns_key: str = "toppFun_results",
        term_col: str = "Name",
        genes_col: str = "Genes",
        score_prefix: str = "toppfun_score",
        case_sensitive: bool = False,
        raise_on_missing: bool = True,
        use_raw: Optional[bool] = None,
        ctrl_size: int = 50,
        n_bins: int = 25,
        random_state: int = 0,
    ) -> Dict[str, str]:
        """Score one or more ToppFun terms and add results to adata.obs via scanpy.tl.score_genes.

        This expects enrichment results to already be present in ``adata.uns[uns_key]`` as a DataFrame.
        Returns a mapping of ``term -> score column name``.
        """
        import scanpy as sc

        if not hasattr(adata, "uns"):
            raise ValueError("Input must be an AnnData-like object with .uns")
        if not hasattr(adata, "obs"):
            raise ValueError("Input must be an AnnData-like object with .obs")

        enrichment_df = adata.uns.get(uns_key)
        if enrichment_df is None:
            raise ValueError(f"No enrichment results found in adata.uns['{uns_key}']")
        if not isinstance(enrichment_df, pd.DataFrame):
            raise ValueError(f"adata.uns['{uns_key}'] must be a pandas DataFrame")

        if term_col not in enrichment_df.columns:
            raise ValueError(f"Column '{term_col}' not found in adata.uns['{uns_key}']")
        if genes_col not in enrichment_df.columns:
            raise ValueError(f"Column '{genes_col}' not found in adata.uns['{uns_key}']")

        term_list = [terms] if isinstance(terms, str) else [str(term) for term in terms]
        term_to_score_name: Dict[str, str] = {}

        term_series = enrichment_df[term_col].astype(str)
        term_series_cmp = term_series if case_sensitive else term_series.str.lower()

        for term in term_list:
            term_cmp = term if case_sensitive else term.lower()
            term_rows = enrichment_df[term_series_cmp == term_cmp]

            if term_rows.empty:
                if raise_on_missing:
                    raise ValueError(
                        f"Term '{term}' not found in adata.uns['{uns_key}']['{term_col}']"
                    )
                continue

            genes: List[str] = []
            seen = set()
            for value in term_rows[genes_col].tolist():
                for gene in self._coerce_genes_value_to_list(value):
                    if gene in seen:
                        continue
                    seen.add(gene)
                    genes.append(gene)

            if not genes:
                if raise_on_missing:
                    raise ValueError(f"No genes available for term '{term}'")
                continue

            if hasattr(adata, "var_names"):
                var_names = set(map(str, adata.var_names))
                genes = [gene for gene in genes if gene in var_names]

            if not genes:
                if raise_on_missing:
                    raise ValueError(
                        f"No valid genes for scoring term '{term}' were found in adata.var_names"
                    )
                continue

            safe_term = re.sub(r"[^0-9a-zA-Z_]+", "_", term).strip("_").lower()
            score_name = f"{score_prefix}_{safe_term}" if safe_term else score_prefix

            sc.tl.score_genes(
                adata,
                gene_list=genes,
                score_name=score_name,
                use_raw=use_raw,
                ctrl_size=ctrl_size,
                n_bins=n_bins,
                random_state=random_state,
            )
            term_to_score_name[term] = score_name

        if not term_to_score_name and raise_on_missing:
            raise ValueError("No term scores were created")

        return term_to_score_name

    def plot_term_scores_umap(self, adata, score_names: Union[str, List[str]], **kwargs):
        """Plot one or more term score columns on UMAP using scanpy.pl.umap."""
        import scanpy as sc

        if isinstance(score_names, str):
            colors = [score_names]
        else:
            colors = list(score_names)
        return sc.pl.umap(adata, color=colors, **kwargs)

    def plot_dotplot(self, enrichment_data, **kwargs):
        from .plotting import plot_dotplot

        return plot_dotplot(enrichment_data, **kwargs)

    def plot_enrichment_summary(self, enrichment_data, **kwargs):
        from .plotting import plot_enrichment_summary

        return plot_enrichment_summary(enrichment_data, **kwargs)

    def plot_term_network(self, enrichment_data, **kwargs):
        from .plotting import plot_term_network

        return plot_term_network(enrichment_data, **kwargs)


ToppGeneAPI = ToppFunAPI


def gene_lookup(genes: Union[List[str], pd.DataFrame, Any], **kwargs) -> Dict[str, Any]:
    return ToppFunAPI().gene_lookup(genes, **kwargs)


def lookup_genes(genes: Union[List[str], pd.DataFrame, Any], **kwargs) -> Dict[str, Any]:
    return gene_lookup(genes, **kwargs)


def toppFun(
    genes: Union[List[str], pd.DataFrame, Any],
    return_json: bool = False,
    key_added: Optional[str] = "toppFun_results",
    **kwargs,
) -> Union[Dict[str, Any], pd.DataFrame]:
    return ToppFunAPI().toppFun(genes, return_json=return_json, key_added=key_added, **kwargs)


def toppfun(
    genes: Union[List[str], pd.DataFrame, Any],
    return_json: bool = False,
    key_added: Optional[str] = "toppFun_results",
    **kwargs,
) -> Union[Dict[str, Any], pd.DataFrame]:
    """Lowercase alias for toppFun."""
    return toppFun(genes, return_json=return_json, key_added=key_added, **kwargs)


def enrich_genes(genes: Union[List[str], pd.DataFrame, Any], **kwargs) -> Dict[str, Any]:
    return toppFun(genes, return_json=True, key_added=None, **kwargs)


def enrich_to_dataframe(genes: Union[List[str], pd.DataFrame, Any], **kwargs) -> pd.DataFrame:
    return ToppFunAPI().enrich_to_dataframe(genes, **kwargs)


def score_terms(
    adata,
    terms: Union[str, List[str]],
    uns_key: str = "toppFun_results",
    term_col: str = "Name",
    genes_col: str = "Genes",
    score_prefix: str = "toppfun_score",
    case_sensitive: bool = False,
    raise_on_missing: bool = True,
    use_raw: Optional[bool] = None,
    ctrl_size: int = 50,
    n_bins: int = 25,
    random_state: int = 0,
) -> Dict[str, str]:
    return ToppFunAPI().score_terms(
        adata,
        terms,
        uns_key=uns_key,
        term_col=term_col,
        genes_col=genes_col,
        score_prefix=score_prefix,
        case_sensitive=case_sensitive,
        raise_on_missing=raise_on_missing,
        use_raw=use_raw,
        ctrl_size=ctrl_size,
        n_bins=n_bins,
        random_state=random_state,
    )


def plot_term_scores_umap(adata, score_names: Union[str, List[str]], **kwargs):
    return ToppFunAPI().plot_term_scores_umap(adata, score_names, **kwargs)
