from typing import Dict, Optional, Union

import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
import warnings


def parse_enrichment_to_dataframe(enrichment_dict: Dict) -> pd.DataFrame:
    try:
        annotations = enrichment_dict.get("Annotations") or []
        rows = []
        for annotation in annotations:
            rows.append(
                {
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
        return pd.DataFrame(rows)
    except Exception as exc:
        warnings.warn(f"Could not parse enrichment results: {exc}")
        return pd.DataFrame()


def plot_dotplot(
    enrichment_data: Union[Dict, pd.DataFrame],
    category: str = "GeneOntologyMolecularFunction",
    n_terms: int = 10,
    figsize: tuple = (8, 6),
    color_col: str = "neg_log10_padj",
    size_col: str = "gene_ratio",
    group: Optional[str] = None,
    title: Optional[str] = None,
    save_path: Optional[str] = None,
    **kwargs,
) -> plt.Figure:
    if isinstance(enrichment_data, dict):
        df = parse_enrichment_to_dataframe(enrichment_data)
    else:
        df = enrichment_data.copy()

    if df.empty:
        warnings.warn("No enrichment data available for plotting.")
        fig, ax = plt.subplots(figsize=figsize)
        ax.text(0.5, 0.5, "No enrichment data available", ha="center", va="center", transform=ax.transAxes)
        return fig

    if "Category" in df.columns:
        category_df = df[df["Category"] == category].copy()
        if category_df.empty:
            available_categories = df["Category"].unique()
            warnings.warn(
                f"No data found for category '{category}'. Available categories: {available_categories}"
            )
            category_df = df.copy()
    else:
        category_df = df.copy()

    if group is not None and "Group" in category_df.columns:
        group_df = category_df[category_df["Group"] == group].copy()
        if group_df.empty:
            available_groups = category_df["Group"].unique()
            warnings.warn(f"No data found for group '{group}'. Available groups: {available_groups}")
            group_df = category_df.copy()
        category_df = group_df

    qval_col = "QValueFDRBH" if "QValueFDRBH" in category_df.columns else "QValueBH"
    if qval_col in category_df.columns and "neg_log10_padj" not in category_df.columns:
        qvals = pd.to_numeric(category_df[qval_col], errors="coerce").replace(0, 1e-300)
        category_df["neg_log10_padj"] = -np.log10(qvals)

    if "Genes" in category_df.columns and "TotalGenes" in category_df.columns and "gene_ratio" not in category_df.columns:
        def calculate_gene_ratio(row):
            genes = row["Genes"]
            total_genes = row["TotalGenes"]
            if isinstance(genes, list) and total_genes > 0:
                return len(genes) / total_genes
            return 0

        category_df["gene_ratio"] = category_df.apply(calculate_gene_ratio, axis=1)

    if "neg_log10_padj" in category_df.columns:
        category_df = category_df.sort_values("neg_log10_padj", ascending=False)
    elif "PValue" in category_df.columns:
        pvals = pd.to_numeric(category_df["PValue"], errors="coerce").replace(0, 1e-300)
        category_df["neg_log10_padj"] = -np.log10(pvals)
        category_df = category_df.sort_values("neg_log10_padj", ascending=False)

    plot_df = category_df.head(n_terms).copy()
    if "gene_ratio" in plot_df.columns:
        plot_df = plot_df.sort_values("gene_ratio", ascending=True)

    fig, ax = plt.subplots(figsize=figsize)
    y_pos = np.arange(len(plot_df))
    x_values = plot_df["gene_ratio"].values if "gene_ratio" in plot_df.columns else np.ones(len(plot_df))
    colors = plot_df[color_col].values if color_col in plot_df.columns else np.ones(len(plot_df))
    sizes = plot_df[size_col].values * 300 if size_col in plot_df.columns else np.full(len(plot_df), 75)

    scatter_kwargs = {"c": colors, "s": sizes, "alpha": 0.7}
    scatter_kwargs.update(kwargs)

    for index, x_val in enumerate(x_values):
        ax.plot([0, x_val], [y_pos[index], y_pos[index]], "k-", alpha=0.3, linewidth=0.8, zorder=1)

    scatter = ax.scatter(x_values, y_pos, zorder=2, **scatter_kwargs)

    if "Name" in plot_df.columns:
        labels = plot_df["Name"].apply(lambda x: x[:50] + "..." if len(str(x)) > 50 else str(x))
        ax.set_yticks(y_pos)
        ax.set_yticklabels(labels)

    ax.set_xlabel("Gene Ratio" if "gene_ratio" in plot_df.columns else "Terms")
    ax.set_ylabel("Terms")
    ax.set_title(title or f"Enrichment Analysis - {category}", fontsize=14, fontweight="bold")

    if color_col in plot_df.columns and len(plot_df[color_col].dropna()) > 0:
        try:
            cbar = plt.colorbar(scatter, ax=ax)
            cbar.set_label("-log10(Adjusted P-value)", rotation=270, labelpad=15)
        except Exception:
            pass

    plt.tight_layout()
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        print(f"Plot saved to {save_path}")
    return fig


def plot_enrichment_summary(
    enrichment_data: Union[Dict, pd.DataFrame],
    top_categories: int = 5,
    figsize: tuple = (12, 8),
    save_path: Optional[str] = None,
) -> plt.Figure:
    if isinstance(enrichment_data, dict):
        df = parse_enrichment_to_dataframe(enrichment_data)
    else:
        df = enrichment_data.copy()

    if df.empty:
        warnings.warn("No enrichment data available for plotting.")
        fig, ax = plt.subplots(figsize=figsize)
        ax.text(0.5, 0.5, "No enrichment data available", ha="center", va="center", transform=ax.transAxes)
        return fig

    if "Category" not in df.columns:
        warnings.warn("No category information available for summary plot.")
        fig, ax = plt.subplots(figsize=figsize)
        ax.text(0.5, 0.5, "No category data available", ha="center", va="center", transform=ax.transAxes)
        return fig

    category_counts = df["Category"].value_counts().head(top_categories)
    fig, ax = plt.subplots(figsize=figsize)
    bars = ax.bar(range(len(category_counts)), category_counts.values)
    ax.set_xticks(range(len(category_counts)))
    ax.set_xticklabels(category_counts.index, rotation=45, ha="right")
    ax.set_ylabel("Number of Enriched Terms")
    ax.set_title("Enrichment Summary by Category", fontsize=14, fontweight="bold")

    for bar in bars:
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width() / 2.0, height + 0.1, f"{int(height)}", ha="center", va="bottom")

    plt.tight_layout()
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        print(f"Summary plot saved to {save_path}")
    return fig


def plot_term_network(
    enrichment_data: Union[Dict, pd.DataFrame],
    category: str = "GeneOntologyBiologicalProcess",
    min_groups: int = 2,
    max_terms: int = 20,
    layout: str = "spring",
    figsize: tuple = (12, 10),
    node_color: str = "skyblue",
    edge_threshold: int = 2,
    title: Optional[str] = None,
    save_path: Optional[str] = None,
    **kwargs,
) -> plt.Figure:
    if isinstance(enrichment_data, dict):
        df = parse_enrichment_to_dataframe(enrichment_data)
    else:
        df = enrichment_data.copy()

    if "Group" not in df.columns:
        warnings.warn("No 'Group' column found. This visualization is designed for multi-group data.")
        fig, ax = plt.subplots(figsize=figsize)
        ax.text(
            0.5,
            0.5,
            "Multi-group data required\nUse enrich_to_dataframe() without group parameter",
            ha="center",
            va="center",
            transform=ax.transAxes,
        )
        return fig

    if "Category" in df.columns:
        category_df = df[df["Category"] == category].copy()
        if category_df.empty:
            available_categories = df["Category"].unique()
            warnings.warn(f"No data found for category '{category}'. Available: {available_categories}")
            category_df = df.copy()
    else:
        category_df = df.copy()

    if category_df.empty:
        warnings.warn("No enrichment data available for network plotting.")
        fig, ax = plt.subplots(figsize=figsize)
        ax.text(0.5, 0.5, "No enrichment data available", ha="center", va="center", transform=ax.transAxes)
        return fig

    term_group_counts = (
        category_df.groupby(["ID", "Name"])
        .agg(
            {
                "Group": "nunique",
                "Genes": lambda x: list(x.iloc[0]) if len(x) > 0 and x.iloc[0] is not None else [],
                "PValue": "min",
                "QValueBH": "min",
            }
        )
        .reset_index()
    )
    term_group_counts.rename(columns={"Group": "GroupCount"}, inplace=True)
    filtered_terms = term_group_counts[term_group_counts["GroupCount"] >= min_groups].copy()

    if filtered_terms.empty:
        warnings.warn(f"No terms appear in >= {min_groups} groups.")
        fig, ax = plt.subplots(figsize=figsize)
        ax.text(0.5, 0.5, f"No terms appear in ≥ {min_groups} groups", ha="center", va="center", transform=ax.transAxes)
        return fig

    filtered_terms = filtered_terms.sort_values(["GroupCount", "QValueBH"], ascending=[False, True]).head(max_terms)

    graph = nx.Graph()
    for _, row in filtered_terms.iterrows():
        term_id = row["ID"]
        term_name = row["Name"]
        display_name = term_name[:30] + "..." if len(term_name) > 30 else term_name
        genes = row["Genes"] if isinstance(row["Genes"], list) else []
        graph.add_node(
            term_id,
            name=term_name,
            display_name=display_name,
            group_count=row["GroupCount"],
            genes=set(genes),
            pvalue=row["PValue"],
            qvalue=row["QValueBH"],
        )

    term_ids = list(filtered_terms["ID"])
    for index, term1 in enumerate(term_ids):
        for term2 in term_ids[index + 1 :]:
            overlap = len(graph.nodes[term1]["genes"] & graph.nodes[term2]["genes"])
            if overlap >= edge_threshold:
                graph.add_edge(term1, term2, weight=overlap, overlap=overlap)

    fig, ax = plt.subplots(figsize=figsize)
    if len(graph.nodes()) == 0:
        ax.text(0.5, 0.5, "No terms to display", ha="center", va="center", transform=ax.transAxes)
        return fig

    if layout == "spring":
        pos = nx.spring_layout(graph, k=2, iterations=50) if len(graph.edges()) > 0 else nx.spring_layout(graph, k=3)
    elif layout == "circular":
        pos = nx.circular_layout(graph)
    elif layout == "kamada_kawai":
        pos = nx.kamada_kawai_layout(graph) if len(graph.nodes()) > 2 else nx.circular_layout(graph)
    elif layout == "shell":
        pos = nx.shell_layout(graph)
    else:
        warnings.warn(f"Unknown layout '{layout}', using spring layout.")
        pos = nx.spring_layout(graph, k=2, iterations=50)

    node_sizes = [graph.nodes[node]["group_count"] * 300 for node in graph.nodes()]
    node_labels = {node: graph.nodes[node]["display_name"] for node in graph.nodes()}

    if len(graph.edges()) > 0:
        edge_weights = [graph[u][v]["weight"] for u, v in graph.edges()]
        max_weight = max(edge_weights) if edge_weights else 1
        edge_widths = [max(1, 4 * (weight / max_weight)) for weight in edge_weights]
        nx.draw_networkx_edges(graph, pos, width=edge_widths, alpha=0.6, edge_color="gray", ax=ax)

    draw_kwargs = {"node_size": node_sizes, "node_color": node_color, "alpha": 0.8}
    draw_kwargs.update(kwargs)
    nx.draw_networkx_nodes(graph, pos, ax=ax, **draw_kwargs)
    nx.draw_networkx_labels(graph, pos, labels=node_labels, ax=ax, font_size=8, font_weight="bold")

    ax.set_title(
        title or f"Term Network: {category}\n({len(graph.nodes())} terms, min {min_groups} groups)",
        fontsize=14,
        fontweight="bold",
        pad=20,
    )
    ax.set_axis_off()
    ax.text(
        0.02,
        0.98,
        f"Node size ∝ # groups\nEdge width ∝ shared genes\n(threshold: {edge_threshold} genes)",
        transform=ax.transAxes,
        verticalalignment="top",
        fontsize=10,
        bbox=dict(boxstyle="round", facecolor="wheat", alpha=0.8),
    )
    ax.text(
        0.02,
        0.02,
        f"Groups: {category_df['Group'].nunique()}\nTotal terms: {len(category_df)}\nDisplayed: {len(graph.nodes())}",
        transform=ax.transAxes,
        verticalalignment="bottom",
        fontsize=9,
        bbox=dict(boxstyle="round", facecolor="lightgray", alpha=0.7),
    )

    plt.tight_layout()
    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches="tight")
        print(f"Term network plot saved to {save_path}")
    return fig
