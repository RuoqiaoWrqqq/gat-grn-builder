#!/usr/bin/env python3
"""
GRN Agent: End-to-end Gene Regulatory Network analysis pipeline
DE genes → Reactome/Harmonizome pathway matching → BioBERT annotation → GRN network
"""

import argparse
import sys
from pathlib import Path

import networkx as nx
import pandas as pd
import requests

SCRIPT_DIR    = Path(__file__).parent
REACTOME_DATA = SCRIPT_DIR.parent / "data" / "reactome"
DEFAULT_CATEGORIES = ["Signal Transduction", "Metabolism", "Immune System", "Hemostasis"]
DEFAULT_SPECIES_FILTER = "Human Immunodeficiency Virus"
DEFAULT_GMT          = REACTOME_DATA / "Reactome_human.gmt"
DEFAULT_PATHWAY_DATA = REACTOME_DATA / "Reactome_pathway_hierarchy_input.csv"
DEFAULT_SPECIES_DATA = REACTOME_DATA / "Reactome_species.csv"
DEFAULT_BIOBERT_CACHE = REACTOME_DATA / "Reactome_Pathway_Filled_BioBERT.csv"


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_args():
    parser = argparse.ArgumentParser(
        description="GRN Agent: DE genes → GRN network via Reactome + BioBERT",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--de-genes", "-d", required=True,
                        help="DE genes file (one gene per line, or CSV with a gene column)")
    parser.add_argument("--harmonizome-diseases", nargs="+", default=["Atherosclerosis"],
                        help="Disease name(s) for Harmonizome query (one or more)")
    parser.add_argument("--species-filter", default=DEFAULT_SPECIES_FILTER,
                        help="Species to include from Reactome species CSV")
    parser.add_argument("--categories", nargs="+", default=DEFAULT_CATEGORIES,
                        help="Reactome top-level pathway categories to include")
    parser.add_argument("--gmt-file", default=str(DEFAULT_GMT),
                        help="Reactome GMT file")
    parser.add_argument("--pathway-data", default=str(DEFAULT_PATHWAY_DATA),
                        help="Reactome pathway hierarchy CSV")
    parser.add_argument("--species-data", default=str(DEFAULT_SPECIES_DATA),
                        help="Reactome species CSV")
    parser.add_argument("--output-dir", "-o", default="./grn_output",
                        help="Output directory")
    parser.add_argument("--skip-biobert", action="store_true",
                        help="Skip BioBERT step (use cached predictions if available)")
    parser.add_argument("--biobert-cache", default=str(DEFAULT_BIOBERT_CACHE),
                        help="Path for caching BioBERT predictions")
    parser.add_argument("--min-genes", type=int, default=1,
                        help="Minimum gene count per pathway")
    parser.add_argument("--max-genes", type=int, default=10000,
                        help="Maximum gene count per pathway")
    return parser.parse_args()


# ---------------------------------------------------------------------------
# Data loading helpers
# ---------------------------------------------------------------------------

def load_de_genes(filepath: str) -> set:
    path = Path(filepath)
    if path.suffix.lower() == ".csv":
        df = pd.read_csv(filepath)
        for col in ("Gene", "gene", "V1", "symbol", "gene_name", "GeneSymbol"):
            if col in df.columns:
                return set(df[col].dropna().str.strip())
        return set(df.iloc[:, 0].dropna().str.strip())
    with open(filepath) as fh:
        return {line.strip() for line in fh if line.strip()}


def parse_gmt(gmt_file: str) -> dict:
    """Return {pathway_name: set[gene]}."""
    pathways = {}
    with open(gmt_file) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            pathways[parts[0]] = set(parts[2:])
    return pathways


def load_pathway_hierarchy(pathway_csv: str, cache_csv: str, skip_biobert: bool) -> pd.DataFrame:
    """
    Load full pathway hierarchy with top-level annotations.
    Merges the Input CSV (known rows) with BioBERT predictions (unknown rows).
    The saved cache only contains unknown rows due to a bug in the original notebook,
    so we always reconstruct from the Input CSV + predictions.
    """
    input_df = pd.read_csv(pathway_csv, index_col=0)
    cache = Path(cache_csv)

    if cache.exists() and skip_biobert:
        print(f"  Using cached BioBERT predictions: {cache}")
        pred_df = pd.read_csv(cache_csv)
        return _merge_predictions(input_df, pred_df)

    if cache.exists():
        print(f"  Found cached predictions ({cache.name}); merging with input data.")
        pred_df = pd.read_csv(cache_csv)
        return _merge_predictions(input_df, pred_df)

    print("  Running BioBERT to fill missing annotations...")
    return run_biobert(input_df, cache_csv)


def _merge_predictions(input_df: pd.DataFrame, pred_df: pd.DataFrame) -> pd.DataFrame:
    """
    Merge known pathway annotations (from input_df) with BioBERT predictions.
    BioBERT cache contains unknown rows with a 'predicted_top_level_pathway_name' column.
    We use that as the effective top_level_pathway_name for unknowns.
    """
    known = input_df[input_df["top_level_pathway_name"].notna()].copy()

    # Fill unknown rows from predictions
    if "predicted_top_level_pathway_name" in pred_df.columns:
        pred_df = pred_df.copy()
        pred_df["top_level_pathway_name"] = pred_df["predicted_top_level_pathway_name"]
        unknown_filled = pred_df[["pathway_name", "top_level_pathway_name",
                                  "similarity_score"]].copy()
        unknown_filled["predicted"] = True
    else:
        unknown_filled = pred_df.copy()

    merged = pd.concat([known, unknown_filled], ignore_index=True)
    total = len(merged)
    annotated = merged["top_level_pathway_name"].notna().sum()
    print(f"  {annotated}/{total} pathways with top-level annotation")
    return merged


# ---------------------------------------------------------------------------
# BioBERT prediction
# ---------------------------------------------------------------------------

def run_biobert(pathway_df: pd.DataFrame, cache_path: str) -> pd.DataFrame:
    try:
        import torch
        from sentence_transformers import SentenceTransformer, util as st_util
    except ImportError:
        print("  Warning: sentence-transformers not installed — skipping BioBERT step.")
        print("  Install with: pip install sentence-transformers torch")
        return pathway_df

    known = pathway_df[pathway_df["top_level_pathway_name"].notna()].reset_index(drop=True)
    unknown = pathway_df[pathway_df["top_level_pathway_name"].isna()].reset_index(drop=True)

    if unknown.empty:
        print(f"  All {len(pathway_df)} pathways already annotated.")
        return pathway_df

    print(f"  Known: {len(known)} | To predict: {len(unknown)}")
    model = SentenceTransformer("pritamdeka/BioBERT-mnli-snli-scinli-scitail-mednli-stsb")

    known_emb = model.encode(known["pathway_name"].tolist(), convert_to_tensor=True, show_progress_bar=True)
    unk_emb = model.encode(unknown["pathway_name"].tolist(), convert_to_tensor=True, show_progress_bar=True)

    scores = st_util.cos_sim(unk_emb, known_emb)
    best_idx = torch.argmax(scores, dim=1).cpu().numpy()
    best_scores = torch.max(scores, dim=1).values.cpu().numpy()

    unknown = unknown.copy()
    unknown["top_level_pathway_name"] = [known.loc[i, "top_level_pathway_name"] for i in best_idx]
    unknown["top_level_pathway_ID"] = [known.loc[i, "top_level_pathway_ID"] for i in best_idx]
    unknown["similarity_score"] = best_scores
    unknown["predicted"] = True

    filled = pd.concat([known, unknown], ignore_index=True)
    filled.to_csv(cache_path, index=False)
    print(f"  Saved predictions → {cache_path}")
    return filled


# ---------------------------------------------------------------------------
# Harmonizome query
# ---------------------------------------------------------------------------

HARMONIZOME_DATASET = "CTD+Gene-Disease+Associations"

def query_harmonizome(disease: str, dataset: str = HARMONIZOME_DATASET) -> tuple[set, str]:
    """Return (gene_set, url_used)."""
    url = (
        f"https://maayanlab.cloud/Harmonizome/api/1.0/gene_set/"
        f"{disease.replace(' ', '+')}/{dataset}"
    )
    try:
        resp = requests.get(url, timeout=30)
        resp.raise_for_status()
        data = resp.json()
        genes = {a["gene"]["symbol"] for a in data.get("associations", [])}
        return genes, url
    except requests.RequestException as exc:
        print(f"  Warning: Harmonizome query failed: {exc}")
        return set(), url


# ---------------------------------------------------------------------------
# Network builder
# ---------------------------------------------------------------------------

def build_network(de_genes: set, reactome_genes: set, harmonizome_genes: set,
                  pathway_gene_sets: dict) -> nx.Graph:
    merged = de_genes | reactome_genes | harmonizome_genes
    G = nx.Graph()

    for gene in merged:
        G.add_node(gene, type="gene",
                   in_DE=str(gene in de_genes),
                   in_reactome=str(gene in reactome_genes),
                   in_harmonizome=str(gene in harmonizome_genes))

    for pathway, genes in pathway_gene_sets.items():
        members = genes & merged
        if members:
            G.add_node(pathway, type="pathway")
            for gene in members:
                G.add_edge(gene, pathway)

    return G, merged


# ---------------------------------------------------------------------------
# Main pipeline
# ---------------------------------------------------------------------------

def main():
    args = parse_args()
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    print("=" * 60)
    print("GRN Agent — End-to-end GRN Analysis")
    print("=" * 60)

    # Step 1: DE genes
    print(f"\n[1] Loading DE genes: {args.de_genes}")
    de_genes = load_de_genes(args.de_genes)
    print(f"    {len(de_genes)} unique DE genes")

    # Step 2: Reactome pathway hierarchy + BioBERT fill
    print(f"\n[2] Reactome pathway hierarchy")
    pathway_df = load_pathway_hierarchy(
        args.pathway_data, args.biobert_cache, args.skip_biobert
    )

    # Step 3: Species-specific pathways (e.g. HIV)
    print(f"\n[3] Species-level pathways (filter: {args.species_filter})")
    species_df = pd.read_csv(args.species_data, index_col=0)
    species_pathways = set(
        species_df[species_df["species"] == args.species_filter]["pathway_name"]
    )
    print(f"    {len(species_pathways)} pathways")
    for p in sorted(species_pathways)[:5]:
        print(f"      · {p}")
    if len(species_pathways) > 5:
        print(f"      ... and {len(species_pathways) - 5} more")

    # Step 4: Filter hierarchy by categories + parse GMT per category
    print(f"\n[4] Selecting pathways from GMT by category")
    print(f"    GMT file: {Path(args.gmt_file).name}")
    all_gmt = parse_gmt(args.gmt_file)

    category_pathway_map = {}   # category → list of pathway names in GMT
    category_gene_map = {}      # category → set of genes
    pathway_category = {}       # pathway_name → category (for later tagging)

    for cat in args.categories:
        cat_pathways = set(
            pathway_df[pathway_df["top_level_pathway_name"] == cat]["pathway_name"]
        )
        in_gmt = {
            name: genes for name, genes in all_gmt.items()
            if name in cat_pathways and args.min_genes <= len(genes) <= args.max_genes
        }
        cat_genes = {g for gs in in_gmt.values() for g in gs}
        category_pathway_map[cat] = in_gmt
        category_gene_map[cat] = cat_genes
        for p in in_gmt:
            pathway_category[p] = cat
        print(f"\n    [{cat}]")
        print(f"      pathways in hierarchy : {len(cat_pathways)}")
        print(f"      pathways found in GMT : {len(in_gmt)}")
        print(f"      unique genes          : {len(cat_genes)}")
        for p in sorted(in_gmt)[:3]:
            print(f"        · {p}  ({len(in_gmt[p])} genes)")
        if len(in_gmt) > 3:
            print(f"        ... and {len(in_gmt) - 3} more pathways")

    # Species pathways from GMT
    species_in_gmt = {
        name: genes for name, genes in all_gmt.items()
        if name in species_pathways and args.min_genes <= len(genes) <= args.max_genes
    }
    species_genes_from_gmt = {g for gs in species_in_gmt.values() for g in gs}
    for p in species_in_gmt:
        pathway_category[p] = args.species_filter
    print(f"\n    [{args.species_filter}]")
    print(f"      pathways found in GMT : {len(species_in_gmt)}")
    print(f"      unique genes          : {len(species_genes_from_gmt)}")

    # Combine all selected pathway → gene sets
    selected = {}
    for in_gmt in category_pathway_map.values():
        selected.update(in_gmt)
    selected.update(species_in_gmt)
    reactome_genes = {g for gs in selected.values() for g in gs}

    print(f"\n    Total pathways selected : {len(selected)}")
    print(f"    Total unique genes      : {len(reactome_genes)}")

    # Step 5: Harmonizome
    print(f"\n[5] Querying Harmonizome API")
    print(f"    Diseases : {', '.join(args.harmonizome_diseases)}")
    print(f"    Dataset  : {HARMONIZOME_DATASET}")
    harmonizome_genes = set()
    for disease in args.harmonizome_diseases:
        genes, url = query_harmonizome(disease)
        print(f"    [{disease}] URL: {url}")
        print(f"    [{disease}] Genes returned: {len(genes)}")
        harmonizome_genes |= genes
    print(f"    Total Harmonizome genes (union) : {len(harmonizome_genes)}")
    sample = sorted(harmonizome_genes)[:8]
    print(f"    Sample   : {', '.join(sample)}{' ...' if len(harmonizome_genes) > 8 else ''}")

    # Step 6: Merge & stats
    print("\n[6] Merging gene sets")
    all_merged = de_genes | reactome_genes | harmonizome_genes
    de_only   = de_genes - reactome_genes - harmonizome_genes
    rxn_only  = reactome_genes - de_genes - harmonizome_genes
    harm_only = harmonizome_genes - de_genes - reactome_genes
    de_rxn    = (de_genes & reactome_genes) - harmonizome_genes
    de_harm   = (de_genes & harmonizome_genes) - reactome_genes
    rxn_harm  = (reactome_genes & harmonizome_genes) - de_genes
    all_three = de_genes & reactome_genes & harmonizome_genes

    print(f"    DE genes          : {len(de_genes)}")
    print(f"    Reactome genes    : {len(reactome_genes)}")
    print(f"    Harmonizome genes : {len(harmonizome_genes)}")
    print(f"    ─────────────────────────────")
    print(f"    Merged (unique)   : {len(all_merged)}")
    print(f"    DE only           : {len(de_only)}")
    print(f"    Reactome only     : {len(rxn_only)}")
    print(f"    Harmonizome only  : {len(harm_only)}")
    print(f"    DE ∩ Reactome     : {len(de_rxn)}")
    print(f"    DE ∩ Harmonizome  : {len(de_harm)}")
    print(f"    Reactome ∩ Harm.  : {len(rxn_harm)}")
    print(f"    All three         : {len(all_three)}")

    # Step 7: Save outputs
    print(f"\n[7] Saving outputs → {out}")

    sorted_genes = sorted(all_merged)
    gene_df = pd.DataFrame({
        "gene": sorted_genes,
        "in_DE": [g in de_genes for g in sorted_genes],
        "in_reactome": [g in reactome_genes for g in sorted_genes],
        "in_harmonizome": [g in harmonizome_genes for g in sorted_genes],
    })
    gene_df.to_csv(out / "merged_gene_list.csv", index=False)
    (out / "merged_genes.txt").write_text("\n".join(sorted_genes))

    # Pathway detail table
    pathway_rows = []
    for name, genes in selected.items():
        de_hit = genes & de_genes
        pathway_rows.append({
            "pathway": name,
            "category": pathway_category.get(name, ""),
            "total_genes": len(genes),
            "DE_overlap": len(de_hit),
            "DE_genes_in_pathway": ";".join(sorted(de_hit)) if de_hit else "",
        })
    pathway_df_out = pd.DataFrame(pathway_rows).sort_values(
        ["category", "DE_overlap"], ascending=[True, False]
    )
    pathway_df_out.to_csv(out / "pathway_selection_detail.csv", index=False)

    G, _ = build_network(de_genes, reactome_genes, harmonizome_genes, selected)
    nx.write_graphml(G, str(out / "GRN_network.graphml"))

    print(f"    merged_gene_list.csv         ({len(sorted_genes)} genes)")
    print(f"    merged_genes.txt")
    print(f"    pathway_selection_detail.csv ({len(selected)} pathways)")
    print(f"    GRN_network.graphml          ({G.number_of_nodes()} nodes, {G.number_of_edges()} edges)")

    # ── Final Summary ──────────────────────────────────────────────
    print("\n" + "=" * 60)
    print("SUMMARY")
    print("=" * 60)
    print(f"  Input DE genes        : {len(de_genes)}")
    print(f"  Reactome GMT file     : {Path(args.gmt_file).name}")
    print(f"  Categories selected   : {', '.join(args.categories)}")
    print(f"  Species filter        : {args.species_filter}")
    print()
    print("  Pathway selection (GMT):")
    for cat in args.categories:
        in_gmt = category_pathway_map[cat]
        n_genes = len(category_gene_map[cat])
        de_hit = de_genes & category_gene_map[cat]
        print(f"    {cat:<32} {len(in_gmt):>4} pathways  {n_genes:>5} genes  "
              f"DE overlap: {len(de_hit)}")
    de_sp = de_genes & species_genes_from_gmt
    print(f"    {args.species_filter:<32} {len(species_in_gmt):>4} pathways  "
          f"{len(species_genes_from_gmt):>5} genes  DE overlap: {len(de_sp)}")
    print()
    print(f"  Harmonizome ({', '.join(args.harmonizome_diseases)}):")
    print(f"    Dataset : {HARMONIZOME_DATASET}")
    print(f"    Genes   : {len(harmonizome_genes)}")
    print(f"    DE overlap : {len(de_genes & harmonizome_genes)}")
    print()
    print("  Gene set overlap:")
    print(f"    Total merged (unique) : {len(all_merged)}")
    print(f"    DE only               : {len(de_only)}")
    print(f"    Reactome only         : {len(rxn_only)}")
    print(f"    Harmonizome only      : {len(harm_only)}")
    print(f"    DE ∩ Reactome         : {len(de_rxn)}")
    print(f"    DE ∩ Harmonizome      : {len(de_harm)}")
    print(f"    Reactome ∩ Harmonizome: {len(rxn_harm)}")
    print(f"    All three             : {len(all_three)}")
    print()
    print("  Output files:")
    print(f"    {out}/")
    print(f"    ├── merged_gene_list.csv         ({len(sorted_genes)} genes, with source flags)")
    print(f"    ├── merged_genes.txt             (plain list)")
    print(f"    ├── pathway_selection_detail.csv ({len(selected)} pathways, DE overlap per pathway)")
    print(f"    └── GRN_network.graphml          ({G.number_of_nodes()} nodes, {G.number_of_edges()} edges)")
    print("=" * 60)


if __name__ == "__main__":
    main()
