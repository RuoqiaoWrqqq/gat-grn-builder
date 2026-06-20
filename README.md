# GRN Analysis — Reactome + BioBERT + Harmonizome

An end-to-end pipeline for building Gene Regulatory Networks (GRN) from differentially expressed (DE) genes using Reactome pathways, BioBERT-predicted pathway annotations, and the Harmonizome disease gene database.

---

## Repository Structure

```
GRN/
├── shiny_app/                      # Interactive R Shiny dashboard (main tool)
│   └── app.R                      # Run: shiny::runApp("shiny_app/")
│
├── pipeline/                       # Command-line pipeline tools
│   ├── grn_agent.py               # Python CLI: DE genes → GRN network (end-to-end)
│   ├── Get_genes_Reactome_Harmonizome.R  # R script: early prototype of gene retrieval
│   └── requirements.txt           # Python dependencies
│
├── notebooks/                      # Analysis notebooks
│   ├── BioBERT_pathway_annotation.ipynb  # Predict Reactome top-level pathway categories using BioBERT
│   ├── network_visualization.ipynb       # Network visualization exploration
│   └── network_import.py                 # NetworkX helper for importing networks
│
├── data/
│   ├── reactome/                   # Reactome pathway reference files
│   │   ├── Reactome_human.gmt                          # Human gene sets (GMT format, ~14k pathways)
│   │   ├── Reactome_pathway_hierarchy_input.csv        # Known pathway → top-level category mapping
│   │   ├── Reactome_pathway_hierarchy_output.csv       # Hierarchy after known-category assignment
│   │   ├── Reactome_Pathway_Filled_BioBERT.csv         # BioBERT-predicted categories for unknown pathways
│   │   ├── Reactome_Pathways_hierarchy_relationship.csv        # Pathway parent-child relationships
│   │   ├── Reactome_Pathways_hierarchy_relationship_update.csv # Updated hierarchy relationships
│   │   ├── Reactome_pathway_network.graphml            # Reactome pathway network graph
│   │   ├── Reactome_Complex_2_Pathway_human.csv        # Complex-to-pathway mapping
│   │   ├── Reactome_species.csv                        # Species-specific pathway list (e.g., HIV)
│   │   └── Reactome_species_codes.csv                  # Reactome species code reference
│   │
│   ├── gmt/                        # Other pathway gene set files (GMT format)
│   │   ├── Reactome_human.gmt      → see data/reactome/
│   │
│   └── example_output/             # Example outputs from running the pipeline
│       ├── GRN_network.graphml         # GRN network — import into Cytoscape
│       ├── merged_gene_list.csv        # All genes with source labels (DE / Reactome / Harmonizome)
│       ├── merged_genes.txt            # Plain gene list
│       └── pathway_selection_detail.csv  # Per-pathway DE gene overlap counts
│
└── legacy/                         # Previous Reactome Dashboard app (kept for reference)
    ├── Reactome_Dashboard/         # Not available
```

---

## Quick Start

### Option A — Shiny App (recommended)

```r
# Install dependencies (first time only)
install.packages(c("shiny", "shinydashboard", "ggplot2", "dplyr","DT", "visNetwork", "igraph", "UpSetR", "jsonlite"))

git clone https://github.com/RuoqiaoWrqqq/shiny_app.git

library(shiny)
shiny::runApp("shiny_app")
```

1. **Step 1** — Paste DE gene symbols (one per line) or upload a `.txt` file
2. **Step 2** — Select Reactome top-level categories; fine-tune individual pathways within each category
3. **Step 3** — Add one or more disease terms for live Harmonizome API queries
4. Click **Run Analysis** → explore Overview / Pathways / Genes / Network tabs
5. Download results as **Edges CSV** from the Network tab

### Option B — Python CLI Pipeline

```bash
pip install -r pipeline/requirements.txt

python pipeline/grn_agent.py \
  --de-genes pipeline/de_genes.txt \
  --categories "Signal Transduction" "Immune System" "Hemostasis" \
  --harmonizome-diseases "Atherosclerosis" \
  --output-dir data/example_output/
```

---

## Data Sources

| Data | Source |
|------|--------|
| Reactome gene sets | [Reactome.org](https://reactome.org) — GMT format |
| Pathway hierarchy annotations | Reactome pathway browser export |
| BioBERT model | `pritamdeka/BioBERT-mnli-snli-scinli-scitail-mednli-stsb` (HuggingFace) |
| Harmonizome disease genes | [Harmonizome API](https://maayanlab.cloud/Harmonizome/) — CTD Gene-Disease Associations |

---

## BioBERT Pathway Annotation

Reactome contains ~14,000 pathways but many lack a top-level category label. `notebooks/BioBERT_pathway_annotation.ipynb` uses BioBERT sentence embeddings to predict the top-level category for each unlabeled pathway via cosine similarity. Results are cached in `data/reactome/Reactome_Pathway_Filled_BioBERT.csv`.
