# RareCell-LM: Foundation-Guided Discovery of Disease-Associated Rare Cells

**RareCell-LM** is a research workflow for identifying and prioritizing low-abundance, disease-associated cell states in single-cell RNA-sequencing (scRNA-seq) data. It combines publicly available single-cell embeddings, graph-based clustering, disease-enrichment testing, donor-level validation, marker-gene ranking, and donor-level disease prediction.

The provided notebook demonstrates this analysis on **human blood cells**, comparing **COVID-19** with **normal** samples from the [CZ CELLxGENE Census](https://cellxgene.cziscience.com/census).

> **Scope of this repository:** The uploaded `RareCell-LM_Colab_Pipeline.ipynb` is the original *single-comparison demonstration* (blood: COVID-19 versus normal). It does **not**, by itself, reproduce the separate lung, colon, and breast results or the later repeated-cross-validation/permutation-test tables shown in the manuscript. Those analyses require their corresponding scripts, processed data, and configuration files. Please do not interpret the notebook's outputs as independent reproduction of those results.

## Workflow

1. Query disease and tissue metadata from CELLxGENE Census.
2. Select disease/control cells and perform balanced cell-level subsampling.
3. Retrieve raw scRNA-seq expression and attempt to load hosted single-cell embeddings.
4. Use an available embedding (in priority order: **scGPT → Geneformer → scVI → UCE**); if none can be obtained, compute a **PCA fallback**.
5. Build a k-nearest-neighbor graph, compute UMAP, and identify communities with Leiden clustering.
6. Select rare clusters and test disease enrichment with Fisher's exact test and Benjamini–Hochberg FDR correction.
7. Compute donor-level cluster proportions and compare groups with a one-sided Mann–Whitney U test.
8. Rank markers of candidate rare cells and train donor-level logistic-regression / random-forest classifiers on **cluster-abundance features**.
9. Export cluster statistics, donor-validation tables, marker lists, plots, and a processed AnnData file.

### Rare-cell prioritization

For cluster \(k\), let \(f_k\) be its fraction of all cells, \(q_k\) its FDR-adjusted enrichment *p*-value, and \(DE_k\) the log2 disease/control enrichment. The notebook computes:

\[
\mathrm{Score}(k) = -\log_{10}(q_k + 10^{-300}) \, \max(DE_k, 0) \, (1 - f_k).
\]

A candidate is selected when its frequency is **below 5%**, its adjusted enrichment *p*-value is **below 0.05**, and its disease/control log2 enrichment is **positive**. These criteria prioritize candidates; they do not establish a cell type or prove a causal disease mechanism.

## Main file

- **`RareCell-LM_Colab_Pipeline.ipynb`** — run the 22 code cells in order. If your uploaded notebook is named `RareCell-LM_Colab_Pipeline(1).ipynb`, you can rename it before placing it in the repository.

The notebook is designed for **Google Colab**. For local Jupyter execution, replace or skip the Colab-only package-install (`!pip`) and `google.colab.files.download()` cells.

## Quick start (Google Colab)

1. Upload or open `RareCell-LM_Colab_Pipeline.ipynb` in Google Colab.
2. Run **Cell 1** once to install dependencies. Restart the runtime if requested.
3. Run the remaining cells **sequentially**, without skipping variable-defining cells.
4. Review the selected disease label and embedding reported in notebook output before interpreting results.
5. Download the generated files when the last cell runs.

The installation cell uses:

```bash
pip install -U cellxgene-census scanpy anndata pandas numpy scipy scikit-learn statsmodels matplotlib seaborn leidenalg igraph
```

The notebook also relies on `IPython`, normally available in Colab. A reasonably large RAM allocation and reliable network access are recommended because expression matrices and hosted embeddings are downloaded from CELLxGENE Census.

### Important settings

The defaults are defined in the notebook:

| Parameter | Default | Meaning |
|---|---|---|
| `CENSUS_VERSION` | `"2023-12-15"` | Requested CELLxGENE Census snapshot |
| `ORGANISM` | `"homo_sapiens"` | Human data |
| `tissue_general` | `blood` | Demonstration tissue |
| `preferred_disease` | `COVID-19` | Preferred disease label |
| `control_label` | `normal` | Control label |
| `MAX_CELLS_PER_GROUP` | `7000` | Maximum sampled cells per group |
| Sampling seed | `42` | Reproducible cell subsampling within the available snapshot |
| Embedding priority | scGPT, Geneformer, scVI, UCE | First available valid hosted embedding |
| Leiden neighbors | `20` | kNN graph size |
| Leiden resolution | `1.8` | Clustering granularity |
| `rare_threshold` | `0.05` | Rare clusters occupy less than 5% of cells |
| Enrichment FDR | `0.05` | Benjamini–Hochberg adjusted threshold |
| Prediction CV | Up to `5` folds | Donor-level stratified CV when sufficient samples exist |

**Note:** The code may choose a different non-normal disease when `COVID-19` is unavailable. Check the printed `Selected disease` value. Likewise, if hosted embedding retrieval fails, the notebook explicitly **falls back to PCA**. In that case the output should **not** be reported as a foundation-model embedding experiment.

## Output files

The notebook saves outputs to the **current notebook working directory** (not automatically to an `llm_rnaseq/` or `RareCellLM_results/` folder):

| File | Description |
|---|---|
| `RareCellLM_cluster_enrichment_results.csv` | Cluster frequency, disease/control counts and proportions, odds ratios, Fisher *p*-values, FDR, log2 enrichment, and RareCell-LM score |
| `RareCellLM_donor_level_validation.csv` | Candidate cluster donor-level mean proportions and Mann–Whitney test results |
| `RareCellLM_candidate_marker_genes.csv` | Ranked marker-gene results (created when candidates exist) |
| `RareCellLM_patient_prediction_cluster_importance.csv` | Random-forest feature importance (created when prediction CV is possible) |
| `RareCellLM_rare_cluster_enrichment_scatter.png` | Cluster frequency versus disease/control log2 enrichment |
| `RareCellLM_processed_data.h5ad` | Processed AnnData with cluster labels, candidate annotations, and embedding metadata |

UMAP plots and a marker dot plot are also displayed interactively; the provided notebook does not save all of these figures automatically. Cross-validation AUROC values are **printed to the notebook output** rather than exported as a dedicated metrics CSV.

## Data availability and reproducibility

The input expression data and metadata are retrieved from **CZ CELLxGENE Census**, rather than stored in this repository. No patient-level raw data or pre-trained model weights are bundled here.

- Data portal: <https://cellxgene.cziscience.com/>
- Census documentation: <https://chanzuckerberg.github.io/cellxgene-census/>
- Snapshot requested by the notebook: **`2023-12-15`** (availability and hosted embedding coverage should be checked when running).

The run depends on the selected Census cells, accessible hosted embeddings, package versions, and clustering implementation. For a rigorous reproduction, save the **selected `soma_joinid` values**, final **embedding key**, `dataset_id` values, package versions, and sample/donor metadata with each analysis run. Some historical Census snapshots or embeddings may no longer be accessible from newer clients.

For large files such as `.h5ad` objects, prefer external data storage or Git LFS rather than committing large binary files directly to GitHub.

## Statistical and methodological cautions

- **Cell-level Fisher tests are not donor-independent.** Donor-level validation helps evaluate replication but does not eliminate all study- or batch-confounding risks.
- **Donor IDs are grouped directly in the demonstration notebook.** If identifiers are reused across source datasets, create a globally unique donor key (for example, `dataset_id + donor_id`) before donor-level analysis.
- **Clustering and candidate discovery precede prediction cross-validation.** Thus the demonstrated prediction metrics are exploratory and should not be described as fully leakage-free or external validation. Leakage-controlled evaluation requires fitting applicable data-dependent transformations and selecting candidate features strictly within training folds, with suitable held-out studies/donors.
- **Logistic-regression scaling** in the notebook is performed before cross-validation; for a strict evaluation it should be moved inside a scikit-learn `Pipeline`.
- **Donor-level prediction uses proportions of all discovered clusters** in the supplied notebook. It is not yet a candidate-only classifier, and no donor mean embedding is concatenated to the features in this implementation.
- **The notebook does not run repeated cross-validation, bootstrap CIs, Wilcoxon baseline comparisons, or permutation tests.** Those later statistical analyses belong to separate code/results and must be supplied separately if claimed in a manuscript.
- Marker results compare pooled candidate cells against other cells and are not a formal donor-aware differential-expression or pathway-enrichment analysis.
- If PCA fallback executes, its normalization occurs before the later expression-preprocessing cell; review and avoid duplicate normalization before using that path for final analyses.

## Suggested repository layout

```text
rarecell_llm/
├── README.md
├── RareCell-LM_Colab_Pipeline.ipynb
├── results/                   # optional, add exported CSVs and figures
└── data/                      # optional, metadata/manifests only
```

> If you have separate four-dataset analysis scripts, statistical-validation notebooks, and archived tables, place them in `scripts/` and `results/` and document their commands and dependencies before describing those experiments as fully reproducible from this repository.

## How to cite

If you use this workflow, please cite the associated **RareCell-LM manuscript** once its final bibliographic details become available:

> *RareCell-LM: Foundation-Guided Discovery of Disease-Associated Rare Cells.* Manuscript; full citation and DOI to be added after publication.

## Acknowledgment

This work acknowledges support from the **Women Scientist grant of the Department of Health Research (DHR), Indian Council of Medical Research (ICMR), Government of India**, as described in the associated manuscript, and the public single-cell data providers contributing to CZ CELLxGENE.

## License

**A license has not been specified in the uploaded notebook.** Add a `LICENSE` file (for example, an appropriate open-source license chosen by the copyright holders) if you intend to grant reuse or redistribution permissions. Dataset and model providers retain their own licensing and usage terms.
