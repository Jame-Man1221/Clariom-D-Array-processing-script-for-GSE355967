# Clariom D Human analysis: knockout vs control at 24 h and 48 h

`clariom_d_pipeline.py` analyses 10 Affymetrix Clariom D Human arrays: knockout (KO) and control cells at 24 h and 48 h. It runs five steps, one after another. Four are R scripts, which it writes out and runs with Rscript; the netaffx step is Python, inside the script itself.

| Step | Script | What it does |
|---|---|---|
| `gene-level` | `run_clariom_analysis.R` | Reads the CEL files, normalises them with RMA, tests one transcript cluster per Entrez gene with limma, then runs GO and KEGG enrichment and GSEA |
| `netaffx` | Python | Builds a transcript-cluster annotation from Thermo Fisher's NetAffx file for the array |
| `gene-names` | `annotation/update_gene_names.R` | Brings the cluster names up to date with current HGNC symbols and Ensembl genes |
| `rna-class` | `RNA_class_postprocessing/run_RNA_class_postprocessing.R` | Tests transcript clusters by RNA class (protein-coding, lncRNA, precursor miRNA and so on), named from the netaffx and gene-names steps |
| `entrez-only` | `RNA_class_postprocessing_entrez_only/run_RNA_class_postprocessing_entrez_only.R` | The same RNA-class test, using only the Bioconductor annotation, on every expressed cluster |

The two RNA-class steps start from the normalised data saved by the gene-level step, so the CEL files are only read once.

## What you need

- **Python 3.8 or later.** The script uses only the standard library.
- **R 4.x.** It was tested with R 4.6.2 on Windows 11.
  - Missing R packages are installed on the first run from CRAN and Bioconductor, so that run needs internet.
  - The packages go in `.clariom_R_library`, beside the results folder, so you don't need admin rights.
- **Internet on later runs too, for two steps:**
  - The gene-level step downloads KEGG pathways on every run.
  - The gene-names step downloads the HGNC tables and the current Ensembl gene file (about 150 MB) the first time. It keeps them in `annotation/reference/` and reuses them after that.
- **The 10 CEL files.** Each name must have the sample number between underscores: `16340_9_(Clariom_D_Human).CEL` is sample 9. If your files are named differently, write your own sample sheet (see the options below).
- **Thermo Fisher's NetAffx transcript-cluster file for the netaffx step:** `Clariom_D_Human.r1.na36.hg38.a1.transcript.csv`. It's free to download from Thermo Fisher with an account. Without it, run only the `gene-level` and `entrez-only` steps.

## Study design

| Samples | Group | Time point |
|---|---|---|
| 1, 2, 3 | Control | 24 h |
| 4, 5, 6 | KO | 24 h |
| 7, 8 | Control | 48 h |
| 9, 10 | KO | 48 h |

The design is set in two places, which must agree:

- `KO_SAMPLES` and `SAMPLES_24H` at the top of `clariom_d_pipeline.py`;
- a check in the gene-level R script, which expects 3, 3, 2 and 2 samples per group.

The script writes `sample_sheet.csv` from the CEL file names and prints the groups it assigned. Check them before you trust the results.

## Running it

From the folder holding the script (on Windows, `py` works in place of `python`):

```
python clariom_d_pipeline.py --cel-dir path/to/cel_files --netaffx-csv path/to/Clariom_D_Human.r1.na36.hg38.a1.transcript.csv --out-dir path/to/results
```

This runs all five steps. Each step prints its progress as it goes, and the R steps also save it in their folder as `analysis_console.log`.

Everything is made from scratch: no step reads results from an earlier run. Later steps only use what earlier steps of the same run made.

Before anything runs, the script checks that the files each chosen step needs exist, so a missing file can't stop the run partway through.

To run only some steps, use `--steps`. For example, to run without the NetAffx file, or to redo the naming and RNA-class steps after the gene-level step has already run:

```
python clariom_d_pipeline.py --cel-dir path/to/cel_files --out-dir path/to/results --steps gene-level entrez-only
python clariom_d_pipeline.py --netaffx-csv path/to/the_netaffx_file.csv --out-dir path/to/results --steps netaffx gene-names rna-class entrez-only
```

To write the R scripts without running them, add `--write-only`. The script then prints the Rscript command for each step.

### Options

| Option | Default | What it sets |
|---|---|---|
| `--out-dir` | (required) | Results folder |
| `--cel-dir` | | Folder holding the CEL files. Needed for the gene-level step unless you give `--sample-sheet` |
| `--sample-sheet` | made from the CEL file names | Your own sample sheet. Columns: `sample_id`, `group` (`KO` or `Control`), `timepoint` (`24h` or `48h`), `cel_path` |
| `--netaffx-csv` | | Thermo Fisher's NetAffx transcript-cluster file. Needed for the netaffx step |
| `--gtf` | the one in `<out-dir>/annotation/reference/`, or the current release, downloaded | An Ensembl gene file (`.gtf.gz`) for the gene-names step |
| `--gtf-label` | worked out from the file | How to describe `--gtf` in the gene-names README, e.g. `"Ensembl GRCh38.p14 geneset 2026-04"` |
| `--steps` | all five | Which steps to run. They always run in the order above |
| `--fdr` | 0.05 | Benjamini–Hochberg FDR cutoff for DEGs and enrichment |
| `--fold-change` | 1.5 | Fold-change cutoff for DEGs, up or down |
| `--min-log2-expression` | 3 | A cluster is kept if its RMA log2 expression is above this… |
| `--min-expressed-samples` | 2 | …in at least this many samples (2 is the smallest group) |
| `--top-pathways` | 15 | Most enriched terms shown per direction in each gene-level figure |
| `--skip-r-package-install` | off | Stop if R packages are missing, instead of installing them |
| `--rscript` | found automatically | Full path to Rscript, if it isn't on PATH or in the usual Windows install folders |
| `--write-only` | off | Write the R scripts (and the sample sheet, with `--cel-dir`) and print the commands, without running them |

## What each step does

### gene-level

1. **Normalisation.** The CEL files are read with oligo and normalised with RMA at core transcript-cluster level: background correction, quantile normalisation and summarisation. All probe sets are normalised together, including the array's controls.
2. **Expression filter.** A cluster is kept if its log2 expression is above 3 in at least 2 samples.
3. **Gene annotation** comes from `clariomdhumantranscriptcluster.db`.
   - Clusters annotated to more than one Entrez gene are removed.
   - Where several clusters share an Entrez gene, the one with the highest mean expression is kept.
   - The control probe sets have no Entrez gene, so they aren't in these results.
4. **Differential expression.** limma fits a 2 × 2 cell-means model (genotype × time point), with `eBayes(trend = TRUE, robust = TRUE)`. DEGs need a Benjamini–Hochberg FDR of 0.05 or below and a fold change of at least 1.5 either way.
5. **Heatmaps.** Each contrast gets a heatmap of its top 50 DEGs.
   - Samples are clustered the way pheatmap does by default.
   - The sample tree is then turned so 24 h samples come before 48 h ones wherever the clustering allows. Which samples cluster together never changes.
   - Where samples split by genotype first, as in the KO vs Control contrasts, 24 h comes first within each genotype.
6. **Enrichment.**
   - GO Biological Process and KEGG over-representation are run on the up and down DEGs separately, with all tested genes as the background. This isn't done for the interaction.
   - Pre-ranked GSEA (GO Biological Process and KEGG) is run for every contrast, ranking genes by limma's moderated t. It uses fgsea, gene sets of 10–500 genes, and seed 1.

### netaffx

Reads Thermo Fisher's transcript-cluster file, the same annotation Thermo Fisher's TAC software uses. It writes `annotation/NetAffx_na36_annotation.tsv`, with one row per transcript cluster:

| Column | What it holds |
|---|---|
| `Group` | The locus type (Coding, NonCoding, Pseudogene, Precursor_microRNA and so on), which the rna-class step turns into an RNA class |
| Gene symbols and descriptions | As TAC exports them |
| `NetAffx_Best_ID` | The best label available (details below), with where it came from |
| Catalogue IDs | Up to 5 ncRNA catalogue IDs |
| Position | The hg38 position |

`NetAffx_Best_ID` is the first of these that exists:

1. a gene symbol, from RefSeq, then Ensembl, Havana, UCSC, then any other source (AceView isn't used here);
2. an ncRNA or transcript catalogue ID, from Ensembl, then Havana, NONCODE, lncRNAdb, MiTranscriptome, circBase, RNAcentral, GenBank, UCSC, Guo;
3. an AceView name;
4. the cluster ID.

### gene-names

Checks each cluster's label against current references. It writes `annotation/current_gene_names.tsv`, which the rna-class step uses for its labels.

- **Gene symbols.** Each symbol is checked in HGNC: current, renamed, alias or withdrawn. A cluster with an Entrez gene takes that gene's current HGNC symbol.
- **Position.** Each cluster's hg38 position is matched to the current Ensembl GRCh38 genes. This records the same-strand gene covering most of the cluster, and any genes on the other strand.
- **Symbols that name the other strand.** Most of these are circRNAs labelled with their sense gene. They're relabelled with an ncRNA catalogue ID instead.
- **Clusters inside a named gene.** These are clusters with no Entrez gene of their own, at least half inside a named same-strand gene. They're labelled with that gene: its name, if the cluster is that gene, or "old label (in gene)" if not.

### rna-class (full version)

1. **Input.** It starts from the normalised matrix the gene-level step saved.
2. **Control removal.** The array's 2,995 control probe sets (names starting `AFFX-`, `ERCC`, `HTA2-neg-` or `HTA2-pos-`) are removed. This happens after normalisation, so the other clusters are normalised exactly as in the gene-level step.
3. **Expression filter.** The same filter as the gene-level step is applied.
4. **RNA class.** Each cluster's class is taken from the first of these that gives one:
   - the NetAffx locus type;
   - the gene type in `org.Hs.eg.db`;
   - symbol and name patterns.

   Clusters that can't be classed confidently stay "Other/unclassified".
5. **Labels** come from the gene-names step.
6. **Avoiding double-counting with the gene-level analysis.**
   - Clusters inside a named gene that the gene-level analysis tested are left out and left to it. They're listed in `tables/clusters_left_to_gene_level_analysis.csv`.
   - Each Entrez gene is represented by one cluster, the one with the highest mean expression, as in the gene-level step.
7. **Differential expression.** The same limma model and DEG cutoffs are used, at transcript-cluster level. The non-coding DEG heatmaps order samples the same way as the gene-level ones.

### entrez-only

1. **Input.** It starts from the same normalised matrix, with the same control removal and expression filter.
2. **Annotation.** Names, IDs and RNA classes come only from `clariomdhumantranscriptcluster.db`. It doesn't need the netaffx or gene-names steps.
   - A cluster is called protein-coding only if it has protein annotation (Ensembl protein, UniProt, Pfam or PROSITE).
   - Non-coding classes come from symbol and name patterns.
3. **What's tested.** Every expressed cluster except the controls. Clusters aren't collapsed to one per gene, and none are left to the gene-level analysis.
4. **Differential expression.** The same limma model and DEG cutoffs as the full version.

### Contrasts (gene-level and both RNA-class steps)

| Contrast | Meaning of a positive log2 fold change |
|---|---|
| `KO_vs_Control_24h`, `KO_vs_Control_48h` | Higher in KO at that time point |
| `KO_vs_Control_overall` | Higher in KO, averaged over both time points |
| `Time_24h_vs_48h_Control`, `Time_24h_vs_48h_KO` | Higher at 24 h in that group |
| `Time_24h_vs_48h_overall` | Higher at 24 h, averaged over both groups |
| `Interaction_KOeffect_48h_minus_24h` | The KO effect is more positive at 48 h than at 24 h |

## What you get

```
<out-dir>/
  sample_sheet.csv, sample_sheet_used.csv
  run_clariom_analysis.R
  analysis_console.log, analysis_summary.txt, R_sessionInfo.txt
  qc/        PCA, sample correlation heatmap and other quality plots
  tables/    normalised expression, DEG counts, and one folder per contrast:
             limma results for all genes, up and down DEGs, GO, KEGG and GSEA tables
  figures/   one folder per contrast: volcano plot, heatmap and enrichment plots
  annotation/
    NetAffx_na36_annotation.tsv, README.txt                       (netaffx)
    update_gene_names.R, analysis_console.log,
    current_gene_names.tsv, current_gene_names_summary.csv,
    README_current_gene_names.txt                                 (gene-names)
    reference/  HGNC tables and the Ensembl gene file, with download dates
  RNA_class_postprocessing/
  RNA_class_postprocessing_entrez_only/
    the step's R script, analysis_console.log, analysis_summary.txt, R_sessionInfo.txt
    tables/  cluster annotation with RNA class, DEG counts by class, and one folder per
             contrast: limma results for all clusters, DEGs by class, non-coding DEGs
    figures/ clusters tested and DEGs by class, and one folder per contrast:
             non-coding volcano plot and heatmap
```

Every figure is saved as a PDF and as a 600 dpi PNG.

## Running the R scripts on their own

Once written, each R script can be run directly with Rscript. Give the arguments in this order (the two in square brackets are optional):

```
Rscript run_clariom_analysis.R  sample_sheet  out_dir  fdr  log2fc  min_expr  min_samples  top_pathways  install_missing

Rscript update_gene_names.R  annotation_dir  r_lib  install_missing  [gtf_file]  [gtf_label]

Rscript run_RNA_class_postprocessing.R  matrix  sample_sheet_used  out_dir  r_lib  fdr  log2fc  min_expr  min_samples  install_missing  netaffx_annotation  current_names  gene_level_annotation

Rscript run_RNA_class_postprocessing_entrez_only.R  matrix  sample_sheet_used  out_dir  r_lib  fdr  log2fc  min_expr  min_samples  install_missing
```

- `log2fc` is the log2 of the fold-change cutoff: 0.5849625007211562 for 1.5.
- `install_missing` is `true` or `false`.
- `matrix` is `tables/rma_core_expression_all_transcript_clusters.csv` from the gene-level step.
- `gene_level_annotation` is `tables/gene_level_annotation_used.csv` from the gene-level step.
- `r_lib` is the `.clariom_R_library` folder beside the results folder.

`--write-only` prints these commands with every path filled in. The scripts stop straight away without their arguments, so they can't be run with RStudio's Source button.

The netaffx step has no separate script. To run it alone, use `--steps netaffx`.

## Notes

- **KEGG results can change between runs.** They depend on the KEGG release on the day. Likewise, the gene names depend on the HGNC and Ensembl releases in `annotation/reference/`.
- **Volcano plot labels move slightly between runs.** This doesn't change the results.
- **Rerunning rewrites the R scripts.** Each run rewrites them from the copies inside `clariom_d_pipeline.py`, so make any changes in the Python file.
