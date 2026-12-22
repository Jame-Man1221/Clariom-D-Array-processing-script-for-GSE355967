#!/usr/bin/env python3
"""Clariom D Human microarray analysis: knockout (KO) vs control cells at 24 h and 48 h.

Runs five steps in order. The R steps are written out and run with Rscript.
  1. gene-level   run_clariom_analysis.R: RMA, limma on one cluster per Entrez gene, GO/KEGG enrichment and GSEA
  2. netaffx      Python: cluster annotation from Thermo Fisher's NetAffx file
  3. gene-names   annotation/update_gene_names.R: current HGNC and Ensembl names for every cluster
  4. rna-class    RNA_class_postprocessing/: limma by RNA class, named from steps 2 and 3
  5. entrez-only  RNA_class_postprocessing_entrez_only/: the same, using only the Bioconductor annotation

Example:
    python clariom_d_pipeline.py --cel-dir cel_files --netaffx-csv Clariom_D_Human.r1.na36.hg38.a1.transcript.csv --out-dir results

README.md has the details.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
from collections import Counter
from datetime import date
from pathlib import Path

# Study design. Each sample's number is read from its CEL file name: 16340_9_(Clariom_D_Human).CEL is sample 9.
# The gene-level R script expects 3, 3, 2 and 2 samples per group: change it too if you change these.
KO_SAMPLES = {4, 5, 6, 9, 10}
SAMPLES_24H = {1, 2, 3, 4, 5, 6}
N_SAMPLES = 10

STEPS = ["gene-level", "netaffx", "gene-names", "rna-class", "entrez-only"]


### Sample sheet

def sample_number(cel: Path) -> int:
    """Read the sample number (1 to 10) from a CEL file name."""
    found = {int(n) for n in re.findall(r"(?:^|_)(10|[1-9])(?=_)", cel.stem)}
    if len(found) != 1:
        raise ValueError(f"Can't tell which sample {cel.name} is. Give a sample sheet with --sample-sheet instead.")
    return found.pop()


def is_clariom_d_human(cel: Path) -> bool:
    """Check that the CEL file's header names the Clariom D Human array."""
    with cel.open("rb") as f:
        header = f.read(2 * 1024 * 1024)
    return any("Clariom_D_Human".encode(enc) in header for enc in ("ascii", "utf-16-le", "utf-16-be"))


def write_sample_sheet(cel_dir: Path, sheet: Path) -> None:
    """Write sample_sheet.csv, giving each CEL file its group and time point from the sample number in its name."""
    if not cel_dir.is_dir():
        raise FileNotFoundError(f"CEL folder not found: {cel_dir}")
    cel_files: dict[int, Path] = {}
    for cel in sorted(cel_dir.iterdir()):
        if not (cel.is_file() and cel.suffix.lower() == ".cel"):
            continue
        n = sample_number(cel)
        if n in cel_files:
            raise ValueError(f"Two CEL files for sample {n}: {cel_files[n].name} and {cel.name}")
        cel_files[n] = cel
    if sorted(cel_files) != list(range(1, N_SAMPLES + 1)):
        raise ValueError(
            f"{cel_dir} should hold one CEL file for each sample from 1 to {N_SAMPLES}, but has samples "
            f"{sorted(cel_files) or 'none'}. Unzip any .CEL.gz files first."
        )
    wrong_array = [cel.name for n, cel in sorted(cel_files.items()) if not is_clariom_d_human(cel)]
    if wrong_array:
        raise ValueError("These CEL files aren't from Clariom D Human arrays: " + ", ".join(wrong_array))

    sheet.parent.mkdir(parents=True, exist_ok=True)
    with sheet.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["sample_number", "sample_id", "group", "timepoint", "condition", "cel_file", "cel_path"])
        for n, cel in sorted(cel_files.items()):
            group = "KO" if n in KO_SAMPLES else "Control"
            timepoint = "24h" if n in SAMPLES_24H else "48h"
            writer.writerow([n, f"Sample_{n:02d}", group, timepoint, f"{group}_{timepoint}", cel.name, str(cel.resolve())])

    print(f"\nSample sheet written to {sheet}. Check the groups before trusting the results:")
    for n, cel in sorted(cel_files.items()):
        group = "KO" if n in KO_SAMPLES else "Control"
        timepoint = "24h" if n in SAMPLES_24H else "48h"
        print(f"  {n:>2}  {group:<8} {timepoint}  {cel.name}")


### NetAffx annotation (the netaffx step)

# Gene symbol sources in gene_assignment, best first (AceView names are kept apart).
SYMBOL_SOURCE_RANK = {"RefSeq": 0, "Ensembl": 1, "Havana": 2, "UCSC": 3, "other": 4}
# ncRNA and transcript catalogues in mrna_assignment, best first, and their names in Catalogue_IDs.
CATALOGUE_RANK = ["ENSEMBL", "Havana transcript", "NONCODE", "lncRNAWiki", "lncRNA Db", "miTranscriptome",
                  "circbase", "RNACentral", "GenBank", "UCSC Genes", "Guo"]
CATALOGUE_NAME = {"ENSEMBL": "Ensembl", "Havana transcript": "Havana", "NONCODE": "NONCODE", "lncRNAWiki": "NONCODE",
                  "lncRNA Db": "lncRNAdb", "miTranscriptome": "MiTranscriptome", "circbase": "circBase",
                  "RNACentral": "RNAcentral", "GenBank": "GenBank", "UCSC Genes": "UCSC", "Guo": "Guo"}
NETAFFX_COLUMNS = ["ID", "Group", "Gene Symbol", "Description", "NetAffx_Best_ID", "NetAffx_Best_ID_source",
                   "NetAffx_gene_symbols", "Catalogue_IDs", "Location"]


def unique_values(values) -> list[str]:
    """Strip each value and keep the first copy of each, leaving out blanks and NetAffx's '---'."""
    seen, kept = set(), []
    for v in values:
        v = (v or "").strip()
        if v and v != "---" and v not in seen:
            seen.add(v)
            kept.append(v)
    return kept


def symbol_source(accession: str) -> str:
    """Name the database a gene_assignment transcript accession comes from."""
    if ".aAug10" in accession or accession.endswith("-unspliced"):
        return "AceView"
    if accession[:3] in ("NM_", "NR_", "XM_", "XR_"):
        return "RefSeq"
    if accession.startswith("ENST"):
        return "Ensembl"
    if accession.startswith("OTTHUMT"):
        return "Havana"
    if accession.startswith("uc"):
        return "UCSC"
    return "other"


def build_netaffx_annotation(netaffx_csv: Path, out_tsv: Path) -> None:
    """Write NetAffx_na36_annotation.tsv, one row per transcript cluster, from Thermo Fisher's transcript-cluster file.

    Group is the locus type, which the rna-class step turns into an RNA class.
    NetAffx_Best_ID is the first of: a gene symbol (best source first), an ncRNA catalogue ID, an AceView name, the cluster ID.
    """
    csv.field_size_limit(2**31 - 1)
    print(f"Reading {netaffx_csv} ...")
    rows = []
    with open(netaffx_csv, encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(line for line in fh if not line.startswith("#"))
        needed = {"transcript_cluster_id", "gene_assignment", "mrna_assignment", "locus type", "seqname", "start", "stop", "strand"}
        if not needed <= set(reader.fieldnames or []):
            raise ValueError(f"{netaffx_csv} isn't the NetAffx transcript-cluster file: it has no {', '.join(sorted(needed - set(reader.fieldnames or [])))} column.")
        for r in reader:
            cluster = r["transcript_cluster_id"]
            genes = [] if r["gene_assignment"].strip() in ("", "---") else [a.split(" // ") for a in r["gene_assignment"].split(" /// ")]
            all_symbols = unique_values(a[1] if len(a) > 1 else "" for a in genes)
            all_descriptions = unique_values(a[2] if len(a) > 2 else "" for a in genes)

            # Symbols from every source but AceView, best source first; AceView names separately.
            ranked = sorted(((SYMBOL_SOURCE_RANK[symbol_source(a[0])], i, a[1]) for i, a in enumerate(genes)
                             if len(a) > 1 and symbol_source(a[0]) != "AceView" and a[1].strip() not in ("", "---")))
            aceview = unique_values(a[1] for a in genes if len(a) > 1 and symbol_source(a[0]) == "AceView")

            transcripts = [] if r["mrna_assignment"].strip() in ("", "---") else [a.split(" // ") for a in r["mrna_assignment"].split(" /// ")]
            catalogue_ids = []
            for db in CATALOGUE_RANK:
                for a in transcripts:
                    if len(a) > 1 and a[1] == db and a[0] not in ("", "---"):
                        catalogue_ids.append(f"{CATALOGUE_NAME[db]}:{a[0]}")
            catalogue_ids = unique_values(catalogue_ids)

            if ranked:
                best, source = ranked[0][2].strip(), "NetAffx gene_assignment symbol"
            elif catalogue_ids:
                first = catalogue_ids[0]
                best = first.split(":", 1)[1] if first.startswith(("Ensembl:", "Havana:", "NONCODE:")) else first
                source = f"NetAffx mrna_assignment ({first.split(':', 1)[0]})"
            elif aceview:
                best, source = f"AceView:{aceview[0]}", "NetAffx AceView name"
            else:
                best, source = cluster, "transcript cluster ID (no other identifier)"

            rows.append({
                "ID": cluster, "Group": r["locus type"], "Gene Symbol": "; ".join(all_symbols), "Description": "; ".join(all_descriptions),
                "NetAffx_Best_ID": best, "NetAffx_Best_ID_source": source,
                "NetAffx_gene_symbols": "; ".join(unique_values([x[2] for x in ranked] + [f"AceView:{a}" for a in aceview])),
                "Catalogue_IDs": "; ".join(catalogue_ids[:5]),
                "Location": f'{r["seqname"]}:{r["start"]}-{r["stop"]}({r["strand"]})',
            })

    # The R steps read this file with quoting and comments switched off, so these characters can't appear in it.
    for row in rows:
        for col in NETAFFX_COLUMNS:
            if any(ch in row[col] for ch in ("\t", "\n", "#", '"')):
                raise ValueError(f"Cluster {row['ID']} has a tab, line break, # or quote in {col}: {row[col]!r}")
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_tsv, "w", encoding="utf-8", newline="") as f:
        f.write("\t".join(NETAFFX_COLUMNS) + "\n")
        for row in rows:
            f.write("\t".join(row[col] for col in NETAFFX_COLUMNS) + "\n")
    (out_tsv.parent / "README.txt").write_text(
        f"{out_tsv.name}: made {date.today().isoformat()} by clariom_d_pipeline.py (netaffx step) from\n"
        f"  {netaffx_csv}\n"
        "(the NetAffx na36 / hg38 transcript-cluster annotation that TAC uses). One row per transcript cluster.\n"
        "Read by the gene-names step (labels) and the rna-class step (Group -> RNA class).\n",
        encoding="utf-8",
    )

    print(f"Wrote {len(rows)} transcript clusters to {out_tsv}")
    print("Locus type (Group), all transcript clusters:")
    for name, count in Counter(row["Group"] for row in rows).most_common():
        print(f"  {count:7d}  {name}")
    print("Where NetAffx_Best_ID came from, all transcript clusters:")
    for name, count in Counter(row["NetAffx_Best_ID_source"] for row in rows).most_common():
        print(f"  {count:7d}  {name}")


### Running R

def find_rscript(requested: str | None) -> str:
    """Find Rscript: the path given with --rscript, then PATH, then the usual Windows install folders."""
    if requested:
        found = shutil.which(requested)
        if not found:
            raise FileNotFoundError(f"Rscript not found at {requested}")
        return found
    found = shutil.which("Rscript")
    if found:
        return found
    if os.name == "nt":
        roots = [Path(os.environ.get("ProgramFiles", r"C:\Program Files")) / "R"]
        if os.environ.get("LOCALAPPDATA"):
            roots.append(Path(os.environ["LOCALAPPDATA"]) / "Programs" / "R")
        installs = [exe for root in roots if root.is_dir() for exe in root.glob("R-*/bin/Rscript.exe")]
        if installs:
            # Use the newest R: R-4.6.2 comes before R-4.5.1.
            return str(max(installs, key=lambda exe: [int(x) for x in re.findall(r"\d+", exe.parent.parent.name)]))
    raise FileNotFoundError("Can't find Rscript. Install R from https://cran.r-project.org, or give its full path with --rscript.")


def command_line(parts: list[str]) -> str:
    """Show a command the way you'd type it in this computer's terminal."""
    return subprocess.list2cmdline(parts) if os.name == "nt" else shlex.join(parts)


### Options

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Run the Clariom D analysis: four R scripts, which this writes out and runs with Rscript, and one Python step.")
    p.add_argument("--out-dir", type=Path, required=True,
                   help="folder for the results; the R packages go in .clariom_R_library beside it")
    p.add_argument("--cel-dir", type=Path,
                   help="folder holding the 10 CEL files (needed for the gene-level step, unless you give --sample-sheet)")
    p.add_argument("--sample-sheet", type=Path,
                   help="your own sample sheet, used instead of working the groups out from the CEL file names")
    p.add_argument("--netaffx-csv", type=Path,
                   help="Thermo Fisher's NetAffx transcript-cluster file, Clariom_D_Human.r1.na36.hg38.a1.transcript.csv (needed for the netaffx step)")
    p.add_argument("--gtf", type=Path,
                   help="Ensembl gene file (.gtf.gz) for the gene-names step; without it, the one in <out-dir>/annotation/reference/ is used, or the current release is downloaded")
    p.add_argument("--gtf-label", help='how to describe --gtf in the gene-names README, e.g. "Ensembl GRCh38.p14 geneset 2026-04"')
    p.add_argument("--steps", nargs="+", choices=STEPS, default=STEPS,
                   help="steps to run; they always run in this order (default: all five)")
    p.add_argument("--fdr", type=float, default=0.05,
                   help="Benjamini-Hochberg FDR cutoff for DEGs and enrichment (default: %(default)s)")
    p.add_argument("--fold-change", type=float, default=1.5,
                   help="fold-change cutoff for DEGs, up or down (default: %(default)s)")
    p.add_argument("--min-log2-expression", type=float, default=3.0,
                   help="keep a cluster if its RMA log2 expression is above this... (default: %(default)s)")
    p.add_argument("--min-expressed-samples", type=int, default=2,
                   help="...in at least this many samples; 2 is the smallest group (default: %(default)s)")
    p.add_argument("--top-pathways", type=int, default=15,
                   help="most enriched terms shown per direction in each gene-level figure (default: %(default)s)")
    p.add_argument("--skip-r-package-install", action="store_true",
                   help="stop if R packages are missing, instead of installing them")
    p.add_argument("--rscript", help="full path to Rscript, if it isn't found on its own")
    p.add_argument("--write-only", action="store_true",
                   help="write the R scripts (and the sample sheet, with --cel-dir) and print the commands to run them, without running anything")
    args = p.parse_args()

    if not 0 < args.fdr < 1:
        p.error("--fdr must be between 0 and 1")
    if args.fold_change <= 1:
        p.error("--fold-change must be more than 1")
    if not 1 <= args.min_expressed_samples <= N_SAMPLES:
        p.error(f"--min-expressed-samples must be between 1 and {N_SAMPLES}")
    if args.top_pathways < 1:
        p.error("--top-pathways must be at least 1")
    if args.gtf_label and not args.gtf:
        p.error("--gtf-label goes with --gtf")
    return args


### Main

def main() -> int:
    args = parse_args()
    steps = [step for step in STEPS if step in args.steps]
    out_dir = args.out_dir.expanduser().resolve()
    sample_sheet = args.sample_sheet.expanduser().resolve() if args.sample_sheet else out_dir / "sample_sheet.csv"
    netaffx_csv = args.netaffx_csv.expanduser().resolve() if args.netaffx_csv else None
    gtf = args.gtf.expanduser().resolve() if args.gtf else None

    # Files one step makes and a later step reads.
    matrix = out_dir / "tables" / "rma_core_expression_all_transcript_clusters.csv"
    used_sheet = out_dir / "sample_sheet_used.csv"
    gene_level_genes = out_dir / "tables" / "gene_level_annotation_used.csv"
    annotation_dir = out_dir / "annotation"
    netaffx_tsv = annotation_dir / "NetAffx_na36_annotation.tsv"
    current_names = annotation_dir / "current_gene_names.tsv"
    # R packages live in .clariom_R_library beside the results folder, where the gene-level script puts them.
    r_lib = out_dir.parent / ".clariom_R_library"

    # Shared R arguments: FDR cutoff, log2 fold-change cutoff and the expression filter.
    cutoffs = [args.fdr, math.log2(args.fold_change), args.min_log2_expression, args.min_expressed_samples]
    install = "false" if args.skip_r_package_install else "true"
    gtf_args = [gtf] + ([args.gtf_label] if args.gtf_label else []) if gtf else []
    rna_class_dir = out_dir / "RNA_class_postprocessing"
    entrez_only_dir = out_dir / "RNA_class_postprocessing_entrez_only"
    # Each step: title, R script path, R script text and arguments (None for the Python step).
    jobs = {
        "gene-level": ("Gene-level analysis", out_dir / "run_clariom_analysis.R", GENE_LEVEL_R,
                       [sample_sheet, out_dir, *cutoffs, args.top_pathways, install]),
        "netaffx": ("NetAffx annotation", None, None, None),
        "gene-names": ("Current gene names", annotation_dir / "update_gene_names.R", GENE_NAMES_R,
                       [annotation_dir, r_lib, install, *gtf_args]),
        "rna-class": ("RNA-class analysis, full version", rna_class_dir / "run_RNA_class_postprocessing.R", RNA_CLASS_R,
                      [matrix, used_sheet, rna_class_dir, r_lib, *cutoffs, install, netaffx_tsv, current_names, gene_level_genes]),
        "entrez-only": ("RNA-class analysis, Entrez-only IDs version",
                        entrez_only_dir / "run_RNA_class_postprocessing_entrez_only.R", ENTREZ_ONLY_R,
                        [matrix, used_sheet, entrez_only_dir, r_lib, *cutoffs, install]),
    }

    print("Clariom D analysis")
    print(f"Results folder: {out_dir}")
    print(f"Steps: {', '.join(steps)}")
    print(f"DEGs: FDR <= {args.fdr:g} and fold change >= {args.fold_change:g}, up or down")

    if not args.write_only:
        # Check inputs before starting, so a missing file can't stop the run partway through.
        if "netaffx" in steps and not netaffx_csv:
            raise ValueError("The netaffx step needs Thermo Fisher's NetAffx file: give --netaffx-csv, or leave out the netaffx step (see README.md).")
        if "gene-level" in steps and not (args.cel_dir or args.sample_sheet):
            raise ValueError("The gene-level step needs the CEL files: give --cel-dir (or your own --sample-sheet).")
        needed = {}
        if "netaffx" in steps:
            needed[netaffx_csv] = "given with --netaffx-csv"
        if gtf and "gene-names" in steps:
            needed[gtf] = "given with --gtf"
        if "netaffx" not in steps and ("gene-names" in steps or "rna-class" in steps):
            needed[netaffx_tsv] = "made by the netaffx step"
        if "gene-names" not in steps and "rna-class" in steps:
            needed[current_names] = "made by the gene-names step"
        if "gene-level" not in steps and ("rna-class" in steps or "entrez-only" in steps):
            needed[matrix] = needed[used_sheet] = "made by the gene-level step"
            if "rna-class" in steps:
                needed[gene_level_genes] = "made by the gene-level step"
        missing = [f"  {f}  ({why})" for f, why in needed.items() if not f.exists()]
        if missing:
            raise FileNotFoundError("These files are needed but missing:\n" + "\n".join(missing))
        if any(jobs[step][1] for step in steps):
            rscript = find_rscript(args.rscript)
            print(f"Rscript: {rscript}")

    if "gene-level" in steps and not args.sample_sheet and args.cel_dir:
        write_sample_sheet(args.cel_dir.expanduser().resolve(), sample_sheet)

    for step in steps:
        _, r_file, r_text, _ = jobs[step]
        if r_file:
            r_file.parent.mkdir(parents=True, exist_ok=True)
            r_file.write_text(r_text, encoding="utf-8")

    if args.write_only:
        print("\nWrote the R scripts. To run the steps yourself, in this order:")
        for step in steps:
            _, r_file, _, r_args = jobs[step]
            if r_file:
                print("  " + command_line(["Rscript", str(r_file), *map(str, r_args)]))
            else:
                print("  (netaffx is the Python step: run this script with --steps netaffx --netaffx-csv <file>)")
        if "gene-level" in steps and not (args.cel_dir or args.sample_sheet):
            print(f"The gene-level step needs {sample_sheet}: run this again with --cel-dir to make it.")
        return 0

    for number, step in enumerate(steps, 1):
        title, r_file, _, r_args = jobs[step]
        print(f"\n=== Step {number} of {len(steps)}: {title} ===\n", flush=True)
        if step == "netaffx":
            build_netaffx_annotation(netaffx_csv, netaffx_tsv)
            continue
        code = subprocess.call([rscript, str(r_file), *map(str, r_args)], cwd=r_file.parent)
        if code != 0:
            print(f"\n{title} stopped with an error. Its output is saved in {r_file.parent / 'analysis_console.log'}", file=sys.stderr)
            return code

    print(f"\nAll done. Results are in {out_dir}")
    return 0


### The R scripts

# Each writes analysis_console.log in its own folder.

GENE_LEVEL_R = r'''
arg_names <- c("sample_sheet", "out_dir", "fdr", "log2fc", "min_expr", "min_samples", "top_pathways", "install_missing")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != length(arg_names)) {
    stop("Expected ", length(arg_names), " arguments: ", paste(arg_names, collapse = " "))
}

out_dir <- normalizePath(args[2], mustWork = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

### Log file

# Everything printed during the run is also saved to analysis_console.log in the output folder.
log_con <- file(file.path(out_dir, "analysis_console.log"), open = "wt", encoding = "UTF-8")
sink(log_con, split = TRUE)
# Messages, warnings and any error that stops the run go into the log too.
call_text <- function(cond) if (is.null(conditionCall(cond))) "" else paste0(" in ", deparse(conditionCall(cond))[1], " ")
globalCallingHandlers(
    message = function(m) if (sink.number() == 1) {
        cat(conditionMessage(m))
        invokeRestart("muffleMessage")
    },
    warning = function(w) if (sink.number() == 1) {
        cat("Warning", call_text(w), ": ", conditionMessage(w), "\n", sep = "")
        invokeRestart("muffleWarning")
    },
    error = function(e) {
        while (sink.number() > 0) sink()
        writeLines(paste0("Error", call_text(e), ": ", conditionMessage(e), "\nExecution halted"), log_con)
        close(log_con)
    }
)
cat("Run started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n",
    "Script: ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), "\n",
    R.version.string, "\n",
    "Arguments:\n", paste0("  ", arg_names, ": ", args, "\n"), "\n", sep = "")

sample_sheet_path <- normalizePath(args[1], mustWork = TRUE)
fdr_cutoff <- as.numeric(args[3])
log2fc_cutoff <- as.numeric(args[4])
min_expr <- as.numeric(args[5])
min_samples <- as.integer(args[6])
top_n <- as.integer(args[7])
install_missing <- tolower(args[8]) == "true"

dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "qc"), recursive = TRUE, showWarnings = FALSE)

options(stringsAsFactors = FALSE)
options(repos = c(CRAN = "https://cloud.r-project.org"))
options(timeout = max(600, getOption("timeout")))

# Use a project-local package library so package installation does not require admin rights.
r_lib <- file.path(dirname(out_dir), ".clariom_R_library")
dir.create(r_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(unique(c(r_lib, .libPaths())))
message("R package library: ", r_lib)

cran_pkgs <- c("ggplot2", "ggrepel", "pheatmap", "statmod")

### Install Bioconductor packages in dependency-safe order.

bioc_install_order <- c(
    "Biobase", "AnnotationDbi", "GO.db", "org.Hs.eg.db",
    "limma", "oligo", "pd.clariom.d.human", "clariomdhumantranscriptcluster.db",
    "GOSemSim", "qvalue", "DOSE", "enrichplot", "clusterProfiler"
)
bioc_pkgs <- c(
    "oligo", "limma", "Biobase", "AnnotationDbi",
    "pd.clariom.d.human", "clariomdhumantranscriptcluster.db",
    "org.Hs.eg.db", "GO.db", "DOSE", "enrichplot", "clusterProfiler"
)

namespace_ok <- function(pkg) {
    isTRUE(suppressWarnings(tryCatch(
        requireNamespace(pkg, quietly = TRUE),
        error = function(e) FALSE
    )))
}

installed_anywhere <- function(pkg) {
    pkg %in% rownames(installed.packages(lib.loc = .libPaths()))
}

remove_stale_locks <- function() {
    locks <- Sys.glob(file.path(r_lib, "00LOCK*"))
    if (length(locks) > 0) {
        message("Removing stale R package installation lock(s): ", paste(basename(locks), collapse = ", "))
        unlink(locks, recursive = TRUE, force = TRUE)
    }
}

install_cran_one <- function(pkg) {
    if (namespace_ok(pkg)) return(invisible(TRUE))
    message(if (installed_anywhere(pkg)) "Repairing CRAN package: " else "Installing CRAN package: ", pkg)
    install.packages(
        pkg,
        lib = r_lib,
        dependencies = c("Depends", "Imports", "LinkingTo")
    )
    if (!namespace_ok(pkg)) {
        stop("CRAN package could not be loaded after installation: ", pkg)
    }
    invisible(TRUE)
}

install_bioc_one <- function(pkg) {
    if (namespace_ok(pkg)) return(invisible(TRUE))
    already_installed <- installed_anywhere(pkg)
    message(if (already_installed) "Repairing Bioconductor package: " else "Installing Bioconductor package: ", pkg)
    BiocManager::install(
        pkg,
        lib = r_lib,
        ask = FALSE,
        update = FALSE,
        force = already_installed,
        dependencies = c("Depends", "Imports", "LinkingTo")
    )
    if (!namespace_ok(pkg)) {
        stop(
            "Bioconductor package could not be loaded after installation: ", pkg,
            ". The package may be partially installed; see analysis_console.log for the preceding error."
        )
    }
    invisible(TRUE)
}

install_if_needed <- function() {
    bad_cran <- cran_pkgs[!vapply(cran_pkgs, namespace_ok, logical(1))]
    bad_bioc <- bioc_pkgs[!vapply(bioc_pkgs, namespace_ok, logical(1))]

    if (length(bad_cran) == 0 && length(bad_bioc) == 0) {
        message("All required R/Bioconductor packages are installed and load correctly.")
        return(invisible(TRUE))
    }

    if (!install_missing) {
        stop(
            paste0(
                "Missing or unloadable R packages. Re-run without --skip-r-package-install or install them manually.\n",
                "CRAN: ", paste(bad_cran, collapse = ", "), "\n",
                "Bioconductor: ", paste(bad_bioc, collapse = ", ")
            )
        )
    }

    message("Installing/repairing R packages. This is normally needed only on the first successful run.")
    remove_stale_locks()

    if (!namespace_ok("BiocManager")) {
        message("Installing CRAN package: BiocManager")
        install.packages(
            "BiocManager",
            lib = r_lib,
            dependencies = c("Depends", "Imports", "LinkingTo")
        )
    }
    if (!namespace_ok("BiocManager")) stop("BiocManager could not be installed or loaded.")

    # Log the Bioconductor version BiocManager picked (3.23 for R 4.6).
    message("Bioconductor version selected by BiocManager: ", as.character(BiocManager::version()))

    for (pkg in cran_pkgs) install_cran_one(pkg)
    for (pkg in bioc_install_order) install_bioc_one(pkg)
    message("All required packages now load successfully.")
}
install_if_needed()

suppressPackageStartupMessages({
    library(oligo)
    library(limma)
    library(Biobase)
    library(AnnotationDbi)
    library(pd.clariom.d.human)
    library(clariomdhumantranscriptcluster.db)
    library(org.Hs.eg.db)
    library(clusterProfiler)
    library(ggplot2)
    library(ggrepel)
    library(pheatmap)
})

message("Reading sample sheet...")
samples <- read.csv(sample_sheet_path, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(samples) == 10)
stopifnot(all(file.exists(samples$cel_path)))

samples$group <- factor(samples$group, levels = c("Control", "KO"))
samples$timepoint <- factor(samples$timepoint, levels = c("24h", "48h"))
samples$condition <- factor(
    paste(samples$group, samples$timepoint, sep = "_"),
    levels = c("Control_24h", "KO_24h", "Control_48h", "KO_48h")
)
stopifnot(all(table(samples$condition) == c(3, 3, 2, 2)))
write.csv(samples, file.path(out_dir, "sample_sheet_used.csv"), row.names = FALSE)

message("Reading CEL files with oligo / pd.clariom.d.human...")
raw <- oligo::read.celfiles(
    filenames = samples$cel_path,
    pkgname = "pd.clariom.d.human",
    sampleNames = samples$sample_id,
    verbose = TRUE
)

message("Running RMA at core transcript-cluster level...")
eset <- oligo::rma(raw, target = "core")
expr_all <- Biobase::exprs(eset)
colnames(expr_all) <- samples$sample_id

write.csv(
    data.frame(PROBEID = rownames(expr_all), expr_all, check.names = FALSE),
    file.path(out_dir, "tables", "rma_core_expression_all_transcript_clusters.csv"),
    row.names = FALSE
)

### QC plots after RMA

message("Creating QC plots...")

save_base_plot <- function(filename_stub, plot_fun, width = 8, height = 6) {
    pdf(file.path(out_dir, "qc", paste0(filename_stub, ".pdf")), width = width, height = height)
    plot_fun()
    dev.off()
    png(file.path(out_dir, "qc", paste0(filename_stub, ".png")), width = width, height = height,
        units = "in", res = 600)
    plot_fun()
    dev.off()
}

### TAC's QC Signal Box Plot analogue.

set.seed(1)
save_base_plot("QC_CEL_signal_boxplot_pre_normalization", function() {
    boxplot(
        raw,
        which = "all",
        transfo = log2,
        nsample = 50000,
        las = 2,
        outline = FALSE,
        ylab = "Raw CEL signal (log2)",
        main = "Raw Clariom D CEL signal (pre-normalization)"
    )
})

save_base_plot("QC_RMA_boxplot", function() {
    boxplot(expr_all, las = 2, outline = FALSE, ylab = "RMA log2 expression",
            main = "Post-RMA core transcript-cluster expression")
})

writeLines(c(
    "QC_CEL_signal_boxplot_pre_normalization.* = raw CEL-level probe-signal QC (log2; sampled probes).",
    "QC_RMA_boxplot.* = post-RMA summarized core transcript-cluster expression.",
    "QC_PCA.* = PCA of post-RMA core transcript-cluster expression.",
    "TAC CEL QC plots and these post-RMA plots are not expected to be numerically identical.",
    "This pipeline uses standard oligo RMA, not TAC SST-RMA/GCCN-SST-RMA."
), file.path(out_dir, "qc", "QC_README.txt"))

rle <- sweep(expr_all, 1, apply(expr_all, 1, median), FUN = "-")
save_base_plot("QC_RLE", function() {
    boxplot(rle, las = 2, outline = FALSE, ylab = "Relative log expression",
            main = "Relative log expression after RMA")
    abline(h = 0, lty = 2)
})

# PCA on transcript clusters before Entrez restriction.
pca <- prcomp(t(expr_all), center = TRUE, scale. = FALSE)
pca_var <- (pca$sdev^2) / sum(pca$sdev^2)
pca_df <- data.frame(
    sample_id = rownames(pca$x),
    group = samples$group[match(rownames(pca$x), samples$sample_id)],
    timepoint = samples$timepoint[match(rownames(pca$x), samples$sample_id)],
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    PC3 = pca$x[, 3]
)
write.csv(pca_df, file.path(out_dir, "qc", "QC_PCA_scores_PC1_PC2_PC3.csv"), row.names = FALSE)
write.csv(
    data.frame(PC = paste0("PC", seq_along(pca_var)), variance_fraction = pca_var, variance_percent = 100 * pca_var),
    file.path(out_dir, "qc", "QC_PCA_variance_explained.csv"),
    row.names = FALSE
)

p_pca <- ggplot(pca_df, aes(PC1, PC2, shape = group, color = timepoint, label = sample_id)) +
    geom_point(size = 3.2) +
    ggrepel::geom_text_repel(size = 3.2, max.overlaps = Inf) +
    labs(
        title = "PCA of RMA-normalized Clariom D expression",
        x = sprintf("PC1 (%.1f%%)", 100 * pca_var[1]),
        y = sprintf("PC2 (%.1f%%)", 100 * pca_var[2]),
        shape = "Genotype",
        color = "Timepoint"
    ) +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold"))

ggsave(file.path(out_dir, "qc", "QC_PCA.pdf"), p_pca, width = 7.5, height = 6)
ggsave(file.path(out_dir, "qc", "QC_PCA.png"), p_pca, width = 7.5, height = 6, dpi = 600)

make_pca_pair <- function(xvar, yvar, xpc, ypc, stub) {
    p <- ggplot(pca_df, aes(x = .data[[xvar]], y = .data[[yvar]], shape = group, color = timepoint, label = sample_id)) +
        geom_point(size = 3.2) +
        ggrepel::geom_text_repel(size = 3.2, max.overlaps = Inf) +
        labs(
            title = paste0("Post-RMA PCA: ", xpc, " vs ", ypc),
            x = sprintf("%s (%.1f%%)", xpc, 100 * pca_var[as.integer(sub("PC", "", xpc))]),
            y = sprintf("%s (%.1f%%)", ypc, 100 * pca_var[as.integer(sub("PC", "", ypc))]),
            shape = "Genotype", color = "Timepoint"
        ) +
        theme_classic(base_size = 12) +
        theme(plot.title = element_text(face = "bold"))
    ggsave(file.path(out_dir, "qc", paste0(stub, ".pdf")), p, width = 7.5, height = 6)
    ggsave(file.path(out_dir, "qc", paste0(stub, ".png")), p, width = 7.5, height = 6, dpi = 600)
}
make_pca_pair("PC1", "PC3", "PC1", "PC3", "QC_PCA_PC1_vs_PC3")
make_pca_pair("PC2", "PC3", "PC2", "PC3", "QC_PCA_PC2_vs_PC3")

sample_cor <- cor(expr_all, method = "pearson")
pdf(file.path(out_dir, "qc", "QC_sample_correlation_heatmap.pdf"), width = 7.5, height = 7)
pheatmap::pheatmap(sample_cor, main = "Sample correlation: RMA expression", border_color = NA)
dev.off()
png(file.path(out_dir, "qc", "QC_sample_correlation_heatmap.png"), width = 7.5, height = 7, units = "in", res = 600)
pheatmap::pheatmap(sample_cor, main = "Sample correlation: RMA expression", border_color = NA)
dev.off()


### Expression filtering

message("Filtering low-expression transcript clusters...")
keep_expr <- rowSums(expr_all > min_expr) >= min_samples
expr_filt <- expr_all[keep_expr, , drop = FALSE]


### Annotation and gene-level collapse to remove duplicates

message("Annotating Clariom D transcript clusters...")
anno_raw <- AnnotationDbi::select(
    clariomdhumantranscriptcluster.db,
    keys = rownames(expr_filt),
    keytype = "PROBEID",
    columns = c("SYMBOL", "ENTREZID", "GENENAME")
)
anno_raw$PROBEID <- as.character(anno_raw$PROBEID)
anno_raw$ENTREZID <- as.character(anno_raw$ENTREZID)

# Remove TCs with no Entrez mapping.
anno_nonmissing <- anno_raw[!is.na(anno_raw$ENTREZID) & anno_raw$ENTREZID != "", , drop = FALSE]

# Remove TCs mapping to multiple distinct Entrez IDs.
probe_to_entrez_n <- tapply(
    anno_nonmissing$ENTREZID,
    anno_nonmissing$PROBEID,
    function(x) length(unique(x))
)
unambiguous_probes <- names(probe_to_entrez_n)[probe_to_entrez_n == 1]
anno_unamb <- anno_nonmissing[anno_nonmissing$PROBEID %in% unambiguous_probes, , drop = FALSE]

### Keep one row per PROBEID-ENTREZID; use first non-empty symbol/name if duplicated.
collapse_first <- function(x) {
    x <- x[!is.na(x) & x != ""]
    if (length(x) == 0) NA_character_ else x[1]
}
probe_ids <- unique(anno_unamb$PROBEID)
anno_one <- do.call(rbind, lapply(probe_ids, function(pid) {
    z <- anno_unamb[anno_unamb$PROBEID == pid, , drop = FALSE]
    data.frame(
        PROBEID = pid,
        ENTREZID = unique(z$ENTREZID)[1],
        SYMBOL = collapse_first(z$SYMBOL),
        GENENAME = collapse_first(z$GENENAME),
        stringsAsFactors = FALSE
    )
}))

anno_one$mean_expression <- rowMeans(expr_filt[anno_one$PROBEID, , drop = FALSE])

# When multiple TCs map to the same gene, retain the most highly expressed TC.
anno_one <- anno_one[order(anno_one$ENTREZID, -anno_one$mean_expression), , drop = FALSE]
anno_gene <- anno_one[!duplicated(anno_one$ENTREZID), , drop = FALSE]

expr_gene <- expr_filt[anno_gene$PROBEID, , drop = FALSE]
rownames(expr_gene) <- anno_gene$ENTREZID

write.csv(anno_gene, file.path(out_dir, "tables", "gene_level_annotation_used.csv"), row.names = FALSE)
write.csv(
    data.frame(ENTREZID = rownames(expr_gene), expr_gene, check.names = FALSE),
    file.path(out_dir, "tables", "rma_gene_level_expression_used.csv"),
    row.names = FALSE
)


### limma factorial differential expression

message("Running limma 2x2 genotype x timepoint differential expression...")
condition <- samples$condition
design <- model.matrix(~0 + condition)
colnames(design) <- levels(condition)
rownames(design) <- samples$sample_id
write.csv(data.frame(sample_id = rownames(design), design, check.names = FALSE),
          file.path(out_dir, "tables", "limma_design_matrix.csv"), row.names = FALSE)

contrast_matrix <- limma::makeContrasts(
    KO_vs_Control_24h = KO_24h - Control_24h,
    KO_vs_Control_48h = KO_48h - Control_48h,
    KO_vs_Control_overall = (KO_24h + KO_48h)/2 - (Control_24h + Control_48h)/2,
    Time_24h_vs_48h_overall = (Control_24h + KO_24h)/2 - (Control_48h + KO_48h)/2,
    Time_24h_vs_48h_Control = Control_24h - Control_48h,
    Time_24h_vs_48h_KO = KO_24h - KO_48h,
    Interaction_KOeffect_48h_minus_24h = (KO_48h - Control_48h) - (KO_24h - Control_24h),
    levels = design
)
write.csv(contrast_matrix, file.path(out_dir, "tables", "limma_contrast_matrix.csv"))

fit <- limma::lmFit(expr_gene, design)
fit2 <- limma::contrasts.fit(fit, contrast_matrix)
fit2 <- limma::eBayes(fit2, trend = TRUE, robust = TRUE)

contrast_info <- data.frame(
    contrast = colnames(contrast_matrix),
    title = c(
        "KO vs Control at 24 h",
        "KO vs Control at 48 h",
        "KO vs Control overall (timepoint-adjusted)",
        "24 h vs 48 h overall (genotype-adjusted)",
        "24 h vs 48 h in Control",
        "24 h vs 48 h in KO",
        "Genotype x time interaction"
    ),
    xlab = c(
        "log2 fold change (KO / Control)",
        "log2 fold change (KO / Control)",
        "log2 fold change (KO / Control)",
        "log2 fold change (24 h / 48 h)",
        "log2 fold change (24 h / 48 h; Control)",
        "log2 fold change (24 h / 48 h; KO)",
        "Interaction log2 effect: KO effect at 48 h minus KO effect at 24 h"
    ),
    run_enrichment = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE),
    run_gsea = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE),
    stringsAsFactors = FALSE
)
write.csv(contrast_info, file.path(out_dir, "tables", "contrast_definitions.csv"), row.names = FALSE)

# Shared column annotation for all heatmaps.
ann_col <- data.frame(Genotype = samples$group, Timepoint = samples$timepoint)
rownames(ann_col) <- samples$sample_id

# Heatmap sample order: pheatmap's clustering, turned so 24 h comes first where the tree allows (clustering unchanged).
cluster_samples_24h_first <- function(mat) {
    grDevices::pdf(NULL)
    tree <- pheatmap::pheatmap(mat, scale = "row", cluster_rows = FALSE, silent = TRUE)$tree_col
    grDevices::dev.off()
    weight <- ifelse(as.character(ann_col[tree$labels, "Timepoint"]) == "24h", 1, 2)
    turned <- as.hclust(reorder(as.dendrogram(tree), wts = weight, agglo.FUN = mean))
    stopifnot(isTRUE(all.equal(as.matrix(cophenetic(turned)), as.matrix(cophenetic(tree)))))
    turned
}

# Shared enrichment helpers.
universe_ids <- unique(as.character(rownames(expr_gene)))

safe_enrich_go <- function(gene_ids) {
    if (length(gene_ids) < 3) return(NULL)
    tryCatch(
        clusterProfiler::enrichGO(
            gene = gene_ids,
            universe = universe_ids,
            OrgDb = org.Hs.eg.db,
            keyType = "ENTREZID",
            ont = "BP",
            pAdjustMethod = "BH",
            pvalueCutoff = fdr_cutoff,
            qvalueCutoff = fdr_cutoff,
            readable = TRUE
        ),
        error = function(e) {
            warning("GO enrichment failed: ", conditionMessage(e))
            NULL
        }
    )
}

safe_enrich_kegg <- function(gene_ids) {
    if (length(gene_ids) < 3) return(NULL)
    tryCatch({
        kk <- clusterProfiler::enrichKEGG(
            gene = gene_ids,
            universe = universe_ids,
            organism = "hsa",
            keyType = "ncbi-geneid",
            pAdjustMethod = "BH",
            pvalueCutoff = fdr_cutoff,
            qvalueCutoff = fdr_cutoff,
            use_internal_data = FALSE
        )
        if (!is.null(kk) && nrow(as.data.frame(kk)) > 0) {
            kk <- clusterProfiler::setReadable(kk, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
        }
        kk
    }, error = function(e) {
        warning("KEGG enrichment failed (internet may be unavailable): ", conditionMessage(e))
        NULL
    })
}


# Pre-ranked GSEA uses the signed moderated limma t-statistic for every tested gene.

make_ranked_gene_list <- function(tt) {
    ranks <- as.numeric(tt$t)
    names(ranks) <- as.character(tt$ENTREZID)
    sort(ranks[is.finite(ranks)], decreasing = TRUE)
}

safe_gsea_go <- function(gene_list) {
    if (length(gene_list) < 10) return(NULL)
    tryCatch({
        set.seed(1)
        x <- clusterProfiler::gseGO(
            geneList = gene_list,
            OrgDb = org.Hs.eg.db,
            keyType = "ENTREZID",
            ont = "BP",
            exponent = 1,
            minGSSize = 10,
            maxGSSize = 500,
            eps = 1e-10,
            pvalueCutoff = 1,
            pAdjustMethod = "BH",
            verbose = FALSE,
            seed = TRUE,
            by = "fgsea"
        )
        if (!is.null(x) && nrow(as.data.frame(x)) > 0) {
            x <- tryCatch(
                clusterProfiler::setReadable(x, OrgDb = org.Hs.eg.db, keyType = "ENTREZID"),
                error = function(e) {
                    warning("GO GSEA completed but symbol conversion failed; retaining Entrez IDs: ", conditionMessage(e))
                    x
                }
            )
        }
        x
    }, error = function(e) {
        warning("GO BP GSEA failed: ", conditionMessage(e))
        NULL
    })
}

safe_gsea_kegg <- function(gene_list) {
    if (length(gene_list) < 10) return(NULL)
    tryCatch({
        set.seed(1)
        x <- clusterProfiler::gseKEGG(
            geneList = gene_list,
            organism = "hsa",
            keyType = "ncbi-geneid",
            exponent = 1,
            minGSSize = 10,
            maxGSSize = 500,
            eps = 1e-10,
            pvalueCutoff = 1,
            pAdjustMethod = "BH",
            verbose = FALSE,
            seed = TRUE,
            by = "fgsea"
        )
        if (!is.null(x) && nrow(as.data.frame(x)) > 0) {
            x <- tryCatch(
                clusterProfiler::setReadable(x, OrgDb = org.Hs.eg.db, keyType = "ENTREZID"),
                error = function(e) {
                    warning("KEGG GSEA completed but symbol conversion failed; retaining Entrez IDs: ", conditionMessage(e))
                    x
                }
            )
        }
        x
    }, error = function(e) {
        warning("KEGG GSEA failed (internet may be unavailable): ", conditionMessage(e))
        NULL
    })
}

prepare_gsea_df <- function(df, fdr_cutoff, top_n) {
    df <- df[is.finite(df$NES) & is.finite(df$p.adjust), , drop = FALSE]
    sig <- df[df$p.adjust <= fdr_cutoff, , drop = FALSE]
    if (nrow(sig) == 0) return(data.frame())

    # Show strongest significant positively and negatively enriched gene sets separately.
    pos <- sig[sig$NES > 0, , drop = FALSE]
    neg <- sig[sig$NES < 0, , drop = FALSE]
    pos <- head(pos[order(-pos$NES, pos$p.adjust), , drop = FALSE], top_n)
    neg <- head(neg[order(neg$NES, neg$p.adjust), , drop = FALSE], top_n)
    z <- rbind(pos, neg)
    if (nrow(z) == 0) return(data.frame())
    z$minus_log10_fdr <- -log10(pmax(z$p.adjust, .Machine$double.xmin))
    z$Enrichment <- ifelse(z$NES > 0, "Positive NES", "Negative NES")
    z$DescriptionWrapped <- wrap_text(z$Description)
    z
}

plot_gsea_nes <- function(df, title, out_stub, interaction = FALSE) {
    z <- prepare_gsea_df(df, fdr_cutoff, top_n)
    if (nrow(z) == 0) {
        p <- ggplot(data.frame(x = 0, y = 0), aes(x, y)) +
            annotate("text", x = 0, y = 0,
                     label = "No GSEA gene sets significant at the selected FDR threshold", size = 4) +
            xlim(-1, 1) + ylim(-1, 1) + labs(title = title) +
            theme_void(base_size = 12) + theme(plot.title = element_text(face = "bold", hjust = 0.5))
    } else {
        # Order by NES so negative and positive enrichment are visually separated.
        z <- z[order(z$NES), , drop = FALSE]
        z$DescriptionWrapped <- factor(z$DescriptionWrapped, levels = unique(z$DescriptionWrapped))
        subtitle_text <- if (interaction) {
            "Positive NES: KO effect shifts more positive at 48 h; negative NES: KO effect shifts more negative at 48 h"
        } else {
            "Pre-ranked GSEA using the signed limma moderated t-statistic; BH FDR shown"
        }
        p <- ggplot(z, aes(NES, DescriptionWrapped)) +
            geom_vline(xintercept = 0, linewidth = 0.4, linetype = 2) +
            geom_point(aes(size = setSize, color = minus_log10_fdr), alpha = 0.9) +
            labs(
                title = title,
                subtitle = subtitle_text,
                x = "Normalized enrichment score (NES)", y = NULL,
                size = "Gene-set size", color = expression(-log[10](FDR))
            ) +
            theme_classic(base_size = 11) +
            theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(size = 8.5))
    }
    h <- max(5.5, min(13, 3.5 + 0.28 * max(1, nrow(z))))
    ggsave(paste0(out_stub, ".pdf"), p, width = 9.2, height = h)
    ggsave(paste0(out_stub, ".png"), p, width = 9.2, height = h, dpi = 600)
}

to_df <- function(x) {
    if (is.null(x)) return(data.frame())
    as.data.frame(x)
}

ratio_to_numeric <- function(x) {
    vapply(strsplit(as.character(x), "/", fixed = TRUE), function(z) {
        if (length(z) != 2) return(NA_real_)
        as.numeric(z[1]) / as.numeric(z[2])
    }, numeric(1))
}

wrap_text <- function(x, width = 48) {
    vapply(x, function(s) paste(strwrap(s, width = width), collapse = "\n"), character(1))
}

prepare_enrich_df <- function(df, direction, top_n) {
    df <- df[is.finite(df$p.adjust), , drop = FALSE]
    if (nrow(df) == 0) return(data.frame())
    df <- df[order(df$p.adjust, -df$Count), , drop = FALSE]
    df <- head(df, top_n)
    df$GeneRatioNumeric <- ratio_to_numeric(df$GeneRatio)
    df$minus_log10_fdr <- -log10(pmax(df$p.adjust, .Machine$double.xmin))
    df$Direction <- direction
    df$DescriptionWrapped <- wrap_text(df$Description)
    df
}

plot_directional_enrichment <- function(up_df, down_df, title, out_stub) {
    a <- prepare_enrich_df(up_df, "Upregulated DEG set", top_n)
    b <- prepare_enrich_df(down_df, "Downregulated DEG set", top_n)
    z <- rbind(a, b)

    if (nrow(z) == 0) {
        p <- ggplot(data.frame(x = 0, y = 0), aes(x, y)) +
            annotate("text", x = 0, y = 0, label = "No significant enriched terms at the selected FDR threshold", size = 4) +
            xlim(-1, 1) + ylim(-1, 1) +
            labs(title = title) +
            theme_void(base_size = 12) +
            theme(plot.title = element_text(face = "bold", hjust = 0.5))
    } else {
        z$term_key <- paste(z$Direction, z$DescriptionWrapped, sep = "___")
        z$term_key <- factor(z$term_key, levels = rev(unique(z$term_key)))
        p <- ggplot(z, aes(GeneRatioNumeric, term_key)) +
            geom_point(aes(size = Count, color = minus_log10_fdr), alpha = 0.9) +
            facet_grid(Direction ~ ., scales = "free_y", space = "free_y") +
            scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
            labs(
                title = title,
                subtitle = "Over-representation analysis performed separately for up- and downregulated DEGs",
                x = "Gene ratio", y = NULL, size = "Genes", color = expression(-log[10](FDR))
            ) +
            theme_classic(base_size = 11) +
            theme(
                plot.title = element_text(face = "bold"),
                strip.text.y = element_text(face = "bold"),
                axis.text.y = element_text(size = 8.5),
                legend.position = "right"
            )
    }
    h <- max(5.5, min(13, 3.5 + 0.28 * max(1, nrow(z))))
    ggsave(paste0(out_stub, ".pdf"), p, width = 9.2, height = h)
    ggsave(paste0(out_stub, ".png"), p, width = 9.2, height = h, dpi = 600)
}

results_summary <- data.frame(
    contrast = character(), title = character(), upregulated = integer(), downregulated = integer(),
    GSEA_GO_positive_NES = integer(), GSEA_GO_negative_NES = integer(),
    GSEA_KEGG_positive_NES = integer(), GSEA_KEGG_negative_NES = integer(),
    stringsAsFactors = FALSE
)

process_contrast <- function(i) {
    cname <- contrast_info$contrast[i]
    ctitle <- contrast_info$title[i]
    cxlab <- contrast_info$xlab[i]
    do_enrich <- contrast_info$run_enrichment[i]
    do_gsea <- contrast_info$run_gsea[i]
    message("Processing contrast: ", ctitle)

    table_dir <- file.path(out_dir, "tables", cname)
    figure_dir <- file.path(out_dir, "figures", cname)
    dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

    tt <- limma::topTable(fit2, coef = cname, number = Inf, sort.by = "P")
    tt$ENTREZID <- rownames(tt)
    ann_match <- anno_gene[match(tt$ENTREZID, anno_gene$ENTREZID), c("ENTREZID", "SYMBOL", "GENENAME", "PROBEID")]
    tt <- cbind(ann_match, tt[, setdiff(colnames(tt), "ENTREZID"), drop = FALSE])
    tt$direction <- "Not significant"
    tt$direction[tt$adj.P.Val <= fdr_cutoff & tt$logFC >= log2fc_cutoff] <- "Up"
    tt$direction[tt$adj.P.Val <= fdr_cutoff & tt$logFC <= -log2fc_cutoff] <- "Down"
    tt <- tt[order(tt$adj.P.Val, -abs(tt$logFC)), , drop = FALSE]

    write.csv(tt, file.path(table_dir, paste0("limma_all_genes_", cname, ".csv")), row.names = FALSE)
    write.csv(tt[tt$direction == "Up", , drop = FALSE], file.path(table_dir, "DEG_upregulated.csv"), row.names = FALSE)
    write.csv(tt[tt$direction == "Down", , drop = FALSE], file.path(table_dir, "DEG_downregulated.csv"), row.names = FALSE)

    n_up <- sum(tt$direction == "Up")
    n_down <- sum(tt$direction == "Down")
    message(sprintf("  FDR <= %.3g and |log2FC| >= %.3f: %d up, %d down",
                    fdr_cutoff, log2fc_cutoff, n_up, n_down))

    # Volcano plot
    volc <- tt
    volc$minus_log10_fdr <- -log10(pmax(volc$adj.P.Val, .Machine$double.xmin))
    volc$direction <- factor(volc$direction, levels = c("Down", "Not significant", "Up"))
    label_pool <- volc[volc$direction != "Not significant" & !is.na(volc$SYMBOL), , drop = FALSE]
    label_pool <- head(label_pool[order(label_pool$adj.P.Val), , drop = FALSE], 12)

    p_volcano <- ggplot(volc, aes(logFC, minus_log10_fdr, color = direction)) +
        geom_point(alpha = 0.72, size = 1.5) +
        geom_vline(xintercept = c(-log2fc_cutoff, log2fc_cutoff), linetype = 2, linewidth = 0.45) +
        geom_hline(yintercept = -log10(fdr_cutoff), linetype = 2, linewidth = 0.45) +
        scale_color_manual(values = c("Down" = "#0072B2", "Not significant" = "grey72", "Up" = "#D55E00")) +
        ggrepel::geom_text_repel(
            data = label_pool, aes(label = SYMBOL), size = 3.0, max.overlaps = Inf,
            box.padding = 0.35, point.padding = 0.25, show.legend = FALSE
        ) +
        labs(
            title = ctitle,
            subtitle = sprintf("BH FDR <= %.3g; |fold change| >= %.2f", fdr_cutoff, 2^log2fc_cutoff),
            x = cxlab, y = expression(-log[10](FDR)), color = NULL
        ) +
        theme_classic(base_size = 12) +
        theme(plot.title = element_text(face = "bold"), legend.position = "top")
    ggsave(file.path(figure_dir, "Figure_volcano.pdf"), p_volcano, width = 7.5, height = 6)
    ggsave(file.path(figure_dir, "Figure_volcano.png"), p_volcano, width = 7.5, height = 6, dpi = 600)

    # Contrast-specific heatmap
    deg_ids <- tt$ENTREZID[tt$direction != "Not significant"]
    has_thresholded_degs <- length(deg_ids) > 0
    if (!has_thresholded_degs) deg_ids <- head(tt$ENTREZID, 50)
    heat_ids <- head(deg_ids, 50)
    heat_mat <- expr_gene[heat_ids, , drop = FALSE]
    heat_symbols <- anno_gene$SYMBOL[match(rownames(heat_mat), anno_gene$ENTREZID)]
    heat_symbols[is.na(heat_symbols) | heat_symbols == ""] <- rownames(heat_mat)[is.na(heat_symbols) | heat_symbols == ""]
    rownames(heat_mat) <- make.unique(heat_symbols)
    heat_title <- if (has_thresholded_degs) paste("Top DEGs:", ctitle) else paste("Top genes by FDR:", ctitle, "(no thresholded DEGs)")

    col_tree <- cluster_samples_24h_first(heat_mat)
    pdf(file.path(figure_dir, "Figure_DEG_heatmap.pdf"), width = 8, height = 10)
    pheatmap::pheatmap(heat_mat, scale = "row", annotation_col = ann_col, show_colnames = TRUE,
                       fontsize_row = 7, border_color = NA, cluster_rows = nrow(heat_mat) > 1, cluster_cols = col_tree, main = heat_title)
    dev.off()
    png(file.path(figure_dir, "Figure_DEG_heatmap.png"), width = 8, height = 10, units = "in", res = 600)
    pheatmap::pheatmap(heat_mat, scale = "row", annotation_col = ann_col, show_colnames = TRUE,
                       fontsize_row = 7, border_color = NA, cluster_rows = nrow(heat_mat) > 1, cluster_cols = col_tree, main = heat_title)
    dev.off()

    if (do_enrich) {
        message("  Running GO BP and KEGG enrichment...")
        up_ids <- unique(as.character(tt$ENTREZID[tt$direction == "Up"]))
        down_ids <- unique(as.character(tt$ENTREZID[tt$direction == "Down"]))
        go_up_df <- to_df(safe_enrich_go(up_ids))
        go_down_df <- to_df(safe_enrich_go(down_ids))
        kegg_up_df <- to_df(safe_enrich_kegg(up_ids))
        kegg_down_df <- to_df(safe_enrich_kegg(down_ids))
        write.csv(go_up_df, file.path(table_dir, "GO_BP_upregulated_DEGs.csv"), row.names = FALSE)
        write.csv(go_down_df, file.path(table_dir, "GO_BP_downregulated_DEGs.csv"), row.names = FALSE)
        write.csv(kegg_up_df, file.path(table_dir, "KEGG_upregulated_DEGs.csv"), row.names = FALSE)
        write.csv(kegg_down_df, file.path(table_dir, "KEGG_downregulated_DEGs.csv"), row.names = FALSE)
        plot_directional_enrichment(go_up_df, go_down_df, paste("GO Biological Process:", ctitle),
                                    file.path(figure_dir, "Figure_GO_BP_up_vs_down"))
        plot_directional_enrichment(kegg_up_df, kegg_down_df, paste("KEGG pathways:", ctitle),
                                    file.path(figure_dir, "Figure_KEGG_up_vs_down"))
    }

    # Pre-ranked GSEA on the full limma-ranked gene list; independent of the DEG cutoff.
    gsea_go_pos <- 0L
    gsea_go_neg <- 0L
    gsea_kegg_pos <- 0L
    gsea_kegg_neg <- 0L
    if (do_gsea) {
        message("  Running pre-ranked GO BP and KEGG GSEA on the full limma t-statistic ranking...")
        gene_list <- make_ranked_gene_list(tt)
        write.csv(
            data.frame(ENTREZID = names(gene_list), limma_moderated_t = unname(gene_list)),
            file.path(table_dir, "GSEA_ranked_gene_list_limma_t.csv"), row.names = FALSE
        )

        gsea_go_df <- to_df(safe_gsea_go(gene_list))
        gsea_kegg_df <- to_df(safe_gsea_kegg(gene_list))
        write.csv(gsea_go_df, file.path(table_dir, "GSEA_GO_BP_all_gene_sets.csv"), row.names = FALSE)
        write.csv(gsea_kegg_df, file.path(table_dir, "GSEA_KEGG_all_gene_sets.csv"), row.names = FALSE)

        gsea_go_sig <- if (nrow(gsea_go_df) > 0) gsea_go_df[!is.na(gsea_go_df$p.adjust) & gsea_go_df$p.adjust <= fdr_cutoff, , drop = FALSE] else data.frame()
        gsea_kegg_sig <- if (nrow(gsea_kegg_df) > 0) gsea_kegg_df[!is.na(gsea_kegg_df$p.adjust) & gsea_kegg_df$p.adjust <= fdr_cutoff, , drop = FALSE] else data.frame()
        write.csv(gsea_go_sig, file.path(table_dir, "GSEA_GO_BP_significant_FDR.csv"), row.names = FALSE)
        write.csv(gsea_kegg_sig, file.path(table_dir, "GSEA_KEGG_significant_FDR.csv"), row.names = FALSE)

        gsea_go_pos <- sum(gsea_go_sig$NES > 0, na.rm = TRUE)
        gsea_go_neg <- sum(gsea_go_sig$NES < 0, na.rm = TRUE)
        gsea_kegg_pos <- sum(gsea_kegg_sig$NES > 0, na.rm = TRUE)
        gsea_kegg_neg <- sum(gsea_kegg_sig$NES < 0, na.rm = TRUE)

        is_interaction <- identical(cname, "Interaction_KOeffect_48h_minus_24h")
        plot_gsea_nes(gsea_go_df, paste("GO Biological Process GSEA:", ctitle),
                      file.path(figure_dir, "Figure_GSEA_GO_BP_NES"), interaction = is_interaction)
        plot_gsea_nes(gsea_kegg_df, paste("KEGG GSEA:", ctitle),
                      file.path(figure_dir, "Figure_GSEA_KEGG_NES"), interaction = is_interaction)
    }

    data.frame(
        contrast = cname, title = ctitle, upregulated = n_up, downregulated = n_down,
        GSEA_GO_positive_NES = gsea_go_pos, GSEA_GO_negative_NES = gsea_go_neg,
        GSEA_KEGG_positive_NES = gsea_kegg_pos, GSEA_KEGG_negative_NES = gsea_kegg_neg,
        stringsAsFactors = FALSE
    )
}

summary_list <- lapply(seq_len(nrow(contrast_info)), process_contrast)
results_summary <- do.call(rbind, summary_list)
write.csv(results_summary, file.path(out_dir, "tables", "DEG_counts_all_contrasts.csv"), row.names = FALSE)


### Summary

summary_lines <- c(
    "Human Clariom D standard-RMA factorial analysis summary",
    "=====================================================",
    sprintf("Samples: %d total; %d KO; %d Control; %d at 24h; %d at 48h",
            nrow(samples), sum(samples$group == "KO"), sum(samples$group == "Control"),
            sum(samples$timepoint == "24h"), sum(samples$timepoint == "48h")),
    "KO samples: 4, 5, 6, 9, 10",
    "Control samples: 1, 2, 3, 7, 8",
    "24h samples: 1, 2, 3, 4, 5, 6",
    "48h samples: 7, 8, 9, 10",
    "Raw preprocessing: oligo RMA, target='core' (background correction + quantile normalization + summarization)",
    sprintf("Expression filter: RMA log2 expression > %.3f in at least %d samples (default chosen to match the smallest replicate group)", min_expr, min_samples),
    "Gene annotation: clariomdhumantranscriptcluster.db",
    "Ambiguous transcript clusters mapping to >1 Entrez gene were removed.",
    "When multiple transcript clusters mapped to one Entrez gene, the transcript cluster with highest mean expression was retained.",
    "Differential expression: limma 2x2 cell-means model (genotype x timepoint), eBayes trend=TRUE robust=TRUE",
    "Primary contrasts include genotype effects at each timepoint, overall genotype effect, time effects overall/within genotype, and genotype x time interaction.",
    "Overall genotype/time effects are equal-cell weighted across the two factor levels.",
    sprintf("DEG threshold: BH FDR <= %.4g and |log2FC| >= %.4f (|FC| >= %.3f)", fdr_cutoff, log2fc_cutoff, 2^log2fc_cutoff),
    "GO enrichment: Biological Process, enrichGO, BH correction, tested annotated genes used as universe",
    "KEGG enrichment: enrichKEGG, Homo sapiens (hsa), BH correction, tested annotated genes used as universe",
    "GO/KEGG over-representation analysis is run for genotype/time contrasts; the interaction is kept as a DE contrast but not labelled as pathway up/down.",
    "Pre-ranked GSEA: GO Biological Process and KEGG for all contrasts using the signed limma moderated t-statistic across all tested genes.",
    "GSEA parameters: BH FDR, min gene-set size 10, max gene-set size 500, fgsea engine, deterministic seed=1.",
    "For ordinary contrasts, positive NES indicates enrichment toward the positive side of the stated contrast and negative NES toward the negative side.",
    "For the genotype x time interaction, positive NES indicates the KO effect becomes more positive at 48 h relative to 24 h; negative NES indicates the opposite shift.",
    "Interpretation: over-representation among up/down DEG sets does not by itself demonstrate pathway activation/inhibition.",
    sprintf("Generated: %s", format(Sys.time(), tz = "UTC", usetz = TRUE))
)
writeLines(summary_lines, file.path(out_dir, "analysis_summary.txt"))

capture.output(sessionInfo(), file = file.path(out_dir, "R_sessionInfo.txt"))

cat("\nAnalysis complete.\n")
cat(sprintf("Gene-level features tested: %d\n", nrow(expr_gene)))
print(results_summary)
cat(sprintf("Results: %s\n", out_dir))

cat("\nRun finished: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n", sep = "")
globalCallingHandlers(NULL)
sink()
close(log_con)
'''

GENE_NAMES_R = r'''# Updates cluster names: checks labels against current HGNC symbols and matches positions to current Ensembl genes.
#
# Current_Label, the label the rna-class step uses:
#   - cluster with an Entrez gene: that gene's current HGNC symbol
#   - NetAffx symbol naming a gene on the other strand only (mostly circRNAs): the first ncRNA catalogue ID, else the cluster ID
#   - at least half inside a named same-strand Ensembl gene: the gene name if the cluster is that gene, else "<old label> (in <gene>)"
#   - at least half inside an unnamed Ensembl gene that it matches: its ENSG ID
#   - otherwise the old label, with renamed and alias symbols updated
#
# Arguments: annotation_dir r_lib install_missing [gtf_file] [gtf_label]
# annotation_dir holds NetAffx_na36_annotation.tsv and receives current_gene_names.tsv, a summary and a README.
# Missing HGNC and Ensembl files are downloaded into annotation_dir/reference/ (needs internet).
# gtf_file and gtf_label pick a different Ensembl gene file.

arg_names <- c("annotation_dir", "r_lib", "install_missing", "gtf_file", "gtf_label")
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 3:5) {
    stop("Expected 3 to 5 arguments: annotation_dir r_lib install_missing [gtf_file] [gtf_label]")
}

anno_dir <- normalizePath(args[1], mustWork = FALSE)
dir.create(anno_dir, recursive = TRUE, showWarnings = FALSE)

### Log file

# Everything printed during the run is also saved to analysis_console.log in the annotation folder.
log_con <- file(file.path(anno_dir, "analysis_console.log"), open = "wt", encoding = "UTF-8")
sink(log_con, split = TRUE)
# Messages, warnings and any error that stops the run go into the log too.
call_text <- function(cond) if (is.null(conditionCall(cond))) "" else paste0(" in ", deparse(conditionCall(cond))[1], " ")
globalCallingHandlers(
    message = function(m) if (sink.number() == 1) {
        cat(conditionMessage(m))
        invokeRestart("muffleMessage")
    },
    warning = function(w) if (sink.number() == 1) {
        cat("Warning", call_text(w), ": ", conditionMessage(w), "\n", sep = "")
        invokeRestart("muffleWarning")
    },
    error = function(e) {
        while (sink.number() > 0) sink()
        writeLines(paste0("Error", call_text(e), ": ", conditionMessage(e), "\nExecution halted"), log_con)
        close(log_con)
    }
)
cat("Run started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n",
    "Script: ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), "\n",
    R.version.string, "\n",
    "Arguments:\n", paste0("  ", arg_names[seq_along(args)], ": ", args, "\n"), "\n", sep = "")

options(stringsAsFactors = FALSE, timeout = 3600)
ref_dir <- file.path(anno_dir, "reference")
dir.create(ref_dir, recursive = TRUE, showWarnings = FALSE)
r_lib <- normalizePath(args[2], mustWork = FALSE)
install_missing <- tolower(args[3]) == "true"

### Packages

dir.create(r_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(r_lib, .libPaths()))
cran_pkgs <- c("data.table")
bioc_pkgs <- c("GenomicRanges", "AnnotationDbi", "clariomdhumantranscriptcluster.db")
ensure_packages <- function() {
    missing_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing_cran) > 0) {
        if (!install_missing) stop("Missing CRAN packages: ", paste(missing_cran, collapse=", "))
        install.packages(missing_cran, repos="https://cloud.r-project.org", lib=r_lib)
    }

    missing_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing_bioc) > 0) {
        if (!install_missing) stop("Missing Bioconductor packages: ", paste(missing_bioc, collapse=", "))
        if (!requireNamespace("BiocManager", quietly = TRUE)) {
            install.packages("BiocManager", repos="https://cloud.r-project.org", lib=r_lib)
        }
        BiocManager::install(missing_bioc, ask=FALSE, update=FALSE, lib=r_lib)
    }
}
ensure_packages()
suppressPackageStartupMessages({
    library(data.table)
    library(GenomicRanges)
    library(AnnotationDbi)
    library(clariomdhumantranscriptcluster.db)
})

netaffx_file <- file.path(anno_dir, "NetAffx_na36_annotation.tsv")
if (!file.exists(netaffx_file)) stop("NetAffx annotation not found: ", netaffx_file, ". Run the netaffx step first.")

### Reference files (kept in reference/ with the date they were fetched)

fetch <- function(url, dest) {
    if (file.exists(dest)) {
        message("Using existing ", basename(dest))
        return(invisible(dest))
    }
    message("Downloading ", url)
    tmp <- paste0(dest, ".part")
    download.file(url, tmp, mode = "wb", quiet = TRUE)
    file.rename(tmp, dest)
    cat(sprintf("%s\t%s\t%s\n", basename(dest), url, format(Sys.Date())),
        file = file.path(ref_dir, "downloaded_files.tsv"), append = TRUE)
    invisible(dest)
}

HGNC_BASE <- "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/"
hgnc_file <- fetch(paste0(HGNC_BASE, "hgnc_complete_set.txt"), file.path(ref_dir, "hgnc_complete_set.txt"))
wd_file <- fetch(paste0(HGNC_BASE, "withdrawn.txt"), file.path(ref_dir, "hgnc_withdrawn.txt"))

if (length(args) >= 4) {
    gtf_file <- normalizePath(args[4], mustWork = TRUE)
} else {
    existing <- list.files(ref_dir, pattern = "\\.gtf\\.gz$", full.names = TRUE)
    if (length(existing) > 1) {
        stop("More than one .gtf.gz in ", ref_dir, ": ", paste(basename(existing), collapse = ", "),
             ". Keep one, or give the one to use as the gtf_file argument.")
    }
    if (length(existing) == 1) {
        gtf_file <- existing[1]
        message("Using existing ", basename(gtf_file))
    } else {
        ens_dir <- "https://ftp.ensembl.org/pub/current_gtf/homo_sapiens/"
        listing <- readLines(ens_dir, warn = FALSE)
        gtf_name <- unique(regmatches(listing, regexpr("Homo_sapiens\\.GRCh38\\.[0-9]+\\.gtf\\.gz", listing)))
        if (length(gtf_name) != 1) stop("Could not find the current Ensembl GTF in ", ens_dir,
                                        ". Download it yourself and give its path as the gtf_file argument.")
        gtf_file <- fetch(paste0(ens_dir, gtf_name), file.path(ref_dir, gtf_name))
    }
}
gtf_head <- readLines(gzfile(gtf_file), n = 20L)
header_value <- function(key) {
    v <- sub(paste0("^#!", key, " "), "", grep(paste0("^#!", key, " "), gtf_head, value = TRUE))
    if (length(v)) v[1] else NA_character_
}
gtf_label <- if (length(args) >= 5) {
    args[5]
} else if (grepl("^Homo_sapiens\\.GRCh38\\.[0-9]+\\.gtf\\.gz$", basename(gtf_file))) {
    paste("Ensembl GRCh38 release", sub("^Homo_sapiens\\.GRCh38\\.([0-9]+)\\.gtf\\.gz$", "\\1", basename(gtf_file)))
} else if (!is.na(header_value("genebuild-last-updated"))) {
    sprintf("Ensembl %s geneset, genebuild last updated %s (%s)",
            header_value("genome-build"), header_value("genebuild-last-updated"), basename(gtf_file))
} else {
    sprintf("%s (file dated %s)", basename(gtf_file), format(file.info(gtf_file)$mtime, "%Y-%m-%d"))
}

### Old labels

# The Entrez symbol (Bioconductor) first, else the NetAffx identifier from the netaffx step.
message("Reading the NetAffx annotation...")
x <- fread(netaffx_file, sep = "\t", quote = "", na.strings = c("", "NA"),
           select = c("ID", "NetAffx_Best_ID", "NetAffx_Best_ID_source", "Catalogue_IDs", "Location"))
setnames(x, "ID", "PROBEID")
message(sprintf("  %d transcript clusters", nrow(x)))

message("Looking up Entrez genes in clariomdhumantranscriptcluster.db...")
db_keys <- intersect(x$PROBEID, keys(clariomdhumantranscriptcluster.db, keytype = "PROBEID"))
sel <- as.data.table(suppressMessages(AnnotationDbi::select(
    clariomdhumantranscriptcluster.db, keys = db_keys, keytype = "PROBEID",
    columns = c("SYMBOL", "ENTREZID", "GENENAME"))))
first_or_na <- function(v) { v <- unique(v[!is.na(v) & v != ""]); if (length(v)) v[1] else NA_character_ }
all_or_na <- function(v) { v <- unique(v[!is.na(v) & v != ""]); if (length(v)) paste(v, collapse = "; ") else NA_character_ }
ez <- sel[, .(Entrez_symbol = first_or_na(SYMBOL), Entrez_ids = all_or_na(ENTREZID)), by = PROBEID]
x <- merge(x, ez, by = "PROBEID", all.x = TRUE, sort = FALSE)
x[, has_entrez := !is.na(Entrez_symbol)]
x[, Original_Best_ID := fifelse(has_entrez, Entrez_symbol, NetAffx_Best_ID)]
x[, Original_Best_ID_source := fifelse(has_entrez, "Entrez symbol (clariomdhumantranscriptcluster.db)", NetAffx_Best_ID_source)]
x[, label_type := fifelse(grepl("symbol", Original_Best_ID_source), "gene symbol",
                  fifelse(grepl("AceView", Original_Best_ID_source), "AceView name",
                  fifelse(grepl("mrna_assignment", Original_Best_ID_source), "ncRNA/transcript catalogue ID",
                          "cluster ID only")))]

### 1. Gene symbols -> HGNC

message("Reading HGNC tables...")
hgnc <- fread(hgnc_file, sep = "\t", quote = "\"", na.strings = c("", "NA"), colClasses = list(character = "entrez_id"))
need <- c("symbol", "name", "locus_type", "alias_symbol", "prev_symbol", "entrez_id", "ensembl_gene_id")
if (length(setdiff(need, names(hgnc)))) stop("HGNC file is missing columns: ", paste(setdiff(need, names(hgnc)), collapse = ", "))
wd <- fread(wd_file, sep = "\t", quote = "\"", na.strings = c("", "NA"))
wd_sym_col <- grep("withdrawn_symbol", names(wd), ignore.case = TRUE, value = TRUE)[1]
wd_merge_col <- grep("merged", names(wd), ignore.case = TRUE, value = TRUE)[1]
if (is.na(wd_sym_col)) stop("HGNC withdrawn file has no WITHDRAWN_SYMBOL column.")

explode <- function(col) {
    d <- hgnc[!is.na(get(col)), .(old = unlist(strsplit(get(col), "|", fixed = TRUE))), by = .(symbol)]
    d[, old := trimws(old)][old != ""]
}
prev_map <- explode("prev_symbol")[, .(renamed_to = paste(unique(symbol), collapse = "; ")), by = old]
alias_map <- explode("alias_symbol")[, .(alias_of = paste(unique(symbol), collapse = "; ")), by = old]
wd_map <- data.table(old = wd[[wd_sym_col]],
                     merged_into = if (is.na(wd_merge_col)) NA_character_ else
                         vapply(regmatches(wd[[wd_merge_col]], gregexpr("HGNC:[0-9]+\\|[^|]+\\|", wd[[wd_merge_col]])),
                                function(m) if (length(m)) paste(sub("^HGNC:[0-9]+\\|([^|]+)\\|$", "\\1", m), collapse = "; ") else NA_character_,
                                character(1)))
wd_map <- wd_map[!is.na(old), .(merged_into = paste(na.omit(unique(merged_into)), collapse = "; ")), by = old]
hgnc_by_symbol <- hgnc[, .(symbol, HGNC_locus_type = locus_type)]
hgnc_by_entrez <- hgnc[!is.na(entrez_id), .(entrez_id, HGNC_symbol_of_entrez = symbol)][!duplicated(entrez_id)]
ens_to_entrez <- hgnc[!is.na(ensembl_gene_id) & !is.na(entrez_id), .(ensembl_gene_id, entrez_id)][!duplicated(ensembl_gene_id)]

x[, sym := fifelse(label_type == "gene symbol", Original_Best_ID, NA_character_)]
x <- merge(x, hgnc_by_symbol, by.x = "sym", by.y = "symbol", all.x = TRUE, sort = FALSE)
x <- merge(x, prev_map, by.x = "sym", by.y = "old", all.x = TRUE, sort = FALSE)
x <- merge(x, alias_map, by.x = "sym", by.y = "old", all.x = TRUE, sort = FALSE)
x <- merge(x, wd_map, by.x = "sym", by.y = "old", all.x = TRUE, sort = FALSE)
x[, HGNC_status := fifelse(is.na(sym), NA_character_,
                   fifelse(!is.na(HGNC_locus_type), "current",
                   fifelse(!is.na(renamed_to), "renamed",
                   fifelse(!is.na(alias_of), "alias",
                   fifelse(!is.na(merged_into) | sym %in% wd_map$old, "withdrawn", "not an HGNC symbol")))))]
x[, HGNC_current_symbol := fcase(HGNC_status == "current", sym,
                                 HGNC_status == "renamed", renamed_to,
                                 HGNC_status == "alias", alias_of,
                                 HGNC_status == "withdrawn" & !is.na(merged_into) & merged_into != "", merged_into,
                                 default = NA_character_)]
# Clusters with one Entrez gene: the HGNC symbol of that Entrez ID is exact, so it wins.
x[, entrez_single := fifelse(!is.na(Entrez_ids) & !grepl(";", Entrez_ids, fixed = TRUE), Entrez_ids, NA_character_)]
x <- merge(x, hgnc_by_entrez, by.x = "entrez_single", by.y = "entrez_id", all.x = TRUE, sort = FALSE)
x[has_entrez == TRUE & !is.na(HGNC_symbol_of_entrez),
  `:=`(HGNC_current_symbol = HGNC_symbol_of_entrez,
       HGNC_status = fifelse(HGNC_symbol_of_entrez == sym, "current", "renamed"))]
# A symbol is only replaced when HGNC gives exactly one current symbol for it.
x[, label_sym := fifelse(!is.na(HGNC_current_symbol) & !grepl(";", HGNC_current_symbol, fixed = TRUE),
                         HGNC_current_symbol, Original_Best_ID)]

### 2. Cluster position -> current Ensembl genes

message("Reading Ensembl genes from ", basename(gtf_file), " (gene lines only)...")
con <- gzfile(gtf_file, "r")
gene_lines <- character(0)
repeat {
    l <- readLines(con, n = 500000L)
    if (!length(l)) break
    gene_lines <- c(gene_lines, l[grepl("\tgene\t", l, fixed = TRUE)])
}
close(con)
if (!length(gene_lines)) stop(basename(gtf_file), " has no 'gene' lines; is it a gene annotation GTF?")
attr_of <- function(a, key) {
    has <- grepl(paste0(key, " \""), a, fixed = TRUE)
    out <- rep(NA_character_, length(a))
    out[has] <- sub(paste0(".*", key, " \"([^\"]*)\".*"), "\\1", a[has])
    out
}
gf <- tstrsplit(gene_lines, "\t", fixed = TRUE)
biotype <- attr_of(gf[[9]], "gene_biotype")        # Ensembl GTFs
if (all(is.na(biotype))) biotype <- attr_of(gf[[9]], "gene_type")   # GENCODE-style files
genes <- data.table(chr = sub("^M$", "MT", sub("^chr", "", gf[[1]])),
                    start = as.integer(gf[[4]]), end = as.integer(gf[[5]]), strand = gf[[7]],
                    gene_id = sub("\\.[0-9]+$", "", attr_of(gf[[9]], "gene_id")),
                    gene_name = attr_of(gf[[9]], "gene_name"), gene_biotype = biotype)
rm(gene_lines, gf, biotype)
message(sprintf("  %d genes from %s; %d with a name", nrow(genes), gtf_label, sum(!is.na(genes$gene_name))))

loc_str <- fifelse(is.na(x$Location), "", x$Location)
m <- regmatches(loc_str, regexec("^(?:chr)?([^:]+):([0-9]+)-([0-9]+)\\(([+-])\\)$", loc_str, perl = TRUE))
ok <- lengths(m) == 5
tc <- data.table(i = which(ok),
                 chr = sub("^M$", "MT", vapply(m[ok], `[`, "", 2)),
                 start = as.integer(vapply(m[ok], `[`, "", 3)),
                 end = as.integer(vapply(m[ok], `[`, "", 4)),
                 strand = vapply(m[ok], `[`, "", 5))
main_chr <- c(1:22, "X", "Y")
found <- mean(tc$chr[tc$chr %in% main_chr] %in% genes$chr)
if (found < 0.99) {
    stop(sprintf("Only %.0f%% of clusters on chromosomes 1-22/X/Y have a matching chromosome name in %s.\n",
                 100 * found, basename(gtf_file)),
         "Chromosome names in the gene file look like: ", paste(head(unique(genes$chr), 8), collapse = ", "),
         "\nUse a GTF with chromosome names 1, 2, ... or chr1, chr2, ... (not accessions such as CM000663.2).")
}
tc_gr <- GRanges(tc$chr, IRanges(tc$start, tc$end), strand = tc$strand)
g_gr <- GRanges(genes$chr, IRanges(genes$start, genes$end), strand = genes$strand)
hits <- suppressWarnings(findOverlaps(tc_gr, g_gr, ignore.strand = TRUE))  # warns about unplaced scaffolds only
h <- data.table(q = queryHits(hits), s = subjectHits(hits))
h[, ov := width(pintersect(ranges(tc_gr)[q], ranges(g_gr)[s]))]
h[, `:=`(frac_cluster = ov / width(tc_gr)[q], frac_gene = ov / width(g_gr)[s],
         same_strand = tc$strand[q] == genes$strand[s],
         label = fifelse(is.na(genes$gene_name[s]), genes$gene_id[s], genes$gene_name[s]),
         gene_id = genes$gene_id[s], gene_name = genes$gene_name[s], biotype = genes$gene_biotype[s])]
setorder(h, q, -frac_cluster, -frac_gene)
best <- h[same_strand == TRUE, .SD[1], by = q]
same_l <- h[same_strand == TRUE, .(Ensembl_same_strand_genes = paste(unique(label), collapse = "; "),
                                   Ensembl_genes_spanned_ids = { s <- unique(gene_id[frac_gene >= 0.5])
                                                                 if (length(s)) paste(s, collapse = "; ") else NA_character_ }), by = q]
anti_l <- unique(h[same_strand == FALSE, .(q, gene_id, label)])[
    , .(Ensembl_antisense_genes = paste(label, collapse = "; "), Ensembl_antisense_gene_ids = paste(gene_id, collapse = "; ")), by = q]

x[, `:=`(Ensembl_gene_id = NA_character_, Ensembl_gene_name = NA_character_, Ensembl_gene_biotype = NA_character_,
         Ensembl_fraction_of_cluster_covered = NA_real_, Ensembl_fraction_of_gene_covered = NA_real_,
         Ensembl_same_strand_genes = NA_character_, Ensembl_genes_spanned_ids = NA_character_,
         Ensembl_antisense_genes = NA_character_, Ensembl_antisense_gene_ids = NA_character_)]
x[tc$i[best$q], `:=`(Ensembl_gene_id = best$gene_id, Ensembl_gene_name = best$gene_name, Ensembl_gene_biotype = best$biotype,
                     Ensembl_fraction_of_cluster_covered = round(best$frac_cluster, 3),
                     Ensembl_fraction_of_gene_covered = round(best$frac_gene, 3))]
x[tc$i[same_l$q], `:=`(Ensembl_same_strand_genes = same_l$Ensembl_same_strand_genes,
                       Ensembl_genes_spanned_ids = same_l$Ensembl_genes_spanned_ids)]
x[tc$i[anti_l$q], `:=`(Ensembl_antisense_genes = anti_l$Ensembl_antisense_genes,
                       Ensembl_antisense_gene_ids = anti_l$Ensembl_antisense_gene_ids)]
x <- merge(x, ens_to_entrez, by.x = "Ensembl_gene_id", by.y = "ensembl_gene_id", all.x = TRUE, sort = FALSE)
setnames(x, "entrez_id", "Ensembl_gene_entrez")

biotype_class <- function(b) {
    fcase(is.na(b), NA_character_,
          grepl("pseudogene", b), "Pseudogene",
          b == "protein_coding" | grepl("^(IG|TR)_", b), "Protein-coding",
          b == "lncRNA", "lncRNA / other long ncRNA",
          b == "miRNA", "Precursor miRNA",
          b %in% c("snRNA", "snoRNA", "scaRNA", "misc_RNA", "rRNA", "Mt_rRNA", "Mt_tRNA", "ribozyme",
                   "sRNA", "scRNA", "vault_RNA", "Y_RNA"), "Other small ncRNA",
          default = "Other")
}
x[, Ensembl_current_class := biotype_class(Ensembl_gene_biotype)]

### Verdict and Current_Label

covered <- !is.na(x$Ensembl_fraction_of_cluster_covered) & x$Ensembl_fraction_of_cluster_covered >= 0.5
named <- covered & !is.na(x$Ensembl_gene_name)
x[, same_feature := covered & !is.na(Ensembl_fraction_of_gene_covered) & Ensembl_fraction_of_gene_covered >= 0.5]
x[, name_status := fcase(
    label_type == "gene symbol" & HGNC_status == "current", "symbol current",
    label_type == "gene symbol" & HGNC_status == "renamed", "symbol renamed",
    label_type == "gene symbol" & HGNC_status == "alias", "symbol is an alias",
    label_type == "gene symbol" & HGNC_status == "withdrawn", "symbol withdrawn",
    label_type == "gene symbol" & named, "not HGNC; Ensembl gene now at locus",
    label_type == "gene symbol" & covered, "not HGNC; unnamed Ensembl gene (ENSG ID only) at locus",
    label_type == "gene symbol", "not HGNC; no Ensembl gene covering cluster",
    named, "now inside a named Ensembl gene",
    covered, "now inside an unnamed Ensembl gene (ENSG ID only)",
    !is.na(Ensembl_same_strand_genes), "only partly overlaps an Ensembl gene",
    default = "no Ensembl gene on this strand")]

# NetAffx symbol that names a gene on the other strand only (no same-strand gene of that name).
split_l <- function(v) strsplit(fifelse(is.na(v), "", v), "; ", fixed = TRUE)
anti_names <- split_l(x$Ensembl_antisense_genes)
same_names <- split_l(x$Ensembl_same_strand_genes)
x[, wrong_strand_symbol := !has_entrez & label_type == "gene symbol" &
      mapply(function(a, b, s, ss) any(c(a, b) %in% s) && !any(c(a, b) %in% ss),
             Original_Best_ID, label_sym, anti_names, same_names)]
# Their new label: the first ncRNA catalogue ID that isn't Ensembl or Havana, else the cluster ID.
first_nc_cat <- vapply(split_l(x$Catalogue_IDs), function(cats) {
    cats <- cats[cats != "" & !grepl("^(Ensembl|Havana):", cats)]
    if (!length(cats)) return(NA_character_)
    sub("^NONCODE:", "", cats[1])
}, character(1))
x[, first_nc_catalogue_id := first_nc_cat]

x[, Inside_named_gene := !has_entrez & named & !wrong_strand_symbol]
x[, c("Current_Label", "Current_Label_source") := {
    lab <- label_sym
    src <- fifelse(label_sym != Original_Best_ID, "HGNC current symbol", Original_Best_ID_source)
    src[has_entrez & label_sym == Original_Best_ID] <- "Entrez symbol (clariomdhumantranscriptcluster.db)"
    src[has_entrez & label_sym != Original_Best_ID] <- "HGNC current symbol of the Entrez gene"
    w <- wrong_strand_symbol
    lab[w] <- fifelse(is.na(first_nc_catalogue_id[w]), PROBEID[w], first_nc_catalogue_id[w])
    src[w] <- fifelse(is.na(first_nc_catalogue_id[w]),
                      "cluster ID (NetAffx symbol named the opposite-strand gene)",
                      "ncRNA catalogue ID (NetAffx symbol named the opposite-strand gene)")
    n <- Inside_named_gene
    same_name <- n & (same_feature | label_sym == Ensembl_gene_name)
    lab[same_name] <- Ensembl_gene_name[same_name]
    src[same_name] <- "Ensembl gene name (cluster is that gene)"
    part <- n & !same_name
    lab[part] <- paste0(label_sym[part], " (in ", Ensembl_gene_name[part], ")")
    src[part] <- "old label + Ensembl gene containing the cluster"
    u <- !has_entrez & !w & !n & covered & same_feature & is.na(Ensembl_gene_name) &
         !(label_type == "gene symbol" & HGNC_status %in% c("current", "renamed", "alias"))
    lab[u] <- Ensembl_gene_id[u]
    src[u] <- "Ensembl gene ID (cluster is that gene)"
    list(lab, src)
}]
x[, label_changes := Current_Label != Original_Best_ID]

### Outputs

out_cols <- c("PROBEID", "Current_Label", "Current_Label_source", "Original_Best_ID", "Original_Best_ID_source",
              "label_type", "name_status", "label_changes", "Inside_named_gene", "wrong_strand_symbol",
              "HGNC_status", "HGNC_current_symbol", "Entrez_ids",
              "Ensembl_gene_id", "Ensembl_gene_name", "Ensembl_gene_biotype", "Ensembl_gene_entrez",
              "Ensembl_fraction_of_cluster_covered", "Ensembl_fraction_of_gene_covered", "Ensembl_current_class",
              "Ensembl_same_strand_genes", "Ensembl_genes_spanned_ids", "Ensembl_antisense_genes",
              "Ensembl_antisense_gene_ids", "Catalogue_IDs", "Location")
setorder(x, PROBEID)
fwrite(x[, ..out_cols], file.path(anno_dir, "current_gene_names.tsv"), sep = "\t", quote = FALSE, na = "NA")

summ <- x[, .(transcript_clusters = .N, label_changes = sum(label_changes), inside_named_gene = sum(Inside_named_gene)),
          by = .(label_type, name_status)][order(label_type, -transcript_clusters)]
fwrite(summ, file.path(anno_dir, "current_gene_names_summary.csv"))

writeLines(c(
    "current_gene_names.tsv: made by update_gene_names.R (the gene-names step of clariom_d_pipeline.py)",
    paste("Run:", format(Sys.time(), tz = "UTC", usetz = TRUE)),
    paste("HGNC:", basename(hgnc_file), "and", basename(wd_file), "(download dates in reference/downloaded_files.tsv)"),
    paste("Ensembl genes:", gtf_label, "-", basename(gtf_file)),
    "Old labels: NetAffx na36 (2016, netaffx step) and clariomdhumantranscriptcluster.db (2021).",
    "One row per transcript cluster. Read by the rna-class step.",
    "",
    "Current_Label        label used by the rna-class step (rules at the top of update_gene_names.R)",
    "Original_Best_ID     the old label: Entrez symbol, else NetAffx symbol > ncRNA catalogue ID > AceView > cluster ID",
    "name_status          verdict on the old label (counts in current_gene_names_summary.csv)",
    "Inside_named_gene    no Entrez gene of its own and >= 50% inside a named same-strand Ensembl gene;",
    "                     the rna-class step leaves these to the gene-level analysis when that gene is in it",
    "wrong_strand_symbol  the NetAffx symbol names a gene on the other strand only",
    "Ensembl_gene_*       the same-strand Ensembl gene covering the largest fraction of the cluster",
    "                     (_entrez: its Entrez ID from HGNC, used to find it in the gene-level analysis)",
    "Ensembl_fraction_of_cluster_covered / _of_gene_covered   overlap of the two spans",
    "Ensembl_genes_spanned_ids   same-strand genes of which the cluster covers >= 50%",
    "Ensembl_antisense_genes     genes on the opposite strand overlapping the cluster",
    "",
    "Coordinates: NetAffx hg38 cluster span vs Ensembl GRCh38 gene span (not exon-level)."
), file.path(anno_dir, "README_current_gene_names.txt"))

message("\nLabel changes and clusters inside named genes, by verdict:")
print(summ)
message(sprintf("\n%d of %d clusters get a new label; %d lie within a named Ensembl gene and have no Entrez gene of their own.",
                sum(x$label_changes), nrow(x), sum(x$Inside_named_gene)))
message("Written to ", anno_dir)

cat("\nRun finished: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n", sep = "")
globalCallingHandlers(NULL)
sink()
close(log_con)
'''

RNA_CLASS_R = r'''
arg_names <- c("matrix", "sample_sheet", "out_dir", "r_lib", "fdr", "log2fc", "min_expr", "min_samples",
               "install_missing", "netaffx_annotation", "current_names", "gene_level_annotation")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != length(arg_names)) {
    stop("Expected ", length(arg_names), " arguments: ", paste(arg_names, collapse = " "))
}

out_dir <- normalizePath(args[3], mustWork = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

### Log file

# Everything printed during the run is also saved to analysis_console.log in the output folder.
log_con <- file(file.path(out_dir, "analysis_console.log"), open = "wt", encoding = "UTF-8")
sink(log_con, split = TRUE)
# Messages, warnings and any error that stops the run go into the log too.
call_text <- function(cond) if (is.null(conditionCall(cond))) "" else paste0(" in ", deparse(conditionCall(cond))[1], " ")
globalCallingHandlers(
    message = function(m) if (sink.number() == 1) {
        cat(conditionMessage(m))
        invokeRestart("muffleMessage")
    },
    warning = function(w) if (sink.number() == 1) {
        cat("Warning", call_text(w), ": ", conditionMessage(w), "\n", sep = "")
        invokeRestart("muffleWarning")
    },
    error = function(e) {
        while (sink.number() > 0) sink()
        writeLines(paste0("Error", call_text(e), ": ", conditionMessage(e), "\nExecution halted"), log_con)
        close(log_con)
    }
)
cat("Run started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n",
    "Script: ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), "\n",
    R.version.string, "\n",
    "Arguments:\n", paste0("  ", arg_names, ": ", args, "\n"), "\n", sep = "")

matrix_path <- normalizePath(args[1], mustWork = TRUE)
sample_sheet_path <- normalizePath(args[2], mustWork = TRUE)
r_lib <- normalizePath(args[4], mustWork = FALSE)
fdr_cutoff <- as.numeric(args[5])
log2fc_cutoff <- as.numeric(args[6])
min_expr <- as.numeric(args[7])
min_samples <- as.integer(args[8])
install_missing <- tolower(args[9]) == "true"
annotation_path <- normalizePath(args[10], mustWork = TRUE)
current_names_path <- normalizePath(args[11], mustWork = TRUE)
gene_level_path <- normalizePath(args[12], mustWork = TRUE)

dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(r_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(r_lib, .libPaths()))

message("R library paths:")
print(.libPaths())

cran_pkgs <- c("ggplot2", "ggrepel", "pheatmap", "statmod")
bioc_pkgs <- c(
    "limma",
    "AnnotationDbi",
    "clariomdhumantranscriptcluster.db",
    "org.Hs.eg.db"
)

ensure_packages <- function() {
    missing_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing_cran) > 0) {
        if (!install_missing) stop("Missing CRAN packages: ", paste(missing_cran, collapse=", "))
        install.packages(missing_cran, repos="https://cloud.r-project.org", lib=r_lib)
    }

    missing_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing_bioc) > 0) {
        if (!install_missing) stop("Missing Bioconductor packages: ", paste(missing_bioc, collapse=", "))
        if (!requireNamespace("BiocManager", quietly = TRUE)) {
            install.packages("BiocManager", repos="https://cloud.r-project.org", lib=r_lib)
        }
        BiocManager::install(missing_bioc, ask=FALSE, update=FALSE, lib=r_lib)
    }
}
ensure_packages()

suppressPackageStartupMessages({
    library(limma)
    library(AnnotationDbi)
    library(clariomdhumantranscriptcluster.db)
    library(org.Hs.eg.db)
    library(ggplot2)
    library(ggrepel)
    library(pheatmap)
})

collapse_unique <- function(x) {
    x <- unique(as.character(x))
    x <- x[!is.na(x) & x != ""]
    if (length(x) == 0) NA_character_ else paste(x, collapse="; ")
}

sanitize_filename <- function(x) {
    x <- gsub("[^A-Za-z0-9._-]+", "_", x)
    gsub("_+", "_", x)
}


### Read saved standard-RMA output from initial normalisation

message("Reading saved standard-RMA transcript-cluster matrix...")
expr_df <- read.csv(matrix_path, check.names=FALSE, stringsAsFactors=FALSE)
if (!"PROBEID" %in% names(expr_df)) {
    stop("The expression matrix must contain a PROBEID column: ", matrix_path)
}
probe_ids <- as.character(expr_df$PROBEID)
expr_all <- as.matrix(expr_df[, setdiff(names(expr_df), "PROBEID"), drop=FALSE])
storage.mode(expr_all) <- "numeric"
rownames(expr_all) <- probe_ids

samples <- read.csv(sample_sheet_path, check.names=FALSE, stringsAsFactors=FALSE)
required_sample_cols <- c("sample_id", "group", "timepoint")
missing_sample_cols <- setdiff(required_sample_cols, names(samples))
if (length(missing_sample_cols) > 0) {
    stop("sample_sheet_used.csv is missing: ", paste(missing_sample_cols, collapse=", "))
}
if (!all(samples$sample_id %in% colnames(expr_all))) {
    stop("Some sample IDs from sample_sheet_used.csv are absent from the RMA matrix.")
}
expr_all <- expr_all[, samples$sample_id, drop=FALSE]

samples$group <- factor(samples$group, levels=c("Control", "KO"))
samples$timepoint <- factor(samples$timepoint, levels=c("24h", "48h"))
samples$condition <- factor(
    paste(samples$group, samples$timepoint, sep="_"),
    levels=c("Control_24h", "KO_24h", "Control_48h", "KO_48h")
)
if (any(is.na(samples$condition))) stop("Unexpected genotype/timepoint labels in sample sheet.")

message(sprintf("Loaded %d transcript clusters x %d samples.", nrow(expr_all), ncol(expr_all)))


### Remove the array's control probe sets

is_control <- grepl("^(AFFX-|ERCC|HTA2-neg-|HTA2-pos-)", rownames(expr_all))
n_controls_removed <- sum(is_control)
expr_all <- expr_all[!is_control, , drop=FALSE]
message(sprintf("Removed %d control probe sets; %d transcript clusters left.", n_controls_removed, nrow(expr_all)))


### Apply same expression filtering as fixed RMA analysis

keep_expr <- rowSums(expr_all > min_expr, na.rm=TRUE) >= min_samples
expr <- expr_all[keep_expr, , drop=FALSE]
message(sprintf(
    "Expression filter retained %d / %d transcript clusters (log2 expression > %.3f in >= %d samples).",
    nrow(expr), nrow(expr_all), min_expr, min_samples
))
n_after_filter <- nrow(expr)


### Cluster annotation

message("Annotating retained transcript clusters...")
anno_raw <- suppressMessages(
    AnnotationDbi::select(
        clariomdhumantranscriptcluster.db,
        keys=rownames(expr),
        keytype="PROBEID",
        columns=c("SYMBOL", "ENTREZID", "GENENAME")
    )
)
anno_raw$PROBEID <- as.character(anno_raw$PROBEID)
anno_raw$SYMBOL <- as.character(anno_raw$SYMBOL)
anno_raw$ENTREZID <- as.character(anno_raw$ENTREZID)
anno_raw$GENENAME <- as.character(anno_raw$GENENAME)

split_anno <- split(anno_raw, anno_raw$PROBEID)
anno <- do.call(rbind, lapply(rownames(expr), function(pid) {
    z <- split_anno[[pid]]
    if (is.null(z)) {
        return(data.frame(
            PROBEID=pid, SYMBOL=NA_character_, ENTREZID=NA_character_,
            GENENAME=NA_character_, annotation_multiplicity=0L,
            stringsAsFactors=FALSE
        ))
    }
    data.frame(
        PROBEID=pid,
        SYMBOL=collapse_unique(z$SYMBOL),
        ENTREZID=collapse_unique(z$ENTREZID),
        GENENAME=collapse_unique(z$GENENAME),
        annotation_multiplicity=nrow(z),
        stringsAsFactors=FALSE
    )
}))
rownames(anno) <- NULL


### Gene type annotation from org.Hs.eg.db when available

anno$GENETYPE <- NA_character_
org_cols <- AnnotationDbi::columns(org.Hs.eg.db)
has_genetype <- "GENETYPE" %in% org_cols

if (has_genetype) {
    message("Using org.Hs.eg.db GENETYPE annotations where available.")

    entrez_keys <- unique(unlist(strsplit(na.omit(anno$ENTREZID), ";\\s*")))
    if (length(entrez_keys) > 0) {
        gt_entrez <- suppressMessages(
            AnnotationDbi::select(
                org.Hs.eg.db,
                keys=entrez_keys,
                keytype="ENTREZID",
                columns=c("ENTREZID", "GENETYPE")
            )
        )
        gt_entrez <- gt_entrez[!is.na(gt_entrez$GENETYPE) & gt_entrez$GENETYPE != "", , drop=FALSE]
        gt_by_entrez <- split(gt_entrez$GENETYPE, gt_entrez$ENTREZID)

        for (i in seq_len(nrow(anno))) {
            ids <- unlist(strsplit(ifelse(is.na(anno$ENTREZID[i]), "", anno$ENTREZID[i]), ";\\s*"))
            types <- unique(unlist(gt_by_entrez[ids]))
            if (length(types) > 0) anno$GENETYPE[i] <- paste(sort(types), collapse="; ")
        }
    }

    symbol_keys <- unique(unlist(strsplit(na.omit(anno$SYMBOL), ";\\s*")))
    if (length(symbol_keys) > 0) {
        gt_symbol <- suppressMessages(
            AnnotationDbi::select(
                org.Hs.eg.db,
                keys=symbol_keys,
                keytype="SYMBOL",
                columns=c("SYMBOL", "GENETYPE")
            )
        )
        gt_symbol <- gt_symbol[!is.na(gt_symbol$GENETYPE) & gt_symbol$GENETYPE != "", , drop=FALSE]
        gt_by_symbol <- split(gt_symbol$GENETYPE, gt_symbol$SYMBOL)

        for (i in which(is.na(anno$GENETYPE))) {
            syms <- unlist(strsplit(ifelse(is.na(anno$SYMBOL[i]), "", anno$SYMBOL[i]), ";\\s*"))
            types <- unique(unlist(gt_by_symbol[syms]))
            if (length(types) > 0) anno$GENETYPE[i] <- paste(sort(types), collapse="; ")
        }
    }
} else {
    message("org.Hs.eg.db does not expose GENETYPE in this installation; classification will use gene symbols/names and optional TAC Group annotation.")
}


### NetAffx annotation plus figure labels

# The NetAffx columns are stored as TAC_*, the names Thermo Fisher's TAC software gives them.
message("Reading the NetAffx annotation: ", annotation_path)
netaffx <- read.delim(
    annotation_path,
    header=TRUE,
    sep="\t",
    comment.char="#",
    quote="",
    fill=TRUE,
    check.names=FALSE,
    stringsAsFactors=FALSE
)
needed_cols <- c("ID", "Group", "Gene Symbol", "Description", "NetAffx_Best_ID", "NetAffx_Best_ID_source",
                 "NetAffx_gene_symbols", "Catalogue_IDs", "Location")
missing_cols <- setdiff(needed_cols, names(netaffx))
if (length(missing_cols) > 0) {
    stop("NetAffx annotation is missing columns: ", paste(missing_cols, collapse=", "),
         ". Rebuild it with the netaffx step.")
}
idx <- match(anno$PROBEID, as.character(netaffx$ID))
if (anyNA(idx)) warning(sum(is.na(idx)), " tested transcript clusters are not in the NetAffx annotation.")
anno$TAC_Group <- as.character(netaffx$Group[idx])
anno$TAC_Description <- as.character(netaffx$Description[idx])
anno$TAC_Gene_Symbol <- as.character(netaffx[["Gene Symbol"]][idx])

# Figure labels from the netaffx and gene-names steps
split_symbols <- function(x) {
    if (is.na(x) || x %in% c("", "NA", "---")) return(character(0))
    s <- trimws(unlist(strsplit(x, ";", fixed=TRUE)))
    s[s != ""]
}
uniq_symbols <- function(x) {
    x <- trimws(x)
    unique(x[!is.na(x) & x != "" & x != "---"])
}
bioc_symbols <- lapply(anno$SYMBOL, split_symbols)
netaffx_syms <- as.character(netaffx$NetAffx_gene_symbols[idx])
anno$All_gene_symbols <- vapply(seq_len(nrow(anno)), function(i) {
    na_syms <- if (is.na(netaffx_syms[i])) character(0) else unlist(strsplit(netaffx_syms[i], "; ", fixed=TRUE))
    paste(uniq_symbols(c(bioc_symbols[[i]], na_syms)), collapse="; ")
}, character(1))
anno$Catalogue_IDs <- as.character(netaffx$Catalogue_IDs[idx])
anno$Location <- as.character(netaffx$Location[idx])
rm(netaffx)


### RNA class assignment

is_mirna_text <- function(symbol, name) {
    txt <- toupper(paste(ifelse(is.na(symbol), "", symbol), ifelse(is.na(name), "", name)))
    grepl("(^|[; ,])MIR[0-9A-Z-]+|MICRORNA|MIRLET", txt, perl=TRUE)
}

is_small_ncrna_text <- function(symbol, name) {
    txt <- toupper(paste(ifelse(is.na(symbol), "", symbol), ifelse(is.na(name), "", name)))
    grepl(
        "(^|[; ,])(SNORD|SNORA|RNU|SCARNA|Y_RNA|RNA5S|RNA18S|RNA28S|RNA45S|RN7S|RMRP|RNASEP|VT[0-9])|SMALL NUCLEOLAR|SMALL NUCLEAR|RIBOSOMAL RNA|Y RNA",
        txt, perl=TRUE
    )
}

is_lnc_text <- function(symbol, name) {
    txt <- toupper(paste(ifelse(is.na(symbol), "", symbol), ifelse(is.na(name), "", name)))
    grepl(
        "LINC[0-9A-Z-]*|LONG INTERGENIC NON-PROTEIN CODING|LONG NON.?CODING|LNCRNA|ANTISENSE RNA|NON-PROTEIN CODING|NCRNA|PROCESSED TRANSCRIPT|SENSE INTRONIC|SENSE OVERLAPPING",
        txt, perl=TRUE
    )
}

is_pseudogene_text <- function(symbol, name) {
    txt <- toupper(paste(ifelse(is.na(symbol), "", symbol), ifelse(is.na(name), "", name)))
    grepl("PSEUDOGENE", txt, fixed=TRUE)
}

map_genetype_to_broad <- function(gt) {
    if (is.na(gt)) return(NA_character_)
    parts <- unlist(strsplit(tolower(gt), ";\\s*"))
    classes <- character(0)

    if (any(parts %in% c("protein-coding", "protein_coding", "protein coding"))) {
        classes <- c(classes, "Protein-coding")
    }
    if (any(grepl("pseudogene|^pseudo$", parts))) {
        classes <- c(classes, "Pseudogene")
    }
    if (any(grepl("mirna|micro.?rna", parts))) {
        classes <- c(classes, "Precursor miRNA")
    }
    if (any(grepl("snorna|snrna|rrna|trna|scrna|sca.?rna|vault.?rna|y.?rna|ribozyme", parts))) {
        classes <- c(classes, "Other small ncRNA")
    }
    if (any(grepl("lncrna|lincrna|antisense|processed_transcript|sense_intronic|sense_overlapping|non.?coding|macro_lncrna|3prime_overlapping_ncrna|bidirectional_promoter_lncrna", parts))) {
        classes <- c(classes, "lncRNA / other long ncRNA")
    }

    if (length(classes) == 0) return(NA_character_)
    if (length(classes) == 1) return(classes)
    "Mixed/complex"
}

map_tac_group_to_broad <- function(group, symbol, name) {
    if (is.na(group) || group == "") return(NA_character_)
    g <- tolower(group)
    if (g == "coding") return("Protein-coding")
    if (g == "pseudogene") return("Pseudogene")
    if (g == "precursor_microrna") return("Precursor miRNA")
    if (g == "multiple_complex") return("Mixed/complex")
    if (g == "noncoding") {
        if (is_mirna_text(symbol, name)) return("Precursor miRNA")
        if (is_small_ncrna_text(symbol, name)) return("Other small ncRNA")
        return("lncRNA / other long ncRNA")
    }
    if (g == "unassigned") return("Other/unclassified")
    NA_character_
}

anno$RNA_class <- NA_character_
anno$RNA_class_source <- NA_character_

for (i in seq_len(nrow(anno))) {
    symbol_for_class <- collapse_unique(c(anno$SYMBOL[i], anno$TAC_Gene_Symbol[i]))
    name_for_class <- collapse_unique(c(anno$GENENAME[i], anno$TAC_Description[i]))

    cls <- map_tac_group_to_broad(anno$TAC_Group[i], symbol_for_class, name_for_class)
    if (!is.na(cls)) {
        anno$RNA_class[i] <- cls
        anno$RNA_class_source[i] <- "TAC Group"
        next
    }

    cls <- map_genetype_to_broad(anno$GENETYPE[i])
    if (!is.na(cls)) {
        anno$RNA_class[i] <- cls
        anno$RNA_class_source[i] <- "org.Hs.eg.db GENETYPE"
        next
    }

    if (is_mirna_text(symbol_for_class, name_for_class)) {
        anno$RNA_class[i] <- "Precursor miRNA"
        anno$RNA_class_source[i] <- "symbol/name heuristic"
    } else if (is_pseudogene_text(symbol_for_class, name_for_class)) {
        anno$RNA_class[i] <- "Pseudogene"
        anno$RNA_class_source[i] <- "symbol/name heuristic"
    } else if (is_small_ncrna_text(symbol_for_class, name_for_class)) {
        anno$RNA_class[i] <- "Other small ncRNA"
        anno$RNA_class_source[i] <- "symbol/name heuristic"
    } else if (is_lnc_text(symbol_for_class, name_for_class)) {
        anno$RNA_class[i] <- "lncRNA / other long ncRNA"
        anno$RNA_class_source[i] <- "symbol/name heuristic"
    } else {
        anno$RNA_class[i] <- "Other/unclassified"
        anno$RNA_class_source[i] <- "unclassified"
    }
}

class_levels <- c(
    "Protein-coding",
    "lncRNA / other long ncRNA",
    "Precursor miRNA",
    "Other small ncRNA",
    "Pseudogene",
    "Mixed/complex",
    "Other/unclassified"
)
anno$RNA_class <- factor(anno$RNA_class, levels=class_levels)


### Current names, and clusters left to the gene-level analysis

message("Reading current gene names: ", current_names_path)
cur <- read.delim(current_names_path, sep="\t", quote="", na.strings="NA", check.names=FALSE,
                  stringsAsFactors=FALSE, colClasses=c(Ensembl_gene_entrez="character"))
cur <- cur[match(anno$PROBEID, cur$PROBEID), , drop=FALSE]
if (anyNA(cur$PROBEID)) {
    stop(sum(is.na(cur$PROBEID)), " tested transcript clusters are missing from ", current_names_path,
         ". Rerun the gene-names step.")
}
cur$Inside_named_gene <- as.logical(cur$Inside_named_gene)
gene_level <- read.csv(gene_level_path, colClasses="character", check.names=FALSE)

# Clusters with no Entrez ID, at least half inside a same-strand gene the gene-level analysis tested, are left to it.
gl_row <- match(cur$Ensembl_gene_entrez, gene_level$ENTREZID)
gl_row[is.na(gl_row)] <- match(cur$Ensembl_gene_name, gene_level$SYMBOL)[is.na(gl_row)]
to_gene_level <- cur$Inside_named_gene %in% TRUE & !is.na(gl_row)

# An opposite-strand gene counts as expressed if a tested cluster covers half of it or the gene-level analysis tested it.
expressed_ids <- unique(unlist(strsplit(na.omit(cur$Ensembl_genes_spanned_ids), "; ", fixed=TRUE)))
no_own_gene <- is.na(cur$Ensembl_same_strand_genes) & !is.na(cur$Ensembl_antisense_gene_ids)
anno$Antisense_to_expressed_genes <- NA_character_
anno$Antisense_to_expressed_genes[no_own_gene] <- mapply(function(ids, nms) {
    ids <- strsplit(ids, "; ", fixed=TRUE)[[1]]
    nms <- strsplit(nms, "; ", fixed=TRUE)[[1]]
    hit <- ids %in% expressed_ids | nms %in% gene_level$SYMBOL
    if (any(hit)) paste(nms[hit], collapse="; ") else NA_character_
}, cur$Ensembl_antisense_gene_ids[no_own_gene], cur$Ensembl_antisense_genes[no_own_gene], USE.NAMES=FALSE)

removed <- data.frame(
    PROBEID=anno$PROBEID[to_gene_level],
    Original_Best_ID=cur$Original_Best_ID[to_gene_level],
    RNA_class=anno$RNA_class[to_gene_level],
    within_gene=cur$Ensembl_gene_name[to_gene_level],
    Ensembl_gene_id=cur$Ensembl_gene_id[to_gene_level],
    Ensembl_gene_biotype=cur$Ensembl_gene_biotype[to_gene_level],
    fraction_of_cluster_in_gene=cur$Ensembl_fraction_of_cluster_covered[to_gene_level],
    gene_level_ENTREZID=gene_level$ENTREZID[gl_row[to_gene_level]],
    gene_level_SYMBOL=gene_level$SYMBOL[gl_row[to_gene_level]],
    gene_level_PROBEID=gene_level$PROBEID[gl_row[to_gene_level]],
    mean_log2_expression=round(rowMeans(expr[to_gene_level, , drop=FALSE]), 3),
    Location=cur$Location[to_gene_level],
    stringsAsFactors=FALSE
)
write.csv(removed, file.path(out_dir, "tables", "clusters_left_to_gene_level_analysis.csv"), row.names=FALSE)
message(sprintf(
    "Left to the gene-level analysis: %d transcript clusters within a named same-strand gene that it tested.",
    sum(to_gene_level)
))


### Collapse to one cluster per Entrez gene

# One cluster per Entrez gene (the most highly expressed); clusters with no Entrez ID count towards the gene they lie in.
remaining <- !to_gene_level
own_gene <- !is.na(anno$ENTREZID) & !grepl(";", anno$ENTREZID, fixed=TRUE)
in_gene <- is.na(anno$ENTREZID) & cur$Inside_named_gene %in% TRUE & !is.na(cur$Ensembl_gene_entrez)
gene_of <- rep(NA_character_, nrow(anno))
gene_of[own_gene] <- anno$ENTREZID[own_gene]
gene_of[in_gene] <- cur$Ensembl_gene_entrez[in_gene]
gene_of[!remaining] <- NA_character_
gene_symbol <- ifelse(own_gene, cur$Current_Label, cur$Ensembl_gene_name)
mean_expr <- rowMeans(expr)
grouped <- which(!is.na(gene_of))
grouped <- grouped[order(gene_of[grouped], -mean_expr[grouped])]
kept_row <- grouped[!duplicated(gene_of[grouped])]
names(kept_row) <- gene_of[kept_row]
collapsed <- rep(FALSE, nrow(anno))
collapsed[setdiff(grouped, kept_row)] <- TRUE
k <- kept_row[gene_of[collapsed]]
write.csv(data.frame(
    PROBEID=anno$PROBEID[collapsed],
    Label=cur$Current_Label[collapsed],
    RNA_class=anno$RNA_class[collapsed],
    gene_ENTREZID=gene_of[collapsed],
    gene_SYMBOL=gene_symbol[k],
    belongs_to_gene_as=ifelse(own_gene[collapsed], "annotated to the gene", "within the gene (same strand)"),
    mean_log2_expression=round(mean_expr[collapsed], 3),
    kept_PROBEID=anno$PROBEID[k],
    kept_Label=cur$Current_Label[k],
    kept_mean_log2_expression=round(mean_expr[k], 3),
    Location=cur$Location[collapsed],
    stringsAsFactors=FALSE
), file.path(out_dir, "tables", "clusters_collapsed_to_one_per_gene.csv"), row.names=FALSE)
n_collapsed_genes <- length(unique(gene_of[collapsed]))
message(sprintf("Collapsed to one cluster per Entrez gene (highest mean expression): %d clusters removed from %d genes.",
                sum(collapsed), n_collapsed_genes))

keep <- !to_gene_level & !collapsed
anno <- anno[keep, , drop=FALSE]
cur <- cur[keep, , drop=FALSE]
expr <- expr[keep, , drop=FALSE]
rownames(anno) <- NULL
write.csv(
    data.frame(PROBEID=rownames(expr), expr, check.names=FALSE),
    file.path(out_dir, "tables", "rma_filtered_transcript_cluster_expression.csv"),
    row.names=FALSE
)

# Display_Label is the gene-names step's label, plus the cluster ID when several tested clusters share it.
anno$Best_ID <- cur$Current_Label
anno$Best_ID_source <- cur$Current_Label_source
anno$Original_Best_ID <- cur$Original_Best_ID
anno$Name_status <- cur$name_status
anno$Ensembl_gene <- ifelse(is.na(cur$Ensembl_gene_name), cur$Ensembl_gene_id, cur$Ensembl_gene_name)
anno$Ensembl_gene_biotype <- cur$Ensembl_gene_biotype
best_counts <- table(anno$Best_ID)
n_sharing <- as.integer(best_counts[anno$Best_ID])
anno$Display_Label <- ifelse(
    is.na(anno$Best_ID) | n_sharing <= 1 | anno$Best_ID == anno$PROBEID,
    anno$Best_ID,
    paste0(anno$Best_ID, " [", gsub(".hg.1", "", anno$PROBEID, fixed=TRUE), "]")
)
front <- c("PROBEID", "SYMBOL", "ENTREZID", "GENENAME", "annotation_multiplicity", "GENETYPE",
           "TAC_Group", "TAC_Description", "TAC_Gene_Symbol", "Best_ID", "Best_ID_source", "Display_Label",
           "Original_Best_ID", "Name_status", "All_gene_symbols", "Catalogue_IDs", "Location",
           "Ensembl_gene", "Ensembl_gene_biotype", "Antisense_to_expressed_genes", "RNA_class", "RNA_class_source")
anno <- anno[, c(front, setdiff(names(anno), front)), drop=FALSE]

# Compare each RNA class with the current Ensembl biotype; nested and intronic genes give some expected mismatches.
cmp <- !(as.character(anno$RNA_class) %in% c("Mixed/complex", "Other/unclassified")) &
    !is.na(cur$Ensembl_current_class) & cur$Ensembl_fraction_of_cluster_covered >= 0.5
class_vs_ensembl <- as.data.frame(table(RNA_class=as.character(anno$RNA_class[cmp]),
                                        Ensembl_current_class=cur$Ensembl_current_class[cmp]),
                                  stringsAsFactors=FALSE)
class_vs_ensembl <- class_vs_ensembl[class_vs_ensembl$Freq > 0, , drop=FALSE]
names(class_vs_ensembl)[names(class_vs_ensembl) == "Freq"] <- "transcript_clusters"
class_vs_ensembl <- class_vs_ensembl[order(class_vs_ensembl$RNA_class, -class_vs_ensembl$transcript_clusters), , drop=FALSE]
write.csv(class_vs_ensembl, file.path(out_dir, "tables", "RNA_class_vs_current_Ensembl_biotype.csv"), row.names=FALSE)

write.csv(
    anno,
    file.path(out_dir, "tables", "transcript_cluster_annotation_with_RNA_class.csv"),
    row.names=FALSE
)

class_counts <- as.data.frame(table(anno$RNA_class), stringsAsFactors=FALSE)
names(class_counts) <- c("RNA_class", "tested_transcript_clusters")
class_counts <- class_counts[class_counts$tested_transcript_clusters > 0, , drop=FALSE]
write.csv(class_counts, file.path(out_dir, "tables", "tested_transcript_clusters_by_RNA_class.csv"), row.names=FALSE)

p_class <- ggplot(class_counts, aes(x=reorder(RNA_class, tested_transcript_clusters), y=tested_transcript_clusters, fill=RNA_class)) +
    geom_col(show.legend=FALSE) +
    coord_flip() +
    labs(
        title="RNA classes among tested Clariom D transcript clusters",
        subtitle=sprintf("After removing control probe sets, expression filtering (RMA log2 > %.2f\nin at least %d samples), leaving clusters within gene-level genes to the\ngene-level analysis and keeping one cluster per Entrez gene (highest mean expression)", min_expr, min_samples),
        x=NULL, y="Transcript clusters"
    ) +
    theme_classic(base_size=12) +
    theme(plot.title=element_text(face="bold"))

ggsave(file.path(out_dir, "figures", "Figure_tested_transcript_clusters_by_RNA_class.pdf"), p_class, width=8.5, height=5.5)
ggsave(file.path(out_dir, "figures", "Figure_tested_transcript_clusters_by_RNA_class.png"), p_class, width=8.5, height=5.5, dpi=600)


### limma at transcript-cluster level

message("Running transcript-cluster-level limma factorial model...")
design <- model.matrix(~0 + samples$condition)
colnames(design) <- levels(samples$condition)
rownames(design) <- samples$sample_id

contrast_matrix <- limma::makeContrasts(
    KO_vs_Control_24h = KO_24h - Control_24h,
    KO_vs_Control_48h = KO_48h - Control_48h,
    KO_vs_Control_overall = (KO_24h + KO_48h)/2 - (Control_24h + Control_48h)/2,
    Time_24h_vs_48h_overall = (Control_24h + KO_24h)/2 - (Control_48h + KO_48h)/2,
    Time_24h_vs_48h_Control = Control_24h - Control_48h,
    Time_24h_vs_48h_KO = KO_24h - KO_48h,
    Interaction_KOeffect_48h_minus_24h = (KO_48h - Control_48h) - (KO_24h - Control_24h),
    levels=design
)

write.csv(
    data.frame(sample_id=rownames(design), design, check.names=FALSE),
    file.path(out_dir, "tables", "limma_design_matrix_transcript_cluster.csv"),
    row.names=FALSE
)
write.csv(contrast_matrix, file.path(out_dir, "tables", "limma_contrast_matrix_transcript_cluster.csv"))

fit <- limma::lmFit(expr, design)
fit2 <- limma::contrasts.fit(fit, contrast_matrix)
fit2 <- limma::eBayes(fit2, trend=TRUE, robust=TRUE)

contrast_info <- data.frame(
    contrast=colnames(contrast_matrix),
    title=c(
        "KO vs Control at 24 h",
        "KO vs Control at 48 h",
        "KO vs Control overall",
        "24 h vs 48 h overall",
        "24 h vs 48 h in Control",
        "24 h vs 48 h in KO",
        "Genotype × time interaction"
    ),
    xlab=c(
        "log2 fold change (KO / Control)",
        "log2 fold change (KO / Control)",
        "log2 fold change (KO / Control)",
        "log2 fold change (24 h / 48 h)",
        "log2 fold change (24 h / 48 h; Control)",
        "log2 fold change (24 h / 48 h; KO)",
        "Interaction log2 effect: KO effect at 48 h minus KO effect at 24 h"
    ),
    stringsAsFactors=FALSE
)
write.csv(contrast_info, file.path(out_dir, "tables", "contrast_definitions.csv"), row.names=FALSE)

ann_col <- data.frame(Genotype=samples$group, Timepoint=samples$timepoint)
rownames(ann_col) <- samples$sample_id

# Heatmap sample order: pheatmap's clustering, turned so 24 h comes first where the tree allows (clustering unchanged).
cluster_samples_24h_first <- function(mat) {
    grDevices::pdf(NULL)
    tree <- pheatmap::pheatmap(mat, scale = "row", cluster_rows = FALSE, silent = TRUE)$tree_col
    grDevices::dev.off()
    weight <- ifelse(as.character(ann_col[tree$labels, "Timepoint"]) == "24h", 1, 2)
    turned <- as.hclust(reorder(as.dendrogram(tree), wts = weight, agglo.FUN = mean))
    stopifnot(isTRUE(all.equal(as.matrix(cophenetic(turned)), as.matrix(cophenetic(tree)))))
    turned
}

### Tables and figures for each contrast

summary_rows <- list()
noncoding_classes <- c(
    "lncRNA / other long ncRNA",
    "Precursor miRNA",
    "Other small ncRNA",
    "Pseudogene"
)

for (i in seq_len(nrow(contrast_info))) {
    cname <- contrast_info$contrast[i]
    ctitle <- contrast_info$title[i]
    cxlab <- contrast_info$xlab[i]
    is_interaction <- cname == "Interaction_KOeffect_48h_minus_24h"

    message("Processing: ", ctitle)
    table_dir <- file.path(out_dir, "tables", cname)
    fig_dir <- file.path(out_dir, "figures", cname)
    dir.create(table_dir, recursive=TRUE, showWarnings=FALSE)
    dir.create(fig_dir, recursive=TRUE, showWarnings=FALSE)

    tt0 <- limma::topTable(fit2, coef=cname, number=Inf, sort.by="P")
    tt0$PROBEID <- rownames(tt0)
    ord_ids <- tt0$PROBEID
    tt <- merge(anno, tt0, by="PROBEID", all.y=TRUE, sort=FALSE)
    tt <- tt[match(ord_ids, tt$PROBEID), , drop=FALSE]

    tt$significance <- "Not significant"
    tt$significance[tt$adj.P.Val <= fdr_cutoff & tt$logFC >= log2fc_cutoff] <- if (is_interaction) "Positive interaction" else "Upregulated"
    tt$significance[tt$adj.P.Val <= fdr_cutoff & tt$logFC <= -log2fc_cutoff] <- if (is_interaction) "Negative interaction" else "Downregulated"

    write.csv(tt, file.path(table_dir, paste0("limma_all_transcript_clusters_", cname, ".csv")), row.names=FALSE)

    deg <- tt[tt$significance != "Not significant", , drop=FALSE]
    write.csv(deg, file.path(table_dir, "DEG_all_RNA_classes.csv"), row.names=FALSE)

    for (cls in class_levels) {
        z <- deg[as.character(deg$RNA_class) == cls, , drop=FALSE]
        write.csv(
            z,
            file.path(table_dir, paste0("DEG_", sanitize_filename(cls), ".csv")),
            row.names=FALSE
        )
    }

    nc <- deg[as.character(deg$RNA_class) %in% noncoding_classes, , drop=FALSE]
    write.csv(nc, file.path(table_dir, "DEG_non_coding_combined.csv"), row.names=FALSE)

    if (nrow(deg) > 0) {
        counts <- as.data.frame(table(
            RNA_class=factor(deg$RNA_class, levels=class_levels),
            direction=deg$significance
        ), stringsAsFactors=FALSE)
        counts <- counts[counts$Freq > 0, , drop=FALSE]
        counts$contrast <- cname
        counts$title <- ctitle
        names(counts)[names(counts) == "Freq"] <- "DEG_count"
        summary_rows[[length(summary_rows)+1]] <- counts
    }

    nc_all <- tt[as.character(tt$RNA_class) %in% noncoding_classes, , drop=FALSE]
    if (nrow(nc_all) > 0) {
        nc_all$minus_log10_fdr <- -log10(pmax(nc_all$adj.P.Val, .Machine$double.xmin))
        nc_all$plot_class <- ifelse(
            nc_all$significance == "Not significant",
            "Not significant",
            as.character(nc_all$RNA_class)
        )
        nc_all$plot_class <- factor(
            nc_all$plot_class,
            levels=c("Not significant", noncoding_classes)
        )

        nc_all$plot_label <- ifelse(!is.na(nc_all$Display_Label) & nc_all$Display_Label != "", nc_all$Display_Label,
                             ifelse(!is.na(nc_all$SYMBOL) & nc_all$SYMBOL != "", nc_all$SYMBOL, nc_all$PROBEID))
        label_pool <- nc_all[nc_all$significance != "Not significant", , drop=FALSE]
        label_pool <- head(label_pool[order(label_pool$adj.P.Val, -abs(label_pool$logFC)), , drop=FALSE], 12)

        p_volc <- ggplot(nc_all, aes(logFC, minus_log10_fdr, color=plot_class)) +
            geom_point(alpha=0.72, size=1.5) +
            geom_vline(xintercept=c(-log2fc_cutoff, log2fc_cutoff), linetype=2, linewidth=0.45) +
            geom_hline(yintercept=-log10(fdr_cutoff), linetype=2, linewidth=0.45) +
            ggrepel::geom_text_repel(
                data=label_pool, aes(label=plot_label),
                size=3, max.overlaps=Inf, box.padding=0.35,
                point.padding=0.25, show.legend=FALSE
            ) +
            labs(
                title=paste("Non-coding RNA differential expression:", ctitle),
                subtitle=sprintf("BH FDR ≤ %.3g; |fold change| ≥ %.2f", fdr_cutoff, 2^log2fc_cutoff),
                x=cxlab, y=expression(-log[10](FDR)),
                color="RNA class"
            ) +
            theme_classic(base_size=12) +
            theme(plot.title=element_text(face="bold"), legend.position="right")

        ggsave(file.path(fig_dir, "Figure_non_coding_volcano.pdf"), p_volc, width=8.5, height=6.2)
        ggsave(file.path(fig_dir, "Figure_non_coding_volcano.png"), p_volc, width=8.5, height=6.2, dpi=600)

        heat_hits <- nc_all[nc_all$significance != "Not significant", , drop=FALSE]
        has_sig <- nrow(heat_hits) > 0
        if (!has_sig) heat_hits <- nc_all
        heat_hits <- head(heat_hits[order(heat_hits$adj.P.Val, -abs(heat_hits$logFC)), , drop=FALSE], 50)

        heat_mat <- expr[heat_hits$PROBEID, , drop=FALSE]
        heat_labels <- heat_hits$plot_label
        rownames(heat_mat) <- make.unique(heat_labels)
        heat_title <- if (has_sig) {
            paste("Top non-coding DEGs:", ctitle)
        } else {
            paste("Top non-coding features by FDR:", ctitle, "(no thresholded ncRNA DEGs)")
        }

        col_tree <- cluster_samples_24h_first(heat_mat)
        pdf(file.path(fig_dir, "Figure_non_coding_heatmap.pdf"), width=8.2, height=10)
        pheatmap::pheatmap(
            heat_mat, scale="row", annotation_col=ann_col,
            show_colnames=TRUE, fontsize_row=7, border_color=NA,
            cluster_rows=nrow(heat_mat) > 1, cluster_cols=col_tree, main=heat_title
        )
        dev.off()

        png(file.path(fig_dir, "Figure_non_coding_heatmap.png"), width=8.2, height=10, units="in", res=600)
        pheatmap::pheatmap(
            heat_mat, scale="row", annotation_col=ann_col,
            show_colnames=TRUE, fontsize_row=7, border_color=NA,
            cluster_rows=nrow(heat_mat) > 1, cluster_cols=col_tree, main=heat_title
        )
        dev.off()
    }
}

### DEG counts by RNA class

if (length(summary_rows) > 0) {
    deg_summary <- do.call(rbind, summary_rows)
} else {
    deg_summary <- data.frame()
}
write.csv(deg_summary, file.path(out_dir, "tables", "DEG_counts_by_RNA_class.csv"), row.names=FALSE)

if (nrow(deg_summary) > 0) {
    ordinary <- deg_summary[!grepl("^Interaction_", deg_summary$contrast), , drop=FALSE]
    if (nrow(ordinary) > 0) {
        ordinary$direction <- factor(ordinary$direction, levels=c("Upregulated", "Downregulated"))
        ordinary$title <- factor(ordinary$title, levels=rev(unique(contrast_info$title[1:6])))

        p_summary <- ggplot(ordinary, aes(x=title, y=DEG_count, fill=RNA_class)) +
            geom_col() +
            coord_flip() +
            facet_grid(direction ~ ., scales="free_y", space="free_y") +
            labs(
                title="Differentially expressed transcript clusters by RNA class",
                subtitle=sprintf("Standard RMA output re-analysed at transcript-cluster level; BH FDR ≤ %.3g, |FC| ≥ %.2f", fdr_cutoff, 2^log2fc_cutoff),
                x=NULL, y="Number of DE transcript clusters", fill="RNA class"
            ) +
            theme_classic(base_size=11) +
            theme(
                plot.title=element_text(face="bold"),
                strip.text=element_text(face="bold"),
                legend.position="right"
            )

        ggsave(file.path(out_dir, "figures", "Figure_DEG_counts_by_RNA_class_up_down.pdf"), p_summary, width=10.5, height=7.5)
        ggsave(file.path(out_dir, "figures", "Figure_DEG_counts_by_RNA_class_up_down.png"), p_summary, width=10.5, height=7.5, dpi=600)
    }

    interaction <- deg_summary[grepl("^Interaction_", deg_summary$contrast), , drop=FALSE]
    if (nrow(interaction) > 0) {
        p_int <- ggplot(interaction, aes(x=direction, y=DEG_count, fill=RNA_class)) +
            geom_col() +
            labs(
                title="Genotype × time interaction DEGs by RNA class",
                subtitle="Positive/negative interaction refers to the sign of (KO48 − Control48) − (KO24 − Control24)",
                x=NULL, y="Number of DE transcript clusters", fill="RNA class"
            ) +
            theme_classic(base_size=11) +
            theme(plot.title=element_text(face="bold"), legend.position="right")

        ggsave(file.path(out_dir, "figures", "Figure_interaction_DEG_counts_by_RNA_class.pdf"), p_int, width=9, height=5.5)
        ggsave(file.path(out_dir, "figures", "Figure_interaction_DEG_counts_by_RNA_class.png"), p_int, width=9, height=5.5, dpi=600)
    }
}

### Non-coding DEGs from all contrasts

all_nc <- list()
for (cname in contrast_info$contrast) {
    z <- read.csv(file.path(out_dir, "tables", cname, "DEG_non_coding_combined.csv"), check.names=FALSE, stringsAsFactors=FALSE)
    if (nrow(z) > 0) {
        z$contrast <- cname
        all_nc[[length(all_nc)+1]] <- z
    }
}
if (length(all_nc) > 0) {
    nc_combined <- do.call(rbind, all_nc)
    nc_combined <- nc_combined[order(nc_combined$adj.P.Val, -abs(nc_combined$logFC)), , drop=FALSE]
} else {
    nc_combined <- data.frame()
}
write.csv(nc_combined, file.path(out_dir, "tables", "ALL_CONTRASTS_non_coding_DEGs.csv"), row.names=FALSE)

### Run summary

summary_lines <- c(
    "Clariom D standard-RMA RNA-class post-processing",
    "================================================",
    "",
    paste("Input expression matrix:", matrix_path),
    paste("Input sample sheet:", sample_sheet_path),
    paste("NetAffx annotation:", annotation_path),
    paste("Current gene names:", current_names_path),
    paste("Gene-level genes:", gene_level_path),
    "No CEL files were read and RMA normalization was NOT repeated.",
    "",
    sprintf("Control probe sets removed first: %d (AFFX-, ERCC, HTA2-neg-, HTA2-pos-; NetAffx categories control->* and normgene->*). Tested: TC... (main) and TSUnmapped... (main->unmapped) clusters only.", n_controls_removed),
    sprintf("Expression filter: RMA log2 expression > %.3f in at least %d samples (%d transcript clusters)", min_expr, min_samples, n_after_filter),
    sprintf("Left to the gene-level analysis: %d clusters with no Entrez gene of their own, >= 50%% within a named same-strand Ensembl gene that the gene-level analysis tested (tables/clusters_left_to_gene_level_analysis.csv)", sum(to_gene_level)),
    sprintf("Collapsed to one cluster per Entrez gene, keeping the highest mean expression as in the gene-level analysis: %d clusters removed from %d genes (clusters annotated to the gene, or with no Entrez gene of their own >= 50%% within it on the same strand; tables/clusters_collapsed_to_one_per_gene.csv)", sum(collapsed), n_collapsed_genes),
    sprintf("Transcript clusters tested here: %d", nrow(expr)),
    sprintf("DEG threshold: BH FDR <= %.4g and |log2FC| >= %.4f (|FC| >= %.3f)", fdr_cutoff, log2fc_cutoff, 2^log2fc_cutoff),
    "Differential expression: limma transcript-cluster-level 2x2 cell-means model; eBayes trend=TRUE robust=TRUE.",
    "As in the gene-level analysis, each Entrez gene is represented by one transcript cluster (highest mean expression). Clusters without an Entrez gene, and clusters annotated to several Entrez genes, are tested individually.",
    "",
    "RNA classes:",
    "- Protein-coding",
    "- lncRNA / other long ncRNA",
    "- Precursor miRNA",
    "- Other small ncRNA",
    "- Pseudogene",
    "- Mixed/complex",
    "- Other/unclassified",
    "",
    "RNA-class labels use the NetAffx na36 locus type (TAC Group; columns TAC_*) first; where that has no mapping, org.Hs.eg.db GENETYPE, then conservative symbol/name heuristics.",
    "Figure labels: Display_Label = Best_ID, plus [cluster ID] when several tested clusters share it. Best_ID is the gene-names step's Current_Label: current HGNC symbol for Entrez genes; current Ensembl gene name or ENSG ID when the cluster is that gene; '<old label> (in <gene>)' for clusters inside a named gene the gene-level analysis did not test; otherwise the old label (Original_Best_ID: Entrez symbol > NetAffx gene symbol > ncRNA catalogue ID > AceView > cluster ID).",
    "Antisense_to_expressed_genes: for clusters with no Ensembl gene on their own strand, the expressed genes they overlap on the other strand. These clusters are kept.",
    "Features that cannot be classified confidently remain Other/unclassified.",
    "Precursor miRNA features should not be interpreted as direct mature-miRNA quantification from a dedicated small-RNA assay.",
    "",
    "Contrast signs:",
    "- KO_vs_Control_*: positive logFC = higher in KO.",
    "- Time_24h_vs_48h_*: positive logFC = higher at 24 h.",
    "- Interaction: positive = KO effect is more positive at 48 h than at 24 h.",
    "",
    paste("Generated:", format(Sys.time(), tz="UTC", usetz=TRUE))
)
writeLines(summary_lines, file.path(out_dir, "analysis_summary.txt"))
capture.output(sessionInfo(), file=file.path(out_dir, "R_sessionInfo.txt"))

cat("\nRNA-class post-processing complete.\n")
cat(sprintf("Transcript clusters tested: %d\n", nrow(expr)))
print(class_counts)
cat("Results:", out_dir, "\n")

cat("\nRun finished: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n", sep = "")
globalCallingHandlers(NULL)
sink()
close(log_con)
'''

ENTREZ_ONLY_R = r'''# Entrez-only IDs version: Bioconductor annotation only, and every expressed non-control cluster is tested.
arg_names <- c("matrix", "sample_sheet", "out_dir", "r_lib", "fdr", "log2fc", "min_expr", "min_samples", "install_missing")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != length(arg_names)) {
    stop("Expected ", length(arg_names), " arguments: ", paste(arg_names, collapse = " "))
}

out_dir <- normalizePath(args[3], mustWork = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

### Log file

# Everything printed during the run is also saved to analysis_console.log in the output folder.
log_con <- file(file.path(out_dir, "analysis_console.log"), open = "wt", encoding = "UTF-8")
sink(log_con, split = TRUE)
# Messages, warnings and any error that stops the run go into the log too.
call_text <- function(cond) if (is.null(conditionCall(cond))) "" else paste0(" in ", deparse(conditionCall(cond))[1], " ")
globalCallingHandlers(
    message = function(m) if (sink.number() == 1) {
        cat(conditionMessage(m))
        invokeRestart("muffleMessage")
    },
    warning = function(w) if (sink.number() == 1) {
        cat("Warning", call_text(w), ": ", conditionMessage(w), "\n", sep = "")
        invokeRestart("muffleWarning")
    },
    error = function(e) {
        while (sink.number() > 0) sink()
        writeLines(paste0("Error", call_text(e), ": ", conditionMessage(e), "\nExecution halted"), log_con)
        close(log_con)
    }
)
cat("Run started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n",
    "Script: ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), "\n",
    R.version.string, "\n",
    "Arguments:\n", paste0("  ", arg_names, ": ", args, "\n"), "\n", sep = "")

matrix_path <- normalizePath(args[1], mustWork = TRUE)
sample_sheet_path <- normalizePath(args[2], mustWork = TRUE)
r_lib <- normalizePath(args[4], mustWork = FALSE)
fdr_cutoff <- as.numeric(args[5])
log2fc_cutoff <- as.numeric(args[6])
min_expr <- as.numeric(args[7])
min_samples <- as.integer(args[8])
install_missing <- tolower(args[9]) == "true"

dir.create(file.path(out_dir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(r_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(r_lib, .libPaths()))

message("R library paths:")
print(.libPaths())

cran_pkgs <- c("ggplot2", "ggrepel", "pheatmap", "statmod")
bioc_pkgs <- c(
    "limma",
    "AnnotationDbi",
    "clariomdhumantranscriptcluster.db"
)

ensure_packages <- function() {
    missing_cran <- cran_pkgs[!vapply(cran_pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing_cran) > 0) {
        if (!install_missing) stop("Missing CRAN packages: ", paste(missing_cran, collapse=", "))
        install.packages(missing_cran, repos="https://cloud.r-project.org", lib=r_lib)
    }

    missing_bioc <- bioc_pkgs[!vapply(bioc_pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing_bioc) > 0) {
        if (!install_missing) stop("Missing Bioconductor packages: ", paste(missing_bioc, collapse=", "))
        if (!requireNamespace("BiocManager", quietly = TRUE)) {
            install.packages("BiocManager", repos="https://cloud.r-project.org", lib=r_lib)
        }
        BiocManager::install(missing_bioc, ask=FALSE, update=FALSE, lib=r_lib)
    }
}
ensure_packages()

suppressPackageStartupMessages({
    library(limma)
    library(AnnotationDbi)
    library(clariomdhumantranscriptcluster.db)
    library(ggplot2)
    library(ggrepel)
    library(pheatmap)
})

collapse_unique <- function(x) {
    x <- unique(as.character(x))
    x <- x[!is.na(x) & x != ""]
    if (length(x) == 0) NA_character_ else paste(x, collapse="; ")
}

sanitize_filename <- function(x) {
    x <- gsub("[^A-Za-z0-9._-]+", "_", x)
    gsub("_+", "_", x)
}


### Read saved standard-RMA output

message("Reading saved standard-RMA transcript-cluster matrix...")
expr_df <- read.csv(matrix_path, check.names=FALSE, stringsAsFactors=FALSE)
if (!"PROBEID" %in% names(expr_df)) {
    stop("The expression matrix must contain a PROBEID column: ", matrix_path)
}
probe_ids <- as.character(expr_df$PROBEID)
expr_all <- as.matrix(expr_df[, setdiff(names(expr_df), "PROBEID"), drop=FALSE])
storage.mode(expr_all) <- "numeric"
rownames(expr_all) <- probe_ids

samples <- read.csv(sample_sheet_path, check.names=FALSE, stringsAsFactors=FALSE)
required_sample_cols <- c("sample_id", "group", "timepoint")
missing_sample_cols <- setdiff(required_sample_cols, names(samples))
if (length(missing_sample_cols) > 0) {
    stop("sample_sheet_used.csv is missing: ", paste(missing_sample_cols, collapse=", "))
}
if (!all(samples$sample_id %in% colnames(expr_all))) {
    stop("Some sample IDs from sample_sheet_used.csv are absent from the RMA matrix.")
}
expr_all <- expr_all[, samples$sample_id, drop=FALSE]

samples$group <- factor(samples$group, levels=c("Control", "KO"))
samples$timepoint <- factor(samples$timepoint, levels=c("24h", "48h"))
samples$condition <- factor(
    paste(samples$group, samples$timepoint, sep="_"),
    levels=c("Control_24h", "KO_24h", "Control_48h", "KO_48h")
)
if (any(is.na(samples$condition))) stop("Unexpected genotype/timepoint labels in sample sheet.")

message(sprintf("Loaded %d transcript clusters x %d samples.", nrow(expr_all), ncol(expr_all)))


### Remove the array's control probe sets

is_control <- grepl("^(AFFX-|ERCC|HTA2-neg-|HTA2-pos-)", rownames(expr_all))
n_controls_removed <- sum(is_control)
expr_all <- expr_all[!is_control, , drop=FALSE]
message(sprintf("Removed %d control probe sets; %d transcript clusters left.", n_controls_removed, nrow(expr_all)))


### Apply same expression filtering as fixed RMA analysis

keep_expr <- rowSums(expr_all > min_expr, na.rm=TRUE) >= min_samples
expr <- expr_all[keep_expr, , drop=FALSE]
message(sprintf(
    "Expression filter retained %d / %d transcript clusters (log2 expression > %.3f in >= %d samples).",
    nrow(expr), nrow(expr_all), min_expr, min_samples
))
write.csv(
    data.frame(PROBEID=rownames(expr), expr, check.names=FALSE),
    file.path(out_dir, "tables", "rma_filtered_transcript_cluster_expression.csv"),
    row.names=FALSE
)


### Clariom D annotation (Bioconductor package only)

message("Annotating retained transcript clusters with clariomdhumantranscriptcluster.db...")

# Use every useful field this version of the Clariom D annotation package has.
available_cols <- AnnotationDbi::columns(clariomdhumantranscriptcluster.db)
wanted_cols <- c(
    "SYMBOL", "GENENAME", "ENTREZID",
    "ENSEMBL", "ENSEMBLTRANS", "ENSEMBLPROT",
    "REFSEQ", "ACCNUM", "UNIPROT", "PFAM", "PROSITE",
    "CHR", "MAP"
)
annotation_cols <- intersect(wanted_cols, available_cols)

message("Clariom D Human annotation columns used: ",
        paste(annotation_cols, collapse=", "))

# Look each column up on its own: asking for all at once returns every combination of values and runs out of memory.
anno <- data.frame(PROBEID=rownames(expr), stringsAsFactors=FALSE)
for (nm in annotation_cols) {
    z <- suppressMessages(AnnotationDbi::select(clariomdhumantranscriptcluster.db, keys=rownames(expr), keytype="PROBEID", columns=nm))
    anno[[nm]] <- unname(vapply(split(as.character(z[[nm]]), factor(z$PROBEID, levels=rownames(expr))), collapse_unique, character(1)))
}
# annotation_multiplicity: rows returned for the symbol, Entrez ID and gene name lookup, as in the full version.
z <- suppressMessages(AnnotationDbi::select(clariomdhumantranscriptcluster.db, keys=rownames(expr), keytype="PROBEID",
                                            columns=c("SYMBOL", "ENTREZID", "GENENAME")))
anno$annotation_multiplicity <- as.vector(table(factor(z$PROBEID, levels=rownames(expr))))
rm(z)

# Add, as empty, any field the classifier uses that this package version doesn't have.
for (nm in c("SYMBOL", "GENENAME", "ENTREZID", "ENSEMBL", "ENSEMBLTRANS",
             "ENSEMBLPROT", "REFSEQ", "ACCNUM", "UNIPROT", "PFAM", "PROSITE",
             "CHR", "MAP")) {
    if (!nm %in% names(anno)) anno[[nm]] <- NA_character_
}


### RNA class assignment from the Clariom D annotation

is_mirna_text <- function(symbol, name) {
    txt <- toupper(paste(ifelse(is.na(symbol), "", symbol),
                         ifelse(is.na(name), "", name)))
    grepl("(^|[; ,])MIR[0-9A-Z-]+|MICRORNA|MIRLET", txt, perl=TRUE)
}

is_small_ncrna_text <- function(symbol, name) {
    txt <- toupper(paste(ifelse(is.na(symbol), "", symbol),
                         ifelse(is.na(name), "", name)))
    grepl(
        "(^|[; ,])(SNORD|SNORA|RNU|SCARNA|Y_RNA|RNA5S|RNA18S|RNA28S|RNA45S|RN7S|RMRP|RNASEP|TRNA|MT-T|VT[0-9])|SMALL NUCLEOLAR|SMALL NUCLEAR|RIBOSOMAL RNA|TRANSFER RNA|Y RNA",
        txt, perl=TRUE
    )
}

is_lnc_text <- function(symbol, name) {
    txt <- toupper(paste(ifelse(is.na(symbol), "", symbol),
                         ifelse(is.na(name), "", name)))
    grepl(
        "LINC[0-9A-Z-]*|LONG INTERGENIC NON-PROTEIN CODING|LONG NON.?CODING|LNCRNA|ANTISENSE RNA|NON-PROTEIN CODING|NCRNA|PROCESSED TRANSCRIPT|SENSE INTRONIC|SENSE OVERLAPPING",
        txt, perl=TRUE
    )
}

is_pseudogene_text <- function(symbol, name) {
    txt <- toupper(paste(ifelse(is.na(symbol), "", symbol),
                         ifelse(is.na(name), "", name)))
    grepl("PSEUDOGENE", txt, fixed=TRUE)
}

has_value <- function(x) {
    !is.na(x) && nzchar(trimws(as.character(x)))
}

# Protein-coding needs a protein mapping (Ensembl protein, UniProt, Pfam or PROSITE), not just an Entrez gene.
has_protein_evidence <- function(row) {
    any(vapply(
        c(row$ENSEMBLPROT, row$UNIPROT, row$PFAM, row$PROSITE),
        has_value,
        logical(1)
    ))
}

anno$RNA_class <- NA_character_
anno$RNA_class_source <- NA_character_

for (i in seq_len(nrow(anno))) {
    sym <- anno$SYMBOL[i]
    gname <- anno$GENENAME[i]

    mir <- is_mirna_text(sym, gname)
    pseudo <- is_pseudogene_text(sym, gname)
    small_nc <- is_small_ncrna_text(sym, gname)
    long_nc <- is_lnc_text(sym, gname)
    coding <- has_protein_evidence(anno[i, , drop=FALSE])

    called <- c(
        if (coding) "Protein-coding" else character(0),
        if (long_nc) "lncRNA / other long ncRNA" else character(0),
        if (mir) "Precursor miRNA" else character(0),
        if (small_nc) "Other small ncRNA" else character(0),
        if (pseudo) "Pseudogene" else character(0)
    )

    if (length(called) == 0) {
        anno$RNA_class[i] <- "Other/unclassified"
        anno$RNA_class_source[i] <- "Clariom D Human annotation: insufficient biotype evidence"
    } else if (length(called) == 1) {
        anno$RNA_class[i] <- called
        anno$RNA_class_source[i] <- if (called == "Protein-coding") {
            "Clariom D Human protein mapping (ENSEMBLPROT/UNIPROT/PFAM/PROSITE)"
        } else {
            "Clariom D Human SYMBOL/GENENAME"
        }
    } else {
        anno$RNA_class[i] <- "Mixed/complex"
        anno$RNA_class_source[i] <- paste(
            "Conflicting Clariom D Human evidence:", paste(called, collapse=" + ")
        )
    }
}

class_levels <- c(
    "Protein-coding",
    "lncRNA / other long ncRNA",
    "Precursor miRNA",
    "Other small ncRNA",
    "Pseudogene",
    "Mixed/complex",
    "Other/unclassified"
)
anno$RNA_class <- factor(anno$RNA_class, levels=class_levels)

write.csv(
    anno,
    file.path(out_dir, "tables", "transcript_cluster_annotation_ClariomD_Human_RNA_class.csv"),
    row.names=FALSE
)

class_counts <- as.data.frame(table(anno$RNA_class), stringsAsFactors=FALSE)
names(class_counts) <- c("RNA_class", "tested_transcript_clusters")
class_counts <- class_counts[class_counts$tested_transcript_clusters > 0, , drop=FALSE]
write.csv(
    class_counts,
    file.path(out_dir, "tables", "tested_transcript_clusters_by_RNA_class.csv"),
    row.names=FALSE
)

p_class <- ggplot(
    class_counts,
    aes(x=reorder(RNA_class, tested_transcript_clusters),
        y=tested_transcript_clusters, fill=RNA_class)
) +
    geom_col(show.legend=FALSE) +
    coord_flip() +
    labs(
        title="RNA classes among tested Clariom D Human transcript clusters",
        subtitle=sprintf(
            "Clariom D Human annotation; control probe sets removed; RMA log2 > %.2f in at least %d samples",
            min_expr, min_samples
        ),
        x=NULL, y="Transcript clusters"
    ) +
    theme_classic(base_size=12) +
    theme(plot.title=element_text(face="bold"))

ggsave(
    file.path(out_dir, "figures", "Figure_tested_transcript_clusters_by_RNA_class.pdf"),
    p_class, width=8.5, height=5.5
)
ggsave(
    file.path(out_dir, "figures", "Figure_tested_transcript_clusters_by_RNA_class.png"),
    p_class, width=8.5, height=5.5, dpi=600
)


### limma at transcript-cluster level

message("Running transcript-cluster-level limma factorial model...")
design <- model.matrix(~0 + samples$condition)
colnames(design) <- levels(samples$condition)
rownames(design) <- samples$sample_id

contrast_matrix <- limma::makeContrasts(
    KO_vs_Control_24h = KO_24h - Control_24h,
    KO_vs_Control_48h = KO_48h - Control_48h,
    KO_vs_Control_overall = (KO_24h + KO_48h)/2 - (Control_24h + Control_48h)/2,
    Time_24h_vs_48h_overall = (Control_24h + KO_24h)/2 - (Control_48h + KO_48h)/2,
    Time_24h_vs_48h_Control = Control_24h - Control_48h,
    Time_24h_vs_48h_KO = KO_24h - KO_48h,
    Interaction_KOeffect_48h_minus_24h = (KO_48h - Control_48h) - (KO_24h - Control_24h),
    levels=design
)

write.csv(
    data.frame(sample_id=rownames(design), design, check.names=FALSE),
    file.path(out_dir, "tables", "limma_design_matrix_transcript_cluster.csv"),
    row.names=FALSE
)
write.csv(contrast_matrix, file.path(out_dir, "tables", "limma_contrast_matrix_transcript_cluster.csv"))

fit <- limma::lmFit(expr, design)
fit2 <- limma::contrasts.fit(fit, contrast_matrix)
fit2 <- limma::eBayes(fit2, trend=TRUE, robust=TRUE)

contrast_info <- data.frame(
    contrast=colnames(contrast_matrix),
    title=c(
        "KO vs Control at 24 h",
        "KO vs Control at 48 h",
        "KO vs Control overall",
        "24 h vs 48 h overall",
        "24 h vs 48 h in Control",
        "24 h vs 48 h in KO",
        "Genotype × time interaction"
    ),
    xlab=c(
        "log2 fold change (KO / Control)",
        "log2 fold change (KO / Control)",
        "log2 fold change (KO / Control)",
        "log2 fold change (24 h / 48 h)",
        "log2 fold change (24 h / 48 h; Control)",
        "log2 fold change (24 h / 48 h; KO)",
        "Interaction log2 effect: KO effect at 48 h minus KO effect at 24 h"
    ),
    stringsAsFactors=FALSE
)
write.csv(contrast_info, file.path(out_dir, "tables", "contrast_definitions.csv"), row.names=FALSE)

ann_col <- data.frame(Genotype=samples$group, Timepoint=samples$timepoint)
rownames(ann_col) <- samples$sample_id

# Heatmap sample order: pheatmap's clustering, turned so 24 h comes first where the tree allows (clustering unchanged).
cluster_samples_24h_first <- function(mat) {
    grDevices::pdf(NULL)
    tree <- pheatmap::pheatmap(mat, scale = "row", cluster_rows = FALSE, silent = TRUE)$tree_col
    grDevices::dev.off()
    weight <- ifelse(as.character(ann_col[tree$labels, "Timepoint"]) == "24h", 1, 2)
    turned <- as.hclust(reorder(as.dendrogram(tree), wts = weight, agglo.FUN = mean))
    stopifnot(isTRUE(all.equal(as.matrix(cophenetic(turned)), as.matrix(cophenetic(tree)))))
    turned
}

### Tables and figures for each contrast

summary_rows <- list()
noncoding_classes <- c(
    "lncRNA / other long ncRNA",
    "Precursor miRNA",
    "Other small ncRNA",
    "Pseudogene"
)

for (i in seq_len(nrow(contrast_info))) {
    cname <- contrast_info$contrast[i]
    ctitle <- contrast_info$title[i]
    cxlab <- contrast_info$xlab[i]
    is_interaction <- cname == "Interaction_KOeffect_48h_minus_24h"

    message("Processing: ", ctitle)
    table_dir <- file.path(out_dir, "tables", cname)
    fig_dir <- file.path(out_dir, "figures", cname)
    dir.create(table_dir, recursive=TRUE, showWarnings=FALSE)
    dir.create(fig_dir, recursive=TRUE, showWarnings=FALSE)

    tt0 <- limma::topTable(fit2, coef=cname, number=Inf, sort.by="P")
    tt0$PROBEID <- rownames(tt0)
    ord_ids <- tt0$PROBEID
    tt <- merge(anno, tt0, by="PROBEID", all.y=TRUE, sort=FALSE)
    tt <- tt[match(ord_ids, tt$PROBEID), , drop=FALSE]

    tt$significance <- "Not significant"
    tt$significance[tt$adj.P.Val <= fdr_cutoff & tt$logFC >= log2fc_cutoff] <- if (is_interaction) "Positive interaction" else "Upregulated"
    tt$significance[tt$adj.P.Val <= fdr_cutoff & tt$logFC <= -log2fc_cutoff] <- if (is_interaction) "Negative interaction" else "Downregulated"

    write.csv(tt, file.path(table_dir, paste0("limma_all_transcript_clusters_", cname, ".csv")), row.names=FALSE)

    deg <- tt[tt$significance != "Not significant", , drop=FALSE]
    write.csv(deg, file.path(table_dir, "DEG_all_RNA_classes.csv"), row.names=FALSE)

    for (cls in class_levels) {
        z <- deg[as.character(deg$RNA_class) == cls, , drop=FALSE]
        write.csv(
            z,
            file.path(table_dir, paste0("DEG_", sanitize_filename(cls), ".csv")),
            row.names=FALSE
        )
    }

    nc <- deg[as.character(deg$RNA_class) %in% noncoding_classes, , drop=FALSE]
    write.csv(nc, file.path(table_dir, "DEG_non_coding_combined.csv"), row.names=FALSE)

    if (nrow(deg) > 0) {
        counts <- as.data.frame(table(
            RNA_class=factor(deg$RNA_class, levels=class_levels),
            direction=deg$significance
        ), stringsAsFactors=FALSE)
        counts <- counts[counts$Freq > 0, , drop=FALSE]
        counts$contrast <- cname
        counts$title <- ctitle
        names(counts)[names(counts) == "Freq"] <- "DEG_count"
        summary_rows[[length(summary_rows)+1]] <- counts
    }

    nc_all <- tt[as.character(tt$RNA_class) %in% noncoding_classes, , drop=FALSE]
    if (nrow(nc_all) > 0) {
        nc_all$minus_log10_fdr <- -log10(pmax(nc_all$adj.P.Val, .Machine$double.xmin))
        nc_all$plot_class <- ifelse(
            nc_all$significance == "Not significant",
            "Not significant",
            as.character(nc_all$RNA_class)
        )
        nc_all$plot_class <- factor(
            nc_all$plot_class,
            levels=c("Not significant", noncoding_classes)
        )

        label_pool <- nc_all[nc_all$significance != "Not significant" & !is.na(nc_all$SYMBOL) & nc_all$SYMBOL != "", , drop=FALSE]
        label_pool <- head(label_pool[order(label_pool$adj.P.Val, -abs(label_pool$logFC)), , drop=FALSE], 12)

        p_volc <- ggplot(nc_all, aes(logFC, minus_log10_fdr, color=plot_class)) +
            geom_point(alpha=0.72, size=1.5) +
            geom_vline(xintercept=c(-log2fc_cutoff, log2fc_cutoff), linetype=2, linewidth=0.45) +
            geom_hline(yintercept=-log10(fdr_cutoff), linetype=2, linewidth=0.45) +
            ggrepel::geom_text_repel(
                data=label_pool, aes(label=SYMBOL),
                size=3, max.overlaps=Inf, box.padding=0.35,
                point.padding=0.25, show.legend=FALSE
            ) +
            labs(
                title=paste("Non-coding RNA differential expression:", ctitle),
                subtitle=sprintf("BH FDR ≤ %.3g; |fold change| ≥ %.2f", fdr_cutoff, 2^log2fc_cutoff),
                x=cxlab, y=expression(-log[10](FDR)),
                color="RNA class"
            ) +
            theme_classic(base_size=12) +
            theme(plot.title=element_text(face="bold"), legend.position="right")

        ggsave(file.path(fig_dir, "Figure_non_coding_volcano.pdf"), p_volc, width=8.5, height=6.2)
        ggsave(file.path(fig_dir, "Figure_non_coding_volcano.png"), p_volc, width=8.5, height=6.2, dpi=600)

        heat_hits <- nc_all[nc_all$significance != "Not significant", , drop=FALSE]
        has_sig <- nrow(heat_hits) > 0
        if (!has_sig) heat_hits <- nc_all
        heat_hits <- head(heat_hits[order(heat_hits$adj.P.Val, -abs(heat_hits$logFC)), , drop=FALSE], 50)

        heat_mat <- expr[heat_hits$PROBEID, , drop=FALSE]
        heat_labels <- ifelse(
            !is.na(heat_hits$SYMBOL) & heat_hits$SYMBOL != "",
            heat_hits$SYMBOL,
            heat_hits$PROBEID
        )
        rownames(heat_mat) <- make.unique(heat_labels)
        heat_title <- if (has_sig) {
            paste("Top non-coding DEGs:", ctitle)
        } else {
            paste("Top non-coding features by FDR:", ctitle, "(no thresholded ncRNA DEGs)")
        }

        col_tree <- cluster_samples_24h_first(heat_mat)
        pdf(file.path(fig_dir, "Figure_non_coding_heatmap.pdf"), width=8.2, height=10)
        pheatmap::pheatmap(
            heat_mat, scale="row", annotation_col=ann_col,
            show_colnames=TRUE, fontsize_row=7, border_color=NA,
            cluster_rows=nrow(heat_mat) > 1, cluster_cols=col_tree, main=heat_title
        )
        dev.off()

        png(file.path(fig_dir, "Figure_non_coding_heatmap.png"), width=8.2, height=10, units="in", res=600)
        pheatmap::pheatmap(
            heat_mat, scale="row", annotation_col=ann_col,
            show_colnames=TRUE, fontsize_row=7, border_color=NA,
            cluster_rows=nrow(heat_mat) > 1, cluster_cols=col_tree, main=heat_title
        )
        dev.off()
    }
}

### DEG counts by RNA class

if (length(summary_rows) > 0) {
    deg_summary <- do.call(rbind, summary_rows)
} else {
    deg_summary <- data.frame()
}
write.csv(deg_summary, file.path(out_dir, "tables", "DEG_counts_by_RNA_class.csv"), row.names=FALSE)

if (nrow(deg_summary) > 0) {
    ordinary <- deg_summary[!grepl("^Interaction_", deg_summary$contrast), , drop=FALSE]
    if (nrow(ordinary) > 0) {
        ordinary$direction <- factor(ordinary$direction, levels=c("Upregulated", "Downregulated"))
        ordinary$title <- factor(ordinary$title, levels=rev(unique(contrast_info$title[1:6])))

        p_summary <- ggplot(ordinary, aes(x=title, y=DEG_count, fill=RNA_class)) +
            geom_col() +
            coord_flip() +
            facet_grid(direction ~ ., scales="free_y", space="free_y") +
            labs(
                title="Differentially expressed transcript clusters by RNA class",
                subtitle=sprintf("Standard RMA output re-analysed at transcript-cluster level; BH FDR ≤ %.3g, |FC| ≥ %.2f", fdr_cutoff, 2^log2fc_cutoff),
                x=NULL, y="Number of DE transcript clusters", fill="RNA class"
            ) +
            theme_classic(base_size=11) +
            theme(
                plot.title=element_text(face="bold"),
                strip.text=element_text(face="bold"),
                legend.position="right"
            )

        ggsave(file.path(out_dir, "figures", "Figure_DEG_counts_by_RNA_class_up_down.pdf"), p_summary, width=10.5, height=7.5)
        ggsave(file.path(out_dir, "figures", "Figure_DEG_counts_by_RNA_class_up_down.png"), p_summary, width=10.5, height=7.5, dpi=600)
    }

    interaction <- deg_summary[grepl("^Interaction_", deg_summary$contrast), , drop=FALSE]
    if (nrow(interaction) > 0) {
        p_int <- ggplot(interaction, aes(x=direction, y=DEG_count, fill=RNA_class)) +
            geom_col() +
            labs(
                title="Genotype × time interaction DEGs by RNA class",
                subtitle="Positive/negative interaction refers to the sign of (KO48 − Control48) − (KO24 − Control24)",
                x=NULL, y="Number of DE transcript clusters", fill="RNA class"
            ) +
            theme_classic(base_size=11) +
            theme(plot.title=element_text(face="bold"), legend.position="right")

        ggsave(file.path(out_dir, "figures", "Figure_interaction_DEG_counts_by_RNA_class.pdf"), p_int, width=9, height=5.5)
        ggsave(file.path(out_dir, "figures", "Figure_interaction_DEG_counts_by_RNA_class.png"), p_int, width=9, height=5.5, dpi=600)
    }
}

### Non-coding DEGs from all contrasts

all_nc <- list()
for (cname in contrast_info$contrast) {
    z <- read.csv(file.path(out_dir, "tables", cname, "DEG_non_coding_combined.csv"), check.names=FALSE, stringsAsFactors=FALSE)
    if (nrow(z) > 0) {
        z$contrast <- cname
        all_nc[[length(all_nc)+1]] <- z
    }
}
if (length(all_nc) > 0) {
    nc_combined <- do.call(rbind, all_nc)
    nc_combined <- nc_combined[order(nc_combined$adj.P.Val, -abs(nc_combined$logFC)), , drop=FALSE]
} else {
    nc_combined <- data.frame()
}
write.csv(nc_combined, file.path(out_dir, "tables", "ALL_CONTRASTS_non_coding_DEGs.csv"), row.names=FALSE)

### Run summary

summary_lines <- c(
    "Clariom D standard-RMA RNA-class post-processing: Entrez-only IDs",
    "=================================================================",
    "",
    paste("Input expression matrix:", matrix_path),
    paste("Input sample sheet:", sample_sheet_path),
    "No CEL files were read and RMA normalization was NOT repeated.",
    "",
    sprintf("Control probe sets removed first: %d (AFFX-, ERCC, HTA2-neg-, HTA2-pos-; NetAffx categories control->* and normgene->*), as in the full analysis.", n_controls_removed),
    sprintf("Expression filter: RMA log2 expression > %.3f in at least %d samples", min_expr, min_samples),
    sprintf("DEG threshold: BH FDR <= %.4g and |log2FC| >= %.4f (|FC| >= %.3f)", fdr_cutoff, log2fc_cutoff, 2^log2fc_cutoff),
    "Differential expression: limma transcript-cluster-level 2x2 cell-means model; eBayes trend=TRUE robust=TRUE.",
    "Unlike the gene-level analysis, transcript clusters are NOT collapsed to one Entrez gene here.",
    "Entrez-only IDs version: names, IDs and RNA classes come only from clariomdhumantranscriptcluster.db (built on Entrez genes). No NetAffx annotation, current gene names, leaving clusters to the gene-level analysis, or collapsing to one cluster per gene; every expressed cluster except the control probe sets is tested. The full analysis is in RNA_class_postprocessing.",
    "",
    "RNA classes:",
    "- Protein-coding",
    "- lncRNA / other long ncRNA",
    "- Precursor miRNA",
    "- Other small ncRNA",
    "- Pseudogene",
    "- Mixed/complex",
    "- Other/unclassified",
    "",
    "RNA-class labels are derived only from clariomdhumantranscriptcluster.db annotation fields.",
    "Protein-coding calls require Clariom D Human protein-oriented annotation (ENSEMBLPROT, UNIPROT, PFAM or PROSITE) when available.",
    "Non-coding classes are assigned conservatively from Clariom D Human SYMBOL/GENENAME patterns.",
    "Features that cannot be classified confidently remain Other/unclassified.",
    "Precursor miRNA features should not be interpreted as direct mature-miRNA quantification from a dedicated small-RNA assay.",
    "",
    "Contrast signs:",
    "- KO_vs_Control_*: positive logFC = higher in KO.",
    "- Time_24h_vs_48h_*: positive logFC = higher at 24 h.",
    "- Interaction: positive = KO effect is more positive at 48 h than at 24 h.",
    "",
    paste("Generated:", format(Sys.time(), tz="UTC", usetz=TRUE))
)
writeLines(summary_lines, file.path(out_dir, "analysis_summary.txt"))
capture.output(sessionInfo(), file=file.path(out_dir, "R_sessionInfo.txt"))

cat("\nRNA-class post-processing (Entrez-only IDs) complete.\n")
cat(sprintf("Transcript clusters tested: %d\n", nrow(expr)))
print(class_counts)
cat("Results:", out_dir, "\n")

cat("\nRun finished: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n", sep = "")
globalCallingHandlers(NULL)
sink()
close(log_con)
'''


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, FileNotFoundError) as err:
        print(f"Error: {err}", file=sys.stderr)
        sys.exit(2)
