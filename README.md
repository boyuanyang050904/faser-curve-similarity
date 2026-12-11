# Adding Sequence Similarity to the faser Curve — supplementary material

This folder contains everything needed to validate the article: the code, the data produced at every step,
the executed notebooks with their outputs, and the result tables and figures.

**Quickest way to check the work without running anything:** open the HTML files in
`supplementary/notebooks_html/` in a web browser. They show every notebook's code together with the output it
produced (counts, tables, figures).

## Final setup in one paragraph

Query peptides (six-frame translations of simulated reads) are aligned to the reference enzymes with
`mmseqs easy-search -s 7.5 -e 1 --max-seqs 10000` (MMseqs2 18-8cc5c, single search). For every alignment,
L, identity (Id), similarity (Sim = mean BLOSUM62 per aligned position / 5.8, the main similarity measure) and
% positives (PosPct, comparison measure) are computed, and the faser curve is fitted for each by maximising F1
(grid start + PyTorch soft-F1). The earlier, stricter search (`-e 1e-3`) and other settings are rerun as a
comparison in notebook 08.

| Curve (same 227,858 alignments, 32.5 % positive) | a | b | Precision | Recall | F1 | AUPRC | Recall at P ≥ 0.8 |
|---|---|---|---|---|---|---|---|
| Identity, fitted | 0.216 | 232.9 | 0.627 | 0.671 | 0.648 | 0.706 | 0.439 |
| **Similarity (mean BLOSUM62), fitted** | 0.255 | 272.5 | 0.624 | 0.694 | **0.657** | **0.713** | 0.428 |
| % positives, fitted | 0.146 | 191.3 | 0.591 | 0.697 | 0.640 | 0.698 | 0.396 |
| Identity, curve fitted on E ≤ 1e-3 | 0.114 | 108.2 | 0.530 | 0.727 | 0.613 | 0.679 | 0.423 |
| Identity, HSSP (0.32, 480) | | | 0.581 | 0.692 | 0.632 | 0.694 | 0.403 |
| Identity, mi-faser 2018 (0.302, 352.3) | | | 0.462 | 0.866 | 0.603 | 0.704 | 0.432 |

## Folder structure

| Path | Contents |
|---|---|
| `raw data/uniprot_bacteria_exist=1_ec=true.json.gz` | UniProtKB download (14,916 entries), input of notebook 01 |
| `scripts/mifaser_utils.py` | All shared computations: filtering, gene download, read simulation, translation, MMseqs2 call, labeling and Id/Sim/PosPct, curve fitting, evaluation (AUPRC, recall at fixed precision, L bins) |
| `scripts/figures.py` | Shared figure functions (Rost-style scatter, L distribution) used by notebooks 07 and 08 |
| `jupyter notebooks/01–10_*.ipynb` | The pipeline, one notebook per step, executed with outputs |
| `processed data/` | Output of every step (see below); `evalue_sweep/` holds the alignments of the other search settings |
| `results/` | Final result tables (CSV/JSON) and figures (PNG) |
| `results/evalue_sweep/` | E-value sweep: tables and figures per search setting (notebook 08) |
| `supplementary/notebooks_html/` | The executed notebooks exported to HTML |
| `supplementary/rost_figures/` | Figures cropped from Rost 1999/2002 used in the talk |
| `documents/` | Project plan, reference papers (`HSSP original.pdf` is Rost 1999, "Twilight zone"; `mi-faser paper.pdf` is mi-faser 2018), results report, project walkthrough (Chinese), slides on Rost 1999/2002 |
| `requirements.txt` | Software versions |

## Pipeline

| Notebook | Step | Main outputs (`processed data/` unless stated) |
|---|---|---|
| 01_rawdatafilter | Download (skipped if present) and filter UniProt entries; remove identical sequences | `targets.fasta`, `targets_meta.tsv` |
| 02_gene_sequences | CDS location of each EMBL protein ID (NCBI, ENA fallback); download CDS ± 249 nt; translation check | `genes.fasta`, `genes_meta.tsv`; caches `coded_by.tsv`, `gene_cache.jsonl` |
| 03_simulate_reads | 10 reads per gene, 6-frame translation, peptides ≥ 11 aa | `reads.fasta`, `reads_meta.tsv`, `queries.fasta` |
| 04_alignment | MMseqs2 `easy-search -s 7.5 -e 1 --max-seqs 10000` of queries against targets | `alignments.parquet` |
| 05_label_metrics | Remove self-hits, label by 4-digit EC, compute L, Id, Sim, PosPct | `labeled_alignments.parquet` |
| 06_curve_fitting | Grid search + PyTorch soft-F1 fit of the faser curve for Id, Sim and PosPct | `results/curve_params.json` |
| 07_evaluation | Metrics of fitted and reference curves, AUPRC, precision at recall, length bins, mi-faser cut-off, Rost-style plots, L distribution, analyses of the negatives | `results/*.csv`, `results/fig1–fig5*.png` |
| 08_evalue_sweep | Search again with E ≤ 1e-3, 0.1, 10 and with 3 iterations (E ≤ 1, E ≤ 10); refit and evaluate each | `processed data/evalue_sweep/`, `results/evalue_sweep/` |
| 09_bootstrap | Bootstrap over target proteins (1,000 replicates, fitted curves fixed; check: over query parent proteins): 95 % CI of F1, AUPRC and ΔF1 Sim − Id, %pos − Id | `results/bootstrap_f1.csv`, `results/fig14_bootstrap_dF1.png` |
| 10_gap_conventions | Gap conventions: denominator of Id/Sim/%pos and L in f(L) without gaps (A, main), both with gaps (B), or gapped denominator with ungapped L in f (C, mixed); refit, evaluate, target bootstrap of ΔF1 | `results/gap_conventions.csv` |

## How to reproduce

1. Install the software in `requirements.txt` and MMseqs2 (the `mmseqs` binary must be on `PATH`).
2. Run the notebooks in order from inside `jupyter notebooks/`:

```bash
cd "jupyter notebooks"
for nb in 01_rawdatafilter 02_gene_sequences 03_simulate_reads 04_alignment 05_label_metrics \
          06_curve_fitting 07_evaluation 08_evalue_sweep 09_bootstrap 10_gap_conventions; do
    jupyter nbconvert --to notebook --execute --inplace "$nb.ipynb"
done
```

Notebooks 01–07 take about 7 minutes on 4 CPU cores (MMseqs2 about 2 min, curve fitting about 2 min).
Notebook 08 reads the cached alignments in `processed data/evalue_sweep/` (about 6 min); if that folder is
deleted it runs the five extra searches again (about 30 min in total). Notebook 09 takes about 3 min, notebook 10 about 8 min.
Notebook 02 reads the NCBI/ENA download caches in `processed data/`; without them it downloads again over the
internet (about 1.5 hours, ≤ 3 requests per second as NCBI requires), and records updated in the databases since
December 2026 could change a few genes. Read simulation uses a fixed random seed (2026), so the reads and all
later results are reproducible.

## Where each claim of the article can be checked

| Claim in the article | File |
|---|---|
| Filter counts (14,916 → 5,361 → 5,305), EC numbers | `01_rawdatafilter` |
| 9,095 candidate protein IDs, all with a CDS location; 5,200 validated genes, flank lengths | `02_gene_sequences`; `processed data/coded_by.tsv`, `genes_meta.tsv` |
| 52,000 reads, 448,791 peptides, read placement | `03_simulate_reads`; `processed data/reads_meta.tsv` |
| MMseqs2 command and 277,122 alignments | `04_alignment` |
| 49,264 self-hits, 227,858 alignments, 32.5 % positives; Id/Sim/PosPct definitions and checks against MMseqs2; class statistics | `05_label_metrics` |
| Fitted a, b for Id, Sim, PosPct; trivial F1 = 0.491; robustness to τ and learning rate; fine-grid check | `06_curve_fitting`; `results/curve_params.json` |
| Precision, recall, F1, AUPRC, recall at precision ≥ 0.8 of all curves on the same alignments | `07_evaluation`; `results/metrics.csv` |
| Alignments accepted by only one curve (Id vs Sim) | `07_evaluation` (disagreement table) |
| AUPRC, incl. Id/Sim/PosPct alone | `results/auprc.csv` |
| Precision at fixed recall | `results/precision_at_recall.csv` |
| Metrics by alignment length | `results/metrics_by_length.csv`, `results/fig3_metrics_by_length.png` |
| mi-faser 2018 curve with cut-off 20; curves shifted to the same precision | `results/mifaser_original_curve_metrics.csv` (E ≤ 1); `results/evalue_sweep/mifaser_original_curve_metrics_E1e-3.csv` (E ≤ 1e-3) |
| L distribution and share of peptides with a hit | `results/L_distribution_bins.csv`, `results/fig5_L_distribution.png` |
| 44 % of negatives share three EC digits (60 % near the curve) | `results/negatives_ec_digits_shared.csv` |
| 1,094 negatives with 100 % identity come from flank reads | `07_evaluation` (last table) |
| E-value sweep: alignments, positive rate, short alignments, fitted a, b, F1, AUPRC per setting | `08_evalue_sweep`; `results/evalue_sweep/curve_params_by_setting.csv`, `L_distribution_bins_by_setting.csv` |
| Earlier baseline (E ≤ 1e-3): Id F1 0.712, Sim F1 0.718, AUPRC 0.766 / 0.772 | `results/evalue_sweep/curve_params_by_setting.csv`, `metrics_by_setting.csv` |
| Sim − Id: ΔF1 = +0.009, 95 % CI [0.007, 0.012] (bootstrap over target proteins), ΔAUPRC = +0.007 [0.005, 0.009]; %pos − Id ΔF1 = −0.008 [−0.012, −0.005] | `09_bootstrap`; `results/bootstrap_f1.csv` |
| Gaps: 30.1 % of alignments have ≥ 1 gap (positives 22.4 %, negatives 33.8 %); counting gap columns in the denominator raises F1 by ≈ +0.005 for Id, Sim and %pos (B − A Id +0.005 [0.004, 0.007]; C − A +0.006 [0.004, 0.008]); Sim > Id in every convention | `10_gap_conventions`; `results/gap_conventions.csv` |
| All curves evaluated on each setting's alignments | `results/evalue_sweep/metrics_by_setting.csv` |
| Figures 1–5 | `results/fig1_curves_density.png`, `fig2_precision_recall.png`, `fig3_metrics_by_length.png`, `fig4_rost_style_{id,sim,pospct}.png`, `fig5_L_distribution.png` |
| Sweep figures | `results/evalue_sweep/fig_L_distribution_by_setting.png`, `fig_curves_by_setting.png`, `<setting>/fig4_rost_style_*.png` |

## Definitions used in the code

- L = matches + mismatches (gapped columns ignored)
- Id = 100 · matches / L
- Sim = 100 · Σ BLOSUM62(q, t) / (5.8 · L), the sum over the L aligned positions; 5.8 = mean BLOSUM62 diagonal of the 20 amino acids
- PosPct = 100 · (aligned pairs with BLOSUM62 > 0) / L (comparison measure; BLAST's "% positives")
- faser curve f(L) = b · L^(−a(1 + e^(−L/1000))); predicted positive if X − f(L) > 0 and L ≥ 11
- Positive alignment = parent and target share all four EC digits
- AUPRC = average precision of the ranking by faser score; recall at P ≥ 0.8 = largest recall at a score threshold whose precision is ≥ 0.8
