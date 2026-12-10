# Adding Sequence Similarity to the faser Curve — Results

All numbers come from the notebooks in `jupyter notebooks/` (01 → 08). Notebooks 01–07 produce the final results
(MMseqs2 E ≤ 1) in about 7 minutes once the gene-sequence cache in `processed data/` exists; notebook 08 repeats
the search with other E-values as a comparison. Shared code is in `scripts/mifaser_utils.py` and `scripts/figures.py`;
tables and figures are in `results/` and `results/evalue_sweep/`.

## 1. Data

### 1.1 Reference set (targets) — notebook 01

UniProt query: SwissProt, Bacteria (taxonomy 2), protein existence 1, has an EC number → 14,916 entries.

| Filter | Removed |
|---|---|
| EC number not supported by experimental evidence (ECO:0000269) | 5,816 |
| No complete (4-digit) EC number | 2,676 |
| More than one complete EC number | 783 |
| Partial EC that is not a prefix of the complete EC (e.g. 3.1.26.- with 3.5.2.6) | 141 |
| No EMBL protein cross-reference (gene sequence not retrievable) | 103 |
| Preliminary EC number (e.g. 1.3.1.n3) | 36 |
| **Kept** | **5,361** |
| 100 % identical sequences removed (56 groups, all with a single EC) | 56 |
| **Non-redundant targets** | **5,305** (2,623 distinct ECs) |

EC numbers are read from the protein names (including `contains`/`includes` sub-names) and from the
CATALYTIC ACTIVITY (Rhea) annotations; the experimental evidence may be attached to either.

**Differences from the 2015 mi-faser data.** mi-faser used SwissProt from October 2015: 5,965 PE1 proteins with
one complete EC, of which 2,848 had experimentally verified function (EXP ∪ CSA; 2,810 after removing identical
sequences = GS-set). This project uses UniProt from December 2026 and does not include the Catalytic Site Atlas.
After 11 more years of curation, the experimentally supported set is about 1.9× larger (5,305 vs 2,810) even
without CSA. Enzymes supported only by CSA literature are missing, and some EC numbers have been transferred
or deleted since 2015.

### 1.2 Gene sequences — notebook 02

* Each target's EMBL protein IDs (at most the first 4, 9,095 IDs in total) were mapped to their CDS location
  on the nucleotide record (INSDC `coded_by`), using NCBI E-utilities in batches; IDs that NCBI could not return
  were resolved through ENA, so all 9,095 IDs obtained a location. ENA, GenBank and DDBJ mirror the same INSDC
  records.
* For each target, its IDs are tried in order. The first ID whose region can be downloaded and whose CDS
  translates (table 11) to the UniProt sequence (same length, ≥ 95 % identity, first residue ignored) is used.
* Gene = CDS + 249 nt on each side, standing in for the 5′ and 3′ UTRs. Flanks are shorter when the CDS
  lies near the end of its record (5′: 825 genes, 3′: 953 genes). The region is fetched from NCBI because ENA
  does not serve sub-ranges of WGS contigs.
* Result: **5,200 / 5,305 targets (98.0 %)** have a validated gene sequence; for the other 105, no candidate CDS
  translated to the UniProt sequence. Median gene length is 1,515 nt.

### 1.3 Reads and query peptides — notebook 03

* 10 reads per gene, length U[50, 250] nt, uniformly placed among all positions that overlap the CDS by
  ≥ 1 nt, taken from either strand (random seed 2026): **52,000 reads** (mean 150 nt; 76.8 % lie entirely in
  the CDS).
* 6-frame translation (table 11), split at stop codons, peptides ≥ 11 aa: **448,791 query peptides**
  (median 24 aa, max 83 aa). Each peptide inherits the EC number of its parent protein.

### 1.4 Alignment and labels — notebooks 04–05

* `mmseqs easy-search` with `-s 7.5 -e 1 --max-seqs 10000` (MMseqs2 18-8cc5c, single search), reporting the
  aligned strings. Result: 277,122 alignments.
* **Why E ≤ 1.** The query peptides are 11–83 aa long (median 24 aa). For such short queries even a perfect
  match rarely reaches E ≤ 1e-3, the cut-off of mi-faser's PSI-BLAST search: with `-e 1e-3` only 2.5 % of the
  labeled alignments had L < 20, so the fitted curve was nearly flat and was effectively decided by long
  alignments. The E-value only decides which alignments the curve gets to judge; the curve then decides which are
  accepted. E ≤ 1 keeps short alignments (15.4 % with L = 11–19) while the fraction of positives stays usable
  (32.5 %). The sweep in section 4 shows the effect of the setting.
* Self-hits removed (query aligned to its own parent): 49,264. **227,858 alignments remain**, from 61,456
  queries and 5,194 parent proteins.
* Positive = parent EC and target EC identical in all 4 digits: **74,058 positive (32.5 %), 153,800 negative**.
* Gapped columns are ignored. L = matches + mismatches; Id = 100 · matches / L;
  **Sim = 100 · Σ B(q,t) / (5.8 · L)**, the sum running over the L match + mismatch positions (BLOSUM62).
  Sim is the mean BLOSUM62 score per aligned position. BLOSUM62 scores are log-odds, so this is the average
  evidence for homology per position: good substitutions add, bad ones subtract, and matches of rare residues
  (W–W 11, C–C 9) count more than matches of common ones (A–A 4).
  The factor 100 / 5.8 only converts the score to a percent-like scale comparable to Id: 5.8 is the mean BLOSUM62
  diagonal of the 20 standard amino acids (116 / 20), i.e. the score of a typical match. Multiplying by a constant
  does not change the ranking of alignments or the fitted decision boundary (b scales by the same factor), so it
  does not affect any result. Sim ranges from 12.6 to 132.2 and is below Id for 81.7 % of the alignments.
* **Comparison measure: % positives**, PosPct = 100 · (aligned pairs with BLOSUM62 > 0) / L, the "% positives" of
  BLAST. It credits every conservative substitution equally and ignores how good or bad a substitution is.
  Rank correlation with Sim: 0.90 (Id: 0.92).
* The counts were checked against MMseqs2's own mismatch and pident columns (100 % agreement).

## 2. Curve fitting — notebook 06

f(L) = b · L^(−a(1 + e^(−L/1000))), score = X − f(L), predicted positive if score > 0 (L < 11 always negative),
X ∈ {Id, Sim, PosPct}.

**Method.** F1 is a step function of (a, b), so its gradient is zero almost everywhere. A differentiable soft-F1
is maximised instead: p = sigmoid(score / τ), soft TP = Σ p·y, soft FP = Σ p·(1−y), soft FN = Σ (1−p)·y.
Adam (lr 0.01, 600 epochs) is used, with τ annealed 4 → 2 → 1 → 0.5 and b parameterised as log b.

**Initialisation matters.** "Predict everything positive" gives F1 = 2p/(1+p) (0.491 here). Started from generic
values, gradient ascent can push the curve below all points, where the sigmoid saturates and training stops at
this trivial solution: here for PosPct started from the HSSP parameters (1 of 9 runs); on the earlier E ≤ 1e-3
alignments (51 % positives, trivial F1 0.676) in 3 of 6 runs. The final procedure is therefore two-stage: a coarse
49 × 49 grid over (a, b) gives the starting point, and PyTorch soft-F1 refines it. All three measures use the same
grid, optimiser and schedule. The optimum is stable across τ schedules and learning rates, and reaches 99.94 % (Id),
99.97 % (Sim) and 99.97 % (PosPct) of the best F1 on a fine grid around it.

## 3. Results — notebook 07

All rows are evaluated on the same 227,858 alignments (`results/metrics.csv`). Reference curves keep their
published or previously fitted a, b.

| Curve | a | b | Precision | Recall | **F1** | AUPRC | Recall at P ≥ 0.8 | TP | FP | FN |
|---|---|---|---|---|---|---|---|---|---|---|
| Identity, fitted | 0.216 | 232.9 | 0.627 | 0.671 | **0.648** | 0.706 | 0.439 | 49,690 | 29,583 | 24,368 |
| **Similarity (mean BLOSUM62), fitted** | 0.255 | 272.5 | 0.624 | 0.694 | **0.657** | **0.713** | 0.428 | 51,428 | 31,006 | 22,630 |
| % positives, fitted | 0.146 | 191.3 | 0.591 | 0.697 | 0.640 | 0.698 | 0.396 | 51,595 | 35,671 | 22,463 |
| Identity, curve fitted on E ≤ 1e-3 | 0.114 | 108.2 | 0.530 | 0.727 | 0.613 | 0.679 | 0.423 | 53,845 | 47,657 | 20,213 |
| Similarity, curve fitted on E ≤ 1e-3 | 0.173 | 152.7 | 0.587 | 0.701 | 0.639 | 0.698 | 0.424 | 51,908 | 36,510 | 22,150 |
| Identity, HSSP | 0.32 | 480 | 0.581 | 0.692 | 0.632 | 0.694 | 0.403 | 51,265 | 36,914 | 22,793 |
| Identity, mi-faser 2018 | 0.302 | 352.3 | 0.462 | 0.866 | 0.603 | 0.704 | 0.432 | 64,104 | 74,583 | 9,954 |

In raw BLOSUM62 units (mean score per position) the similarity curve is f(L) = 15.8 · L^(−0.255(1 + e^(−L/1000))).

**Similarity gives a small, consistent improvement over identity.** F1 rises from 0.648 to 0.657 (+0.009) and
AUPRC from 0.706 to 0.713 (+0.007). At score > 0 the gain comes from recall (+2.3 percentage points, 1,738 more
true positives) at almost the same precision (−0.3 points). % positives is worse than identity on every measure
(F1 0.640, AUPRC 0.698): counting conservative substitutions as matches, without weighting them, adds more
evidence to negatives than to positives. The fitted curves beat the HSSP and mi-faser parameters and the curves
fitted on the stricter E ≤ 1e-3 search, which are too permissive for short alignments (the identity curve fitted on
E ≤ 1e-3 has precision 0.530 here).

Alignments on which the identity and similarity curves disagree:

| | Alignments | Fraction positive |
|---|---|---|
| Predicted positive by both | 71,079 | 0.664 |
| Only by the identity curve | 8,194 | 0.302 |
| Only by the similarity curve | 11,355 | 0.371 |

The alignments accepted only by the similarity curve are more numerous and more often correct (37.1 % vs 30.2 %)
than those accepted only by the identity curve.

**By alignment length** (`results/metrics_by_length.csv`, Figure 3), similarity has a higher F1 for L ≥ 20 (by
0.004–0.026, largest at L = 20–29) and is equal at L = 11–19 (0.534 vs 0.537). % positives has the lowest F1 in every bin.

**Threshold-free comparison (AUPRC).** F1 judges a single threshold (score > 0) and is flat around its optimum,
so alignments were also ranked by faser score and the area under the precision–recall curve was computed
(average precision; `results/auprc.csv`). A random ranking gives the fraction of positives, 0.325.

| Ranking | AUPRC |
|---|---|
| faser score, identity (fitted curve) | 0.706 |
| faser score, similarity (fitted curve) | **0.713** |
| faser score, % positives (fitted curve) | 0.698 |
| Identity alone (ignoring L) | 0.586 |
| Similarity alone (ignoring L) | 0.558 |
| % positives alone (ignoring L) | 0.564 |
| Random ranking | 0.325 |

The length-dependent curve is essential: without it the measures rank far worse (0.56–0.59), and similarity alone
is even below identity alone, because short alignments have systematically high Sim. With the curve, similarity
ranks best. Along the precision–recall curve (Figure 2, `results/precision_at_recall.csv`) similarity is more
precise at recall 0.1 (0.890 vs 0.881) and at recall ≥ 0.6 (+0.008 to +0.018), and slightly less precise at recall
0.3–0.4 (−0.007 to −0.009).

**High precision.** No curve reaches precision 0.9 except at recall < 0.03: some negatives have very high identity
(below). At precision ≥ 0.8 the curves reach recall 0.40–0.44, with identity slightly ahead (0.439 vs 0.428).
mi-faser deploys its curve with a faser-score cut-off of 20 for high precision. On these alignments the mi-faser
curve + 20 gives precision 0.799 at recall 0.434; our identity and similarity curves shifted to the same precision
give recall 0.441 and 0.430 (`results/mifaser_original_curve_metrics.csv`).

**What the negatives are.** 44 % of all negatives share the first three EC digits with the parent, 60 % of the
negatives within 5 points of the similarity curve (`results/negatives_ec_digits_shared.csv`). 1,094 negatives have
Id = 100 %; their reads have a median of only 40 % of their length inside the parent's CDS (vs 100 % for other
alignments): the read mostly covers a neighbouring gene in the 249-nt flank and inherits the parent's EC.

Figures:
* `results/fig1_curves_density.png`: L–Id, L–Sim and L–PosPct density of positives and negatives, with the fitted
  curves (and the HSSP curve for identity).
* `results/fig2_precision_recall.png`: precision–recall over score thresholds, with AUPRC.
* `results/fig3_metrics_by_length.png`: precision, recall and F1 by alignment length.
* `results/fig4_rost_style_{id,sim,pospct}.png`: scatter of positives (A) and negatives (B) in the style of
  Rost 1999, with the fitted curve, the curve fitted on E ≤ 1e-3 and the mi-faser curve.
* `results/fig5_L_distribution.png`: L distribution of the labeled alignments and lengths of the query peptides
  with and without a hit.

## 4. Effect of the search setting — notebook 08

The search was repeated with other settings on the same queries and targets (`-s 7.5 --max-seqs 10000`), and
the curves were refitted on each alignment set (`results/evalue_sweep/curve_params_by_setting.csv`).

| Setting | Alignments | Positive | L < 20 | Id a | Id F1 | Sim a | Sim F1 | Sim − Id F1 | Sim − Id AUPRC |
|---|---|---|---|---|---|---|---|---|---|
| E ≤ 1e-3 (earlier baseline) | 122,788 | 51.0 % | 2.5 % | 0.114 | 0.712 | 0.173 | 0.718 | +0.006 | +0.006 |
| E ≤ 0.1 | 163,029 | 43.5 % | 5.8 % | 0.147 | 0.671 | 0.194 | 0.678 | +0.007 | +0.007 |
| **E ≤ 1 (final)** | 227,858 | 32.5 % | 16.0 % | 0.216 | 0.648 | 0.255 | 0.657 | +0.009 | +0.007 |
| E ≤ 10 | 559,431 | 13.6 % | 44.0 % | 0.233 | 0.634 | 0.272 | 0.644 | +0.010 | +0.013 |
| E ≤ 1, 3 iterations | 349,077 | 24.6 % | 14.0 % | 0.225 | 0.601 | 0.266 | 0.611 | +0.011 | +0.010 |
| E ≤ 10, 3 iterations | 740,816 | 11.9 % | 45.4 % | 0.242 | 0.588 | 0.292 | 0.599 | +0.011 | +0.015 |

* A more permissive search adds mainly short alignments, most of them negative, and the fitted curve becomes
  steeper (Id a 0.114 → 0.216 → 0.233), i.e. closer in shape to the mi-faser curve (a = 0.302). Above E ≤ 1 the
  curve barely changes (`fig_curves_by_setting.png`).
* F1 values of different settings are **not comparable**: each setting has a different set of alignments and a
  different fraction of positives (the trivial F1 drops from 0.676 to 0.212). On a common set the final curves
  generalise well: e.g. on the E ≤ 1e-3 alignments the E ≤ 1 similarity curve gives F1 0.713 (refit: 0.718),
  whereas on the E ≤ 1 alignments the E ≤ 1e-3 identity curve drops to 0.613 (`metrics_by_setting.csv`).
* Similarity beats identity in F1 and AUPRC in every setting, and the gain grows as more short and distant
  alignments are included (+0.006 → +0.011 F1). % positives is below identity for single searches, on par with it after 3 iterations
  (within 0.008 AUPRC), and always below similarity.
* Three profile iterations add alignments, mostly negatives. The final (E ≤ 1) curves work as well on the
  iteration alignments as curves refitted there (Sim F1 0.611 in both cases).
* On the E ≤ 1e-3 alignments the mi-faser curve + 20 reaches precision 0.800 at recall 0.512
  (`mifaser_original_curve_metrics_E1e-3.csv`).

E ≤ 1 was chosen as the final setting: it keeps a substantial share of short alignments, as metagenomic reads
produce, while the positive fraction (32.5 %) still leaves a meaningful F1 range; E ≤ 10 is dominated by short
negatives (86 % negative).

## 5. Discussion

**Why the mean BLOSUM62 score helps.** BLOSUM62 entries are log-odds of observing two residues aligned in
homologous proteins versus by chance. A match of a rare residue (W–W 11, C–C 9) is stronger evidence of a
conserved position than a match of a common one (A–A 4), and a conservative substitution (I–V 3) is evidence too,
whereas identity treats every match as 1 and every substitution as 0. Averaging the log-odds per position keeps
this information. % positives, which only counts whether a substitution is positive, does worse than identity:
the size of the score matters, not only its sign.

**Why it helps only a little.** Similarity measures homology, while EC numbers distinguish functions within
homologous families. Conservative substitutions are frequent between homologous enzymes with different EC numbers
(44 % of the negatives share three EC digits), so crediting them raises many negatives as well as positives.
Whole-alignment scores cannot capture what distinguishes functions within a family, which often depends on a few
specific residues (e.g. in the active site); position-specific information (profiles, HMMs, annotated catalytic
sites) would be needed for a larger improvement.

**The search setting shapes the curve.** With E ≤ 1e-3 the search itself already removes nearly all short,
low-scoring alignments, so the fitted curve is flat (a = 0.11). With E ≤ 1 the curve has to separate short
alignments too and becomes steeper (a = 0.22 for identity, 0.25 for similarity), still flatter than HSSP
(0.32) and mi-faser (0.302); the peptide alignments only cover 11–83 aa. The maximum F1 (≈ 0.66) is lower than
the F_max of 0.76 reported by mi-faser; the different alignment set, the larger and more diverse reference set and
the single-iteration search are plausible reasons.

**Label noise from the 1-nt overlap rule.** 1,094 negative alignments have Id = 100 %. Their reads lie mostly
outside the parent's CDS and the parent and target are often adjacent genes: the peptide is correctly matched to
the neighbour's protein but labelled negative because the read inherits the parent's EC. This follows the mi-faser
labelling rule and was kept, but it caps the attainable precision (no curve reaches precision 0.9 at a useful
recall).

## 6. Limitations

* No cross-validation (the paper used 10-fold CV on 40 % CD-HIT clusters); the parameters are fitted and evaluated
  on the same alignments, so all F1 values may be slightly optimistic.
* No significance test of the Id–Sim difference; the improvement (0.009 in F1, 0.007 in AUPRC) is small, although
  it has the same sign in every search setting.
* Only one substitution matrix (BLOSUM62) and two similarity definitions were evaluated.
* F1, the metric prescribed by the faser method, depends on the fraction of positives, which depends on the search
  setting; AUPRC and recall at fixed precision are reported as complements.
* The curve form was designed for identity; another functional form might suit similarity better.
* MMseqs2 instead of 3-iteration PSI-BLAST; no CSA proteins; UTRs approximated by 249-nt flanks.
