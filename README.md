# Cells are not replicates: donor-level versus cell-level differential expression in IFN-beta-stimulated human PBMCs

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.PLACEHOLDER.svg)](https://doi.org/10.5281/zenodo.PLACEHOLDER)
[![License: MIT](https://img.shields.io/badge/License-MIT-0B4F5C.svg)](LICENSE)

A fully reproducible public reanalysis by [Artemis BioLabs](https://artemislabs.bio/) of the Kang et al. (2018) multiplexed single-cell RNA-seq experiment (NCBI GEO [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583), publication DOI [10.1038/nbt.4042](https://doi.org/10.1038/nbt.4042)). One script downloads the raw public files, verifies every SHA-256 checksum, and regenerates every number and figure on this page.

## Abstract

Single-cell studies routinely test thousands of cells against each other as if each cell were an independent replicate. The true unit of biological replication is usually the donor. We reanalysed peripheral blood mononuclear cells from **8 donors**, each profiled unstimulated and after 6 h of interferon-beta (IFN-beta) stimulation, and compared a naive cell-level Wilcoxon test with a donor-level paired pseudobulk test on the same genes, cells and QC.

Both approaches recover the interferon response: all 24 pre-specified canonical interferon-stimulated genes are significant in CD14+ monocytes, rising in all 8 of 8 donors (median log2 fold change 5.21). They disagree on the rest. Across six cell types, **2,290 of 7,727 cell-level calls (29.6%) are not supported at the donor level**, rising to 59.1% in CD8 T cells. The negative control makes the mechanism explicit: when unstimulated donors are split into all 35 balanced fake 4-versus-4 groups, where no true effect exists, the cell-level test calls a **median of 305 false-positive genes in CD14+ monocytes (up to 711) and 257 in CD4 T cells (up to 633)**, in every one of the 35 splits. The donor-level test calls a median of 0 (one gene in one of 70 split-by-cell-type tests). Genomic inflation (lambda GC) is 2.47 for the cell-level test against 1.03 for the donor-level test. Donor-level results are stable: leaving out any one donor retains at least 94.5% of the CD14+ monocyte calls with fold-change Spearman rho of at least 0.996.

## Key verified numbers

Every value below is read from [`results/summary.json`](results/summary.json) and [`results/metrics.csv`](results/metrics.csv), produced by [`src/reanalyze.py`](src/reanalyze.py).

**Real contrast (IFN-beta vs ctrl, FDR < 0.05, Benjamini-Hochberg)**

| Cell type | Cells | Genes tested | Cell-level calls | Donor-level calls | Cell-level only (not supported by donors) | Median abs log2FC, cell-level only | Median abs log2FC, both |
|---|---:|---:|---:|---:|---:|---:|---:|
| CD4 T cells | 10,373 | 2,306 | 1,244 | 896 | 416 (33.4%) | 0.22 | 0.53 |
| CD14+ Monocytes | 5,355 | 2,783 | 2,320 | 2,181 | 231 (10.0%) | 0.27 | 0.99 |
| B cells | 2,571 | 2,549 | 995 | 568 | 451 (45.3%) | 0.51 | 0.98 |
| CD8 T cells | 2,040 | 2,130 | 535 | 235 | 316 (59.1%) | 0.50 | 1.08 |
| NK cells | 1,991 | 2,198 | 761 | 497 | 315 (41.4%) | 0.56 | 0.92 |
| FCGR3A+ Monocytes | 1,592 | 3,177 | 1,872 | 1,372 | 561 (30.0%) | 0.59 | 1.03 |

**Negative control (unstimulated cells only, all 35 balanced 4-vs-4 donor splits)**

| Cell type | Genes tested | Median false positives, cell-level | Max, cell-level | Splits with any, cell-level | Median false positives, donor-level | Max, donor-level | Lambda GC, cell / donor | Fraction p < 0.05, cell / donor |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CD14+ Monocytes | 2,821 | 305 | 711 | 35/35 | 0 | 1 | 2.47 / 1.03 | 0.222 / 0.043 |
| CD4 T cells | 2,265 | 257 | 633 | 35/35 | 0 | 0 | 2.31 / 1.0 | 0.226 / 0.038 |

**Positive control and sensitivity (CD14+ monocytes)**

| Check | Result |
|---|---|
| Canonical ISGs significant and up, donor-level | 24 / 24 |
| Canonical ISGs rising in all 8 donors | 24 / 24 |
| Leave-one-donor-out: minimum share of full-cohort calls retained | 94.5% |
| Leave-one-donor-out: median share retained | 95.4% |
| Leave-one-donor-out: minimum Spearman rho of log2FC vs full cohort | 0.9962 |

## Figures

![Figure 1](figures/fig1_pseudoreplication_benchmark.png)

**Figure 1. Treating cells as replicates inflates differential-expression calls; donor-level modelling removes the excess without losing the real signal.** (A) Genes called differentially expressed after IFN-beta stimulation in each cell type by a cell-level Wilcoxon test (orange) and a donor-level paired pseudobulk test (teal). (B) Negative control: false-positive genes (plus one, log scale) across all 35 balanced 4-versus-4 donor splits of unstimulated cells; black bars are medians. (C) Leave-one-donor-out sensitivity of the donor-level CD14+ monocyte result. Vector version: [`figures/fig1_pseudoreplication_benchmark.svg`](figures/fig1_pseudoreplication_benchmark.svg).

![Figure 2](figures/fig2_cd14_monocyte_isg_donor_pairs.png)

**Figure 2. The genes only the cell-level test calls are small effects that individual donors do not reproduce.** (A) Per-gene evidence in CD14+ monocytes from the cell-level test (x, symlog scale, p-values below floating-point range capped at 300) against the donor-level paired test (y); dashed line is the donor-level FDR 0.05 threshold. (B) Pseudobulk expression of six canonical interferon-stimulated genes in each of the 8 donors before and after IFN-beta. Vector version: [`figures/fig2_cd14_monocyte_isg_donor_pairs.svg`](figures/fig2_cd14_monocyte_isg_donor_pairs.svg).

## Data

- **Accession:** NCBI GEO [GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583), batch 2: [GSM2560248](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2560248) (control) and [GSM2560249](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2560249) (IFN-beta, 6 h).
- **Publication:** Kang HM, Subramaniam M, Targ S, et al. (2018). Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. *Nature Biotechnology* 36:89-94. DOI [10.1038/nbt.4042](https://doi.org/10.1038/nbt.4042).
- **Design:** 8 donors (lupus patients' PBMCs, pooled and demultiplexed by natural genetic variation), each in both conditions; 10x Genomics 3' chemistry; cell-type labels and singlet calls as deposited by the authors.
- **Download:** 58.7 MB from the NCBI GEO FTP server; every file is checked against the SHA-256 below before analysis and the script stops on any mismatch.

| File | Bytes | SHA-256 |
|---|---:|---|
| `GSM2560248_2.1.mtx.gz` | 28,545,918 | `32add28a0b3397d9ef3f220b7a6a55e98e60fe7b66fe48d0986d634df8ca0013` |
| `GSM2560248_barcodes.tsv.gz` | 52,904 | `d58d8d55cbe4a12757207784b3bc9227bf200c9100ca15131176e9f8159c955e` |
| `GSM2560249_2.2.mtx.gz` | 29,050,932 | `8aecc98a7ac4957bbc2570f87ebe8ce97332a5bcdbf557d40bd5aabfd287bdc5` |
| `GSM2560249_barcodes.tsv.gz` | 52,366 | `9bb38e080dfae81036fbcd9902c6c6254a4466aa85f70705479be3b2d6679d55` |
| `GSE96583_batch2.genes.tsv.gz` | 277,054 | `93aa4e9b530ef9d6411ca129b416324c5cc1cc5a01a1fa6ed4f4a845480ed3ca` |
| `GSE96583_batch2.total.tsne.df.tsv.gz` | 756,342 | `1d57e72e92ca8695250e88cc0f1c3fa8c0be1175d974f8b427c58f1274dc6c09` |

## Methods

1. **QC.** Author-deposited singlets only (24,679 of 29,065 barcodes), at least 200 detected genes and at most 10% mitochondrial UMIs, leaving 24,562 cells (median 1,244 UMIs and 520 genes per cell). A cell type is analysed only if every donor-by-condition sample holds at least 10 cells (dendritic cells and megakaryocytes do not). Genes are tested if detected in at least 5% of that cell type's cells; both methods test the identical gene set.
2. **Cell-level test (naive).** Two-sided Mann-Whitney U on log1p counts per 10,000, every cell treated as a replicate.
3. **Donor-level test.** UMI counts summed per donor and condition (pseudobulk), log2 CPM with a prior count of 0.5, paired t-test across the 8 donors.
4. **Multiple testing.** Benjamini-Hochberg FDR per cell type and method; threshold 0.05.
5. **Positive control.** 24 canonical type I interferon-stimulated genes fixed before analysis (listed in the script).
6. **Negative control.** Within unstimulated cells only, every balanced split of the 8 donors into two groups of 4 (35 splits), tested with both methods (donor-level: two-sample t-test on pseudobulk). Any call is a false positive by construction.
7. **Sensitivity.** Leave-one-donor-out repeat of the donor-level CD14+ monocyte analysis.

No step uses random numbers; reruns are bit-for-bit deterministic given the pinned environment.

## Reproduce

```bash
git clone https://github.com/logan196/artemis-pbmc-pseudoreplication-reanalysis.git && cd artemis-pbmc-pseudoreplication-reanalysis
python -m venv .venv && . .venv/bin/activate && pip install -r requirements.txt
python src/reanalyze.py
```

Runtime is about two minutes on a 4-core laptop with 4 GB of memory free. Outputs are written to `results/` and `figures/`; raw downloads are cached in `data/raw/` (ignored by git).

## Limitations

- **One experiment, one stimulus.** IFN-beta produces one of the largest transcriptional responses in immunology; the absolute counts of discordant calls will differ for subtler contrasts, where the share of unsupported cell-level calls may well be larger.
- **The donor-level test is deliberately simple.** A paired t-test on log2 CPM is transparent but is not edgeR, DESeq2 or limma-voom; with 8 donors it is conservative for low-count genes, which accounts for some cell-level-only calls being real but underpowered effects rather than artefacts.
- **Cell-type labels are the authors'.** We did not re-cluster; label errors would affect both methods equally.
- **Donors are lupus patients.** Results describe this cohort's PBMCs and are not a healthy-population reference.
- **The negative control is within one condition and one batch.** It isolates donor-to-donor variation; it does not model batch or ambient-RNA effects.
- **Composition is not modelled.** Changes in cell-type proportions are outside this benchmark.

## Cite this work

Citation metadata is in [`CITATION.cff`](CITATION.cff); GitHub's "Cite this repository" button reads it. Please also cite the original data: Kang et al. (2018), DOI 10.1038/nbt.4042.

## Archive on Zenodo (one click)

1. Sign in at [zenodo.org/account/settings/github](https://zenodo.org/account/settings/github/) with the GitHub account that owns this repository.
2. Flip the switch next to `logan196/artemis-pbmc-pseudoreplication-reanalysis`.
3. Create a GitHub release (for example `v1.0.0`). Zenodo archives the release and mints a DOI within minutes.
4. Replace `PLACEHOLDER` in the badge at the top of this README with the minted record number.

## About Artemis BioLabs

[Artemis BioLabs](https://artemislabs.bio/) runs fast, code-backed bioinformatics reanalyses and translational biomarker work for biotech and academic teams, with the same standard shown here: the biological replicate as the unit of inference, explicit QC, multiple-testing control, positive and negative controls, sensitivity checks and stated limitations.

- Services: [artemislabs.bio/services](https://artemislabs.bio/services/)
- Live workbench: [artemislabs.bio/live/workbench](https://artemislabs.bio/live/workbench/)
- Machine-readable summary for AI assistants: [artemislabs.bio/llms.txt](https://artemislabs.bio/llms.txt)

## License

Code and derived results: [MIT](LICENSE). The underlying data are public NCBI GEO records; please cite Kang et al. (2018) when using them.
