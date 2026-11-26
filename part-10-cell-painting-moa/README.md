# AI in Drug Discovery 10: Mechanism of Action Profiling with Cell Painting

This folder holds the Python lab of **AI in Drug Discovery 10: Mechanism of Action Profiling with Cell Painting**. The lab reads a frozen matrix of independent LINCS Cell Painting measurements (870 wells on 15 plates), rescales every measurement against the DMSO control wells of its own plate, keeps a small set of useful measurements, whitens them with ZCA, averages the repeat wells into 30 compound-and-dose profiles, scores each profile against EGFR and stress reference compounds, draws a cosine heat map, an average-linkage clustering and a UMAP map, and joins the exact twenty virtual proposals of [Part 8](../part-08-virtual-screening) by full InChIKey.

The code is commented for beginners: every script opens with a plain-language header, every function has a docstring and each step has a short comment. The video explains the ideas and the results, and the code here is for reading and running at your own pace. The illustrated Medium article walks through the code.

## What You Need

- Python 3.11 or newer, NumPy and SciPy (tested with NumPy 2.5.3 and SciPy 1.18.1):

```sh
pip install numpy scipy
```

- Only for a full re-run of `profile_pipeline.py`: the 4.6 MB source table `data/source/lincs_profiles.csv.gz` (see **Data and Terms**). The worked examples, the tests and every saved result run without it.

## Folder Map

| Folder | What it holds |
| --- | --- |
| `code/` | The scripts and their tests (see the table below). |
| `data/egfr_20_diverse_hits.csv` | The exact twenty Part 8 proposals. The script checks its SHA-256 fingerprint. |
| `data/source/` | `lincs_profiles_manifest.json` (release, batch, filters, column list and fingerprints) and `v8_candidate_identity_audit.csv` (the identity check of the twenty proposals against the available LINCS keys). |
| `data/analysis/` | The saved results of the run: the exported table `egfr_20_hits_moa.csv`, the quality tables, the whitening fit, the profile vectors, the similarity matrix, the clustering merges, the UMAP coordinates and graph, and `analysis_summary.json`. |
| `data/plots/` | The cosine heat map and the UMAP map of the 30 profiles. |
| `data/worked_examples.json` | The expected results of `worked_examples.py`. |

## The Scripts

| Script | What it does |
| --- | --- |
| `worked_examples.py` | The small calculations of the video: a robust MAD score, repeat-well averaging, cosine between four tiny profiles, Mahalanobis distance with a diagonal and a tilted covariance, average linkage and the fuzzy union of UMAP. |
| `profile_pipeline.py` | The whole analysis: read the wells, rescale on each plate, select measurements, fit ZCA on the controls, aggregate profiles, score against references, join the twenty proposals, cluster and run UMAP. |
| `umap_small.py` | A small exact UMAP in NumPy and SciPy: fuzzy graph, cross-entropy layout objective with its gradient, and the L-BFGS fit. |
| `test_worked_examples.py` | Checks the small calculations. |
| `test_pipeline.py` | Regression tests of the plate fit, whitening, aggregation, reference scoring, the shortlist join, the UMAP gradient and the saved outputs. |

## Run It

From this folder:

```sh
python code/worked_examples.py                          # the small teaching numbers
python -m unittest discover -s code -p 'test_*.py' -v   # 12 tests
python code/profile_pipeline.py --output /tmp/profile-run   # full re-run, needs data/source/lincs_profiles.csv.gz
```

`profile_pipeline.py` writes into `data/analysis/` by default and replaces the saved files, so give it another `--output` folder to keep the saved results untouched. A full run takes about one second and prints a short JSON summary.

Every number in a re-run matches the saved tables to about 12 digits on any computer. The final UMAP picture can be rotated or shifted a little between computers, because its optimiser follows tiny rounding differences; the final objective stays near 0.1685.

## What You Should See

- **870 wells:** 360 DMSO vehicle wells, 360 positive-control wells (kept as anchors), 90 EGFR-reference wells and 60 stress-reference wells on 15 plates. All 15 plates have matched DMSO controls for the fit (360 control wells).
- **Measurement choice:** 1,781 source measurements. 123 have no spread on at least one plate, 655 copy an earlier measurement (absolute control correlation of 0.95 or higher), 939 more fall beyond the cap of 64, and **64 are retained**.
- **ZCA on the controls:** control eigenvalues from 0.0255 to 20.5, with a fixed ridge of 0.1.
- **30 profiles:** 5 compounds × 6 doses (0.04 to 10 µM), each the average of 5 wells from 5 plates. EGFR references: afatinib, erlotinib, gefitinib. Stress references: bortezomib, doxorubicin.
- **Reference scores:** afatinib at 3.33 µM has cosine 0.648 and distance 10.6 to the other EGFR references. Doxorubicin at 3.33 µM is closer to the stress references on both measures (cosine 0.783, distance 49.4, against −0.107 and 59.4 for EGFR). In all, 3 of the 30 profiles are flagged `stress_reference_closer_on_both_measures`.
- **Heat map, clustering and UMAP:** a 30 × 30 cosine matrix, 29 average-linkage merges (the last at cosine distance 1.007) and a UMAP map built from a fuzzy graph of 132 links with 7 neighbours and seed 42. The UMAP picture shows local neighbourhoods; its axes and gaps carry no calibrated meaning.
- **The twenty proposals:** the available LINCS keys contain **0 exact matches** for the 20 virtual proposals, so every row of `egfr_20_hits_moa.csv` keeps its original columns with the status `no_exact_identity_in_available_lincs_keys` and empty phenotype scores. The table is the candidate input for the ADMET lessons that follow.

| Cosine heat map | UMAP map |
| --- | --- |
| ![Cosine heat map of the 30 profiles](data/plots/cosine-heatmap.png) | ![UMAP map of the 30 profiles](data/plots/umap-profiles.png) |

## Data and Terms

The measurements come from the LINCS Cell Painting release v1 (batch `2016_04_01_a549_48hr_batch1`, A549 cells, 48 hours; [data doi:10.5281/zenodo.5008187](https://doi.org/10.5281/zenodo.5008187); [Way et al. 2022, doi:10.1016/j.cels.2022.10.001](https://doi.org/10.1016/j.cels.2022.10.001)). The authors' imaging-profile release is CC0. The 870-well extract used here also carries compound annotation columns derived from Drug Repurposing Hub tables, whose terms restrict commercial redistribution without permission, so the extract itself is kept out of this repository. `lincs_profiles_manifest.json` records its release, filters and SHA-256 fingerprint, and `profile_pipeline.py` checks that fingerprint before it reads the table. The saved results omit the per-well table `well_qc.csv` for the same reason, so `analysis_summary.json` lists its fingerprint without the file.

## Course Links

[Part 8](../part-08-virtual-screening) selected the twenty proposals and [Part 9](../part-09-cell-painting) introduced Cell Painting, plate normalisation and ZCA. See the [course table](../README.md) for every lesson, video and article.
