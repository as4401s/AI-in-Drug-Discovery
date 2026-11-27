# AI in Drug Discovery

Code that accompanies the **WhiskerBrief "AI in Drug Discovery"** video course. Every video has its own folder (`part-NN-…`) holding the code used in that video. Shared tooling lives in `shared/`.

| Part | Video | Folder | Article |
|------|-------|--------|---------|
| 1 | [AI in Drug Discovery 1: Biology, How Models Learn, Transformers and ESM-2](https://youtu.be/n_C-w4SAVeY) | [`part-01-can-ai-simulate-a-cell`](part-01-can-ai-simulate-a-cell) | [Medium](https://arjun-sarkar786.medium.com/can-ai-simulate-a-cell-biology-basics-and-a-first-protein-language-model-with-esm-2-2ae9087f40b0) |
| 2 | [AI in Drug Discovery 2: Microscopy, Organoids and Image Analysis in Python](https://youtu.be/gHBcBv8qsrg) | [`part-02-microscopy-cells-to-organoids-and-tissues`](part-02-microscopy-cells-to-organoids-and-tissues) | [Medium](https://arjun-sarkar786.medium.com/from-microscope-images-to-measurements-fluorescence-organoids-and-a-python-segmentation-baseline-6ec4ecdf5ada) |
| 3 | [AI in Drug Discovery 3: The Drug Discovery Pipeline, EGFR and KRAS G12D](https://youtu.be/1OmpK0Qh-5s) | [`part-03-drug-discovery-targets-and-molecular-identity`](part-03-drug-discovery-targets-and-molecular-identity) | [Medium](https://arjun-sarkar786.medium.com/ai-in-drug-discovery-3-the-drug-discovery-pipeline-egfr-and-kras-g12d-ba3ce9e762ea) |
| 4 | [AI in Drug Discovery 4: Dose-Response Curves, IC50 and a Python Fit](https://youtu.be/_vGbKQa2eMA) | [`part-04-dose-response-curves-and-ic50`](part-04-dose-response-curves-and-ic50) | [Medium](https://arjun-sarkar786.medium.com/ai-in-drug-discovery-4-dose-response-curves-ic50-and-a-python-fit-020f02845bb1) |
| 5 | [AI in Drug Discovery 5: Molecules as Data with SMILES, Graphs and Fingerprints](https://youtu.be/IQGfMh4PMd4) | [`part-05-molecules-as-data-smiles-fingerprints-and-graphs`](part-05-molecules-as-data-smiles-fingerprints-and-graphs) | [Medium](https://arjun-sarkar786.medium.com/ai-in-drug-discovery-5-molecules-as-data-with-smiles-graphs-and-fingerprints-652af920c64e) |
| 6 | AI in Drug Discovery 6: QSAR, Potency Scores and Honest Evaluation (video coming soon) | [`part-06-qsar-evaluation`](part-06-qsar-evaluation) | – |
| 7 | AI in Drug Discovery 7: Train and Validate EGFR QSAR Models in Python (video coming soon) | [`part-07-qsar-python`](part-07-qsar-python) | – |
| 8 | AI in Drug Discovery 8: Virtual Screening and Chemical Diversity in Python (video coming soon) | [`part-08-virtual-screening`](part-08-virtual-screening) | – |
| 9 | AI in Drug Discovery 9: Cell Painting and Morphological Profiling (video coming soon) | [`part-09-cell-painting`](part-09-cell-painting) | – |
| 10 | AI in Drug Discovery 10: Mechanism of Action Profiling with Cell Painting (video coming soon) | [`part-10-cell-painting-moa`](part-10-cell-painting-moa) | – |

## Layout

```
part-NN-<video-name>/
  README.md        what the video covers, what each folder contains, how to run it
  code/            the scripts used in the video, with beginner-level comments
  data/            small sample inputs needed to run the code, and the saved results
  research/        (some parts) receipts for the downloaded source files
```

## Notes

- Every script opens with a plain-language header (what it does, what it needs, what to expect) and explains each step in comments, so you can adapt it for your own data.
- Some scripts still use the absolute paths of the machine they were built on. Change those paths to your own checkout before running them.
- Rendered videos, audio, slides, web pages and large data files are not stored here (see `.gitignore`).
