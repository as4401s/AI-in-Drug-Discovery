# AI in Drug Discovery 9: Cell Painting and Morphological Profiling

This folder holds the Python worked examples of **AI in Drug Discovery 9: Cell Painting and Morphological Profiling**. The video follows a fluorescent image to a cell mask, a table of measurements and a profile of a well that can be compared across a plate. The examples repeat every small calculation of the lesson with NumPy and made-up numbers, so each step can be followed on a calculator. The video shows published microscope fields beside them.

The code is commented for beginners: every script opens with a plain-language header, every function has a docstring and each step has a short comment. The video explains the ideas and the results, and the code here is for reading and running at your own pace. The illustrated Medium article walks through the code.

## What You Need

- Python 3.11 or newer and NumPy (tested with NumPy 2.5.3):

```sh
pip install numpy
```

## Folder Map

| Folder | What it holds |
| --- | --- |
| `code/` | The worked examples and their tests. |
| `data/` | `worked_examples.json` (the expected results) and `BBBC047_CONTEXT.json` (the source and licence of the microscopy panel shown in the video). |

## The Scripts

| Script | What it does |
| --- | --- |
| `worked_examples.py` | Cell area and brightness from a mask, a well median, robust plate scores with the median and MAD, selection of named measurements, and ZCA whitening of four control profiles. |
| `test_worked_examples.py` | Checks each example against its hand-calculated value. |

## Run It

From this folder:

```sh
python code/worked_examples.py                          # prints every number as JSON
python -m unittest discover -s code -p 'test_*.py' -v   # runs the five checks
```

The printed numbers are identical to [`data/worked_examples.json`](data/worked_examples.json).

## What You Should See

- **Image to cell measurements:** a 3 × 4 picture with a 5-pixel cell mask gives an area of 5 pixels and a mean brightness of 4. A banded texture changes once and an alternating texture changes three times, although both have the average 5. Two pixel measurements that always move together have correlation 1.
- **From cells to a well:** the cells 6, 8 and 100 have the median 8, so the well value stays at 8 even though one cell reads 100.
- **Plate normalisation:** plate A (controls 8, 10, 12; value 16) and plate B (controls 18, 20, 22; value 26) both score **3**, because each plate is scored against its own controls: (value − median) / MAD. An outlier control (8, 10, 50) keeps the median 10 and the MAD 2. Multiplying the MAD by 1.4826 gives the standard-deviation scale: 6 / (2 × 1.4826) = 2.02.
- **Choosing measurements:** from five named columns, `area` and `texture` stay. `constant` has no spread, `missing` has a gap and `area_copy` repeats `area`.
- **ZCA whitening:** the four control profiles have covariance [[2, 1], [1, 2]] with spreads 3 and 1. After whitening their covariance is the identity matrix, and the treated profile (2, 0) becomes (1 + 1/√3, 1/√3 − 1) ≈ (1.577, −0.423).

Everything in this folder is a **teaching example with made-up numbers**; the treated rows are invented values, not experimental compounds.

## Data and Credits

The microscopy panel in the video comes from BBBC047v1, a U2OS DMSO-vehicle versus parbendazole illustration with five grayscale channels and a 20 µm scale bar ([Broad Bioimage Benchmark Collection](https://bbbc.broadinstitute.org/BBBC047), images under CC BY 3.0; [dataset paper](https://doi.org/10.1093/gigascience/giw014)). The lesson draws on Bray et al., *Cell Painting, a high-content image-based assay for morphological profiling using multiplexed fluorescent dyes* ([doi:10.1038/nprot.2016.105](https://doi.org/10.1038/nprot.2016.105)); Caicedo et al., *Data-analysis strategies for image-based cell profiling* ([doi:10.1038/nmeth.4397](https://doi.org/10.1038/nmeth.4397)); Moshkov et al. 2024 ([doi:10.1038/s41467-024-45999-1](https://doi.org/10.1038/s41467-024-45999-1)); Chandrasekaran et al. 2024 ([doi:10.1038/s41592-024-02241-6](https://doi.org/10.1038/s41592-024-02241-6)); and Way et al. 2022 ([doi:10.1016/j.cels.2022.10.001](https://doi.org/10.1016/j.cels.2022.10.001)).

## Course Links

[Part 8](../part-08-virtual-screening) exported the twenty virtual EGFR proposals. This part teaches how a cell's response is measured; [Part 10](../part-10-cell-painting-moa) applies the same ideas (plate normalisation, feature selection, ZCA) to real published Cell Painting measurements and joins them to those twenty proposals. See the [course table](../README.md) for every lesson, video and article.
