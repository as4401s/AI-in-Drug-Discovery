"""worked_examples.py (Video 9) - the small image and profile calculations of the Cell Painting lesson.

Everything here uses made-up numbers small enough to follow by hand. The returned dictionary has these parts:
  image_features       a 3 x 4 picture and a mask: cell area, mean brightness, texture changes, paired pixels
  well_profile         one well summarised by the median of its cells, then repeat wells
  plate_normalization  robust scores: (value - plate median) / MAD, on two plates and with an outlier control
  feature_selection    which named measurements are kept: finite, varying and not a copy of an earlier one
  zca                  ZCA whitening of four control profiles, step by step, and one treated profile

What you need: Python 3.11 or newer and numpy.
Run it: python worked_examples.py     (prints every number as JSON; test_worked_examples.py checks them)
"""

# json prints the results, numpy does the arithmetic, sqrt comes from the math module.
import json
from collections.abc import Sequence
from math import sqrt

import numpy as np
from numpy.typing import NDArray


def plate_robustize(controls: Sequence[float], value: float) -> dict:
    """Center and scale one value by this plate's vehicle-control median and raw MAD.

    controls are the vehicle (DMSO) wells of one plate; value is the number to score.
    score = (value - median of controls) / MAD, where MAD is the median distance of the controls from their median.
    Raises ValueError for fewer than three controls, missing numbers, or a MAD of zero (nothing to divide by).
    """
    # Turn the controls into a NumPy array and check them: at least three finite numbers, and a finite value to score.
    reference = np.asarray(controls, dtype=float)
    if reference.ndim != 1 or len(reference) < 3 or not np.isfinite(reference).all() or not np.isfinite(value):
        raise ValueError("Use at least three finite control values and a finite observation")
    # Median of the controls: the middle value.
    center = float(np.median(reference))
    # How far each control lies from that middle value.
    deviations = np.abs(reference - center)
    # MAD: the median of those distances. A single odd control barely moves it.
    mad = float(np.median(deviations))
    # All controls agree exactly, so dividing by the MAD would be impossible. Flag the measurement instead.
    if mad == 0:
        raise ValueError("Encountered zero MAD: flag this feature/plate before dividing")
    # score = (value - median) / MAD, plus every intermediate number for the lesson.
    return {"controls": reference.tolist(), "center": center, "absolute_deviations": deviations.tolist(),
            "mad": mad, "value": value, "score": (value - center) / mad}


def choose_columns(reference: dict[str, Sequence[float]], redundancy: float = .95) -> dict:
    """Freeze readable feature names using the declared reference set alone.

    reference maps each measurement name to its numbers in the reference (control) wells.
    A measurement is dropped when it has a missing value, is constant, or has an absolute correlation of
    0.95 (redundancy) or higher with a measurement kept earlier. Returns the kept names, the dropped names with reasons,
    and the threshold used.
    """
    # kept collects the names that stay; removed collects the dropped names with a reason.
    kept: list[str] = []
    removed = {}
    # Check the measurements in their declared order.
    for name, values in reference.items():
        # The numbers of this measurement in the reference wells.
        column = np.asarray(values, dtype=float)
        # A missing or infinite number removes the measurement.
        if not np.isfinite(column).all():
            removed[name] = "missing reference values"
            continue
        # A constant measurement (largest minus smallest equals zero) carries no information.
        if np.ptp(column) == 0:
            removed[name] = "constant"
            continue
        # The first retained feature wins a redundant pair, making column order explicit.
        # Find the first kept measurement whose correlation with this one is 0.95 or higher in size.
        redundant_with = next((prior for prior in kept
                               if abs(np.corrcoef(reference[prior], column)[0, 1]) >= redundancy), None)
        # A near copy of a kept measurement is dropped; the first one in the order wins.
        if redundant_with is not None:
            removed[name] = f"correlated with {redundant_with}"
        else:
            kept.append(name)
    # Return the decisions.
    return {"kept": kept, "removed": removed, "absolute_correlation_threshold": redundancy}


def zca_fit(reference: Sequence[Sequence[float]], epsilon: float = 0.0) -> tuple[NDArray, NDArray, NDArray, NDArray]:
    """Fit the average, covariance, and symmetric whitening matrix on reference rows.

    reference is a table of control profiles (one row each). epsilon is a small number added to every
    eigenvalue for stability (0 means none). Returns the mean, the covariance, the whitening matrix and
    the eigenvalues from largest to smallest. Raises ValueError for unusable input or a collapsed axis without regularisation.
    """
    # The control profiles as an array (rows are wells, columns are measurements), checked for size and finite numbers.
    controls = np.asarray(reference, dtype=float)
    if controls.ndim != 2 or min(controls.shape) < 2 or not np.isfinite(controls).all():
        raise ValueError("Provide a finite two-dimensional matrix of control profiles")
    if not np.isfinite(epsilon) or epsilon < 0:
        raise ValueError("Choose nonnegative finite regularization")

    # The average control profile.
    center = controls.mean(axis=0)
    # Shift the controls so their average sits at zero.
    centered = controls - center
    # Population convention is used in the numerical lesson, so the denominator is n.
    # Covariance: how every pair of measurements moves together across the controls.
    covariance = centered.T @ centered / len(centered)
    # Independent directions (columns of "directions") and the spread along each (eigenvalues).
    eigenvalues, directions = np.linalg.eigh(covariance)
    # Rounding can create tiny negative spreads; lift them to zero.
    eigenvalues = np.maximum(eigenvalues, 0.0)
    # A direction with no spread at all cannot be rescaled, so regularisation is required.
    if epsilon == 0 and eigenvalues[0] <= np.finfo(float).eps * max(1, eigenvalues[-1]):
        raise ValueError("This covariance has a collapsed axis; use positive regularization")
    # Divide each direction by its spread (standard deviation); epsilon keeps the division safe.
    inverse_scale = 1.0 / np.sqrt(eigenvalues + epsilon)
    # ZCA whitening matrix: rotate onto the directions, rescale each, rotate back.
    whitening = (directions * inverse_scale) @ directions.T
    # Eigenvalues are returned from largest to smallest.
    return center, covariance, whitening, eigenvalues[::-1]


def examples() -> dict:
    """Run the example values used in the narration and its teaching diagrams.

    Returns one dictionary with the five parts listed at the top of the file.
    """
    # Example image_features: a 3 x 4 picture and a mask marking the cell pixels (True or 1).
    mask = np.array([[0, 1, 1, 0], [0, 1, 1, 0], [0, 0, 1, 0]], dtype=bool)
    # The pixel brightness values.
    image = np.array([[0, 2, 4, 0], [0, 4, 8, 0], [0, 0, 2, 0]])
    # Brightness of the cell pixels only: 2, 4, 4, 8, 2.
    inside = image[mask]
    # Two textures with the same average (5): dark then bright (one change), and alternating (three changes).
    banded = [2, 2, 8, 8]
    alternating = [2, 8, 2, 8]
    # Two pixel measurements that always change together (the second is double the first).
    pair_a, pair_b = [1, 2, 3, 4], [2, 4, 6, 8]
    # Example well_profile: three cells in a well; the median (8) ignores the bright outlier 100.
    measured_cells = [6, 8, 100]
    # Example feature_selection: "constant" never changes, "missing" has a gap, "area_copy" repeats "area" (twice its values).
    selected = choose_columns({"area": [1, 2, 3, 4], "constant": [5] * 4,
                               "missing": [2, 3, np.nan, 4], "area_copy": [2, 4, 6, 8],
                               "texture": [1, 3, 1, 3]})

    # Example zca: four control profiles with two measurements.
    controls = np.array([[sqrt(3), sqrt(3)], [-sqrt(3), -sqrt(3)], [1, -1], [-1, 1]])
    # Fit the whitening map: covariance [[2, 1], [1, 2]] with spreads 3 and 1.
    center, covariance, whitening, eigenvalues = zca_fit(controls)
    # The controls after whitening: equal spread in every direction, no correlation.
    whitened = (controls - center) @ whitening
    # One treated profile to transform (made-up numbers, not a real compound).
    treated = np.array([2.0, 0.0])
    sqrt_two = sqrt(2)
    # The two independent axes, written out so the lesson can show rotate, then scale.
    axes = np.array([[1, 1], [1, -1]]) / sqrt_two
    # Step 1: rotate the treated profile onto the two axes.
    projected = (treated - center) @ axes
    # Step 2: divide by each axis' spread.
    scaled = projected / np.sqrt(eigenvalues)
    # Collect every example and its intermediate numbers.
    return {
        # Everything below is made up for teaching; the treated rows are not experimental compounds.
        "scope": "Synthetic arithmetic examples. The treated rows are not experimental compounds.",
        "image_features": {"image": image.tolist(), "mask": mask.astype(int).tolist(), "inside": inside.tolist(),
                           "area_pixels": int(mask.sum()), "mean_intensity": float(inside.mean()),
                           "banded": banded, "alternating": alternating, "texture_means": [5, 5],
                           "banded_changes": int(np.count_nonzero(np.diff(banded))),
                           "alternating_changes": int(np.count_nonzero(np.diff(alternating))),
                           "paired_pixels": [pair_a, pair_b], "paired_pixel_correlation": float(np.corrcoef(pair_a, pair_b)[0, 1])},
        "well_profile": {"cell_values": measured_cells, "median": float(np.median(measured_cells)),
                         "replicate_values": [7, 9, 11], "replicate_median": 9},
        # Plate A controls 8, 10, 12 score the value 16 as 3; plate B (18, 20, 22 and 26) gives the same 3.
        # With an outlier control (8, 10, 50) the median (10) and MAD (2) barely move.
        "plate_normalization": {"plate_a": plate_robustize([8, 10, 12], 16),
                                "plate_b": plate_robustize([18, 20, 22], 26),
                                "outlier_control": plate_robustize([8, 10, 50], 16),
                                "normal_consistent_example": 6.0 / (2.0 * 1.4826)},
        "feature_selection": selected,
        # The whitened controls have identity covariance, and the treated profile comes out the same by rotating and scaling or by the whitening matrix.
        "zca": {"reference": controls.tolist(), "mean": center.tolist(), "covariance": covariance.tolist(),
                "eigenvalues": eigenvalues.tolist(), "axes": axes.tolist(), "regularization": 0,
                "whitening_matrix": whitening.tolist(), "whitened_reference": whitened.tolist(),
                "whitened_covariance": (whitened.T @ whitened / len(whitened)).tolist(),
                "treated_input": treated.tolist(), "treated_rotated": projected.tolist(),
                "treated_scaled": scaled.tolist(), "treated_output": ((treated - center) @ whitening).tolist()},
    }


# Print every number when the file is run directly.
if __name__ == "__main__":
    print(json.dumps(examples(), indent=2, allow_nan=False))
