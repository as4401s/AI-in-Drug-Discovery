"""worked_examples.py (Video 10) - the small calculations spoken in the lesson, with NumPy and made-up numbers.

Each example is small enough to repeat on a calculator:
  mad                a robust control score: median, MAD, and the 1.4826 scaling
  well_aggregation   why repeat wells are averaged, and what an outlier does to the average
  cosine             direction agreement of four tiny profiles A, B, C and D
  mahalanobis        distance measured in units of the control spread, with a diagonal and a tilted example
  heatmap            the 4 x 4 cosine table and two average-linkage distances
  umap               one link strength, then the fuzzy union of two directions

What you need: Python 3.11 or newer and numpy.
Run it: python worked_examples.py     (prints every number as JSON; test_worked_examples.py checks them)
"""

# json prints the results; numpy does the arithmetic.
import json

import numpy as np


def cosine(left: np.ndarray, right: np.ndarray) -> float:
    """Read direction from two profiles with nonzero length.

    cosine = dot product / (length of left x length of right). 1 means the same direction,
    0 a right angle, -1 opposite directions.
    """
    # Product of the two vector lengths (the cosine's denominator).
    scale = np.linalg.norm(left) * np.linalg.norm(right)
    # A vector of length zero has no direction, so the cosine is undefined.
    if scale == 0:
        raise ValueError("Cosine requires two nonzero profiles")
    # Dot product divided by the lengths; np.clip keeps rounding inside -1 to 1.
    return float(np.clip(np.dot(left, right) / scale, -1, 1))


def mahalanobis(delta: np.ndarray, covariance: np.ndarray) -> float:
    """Measure a difference in comparison with the control covariance.

    sqrt(delta^T x C^-1 x delta): the length of delta in units of the spread of the control wells.
    A difference along a direction where the controls vary a lot counts for less
    than the same difference along a direction where they barely vary.
    """
    # np.linalg.solve(covariance, delta) applies the inverse covariance without forming the inverse.
    return float(np.sqrt(delta @ np.linalg.solve(covariance, delta)))


def worked_examples() -> dict:
    """Return the inputs, intermediate steps and outcomes spoken in the lesson.

    The returned dictionary has one entry per example (mad, well_aggregation, cosine,
    mahalanobis, heatmap, umap) and keeps every intermediate number the narration mentions.
    """
    # Example mad: three control wells of one measurement; the treated value 16 is scored below.
    controls = np.array([8, 10, 12])
    # Median: the middle control value (10).
    median = int(np.median(controls))
    # Distance of each control from the median: 2, 0, 2.
    deviations = abs(controls - median)
    # MAD: the median of those distances (2).
    mad = int(np.median(deviations))
    # Example cosine: four tiny two-number profiles. B points the same way as A,
    # C is at a right angle to A, and D points close to A.
    a, b, c, d = np.array([[3, 4], [6, 8], [4, -3], [0, 5]])
    vectors = [a, b, c, d]
    # Cosine of every profile with every other profile: the 4 x 4 heatmap table.
    heatmap = np.array([[cosine(x, y) for y in vectors] for x in vectors])
    # Example mahalanobis, part 1: the controls vary 16 times more along x than along y (covariance diag(16, 1)).
    diagonal = np.diag([16., 1.])
    # Two treated points: (4, 0) lies along the wide direction, (0, 2) along the narrow one.
    diagonal_points = np.array([[4, 0], [0, 2]])
    # Part 2: a tilted covariance, where the controls vary together along a diagonal.
    tilted = np.array([[2., 1.], [1., 2.]])
    # Two points of equal ordinary length, on different diagonals.
    tilted_points = np.array([[2, 2], [2, -2]])
    # Split the tilted covariance into its independent axes and the spread along each.
    eigenvalues, axes = np.linalg.eigh(tilted)
    # Whitening matrix: rotate onto the axes, divide by each spread, rotate back.
    whitening = (axes / np.sqrt(eigenvalues)) @ axes.T
    # Collect every example, with its intermediate steps, in one dictionary.
    return {
        # MAD example: treated 16 scores (16 - 10) / 2 = 3; with the 1.4826 scaling, 6 / (2 x 1.4826) = 2.02.
        "mad": {"controls": controls.tolist(), "median": median, "deviations": deviations.tolist(),
                "mad": mad, "treated": 16, "score": (16-median)/mad,
                "scaled_mad": mad*1.4826, "scaled_score": (16-median)/(mad*1.4826)},
        # Repeat wells 1, 2 and 9 average to 4; the outlier 9 pulls the mean above the median (2).
        "well_aggregation": {"repeats": [1,2,9], "mean": float(np.mean([1,2,9]))},
        # Cosine example: A.B = 3x6 + 4x8 = 50 and both lengths are 5 and 10, so cosine = 50 / 50 = 1.
        # A.C = 3x4 + 4x(-3) = 0, a right angle. The straight distance between A and B is 5.
        "cosine": {"profiles": [x.tolist() for x in vectors], "ab_products": (a*b).tolist(),
                   "ab_dot": int(a @ b), "ab_norms": [float(np.linalg.norm(x)) for x in (a,b)],
                   "ab": cosine(a,b), "ac_products": (a*c).tolist(), "ac": cosine(a,c),
                   "ab_euclidean": float(np.linalg.norm(a-b))},
        # Mahalanobis example: the diagonal covariance reverses the order of the two points (4, 2 become 1, 2);
        # the tilted covariance separates two points of equal ordinary length, and whitening gives the same lengths.
        "mahalanobis": {
            "diagonal_covariance": diagonal.tolist(), "diagonal_points": diagonal_points.tolist(),
            "diagonal_ordinary": np.linalg.norm(diagonal_points,axis=1).tolist(),
            "diagonal_adjusted": [mahalanobis(point,diagonal) for point in diagonal_points],
            "tilted_covariance": tilted.tolist(), "tilted_points": tilted_points.tolist(),
            "tilted_ordinary": np.linalg.norm(tilted_points,axis=1).tolist(),
            "tilted_adjusted": [mahalanobis(point,tilted) for point in tilted_points],
            "tilted_whitened_lengths": np.linalg.norm(tilted_points @ whitening,axis=1).tolist(),
        },
        # Average linkage: A and B (distance 0) form a group, D joins it at average distance 0.2, then C joins at 1.2.
        "heatmap": {"order": ["A", "B", "C", "D"], "cosines": heatmap.tolist(),
                    "ab_to_d_average_distance": float(np.mean(1-heatmap[[0,1],3])),
                    "abd_to_c_average_distance": float(np.mean(1-heatmap[[0,1,3],2]))},
        # UMAP example: a neighbour 2 away when the closest is 1 away (rho = 1) with sigma = 1 gets strength exp(-1) = 0.37.
        # Link strengths 0.8 and 0.5 combine to 0.8 + 0.5 - 0.8 x 0.5 = 0.9.
        "umap": {"local_distance": 2, "local_rho": 1, "local_sigma": 1, "directed_weight": float(np.exp(-1)),
                 "directed_ab": 0.8, "directed_ba": 0.5, "fuzzy_union": 0.8+0.5-0.8*0.5},
    }


# Print every number when the file is run directly.
if __name__ == "__main__":
    print(json.dumps(worked_examples(), indent=2))
