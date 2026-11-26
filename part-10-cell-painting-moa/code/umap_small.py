"""umap_small.py - a small, exact UMAP written with NumPy and SciPy, used by profile_pipeline.py in Video 10.

UMAP draws high-dimensional profiles on a flat 2D map so that close neighbours stay close.
It works in three stages, and each stage is one function below:
  1. fuzzy_graph: link every profile to its k nearest neighbours with a strength between 0 and 1,
     then combine the two directions of each pair (the "fuzzy union").
  2. layout_objective: score a candidate map. Linked profiles should sit close together
     and unlinked profiles far apart (a cross-entropy loss), and the gradient says which way to move.
  3. embed: choose starting positions from the graph, fit the shape of the map curve,
     and let the L-BFGS optimiser move all points until the loss stops improving.

The method follows McInnes, Healy and Melville, https://arxiv.org/abs/1802.03426, Sections 3 and 4.
For a table this small (30 profiles) the script searches neighbours exactly and uses every pair of profiles
in each step. The memory and the work of each step grow with the square of the profile count,
which suits tens or hundreds of profiles.

What you need: Python 3.11 or newer, numpy and scipy.
How to use it: profile_pipeline.py calls embed(distances); you can also call it with any square matrix
of distances (symmetric, zero diagonal) to draw your own map.
"""

# NumPy for arrays; SciPy for curve fitting, optimisation, connected components and the logistic function.
import numpy as np
from scipy.optimize import curve_fit, minimize
from scipy.sparse.csgraph import connected_components
from scipy.special import expit


def fuzzy_graph(distances: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build directed smooth k-neighbor memberships, then take their fuzzy union.

    distances is a square matrix (profile i to profile j). k is the number of neighbours per profile.
    Returns the symmetric link-strength matrix (0 to 1), the distance to each profile's closest neighbour (rho)
    and each profile's own distance scale (sigma).
    """
    # Check the input first: a square, finite, symmetric, non-negative matrix with a zero diagonal.
    distances = np.asarray(distances, dtype=float)
    if distances.ndim != 2 or distances.shape[0] != distances.shape[1]:
        raise ValueError("The input must be a square distance matrix")
    # n is the number of profiles.
    n = len(distances)
    if not 2 <= k < n or not np.isfinite(distances).all():
        raise ValueError("Choose 2 <= k < number of profiles and supply finite distances")
    if np.min(distances) < 0 or not np.allclose(distances, distances.T) or not np.allclose(np.diag(distances), 0):
        raise ValueError("Distances must be symmetric and nonnegative, with zero diagonal")

    # Copy the distances and set the diagonal to infinity, so a profile is never its own neighbour.
    searchable = distances.copy()
    np.fill_diagonal(searchable, np.inf)
    # Stable sorting breaks distance ties in the published profile order.
    # For every profile, the positions of its k nearest other profiles.
    neighbors = np.argsort(searchable, axis=1, kind="stable")[:, :k]
    # The distances to those k neighbours.
    nearby = np.take_along_axis(searchable, neighbors, axis=1)
    # Ignore exact duplicates (distance zero) when looking for the closest neighbour.
    positive = np.where(nearby > 1e-12, nearby, np.inf)
    # rho: the distance to the closest neighbour. A link to that neighbour gets full strength 1.
    rho = positive.min(axis=1)
    # A profile whose neighbours are all duplicates gets rho = 0.
    rho[~np.isfinite(rho)] = 0.0
    # How much farther each neighbour is than the closest one.
    offsets = np.maximum(nearby - rho[:, None], 0.0)
    # Every profile should have a total link strength of log2(k), the rule from the UMAP paper.
    target = np.log2(k)

    # The smallest scale allowed, which prevents division by zero.
    floor = 1e-6 * max(float(nearby.mean()), 1e-6)
    # Search range for sigma, each profile's own distance scale.
    lower = np.full(n, floor)
    upper = np.maximum(nearby.max(axis=1), floor) * 512
    # Bisection: halve the search range 48 times to find the sigma at which the link strengths add up to the target.
    for _ in range(48):
        # Try the middle of the range.
        midpoint = (lower + upper) / 2
        # Total link strength with that sigma: the sum of exp(-offset / sigma).
        mass = np.exp(-offsets / midpoint[:, None]).sum(axis=1)
        # Too weak: raise sigma. Too strong: lower sigma.
        lower = np.where(mass < target, midpoint, lower)
        upper = np.where(mass >= target, midpoint, upper)
    # The final sigma of every profile.
    sigma = (lower + upper) / 2
    # Directed link strengths: from each profile to its neighbours, exp(-offset / sigma).
    directed = np.zeros((n, n))
    directed[np.arange(n)[:, None], neighbors] = np.exp(-offsets / sigma[:, None])
    # Fuzzy union: combine both directions of a pair as a + b - a x b. Strengths 0.8 and 0.5 give 0.9.
    union = directed + directed.T - directed * directed.T
    # Return the graph with the two scales for the diagnostics.
    return union, rho, sigma


def layout_objective(
    coordinates: np.ndarray, rows: np.ndarray, cols: np.ndarray,
    membership: np.ndarray, a: float, b: float,
) -> tuple[float, np.ndarray]:
    """Return mean fuzzy cross-entropy (up to a fixed constant) and its gradient.

    coordinates is the flat list x1, y1, x2, y2, ... of the map. rows and cols name the two profiles of every pair,
    membership is the link strength of each pair, and a and b shape the map curve. The optimiser calls this
    again and again: the loss tells it how good the map is, the gradient tells it which way to move every point.
    """
    # Unpack the flat list into one (x, y) row per profile.
    positions = coordinates.reshape(-1, 2)
    # The offset between the two profiles of every pair.
    delta = positions[rows] - positions[cols]
    # Squared distance of every pair on the map, plus a tiny number so the logarithm below stays finite.
    squared = np.einsum("ij,ij->i", delta, delta) + 1e-12
    # log(a x distance^(2b)), kept in logarithm form for numerical stability.
    logits = np.log(a) + b * np.log(squared)
    # q = sigmoid(-logits) = 1 / (1 + a * distance ** (2 * b)).
    # Cross-entropy of every pair: how far the map's link strength q is from the fuzzy graph's link strength.
    loss = np.logaddexp(0, logits) - (1 - membership) * logits
    # How the loss changes as the pair moves apart or together.
    slope = (membership - expit(-logits)) * (2 * b / squared)
    # Scale each pair's offset by that slope.
    weighted = delta * slope[:, None]
    # Add each pair's push to one profile and subtract it from the other:
    # the gradient with respect to every coordinate.
    gradient = np.column_stack([
        np.bincount(rows, weights=weighted[:, coordinate], minlength=len(positions))
        - np.bincount(cols, weights=weighted[:, coordinate], minlength=len(positions))
        for coordinate in range(2)
    ]) / len(rows)
    # Return the average loss and its gradient, which is everything the optimiser needs.
    return float(loss.mean()), gradient.ravel()


def embed(
    distances: np.ndarray, *, k: int = 7, seed: int = 42, min_dist: float = 0.1,
) -> tuple[np.ndarray, np.ndarray, dict]:
    """Optimize the actual 2D graph layout and return all graph diagnostics.

    distances is the square cosine-distance matrix, k the number of neighbours, seed the random seed
    (the same seed gives the same map) and min_dist how tightly points may pack together.
    Returns the map coordinates (centred on zero), the fuzzy graph and a dictionary of diagnostics.
    """
    # min_dist must lie between 0 and 1 (spread stays at 1).
    if not 0 <= min_dist < 1:
        raise ValueError("min_dist must be in [0, 1) with spread fixed to 1")
    # Stage 1: the fuzzy graph.
    graph, rho, sigma = fuzzy_graph(distances, k)
    # n is again the number of profiles.
    n = len(graph)
    # Every pair of profiles once (the upper triangle of the matrix).
    rows, cols = np.triu_indices(n, k=1)
    # The link strength of every pair.
    memberships = graph[rows, cols]
    spread = 1.0
    # Distances at which the target curve is sampled.
    curves = np.linspace(0, 3 * spread, 300)
    # Target curve: full strength inside min_dist, fading beyond it.
    decay = np.exp(-np.maximum(curves - min_dist, 0) / spread)
    # Fit the smooth map curve 1 / (1 + a x r^(2b)) to that target; a and b set its shape.
    parameters, _ = curve_fit(
        lambda radius, a, b: 1 / (1 + a * radius ** (2 * b)),
        curves, decay, p0=(1.0, 1.0), bounds=(1e-6, np.inf),
    )
    # Plain numbers a and b.
    a, b = map(float, parameters)

    # Starting positions from the graph itself (spectral start): first the graph Laplacian,
    # a matrix that describes how the profiles are connected.
    degree = graph.sum(axis=1)
    inverse_root = 1 / np.sqrt(degree)
    laplacian = np.eye(n) - (graph * inverse_root[:, None] * inverse_root[None, :])
    # Its eigenvectors describe the large-scale shape of the graph.
    _, eigenvectors = np.linalg.eigh(laplacian)
    # The 2nd and 3rd eigenvectors become x and y (the 1st is constant).
    initial = eigenvectors[:, 1:3].copy()
    # Fix sign ambiguity and add seeded jitter to give exact ties a direction.
    pivots = np.abs(initial).argmax(axis=0)
    initial *= np.sign(initial[pivots, np.arange(2)])
    # Scale the start to a width of about 5 map units.
    initial *= 5 / np.max(np.abs(initial))
    initial += np.random.default_rng(seed).normal(0, 0.001, initial.shape)

    # The fixed inputs that every evaluation of the objective receives.
    objective_args = (rows, cols, memberships, a, b)
    # Loss at the starting positions, kept for comparison with the final loss.
    initial_loss, _ = layout_objective(initial.ravel(), *objective_args)
    # A finite search box makes the full objective well posed for disconnected components.
    # Every coordinate stays within the range -50 to 50, which keeps the search well defined.
    coordinate_bound = 50.0
    # Stage 3: L-BFGS-B moves every point to lower the loss, until the loss stops improving.
    result = minimize(
        layout_objective, initial.ravel(), args=objective_args, jac=True, method="L-BFGS-B",
        bounds=[(-coordinate_bound, coordinate_bound)] * (2 * n),
        options={"maxiter": 6000, "ftol": 1e-10, "gtol": 1e-6},
    )
    # Safety check: the final loss must be finite and lower than the starting loss.
    if not np.isfinite(result.fun) or result.fun > initial_loss:
        raise RuntimeError("UMAP layout did not decrease the finite fuzzy objective")

    # Back to one (x, y) row per profile.
    positions = result.x.reshape(n, 2)
    # Settings and results of the run, saved so the layout can be audited.
    diagnostics = {
        "algorithm": "Exact small-data UMAP, full-pair fuzzy binary cross-entropy",
        "paper": "https://arxiv.org/abs/1802.03426",
        "input_metric": "cosine distance",
        "profiles": n,
        "k_nonself": k,
        "seed": seed,
        "min_dist": min_dist,
        "spread": spread,
        "curve_a": a,
        "curve_b": b,
        "undirected_positive_edges": int(np.count_nonzero(memberships)),
        "connected_components": int(connected_components(graph > 0, directed=False)[0]),
        "evaluated_pairs": len(rows),
        "mean_cross_entropy_initial": initial_loss,
        "mean_cross_entropy_final": float(result.fun),
        "optimization_method": "L-BFGS-B with analytic full-pair gradients",
        "optimizer_success": bool(result.success),
        "optimizer_message": str(result.message),
        "optimizer_iterations": int(result.nit),
        "optimization_coordinate_bound": coordinate_bound,
        "coordinates_touching_bound": int(np.sum(np.isclose(np.abs(positions), coordinate_bound))),
        "rho_range": [float(rho.min()), float(rho.max())],
        "sigma_range": [float(sigma.min()), float(sigma.max())],
        "interpretation": "Local-neighbor visualization. Axes, large gaps and visual groups have no mechanistic calibration.",
    }
    # Centre the map on (0, 0) and return it with the graph and the diagnostics.
    return positions - positions.mean(axis=0), graph, diagnostics
