"""profile_pipeline.py - Video 10: compare Cell Painting profiles and audit the Video 8 shortlist.

What this script does, in order
  1. Reads the frozen LINCS Cell Painting table: one row per physical well, one column per image measurement.
  2. Rescales every measurement against the DMSO (vehicle) wells of the same plate:
     (value - control median) / (1.4826 x MAD).
  3. Keeps measurements that are finite, vary, and are not near copies of an earlier one
     (absolute control correlation below 0.95), at most 64 of them.
  4. Learns one ZCA whitening map from the DMSO control wells only, so correlated measurements stop counting twice.
  5. Averages the repeat wells of each compound in one measured context into a single profile
     and records how well the repeats agree.
  6. Scores every profile against the EGFR and stress reference compounds (cosine and whitened distance).
  7. Joins the exact twenty Video 8 hits by full InChIKey and writes egfr_20_hits_moa.csv,
     the quality-control tables, the cosine heatmap, average-linkage clustering and the UMAP layout.

What you need
  Python 3.11 or newer, numpy and scipy, and umap_small.py in the same folder.
  The data folder sits next to code/: data/source/ (LINCS table, manifest, identity audit)
  and data/egfr_20_diverse_hits.csv (the Video 8 shortlist).

What to expect
  About one second on a laptop. The script prints a short JSON summary and writes 13 files to
  data/analysis/ (or to the folder given with --output).
  Every table matches the lesson to about 12 digits on any computer. The final UMAP picture can
  be shifted or rotated a little between computers, because its optimiser follows tiny rounding
  differences; the final objective stays near 0.1685.

Run it
  python profile_pipeline.py            (add --help to list the options)
"""

# Tools from the Python standard library: command-line options, counting, CSV files, simple record
# classes, gzip, fingerprints, JSON, pairs of items, file paths and text patterns.
import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import gzip
from hashlib import file_digest
import json
from itertools import combinations
from pathlib import Path
import re

# Third-party tools: NumPy for arrays and SciPy for clustering.
import numpy as np
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform

# Our own small UMAP, in umap_small.py next to this file.
from umap_small import embed

# The lesson folder, so default input and output paths work from any starting directory.
EPISODE = Path(__file__).resolve().parent.parent
BUNDLED_SHORTLIST = EPISODE / "data/egfr_20_diverse_hits.csv"
WORKSPACE_SHORTLIST = EPISODE.parent / "8/revisions/r3-saved-model/data/output/egfr_20_diverse_hits.csv"
# Use the shortlist copy inside this lesson when it is present, otherwise the copy saved by Video 8.
SHORTLIST = BUNDLED_SHORTLIST if BUNDLED_SHORTLIST.is_file() else WORKSPACE_SHORTLIST
# Fingerprint of the exact Video 8 shortlist file. A changed copy is refused.
SHORTLIST_SHA256 = "dfcfef3eca29e2b08da844d637e59d8b9c0ebe21c7c7809dbd46b66c183dc1fe"
# Shape of a full InChIKey: 14 capital letters, a hyphen, 10 capital letters, a hyphen, 1 capital letter.
# It names one exact chemical identity.
KEY_PATTERN = re.compile(r"[A-Z]{14}-[A-Z]{10}-[A-Z]")
# The first 15 columns of the source table describe each well.
# Every column after them is one image measurement.
METADATA = (
    "plate", "well", "plate_map", "cell_line", "exposure_h", "dose_uM",
    "source_nominal_dose", "compound_id", "compound_name", "inchikey", "role", "solvent",
    "reported_sample_name", "source_moa", "source_target",
)
# Reference groups: the role labels of the EGFR-like and the stress-like reference compounds.
CATEGORY_ROLES = {"egfr": "egfr_reference", "stress": "stress_reference"}
# Multiplying the MAD by 1.4826 puts it on the same scale as a standard deviation for bell-shaped data.
MAD_SCALE = 1.4826
# A plate group needs at least 3 matched DMSO wells before its median and MAD are used.
MIN_PLATE_CONTROLS = 3
# A profile needs at least 2 usable repeat wells.
MIN_REPLICATES = 2
# Two measurements whose absolute correlation across the control wells is 0.95 or higher count as copies of each other.
CORRELATION_CUTOFF = 0.95
# Keep at most 64 measurements, taking them in the original column order.
FEATURE_CAP = 64
# A small constant added to every eigenvalue before whitening, which keeps tiny directions stable.
ZCA_RIDGE = 0.1
# Anything below this size counts as zero when dividing or checking for an empty vector.
EPSILON = 1e-12


@dataclass(frozen=True, order=True)
class Context:
    """The measured context that must agree for any direct comparison.

    Two profiles are compared only when the cell line, exposure time, dose and solvent are the same.
    frozen=True makes a Context unchangeable, and order=True lets contexts be sorted.
    """

    # Cell line that was imaged, for example A549.
    cell_line: str
    # Hours of exposure to the compound.
    exposure_h: float
    # Dose in micromolar (µM).
    dose_uM: float
    # Solvent the compound was dissolved in, written in capitals (DMSO).
    solvent: str

    def as_row(self) -> dict:
        """Use the source's context column names in exported tables.

        Returns a dictionary with the four context fields, ready to merge into a CSV row.
        """
        return dict(cell_line=self.cell_line, exposure_h=self.exposure_h,
                    dose_uM=self.dose_uM, solvent=self.solvent)


@dataclass
class Profile:
    """A single full chemical identity aggregated within one measured context.

    A profile is the average whitened vector of the repeat wells of one compound (one full InChIKey)
    in one context, plus how many wells and plates support it and how well those repeats agree.
    """

    # Readable unique name: full key plus cell line, hours, dose and solvent.
    profile_id: str
    # Full chemical identity key.
    inchikey: str
    compound_name: str
    role: str
    context: Context
    # The averaged whitened measurements.
    vector: np.ndarray
    # Number of usable repeat wells in the average.
    well_count: int
    # Number of different plates those wells came from.
    plate_count: int
    # Median cosine between pairs of repeat wells; close to 1 means the repeats look alike.
    replicate_cosine_median: float

    def as_row(self) -> dict:
        """Expose profile identity, context and support without embedding vectors.

        Returns a dictionary for CSV export, including the length of the whitened vector.
        """
        return {
            "profile_id": self.profile_id, "inchikey": self.inchikey,
            "compound_name": self.compound_name, "role": self.role, **self.context.as_row(),
            "well_count": self.well_count, "plate_count": self.plate_count,
            "replicate_cosine_median": self.replicate_cosine_median,
            "whitened_norm": float(np.linalg.norm(self.vector)),
        }


def sha(path: Path) -> str:
    """Hash exact source or exported bytes.

    Returns the SHA-256 fingerprint of a file as text. Two files share a fingerprint only when
    every byte is the same, so this proves that inputs and outputs are exactly the ones in the lesson.
    """
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def save_csv(path: Path, rows: list[dict], columns: list[str] | None = None) -> None:
    """Save one auditable table without changing the fields of existing records.

    rows is a list of dictionaries; columns fixes the column order (the first row's keys by default).
    The file is written under a temporary ".pending" name and renamed at the end,
    so a stopped run can never leave a half-written table behind.
    """
    names = columns if columns is not None else list(rows[0])
    pending = path.with_suffix(path.suffix + ".pending")
    with pending.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=names)
        writer.writeheader()
        writer.writerows(rows)
    pending.replace(path)


def save_json(path: Path, value: dict) -> None:
    """Keep structured numeric results finite and replace complete files atomically.

    allow_nan=False raises an error for NaN or infinity, so every saved number is a real number.
    The temporary-name-then-rename step works as in save_csv.
    """
    pending = path.with_suffix(path.suffix + ".pending")
    pending.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    pending.replace(path)


def context_of(row: dict) -> Context:
    """Parse and validate a measured treatment context, with doses expressed in µM.

    row needs the keys cell_line, exposure_h, dose_uM and solvent. Returns a Context,
    or raises ValueError when exposure time or dose is missing, infinite or not above zero.
    """
    # Read the four context columns: numbers become floats, the solvent name becomes capitals.
    context = Context(row["cell_line"], float(row["exposure_h"]),
                      float(row["dose_uM"]), row["solvent"].upper())
    # Exposure time and dose must be real numbers above zero. Anything else stops the run.
    if not all(np.isfinite((context.exposure_h, context.dose_uM))) or min(context.exposure_h, context.dose_uM) <= 0:
        raise ValueError("Treatment exposure and dose must be finite and positive")
    return context


def profile_source(path: Path) -> tuple[list[dict], list[str], np.ndarray]:
    """Keep every physical well and original quantitative column in source order.

    Reads the compressed source table and checks it row by row. Returns
    (rows, features, values): the well descriptions, the measurement names,
    and a matrix of numbers with one row per well and one column per measurement.
    """
    # Open the compressed table as text and read it row by row.
    with gzip.open(path, "rt", newline="") as file:
        reader = csv.DictReader(file)
        # The first columns must be exactly the declared well descriptions, in the declared order.
        if reader.fieldnames is None or tuple(reader.fieldnames[:len(METADATA)]) != METADATA:
            raise ValueError("Frozen CSV must start with the declared well metadata fields")
        # Every column after the descriptions is one image measurement (a feature).
        features = reader.fieldnames[len(METADATA):]
        # Measurement names must exist and each name may appear once.
        if not features or len(set(features)) != len(features):
            raise ValueError("A source feature is missing or duplicated")
        # rows keeps the well descriptions; values keeps the measurement numbers.
        rows, values = [], []
        # Remember every (plate, well) pair seen so far, to catch duplicates.
        physical_ids = set()
        # Go through the wells one at a time.
        for record in reader:
            # Copy the descriptions and trim stray spaces.
            row = {name: record[name].strip() for name in METADATA}
            # A physical well is identified by its plate and its position on the plate.
            physical = (row["plate"], row["well"])
            # Every well needs a plate and a position, and each position appears once.
            if not all(physical) or physical in physical_ids:
                raise ValueError(f"Missing or duplicate source well {physical}")
            physical_ids.add(physical)
            # Only known roles are accepted: vehicle, positive control, candidate and the two reference groups.
            if row["role"] not in {"vehicle", "positive_control", "candidate", *CATEGORY_ROLES.values()}:
                raise ValueError(f"Unknown source role for {physical}: {row['role']}")
            # Treated wells need a valid context and a complete chemical identity key.
            if row["role"] in {"candidate", *CATEGORY_ROLES.values()}:
                context_of(row)
                if not KEY_PATTERN.fullmatch(row["inchikey"]):
                    raise ValueError(f"Treatment well lacks a full InChIKey: {physical}")
            rows.append(row)
            # Keep the numbers of this well. A blank cell becomes NaN ("not a number") and is handled later.
            values.append([float(record[name]) if record[name] else np.nan for name in features])
    # An empty table stops the run with a clear message.
    if not rows:
        raise ValueError("The frozen source contains no wells")
    # Return the descriptions, the measurement names and the numbers as one matrix (wells x features).
    return rows, features, np.asarray(values, dtype=float)


def fit_plate_features(
    wells: list[dict], features: list[str], values: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, list[str], list[dict], list[dict], list[dict]]:
    """Fit matched-control medians and MADs, then filter control features.

    For each plate group (plate, cell line, exposure time, solvent) the DMSO wells give a median and a MAD
    for every measurement. Every well of that group is rescaled with them. Measurements that are missing,
    constant or near copies of an earlier one are dropped, and at most FEATURE_CAP are kept.
    Returns the rescaled values of the kept measurements, the control well numbers, the kept names,
    the feature audit table, the plate quality table and the fitted medians and MADs.
    """
    # Step 1: group the wells by plate, cell line, exposure time and solvent.
    # The DMSO wells of a group are the baseline for the treated wells of the same group.
    groups = defaultdict(list)
    for index, row in enumerate(wells):
        # The group key; the well number is stored under it.
        key = (row["plate"], row["cell_line"], float(row["exposure_h"]), row["solvent"].upper())
        groups[key].append(index)

    # Empty table (NaN everywhere) that will hold the rescaled numbers.
    raw_scaled = np.full_like(values, np.nan)
    # Two checks per measurement, switched off when a plate fails them:
    # finite in every control well ...
    feature_is_finite = np.ones(len(features), dtype=bool)
    # ... and a MAD above zero (the measurement varies).
    feature_has_mad = np.ones(len(features), dtype=bool)
    # Collectors: control well numbers, a quality record per plate group, and the fitted medians and MADs.
    control_ids, plate_qc, fits = [], [], []
    # Handle one plate group at a time; sorting keeps the result reproducible.
    for key, indexes in sorted(groups.items()):
        # Matched controls: vehicle wells of this group, accepted only when the solvent is DMSO.
        controls = [index for index in indexes if wells[index]["role"] == "vehicle" and key[3] == "DMSO"]
        # Record how many wells and matched controls the group has and whether it can be fitted.
        plate_qc.append({
            "plate": key[0], "cell_line": key[1], "exposure_h": key[2], "solvent": key[3],
            "total_wells": len(indexes), "matched_dmso_wells": len(controls),
            "status": "fitted" if len(controls) >= MIN_PLATE_CONTROLS else "unmatched_or_insufficient_controls",
        })
        # Vehicle observations from a different plate, exposure or solvent never fill in.
        if len(controls) < MIN_PLATE_CONTROLS:
            continue
        # The raw numbers of this group's control wells.
        control_values = values[controls]
        # Which measurements have no missing value in any control well.
        finite = np.isfinite(control_values).all(axis=0)
        # Median and MAD for each measurement, NaN until calculated.
        medians = np.full(len(features), np.nan)
        mads = np.full(len(features), np.nan)
        # Median: the middle control value of each measurement.
        medians[finite] = np.median(control_values[:, finite], axis=0)
        # MAD (median absolute deviation): the median distance of the control values from that middle value.
        # Outliers barely move it.
        mads[finite] = np.median(np.abs(control_values[:, finite] - medians[finite]), axis=0)
        # A measurement is usable on this plate when it is finite and its MAD is above zero.
        usable = finite & (mads > EPSILON)
        # A measurement stays eligible only while it passes on every plate.
        feature_is_finite &= finite
        feature_has_mad &= usable
        # Robust z-score for every well of the group: (value - control median) / (1.4826 x MAD).
        raw_scaled[np.ix_(indexes, usable)] = (
            values[np.ix_(indexes, usable)] - medians[usable]
        ) / (MAD_SCALE * mads[usable])
        # Remember these control wells; the whitening step learns from them.
        control_ids.extend(controls)
        # Store the medians and MADs of the group for the audit file.
        fits.append((key, controls, medians, mads))

    # Step 2: the measurements that are finite and varying on every plate.
    eligible = np.flatnonzero(feature_is_finite & feature_has_mad)
    # Stop when too little data remains to compare profiles.
    if len(eligible) < 2 or len(control_ids) < MIN_PLATE_CONTROLS:
        raise ValueError("Too few matched DMSO control wells or usable quantitative features")

    # Correlations are calculated only on normalized control rows. The first
    # original release column wins a tie, independently of treatment labels.
    # The rescaled control wells, eligible measurements only.
    control = raw_scaled[np.ix_(control_ids, eligible)]
    # Shift every column so its average is zero.
    centered = control - control.mean(axis=0)
    # Length of every centred column.
    norms = np.linalg.norm(centered, axis=0)
    # Divide by that length: every column now has length 1.
    unit = centered / norms
    # For unit-length columns the dot product equals the correlation, so this is the correlation of every pair of measurements.
    correlations = unit.T @ unit
    # Positions of the measurements we keep, the first of each group of copies.
    representatives = []
    # Why measurements are dropped, so the audit table can explain every decision.
    # Measurements with a missing control value go first ...
    reasons = dict.fromkeys(np.flatnonzero(~feature_is_finite), ("nonfinite_matched_control", ""))
    # ... then measurements that have no spread on at least one plate.
    reasons.update(dict.fromkeys(np.flatnonzero(feature_is_finite & ~feature_has_mad), ("zero_mad_on_at_least_one_plate", "")))
    # Walk through the eligible measurements in their original order.
    for position, original_index in enumerate(eligible):
        # Earlier kept measurements that this one copies (absolute correlation of at least 0.95).
        related = [
            representative for representative in representatives
            if abs(correlations[position, representative]) >= CORRELATION_CUTOFF
        ]
        # A copy is dropped, and the audit names the kept measurement it copies.
        if related:
            reasons[original_index] = ("redundant_control_correlation", features[eligible[related[0]]])
        else:
            # A measurement that copies nothing is kept.
            representatives.append(position)
    # Keep the first 64 distinct measurements.
    selected = eligible[representatives[:FEATURE_CAP]]
    if len(selected) < 2:
        raise ValueError("Too few nonredundant features for multivariate comparison")
    # Distinct measurements beyond the cap of 64 are dropped by this fixed rule.
    reasons.update(dict.fromkeys(eligible[representatives[FEATURE_CAP:]], ("deterministic_feature_cap", "")))
    # Names of the kept measurements.
    names = [features[index] for index in selected]
    # Feature audit: one row per source measurement with the decision taken.
    audit = [
        {"feature": name, "release_order": index + 1, "decision": reasons.get(index, ("retained", ""))[0],
         "correlated_representative": reasons.get(index, ("", ""))[1]}
        for index, name in enumerate(features)
    ]
    # Fit record per plate group: the control wells used and the medians and MADs.
    fit_rows = [
        {"plate": key[0], "cell_line": key[1], "exposure_h": key[2], "solvent": key[3],
         "control_wells": [wells[index]["well"] for index in controls],
         "feature_median": medians[selected].tolist(), "feature_mad": mads[selected].tolist()}
        for key, controls, medians, mads in fits
    ]
    # Return the rescaled kept measurements and everything needed for the audit.
    return raw_scaled[:, selected], np.asarray(control_ids), names, audit, plate_qc, fit_rows


def zca_fit(controls: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Fit one symmetric whitening map to pooled normalized vehicle controls only.

    Whitening rotates and rescales the data so that the control wells have equal spread in every direction
    and no correlation between measurements. "Symmetric" (ZCA) means the result stays as close as possible
    to the original axes. Returns the control mean, the covariance matrix, its eigenvalues and the whitening matrix.
    """
    # The average control profile.
    center = controls.mean(axis=0)
    # Shift the controls so their average sits at zero.
    centered = controls - center
    # Covariance matrix: how every pair of measurements moves together across the controls
    # (sum of products divided by n - 1, the usual sample covariance).
    covariance = centered.T @ centered / (len(centered) - 1)
    # Split the covariance into independent directions (eigenvectors) and the spread along each (eigenvalues).
    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    # Rounding can produce tiny negative spreads; lift them to zero.
    safe_eigenvalues = np.maximum(eigenvalues, 0)
    # ZCA whitening matrix: rotate onto the independent directions, divide each by its spread
    # (plus the ridge), and rotate back. Controls then have equal spread in every direction.
    whitening = (eigenvectors * (safe_eigenvalues + ZCA_RIDGE) ** -0.5) @ eigenvectors.T
    # Return the pieces so the fit can be saved and audited.
    return center, covariance, safe_eigenvalues, whitening


def cosine(first: np.ndarray, second: np.ndarray) -> float:
    """Compare vector direction for nonzero phenotype profiles.

    cosine = dot product / (length of first x length of second). It is 1 for the same direction,
    0 for a right angle and -1 for opposite directions.
    """
    # Length of each vector.
    first_norm, second_norm = np.linalg.norm(first), np.linalg.norm(second)
    # A vector of length zero has no direction, so the cosine is undefined and the run stops.
    if min(first_norm, second_norm) <= EPSILON:
        raise ValueError("Cosine requires two nonzero vectors")
    # Cosine = dot product / (length x length). np.clip keeps rounding from pushing it outside -1 to 1.
    return float(np.clip(first @ second / (first_norm * second_norm), -1.0, 1.0))


def aggregate_profiles(wells: list[dict], transformed: np.ndarray) -> tuple[list[Profile], list[dict], list[dict]]:
    """Aggregate equal-context repeats after plate-specific normalization and ZCA.

    Wells with the same full InChIKey and the same context are averaged into one Profile when at least
    MIN_REPLICATES of them are usable. Returns the profiles, one quality record per attempted group
    and one quality record per well.
    """
    # Wells that become profiles: candidates and the reference compounds.
    active_roles = {"candidate", *CATEGORY_ROLES.values()}
    # Group wells by (context, full chemical key): only wells with the same dose, cell line,
    # time and solvent are averaged together.
    groups = defaultdict(list)
    # One quality record per well.
    well_qc = []
    for index, (row, vector) in enumerate(zip(wells, transformed, strict=True)):
        # True when every number of this well's transformed vector is finite.
        finite = np.isfinite(vector).all()
        # File treated wells under their group.
        if row["role"] in active_roles:
            groups[(context_of(row), row["inchikey"])].append(index)
        # Record whether this well is usable.
        well_qc.append({
            **row, "scaled_vector_finite": bool(finite),
            "profile_aggregation_scope": row["role"] in active_roles,
            "status": "valid" if finite else "unusable_transformed_feature",
        })

    # profiles holds the finished averages; group_qc records every group that was tried.
    profiles, group_qc = [], []
    # Handle one group at a time.
    for (context, key), indexes in sorted(groups.items()):
        # The descriptions of the wells in this group.
        declarations = [wells[index] for index in indexes]
        # The roles found in this group; there should be exactly one.
        roles = {row["role"] for row in declarations}
        # One compound keeps one biological role within a context.
        if len(roles) != 1:
            raise ValueError(f"A compound has conflicting biological roles in one context: {key}")
        # Usable wells: finite numbers and a vector length above zero.
        valid = [
            index for index in indexes
            if np.isfinite(transformed[index]).all() and np.linalg.norm(transformed[index]) > EPSILON
        ]
        # Compound names in this group; the alphabetically first one labels the profile.
        labels = sorted({row["compound_name"] for row in declarations})
        name, role = labels[0], roles.pop()
        # How many different plates contribute usable wells.
        plate_count = len({wells[index]["plate"] for index in valid})
        # A readable unique id: full key @ cell line : hours : dose : solvent.
        group_id = f"{key}@{context.cell_line}:{context.exposure_h:g}h:{context.dose_uM:g}uM:{context.solvent}"
        # Start the quality record; its status changes if the group is aggregated.
        summary = {
            "profile_id": group_id, "inchikey": key, "compound_name": name, "role": role, **context.as_row(),
            "source_wells": len(indexes), "valid_wells": len(valid), "valid_plates": plate_count,
            "replicate_cosine_median": None, "status": "fewer_than_two_valid_wells",
        }
        group_qc.append(summary)
        # Groups with fewer than two usable wells are skipped (the record keeps the status).
        if len(valid) < MIN_REPLICATES:
            continue
        # The vectors of the usable wells.
        vectors = transformed[valid]
        # The profile is the average of the repeat wells.
        aggregate = vectors.mean(axis=0)
        # An average of length zero has no direction; note the reason and skip the group.
        if np.linalg.norm(aggregate) <= EPSILON:
            summary["status"] = "zero_aggregate_norm"
            continue
        # Replicate agreement: the median cosine over every pair of repeat wells.
        # A value near 1 means the repeats look alike.
        agreement = float(np.median([cosine(left, right) for left, right in combinations(vectors, 2)]))
        # Mark the group as aggregated.
        summary.update(replicate_cosine_median=agreement, status="aggregated")
        # Save the finished profile.
        profiles.append(Profile(group_id, key, name, role, context, aggregate, len(valid), plate_count, agreement))
    return profiles, group_qc, well_qc


def reference_scores(profiles: list[Profile]) -> list[dict]:
    """Compare with exact-context category centroids after excluding the query compound.

    Each profile in turn is the query. Its cosine and distance to the average of the EGFR references
    and of the stress references (same context, query compound left out) go into a result row.
    Returns one row per profile.
    """
    # Index the profiles by (context, role), so references are found in the same measured context.
    references = defaultdict(list)
    for profile in profiles:
        references[profile.context, profile.role].append(profile)
    # One result row per profile will be collected here.
    scores = []
    # Every profile takes a turn as the query.
    for query in profiles:
        # Start the result row with the query's identity and support.
        row = query.as_row()
        # Compare with each reference group in turn: EGFR, then stress.
        for category, role in CATEGORY_ROLES.items():
            # Reference compounds measured in the same context, leaving the query compound itself out.
            others = [
                reference for reference in references[query.context, role]
                if reference.inchikey != query.inchikey
            ]
            # Record how many references were used and which ones.
            row[f"{category}_reference_n"] = len(others)
            row[f"{category}_reference_names"] = "; ".join(sorted(reference.compound_name for reference in others))
            row[f"{category}_reference_inchikeys"] = "; ".join(sorted(reference.inchikey for reference in others))
            # Blank until a comparison exists.
            row[f"{category}_reference_cosine"] = None
            row[f"{category}_reference_covariance_distance"] = None
            # Compare only when at least one reference exists.
            if others:
                # The reference centroid: the average of the reference profiles, each compound weighted equally.
                center = np.stack([reference.vector for reference in others]).mean(axis=0)
                # A centroid of length zero has no direction.
                if np.linalg.norm(center) > EPSILON:
                    # Cosine between the query and the centroid (direction), and the straight distance between them in whitened space.
                    row[f"{category}_reference_cosine"] = cosine(query.vector, center)
                    row[f"{category}_reference_covariance_distance"] = float(np.linalg.norm(query.vector - center))
        # The four numbers in a fixed order: EGFR cosine, EGFR distance, stress cosine, stress distance.
        metrics = tuple(
            row[f"{category}_reference_{metric}"]
            for category in CATEGORY_ROLES for metric in ("cosine", "covariance_distance")
        )
        egfr_cosine, egfr_distance, stress_cosine, stress_distance = metrics
        # Blank unless all four numbers exist.
        row["stress_reference_follow_up"] = None
        if None not in metrics:
            # Stress counts as closer only when it wins on both measures: higher cosine and shorter distance.
            closer = stress_cosine > egfr_cosine and stress_distance < egfr_distance
            row["stress_reference_follow_up"] = (
                "stress_reference_closer_on_both_measures" if closer else "comparison_mixed_or_egfr_closer"
            )
        scores.append(row)
    return scores


def shortlist_rows(path: Path) -> tuple[list[str], list[dict]]:
    """Require the original bytes and keep the original rows and fields unchanged.

    Returns the shortlist's column names and its twenty rows. Raises ValueError when the file's fingerprint,
    the rank order 1 to 20 or the identity keys differ from the frozen Video 8 shortlist.
    """
    # Compare the file's fingerprint with the frozen one; a changed copy is refused.
    if sha(path) != SHORTLIST_SHA256:
        raise ValueError("Input differs from the exact frozen Video 8 shortlist")
    # Read the shortlist as a table, keeping column names and rows exactly as stored.
    with path.open(newline="") as file:
        reader = csv.DictReader(file)
        columns = reader.fieldnames
        rows = list(reader)
    # The twenty hits must arrive in rank order, 1 to 20.
    if columns is None or [int(row["maxmin_rank"]) for row in rows] != list(range(1, 21)):
        raise ValueError("The exact ordered list of twenty original hits is required")
    # Each hit's identity must be a unique, complete InChIKey.
    keys = [row["identity"] for row in rows]
    if len(set(keys)) != len(rows) or not all(KEY_PATTERN.fullmatch(key) for key in keys):
        raise ValueError("Shortlist identity must be a unique full InChIKey")
    return columns, rows


def annotate_shortlist(
    shortlist: list[dict], inventory: list[dict], score_rows: list[dict],
    profiled_keys: set[str], wanted: Context,
) -> list[dict]:
    """Join an audit by full key and append context-compatible evidence when available.

    Each of the twenty hits keeps every original column. New columns record what the identity audit found
    and, when a profile exists in the requested context, the reference comparison numbers.
    Returns the annotated rows in the original order.
    """
    # Index the identity audit by full InChIKey.
    audit_by_key = {record["inchikey"]: record for record in inventory}
    # The audit must cover every shortlisted compound exactly once.
    if len(audit_by_key) != len(inventory) or set(audit_by_key) != {row["identity"] for row in shortlist}:
        raise ValueError("Full-key inventory audit must cover every original candidate exactly once")
    # Score rows of profiles measured in the requested context (cell line, hours, dose, solvent).
    matching_scores = {
        row["inchikey"]: row for row in score_rows if context_of(row) == wanted
    }
    # The annotated rows are collected here.
    annotation = []
    # Walk through the twenty hits in their original order.
    for row in shortlist:
        key = row["identity"]
        # The audit record of this hit.
        audit = audit_by_key[key]
        # The audit record must agree with the shortlist on rank, compound id and structure (SMILES).
        if any(audit[field] != row[field] for field in ("maxmin_rank", "compound_id", "smiles")):
            raise ValueError(f"The inventory audit record does not match the original candidate {key}")
        # How many exact lot matches the audit found among the available LINCS keys.
        exact_hits = int(audit["exact_inchikey_hit_count"])
        # A measured profile cannot exist for a compound the audit lists as absent.
        if key in profiled_keys and not exact_hits:
            raise ValueError(f"Observed profile contradicts the audited source inventory for {key}")
        # This compound's score row in the requested context, or None.
        score = matching_scores.get(key)
        # Choose the evidence status. The first rule that applies wins:
        # no exact identity, identity without a frozen profile, no usable profile in this context, exact match.
        if not exact_hits:
            status = "no_exact_identity_in_available_lincs_keys"
        elif key not in profiled_keys:
            status = "exact_inventory_hit_without_frozen_profile"
        elif score is None:
            status = "no_usable_profile_in_selected_measured_context"
        else:
            status = "exact_profile_match_in_selected_measured_context"
        # The output row: every original column unchanged, plus the audit and phenotype columns.
        report = {
            **row,
            "lincs_identity_status": audit["lincs_audit_status"],
            "lincs_exact_lot_matches": exact_hits,
            "lincs_connectivity_lot_matches": int(audit["connectivity_hit_count"]),
            "phenotype_evidence_status": status,
            "phenotype_interpretation": "Pending measured phenotype" if score is None else
                "Imaging comparison to reference profiles; mechanism remains a hypothesis",
            "measured_cell_line": score["cell_line"] if score else None,
            "measured_exposure_h": score["exposure_h"] if score else None,
            "measured_dose_uM": score["dose_uM"] if score else None,
            "measured_solvent": score["solvent"] if score else None,
            "phenotype_well_count": score["well_count"] if score else None,
            "phenotype_plate_count": score["plate_count"] if score else None,
            "phenotype_replicate_cosine": score["replicate_cosine_median"] if score else None,
            "phenotype_stress_reference_follow_up": score["stress_reference_follow_up"] if score else None,
        }
        # Copy the reference comparison numbers when a score exists, otherwise leave blanks.
        for category in CATEGORY_ROLES:
            for field in ("reference_n", "reference_cosine", "reference_covariance_distance"):
                metric = f"{category}_{field}"
                report[f"phenotype_{metric}"] = score[metric] if score else None
        annotation.append(report)
    return annotation


def clustering_and_umap(profiles: list[Profile], output: Path) -> dict:
    """Export the complete similarity heatmap, real average linkage and the UMAP fit.

    Saves the cosine similarity matrix, the merge table of the clustering, the UMAP coordinates
    and the fuzzy graph links, then returns a summary dictionary for analysis_summary.json.
    """
    # A matrix with one row per profile.
    vectors = np.stack([profile.vector for profile in profiles])
    # Scale each row to length 1, so a dot product is a cosine.
    unit = vectors / np.linalg.norm(vectors, axis=1, keepdims=True)
    # Cosine similarity of every profile with every other profile: these are the heatmap values.
    similarities = np.clip(unit @ unit.T, -1, 1)
    # A profile is identical to itself: exactly 1.
    np.fill_diagonal(similarities, 1)
    # Cosine distance = 1 - cosine similarity.
    distances = 1 - similarities
    identifiers = [profile.profile_id for profile in profiles]

    # Average-linkage clustering: repeatedly merge the two closest clusters,
    # measuring the distance between clusters as the average of all pair distances.
    tree = linkage(squareform(distances), method="average", optimal_ordering=True)
    # The profile order along the bottom of the dendrogram.
    leaves = [identifiers[index] for index in leaves_list(tree)]
    # Save the full similarity matrix.
    save_csv(output / "cosine_similarity.csv", [
        {"profile_id": profile_id, **dict(zip(identifiers, values, strict=True))}
        for profile_id, values in zip(identifiers, similarities.tolist(), strict=True)
    ])
    # Save every merge: which two clusters joined, at what distance, with how many profiles.
    save_csv(output / "average_linkage.csv", [
        {"cluster_id": len(profiles) + index, "left_child": int(merge[0]), "right_child": int(merge[1]),
         "cosine_distance": float(merge[2]), "leaf_count": int(merge[3])}
        for index, merge in enumerate(tree)
    ])

    # UMAP: place every profile on a 2D map that keeps close neighbours close
    # (7 neighbours; seed 42 makes the run repeatable).
    positions, graph, diagnostics = embed(distances, k=min(7, len(profiles) - 1), seed=42)
    # Save the map coordinates next to each profile's identity.
    save_csv(output / "umap_coordinates.csv", [
        {"leaf_index": index, **profile.as_row(), "umap_1": float(x), "umap_2": float(y)}
        for index, (profile, (x, y)) in enumerate(zip(profiles, positions, strict=True))
    ])
    # The fuzzy graph's links: every pair of profiles with a link strength above zero.
    links = [
        {"from_profile": identifiers[one], "to_profile": identifiers[two], "fuzzy_membership": float(graph[one, two])}
        for one, two in combinations(range(len(profiles)), 2) if graph[one, two] > 0
    ]
    # Save the links.
    save_csv(output / "umap_fuzzy_graph.csv", links)
    # A short summary for analysis_summary.json.
    return {
        "heatmap_shape": list(similarities.shape),
        "clustering_method": "Average linkage on full-dimension cosine distances",
        "cluster_merge_count": len(tree),
        "final_merge_cosine_distance": float(tree[-1][2]),
        "clustering_leaf_ids_in_matrix_order": identifiers,
        "clustering_dendrogram_leaf_order": leaves,
        "umap": diagnostics,
    }


def main() -> None:
    """Run the exact frozen source analysis with a declared shortlist join context.

    Reads the command-line options, runs the seven steps listed at the top of the file
    and writes all tables and the summary to the output folder.
    """
    # Command-line options. The defaults reproduce the lesson, so running the file without options works.
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=EPISODE / "data/source")
    parser.add_argument("--shortlist", type=Path, default=SHORTLIST)
    parser.add_argument("--output", type=Path, default=EPISODE / "data/analysis")
    parser.add_argument("--match-cell-line", default="A549")
    parser.add_argument("--match-exposure-hours", type=float, default=48)
    parser.add_argument("--match-dose", type=float, default=3.33)
    parser.add_argument("--match-solvent", default="DMSO")
    # Read what was typed on the command line.
    args = parser.parse_args()
    # The measured context used to join the shortlist (defaults: A549 cells, 48 hours, 3.33 µM, DMSO).
    wanted = context_of(dict(cell_line=args.match_cell_line, exposure_h=args.match_exposure_hours,
                             dose_uM=args.match_dose, solvent=args.match_solvent))
    # Load the manifest: the record of what the frozen source files must look like.
    manifest_path = args.source / "lincs_profiles_manifest.json"
    manifest = json.loads(manifest_path.read_text())
    profile_path = args.source / "lincs_profiles.csv.gz"
    audit_path = args.source / "v8_candidate_identity_audit.csv"
    # Check the source files by fingerprint before using them.
    if sha(profile_path) != manifest["sha256"] or sha(audit_path) != manifest["identity_audit"]["sha256"]:
        raise ValueError("Frozen input or source inventory bytes differ from the source manifest")
    # Load and check the twenty hits from Video 8.
    columns, candidates = shortlist_rows(args.shortlist)
    # Load the identity audit.
    with audit_path.open(newline="") as file:
        inventory = list(csv.DictReader(file))

    # Step 1: read the wells.
    wells, features, values = profile_source(profile_path)
    # Count the wells in each role.
    counts = Counter(row["role"] for row in wells)
    # Compare well count, role counts and measurement order with the manifest.
    if len(wells) != manifest["rows"] or features != manifest["feature_columns"] or counts != manifest["role_counts"]:
        raise ValueError("Frozen well count, roles or feature order differ from the source manifest")
    # Step 2: rescale on each plate against its own DMSO wells and keep the useful measurements.
    scaled, control_ids, retained, feature_audit, plate_audit, plate_fits = fit_plate_features(wells, features, values)
    # Step 3: learn the whitening map from the control wells only.
    control_mean, control_covariance, spectrum, whitening = zca_fit(scaled[control_ids])
    # Apply the map to every well.
    whitened = (scaled - control_mean) @ whitening
    # Step 4: average the repeat wells into profiles.
    profiles, profile_audit, well_audit = aggregate_profiles(wells, whitened)
    # The heatmap, the clustering and the UMAP need at least three profiles.
    if len(profiles) < 3:
        raise ValueError("At least three usable treatment profiles are needed for the heatmap, clusters and UMAP")
    # Step 5: compare every profile with the reference compounds.
    score_rows = reference_scores(profiles)
    # Chemical keys that have at least one treated well.
    profiled_keys = {row["inchikey"] for row in wells if row["role"] in {"candidate", *CATEGORY_ROLES.values()}}
    # Step 6: join the twenty hits.
    annotations = annotate_shortlist(candidates, inventory, score_rows, profiled_keys, wanted)

    # Step 7: write the results.
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    # The original columns stay first; the new columns follow.
    annotation_columns = columns + [name for name in annotations[0] if name not in columns]
    # The lesson's main table, then the quality-control tables.
    save_csv(output / "egfr_20_hits_moa.csv", annotations, annotation_columns)
    save_csv(output / "well_qc.csv", well_audit)
    save_csv(output / "plate_qc.csv", plate_audit)
    save_csv(output / "feature_audit.csv", feature_audit)
    save_csv(output / "profile_qc.csv", profile_audit)
    save_csv(output / "reference_similarity.csv", score_rows)
    save_csv(output / "profile_vectors.csv", [
        {"profile_id": profile.profile_id, **dict(zip(retained, profile.vector.tolist(), strict=True))}
        for profile in profiles
    ])
    # Save everything learned from the control wells so the fit can be audited or reused.
    save_json(output / "preprocessing_fit.json", {
        "feature_order": retained,
        "plate_fit": {"mad_scale": MAD_SCALE, "minimum_matched_dmso_wells": MIN_PLATE_CONTROLS, "groups": plate_fits},
        "feature_selection": {
            "training_rows": "Matched plate-normalized DMSO only",
            "absolute_correlation_cutoff": CORRELATION_CUTOFF, "retained_cap": FEATURE_CAP,
            "cap_policy": "First nonredundant representatives in the authors' source column order",
        },
        "zca_fit": {
            "training_rows": len(control_ids),
            "estimator": "Pooled sample covariance plus a fixed ridge times the identity",
            "ridge": ZCA_RIDGE, "control_mean": control_mean.tolist(), "control_covariance": control_covariance.tolist(),
            "control_eigenvalues_before_ridge": spectrum.tolist(), "whitening_matrix": whitening.tolist(),
        },
    })
    # Heatmap table, clustering and UMAP.
    display = clustering_and_umap(profiles, output)
    # How many hits fall in each evidence status.
    status = Counter(row["phenotype_evidence_status"] for row in annotations)
    # One record with the inputs, counts, settings and limits of this run.
    summarised = {
        "inputs": {
            "profile_file_sha256": manifest["sha256"],
            "profile_manifest_sha256": sha(manifest_path),
            "original_shortlist_sha256": SHORTLIST_SHA256,
            "candidate_identity_audit_sha256": manifest["identity_audit"]["sha256"],
            "dataset_release": manifest["release"],
            "release_commit": manifest["release_commit"],
            "batch": manifest["batch"],
        },
        "wells": {
            "total": len(wells), "roles": dict(counts),
            "physical_plates": len({row["plate"] for row in wells}),
            "matched_dmso_wells_in_fit": len(control_ids),
            "physical_plates_with_matched_control_fit": len({row["plate"] for row in plate_audit if row["status"] == "fitted"}),
            "positive_control_anchors_excluded": counts["positive_control"],
        },
        "features": {
            "source": len(features), "decisions": dict(Counter(row["decision"] for row in feature_audit)),
            "fit_control_only": True, "mad_multiplier": MAD_SCALE, "redundancy_threshold": CORRELATION_CUTOFF,
            "retained_cap": FEATURE_CAP, "retained_features": retained,
        },
        "zca": {
            "control_rows": len(control_ids), "ridge": ZCA_RIDGE,
            "min_control_eigenvalue": float(spectrum[0]), "max_control_eigenvalue": float(spectrum[-1]),
        },
        "profiles": {
            "proposed_groups": len(profile_audit), "usable_aggregates": len(profiles),
            "by_role": dict(Counter(profile.role for profile in profiles)),
            "dose_values_uM": sorted({profile.context.dose_uM for profile in profiles}),
            "minimum_wells_per_aggregate": MIN_REPLICATES,
            "actual_wells_per_aggregate": sorted({profile.well_count for profile in profiles}),
            "actual_plates_per_aggregate": sorted({profile.plate_count for profile in profiles}),
            "role_names": {
                role: sorted({profile.compound_name for profile in profiles if profile.role == role})
                for role in sorted({profile.role for profile in profiles})
            },
            "weak_replicate_threshold_used": None,
            "aggregation": "Arithmetic mean of usable whitened wells with the same full key and exact dose, cell line, time and solvent",
            "replicate_agreement": "Median pairwise cosine of all usable wells in an aggregate",
        },
        "scores": {
            "query_profiles": len(score_rows),
            "rule": "Same measured context; other full compound keys only; centroid weights other compounds equally",
            "cosine": "Direction agreement in retained whitened feature space",
            "covariance_aware_distance": "Euclidean distance after control-fit regularized ZCA, equivalent to distance in the inverse regularized normalized control covariance metric",
            "stress_follow_up": {
                "rule": "Stress reference cosine strictly higher and its covariance-aware distance strictly lower than EGFR; blank if either comparison is unavailable",
                "scope": "Descriptive resemblance for follow-up; the comparison is not an off-target or validated stress diagnosis",
                "profile_counts": dict(Counter(row["stress_reference_follow_up"] or "unavailable" for row in score_rows)),
            },
            "limits": "Small reference panel, dose and cell context matter, weak replicates warrant caution, and similar morphology supports a hypothesis only",
        },
        "selected_candidate_context": wanted.as_row(),
        "candidate_join": {
            "input_rows": len(candidates), "retained_rows": len(annotations),
            "exact_available_full_key_hits": sum(row["lincs_exact_lot_matches"] > 0 for row in annotations),
            "usable_exact_context_profiles": status["exact_profile_match_in_selected_measured_context"],
            "status_counts": dict(status), "source_inventory_scope": manifest["identity_audit"],
        },
        "cluster_heatmap_display": display,
    }
    # The files whose fingerprints are stored in the summary.
    names = (
        "egfr_20_hits_moa.csv", "well_qc.csv", "plate_qc.csv", "feature_audit.csv",
        "profile_qc.csv", "reference_similarity.csv", "profile_vectors.csv", "preprocessing_fit.json",
        "cosine_similarity.csv", "average_linkage.csv", "umap_coordinates.csv", "umap_fuzzy_graph.csv",
    )
    # Fingerprint of every output file.
    summarised["output_sha256"] = {name: sha(output / name) for name in names}
    # Save the summary.
    save_json(output / "analysis_summary.json", summarised)
    # Print a short report on the terminal.
    print(json.dumps({
        "wells": summarised["wells"], "feature_decisions": summarised["features"]["decisions"],
        "profiles": summarised["profiles"]["usable_aggregates"],
        "exact_available_full_key_hits": summarised["candidate_join"]["exact_available_full_key_hits"],
        "usable_exact_context_profiles": summarised["candidate_join"]["usable_exact_context_profiles"],
        "umap": display["umap"],
    }, indent=2))


# Start main() when this file is run directly. Importing it from the tests only loads the functions.
if __name__ == "__main__":
    main()
