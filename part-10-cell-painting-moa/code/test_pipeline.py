"""test_pipeline.py (Video 10) - regression tests for profile_pipeline.py and umap_small.py.

A regression test pins down behaviour that must stay true. These tests use tiny made-up wells, vectors and keys,
so every expected number can be checked by hand.

ProfileTests
  - only matched DMSO wells of the same plate set the baseline, and useless or copied measurements are dropped
  - whitened distance equals the distance measured with the (regularised) control covariance
  - repeats are averaged only inside one dose group, and need two usable wells
  - reference scores leave out the query compound and any other dose
  - the stress follow-up flag needs both measures and both references
  - the shortlist file must have the exact frozen bytes and order
  - the join to the identity audit needs the full key and the requested context
UmapTests
  - the fuzzy graph is symmetric and between 0 and 1, the gradient matches a numerical check,
    and the same seed gives the same map
FrozenOutputsTests
  - the saved lesson tables keep all twenty original rows and the documented results

What you need: Python 3.11 or newer, numpy and scipy, and the lesson's data folder next to code/
(only FrozenOutputsTests and the shortlist test read it).
Run it: python -m unittest -v test_pipeline      (every test should print "ok")
"""

# Tools: CSV reading, file paths, temporary folders and the unittest runner.
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

# NumPy and SciPy helpers: a gradient checker and a reference distance function.
import numpy as np
from scipy.optimize import check_grad
from scipy.spatial.distance import cdist

# The code under test.
from profile_pipeline import (
    Context, EPISODE, MAD_SCALE, Profile, SHORTLIST, ZCA_RIDGE, aggregate_profiles, annotate_shortlist,
    fit_plate_features, reference_scores, shortlist_rows, zca_fit,
)
from umap_small import embed, fuzzy_graph, layout_objective

# Four made-up full InChIKeys: A and B share the first two blocks, C and D differ.
KEY_A = "AAAAAAAAAAAAAA-AAAAAAAAAA-A"
KEY_B = "AAAAAAAAAAAAAA-AAAAAAAAAA-B"
KEY_C = "BBBBBBBBBBBBBB-AAAAAAAAAA-A"
KEY_D = "CCCCCCCCCCCCCC-AAAAAAAAAA-A"
# The context most tests use (A549 cells, 48 h, 3.33 µM, DMSO) and a second dose to test mismatches.
CONTEXT = Context("A549", 48.0, 3.33, "DMSO")
OTHER_DOSE = Context("A549", 48.0, 10.0, "DMSO")


def well(plate: str, identifier: str, role: str, solvent: str = "DMSO", dose: float = 3.33) -> dict:
    """A distinct synthetic well with explicit context.

    Returns a dictionary shaped like one row of the source table, with plate, well position,
    role, solvent and dose chosen by the caller.
    """
    return {"plate": plate, "well": identifier, "cell_line": "A549",
            "exposure_h": 48, "dose_uM": dose, "solvent": solvent,
            "role": role, "compound_name": "Fixture", "inchikey": KEY_A}


def profile(key: str, role: str, context: Context, vector: list[float]) -> Profile:
    """Use visible, uncomplicated vectors to establish the metric behavior.

    Builds a Profile from a short vector so cosine and distance results are easy to verify by hand.
    """
    return Profile(key, key, key, role, context, np.array(vector), 3, 3, 0.9)


class ProfileTests(unittest.TestCase):
    """Tests for plate normalisation, whitening, aggregation, reference scoring and the shortlist join."""
    def test_uses_only_plate_matched_dmso_and_filters_features(self):
        """Only matched DMSO controls set the baseline, and dropped measurements are explained.

        Four measurements: "a" and "a_copy" are perfect copies, "b" is independent, "flat" never varies.
        Plate P1 and P2 each have their own controls; P3 has none, and one well uses a different solvent.
        """
        # Four measurements: "a_copy" is exactly twice "a" (a perfect copy), "b" is independent, "flat" never changes.
        features = ["a", "a_copy", "b", "flat"]
        # Four control wells of plate P1 (one row each).
        controls = np.array([[-2, -4, 1, 2], [-1, -2, -2, 2],
                             [1, 2, 2, 2], [2, 4, -1, 2]], dtype=float)
        # Plate P1 and plate P2 each get four DMSO control wells.
        wells = [well("P1", f"C{i}", "vehicle", dose=0) for i in range(4)]
        wells.extend(well("P2", f"C{i}", "vehicle", dose=0) for i in range(4))
        # Treated wells: P3 has no controls, and the last well uses a different solvent.
        wells.extend([well("P1", "T1", "candidate"), well("P2", "T2", "candidate"),
                      well("P3", "T3", "candidate"), well("P1", "T4", "candidate", solvent="ETOH")])
        # P2 controls are shifted by 50 to prove each plate uses its own baseline.
        values = np.vstack([controls, controls + 50, [3, 6, 4, 2], [53, 56, 54, 52], [3, 6, 4, 2], [3, 6, 4, 2]])
        # Run the plate fit.
        scaled, ids, names, audits, plates, fits = fit_plate_features(wells, features, values)
        # Only "a" and "b" survive; the copy and the flat measurement are dropped.
        self.assertEqual(names, ["a", "b"])
        np.testing.assert_array_equal(ids, np.arange(8))
        # A treated well is rescaled with its own plate's median (0) and MAD (1.5). The same pattern on plate P2 gives the same scores, because each plate has its own baseline.
        np.testing.assert_allclose(scaled[8], [3 / (MAD_SCALE * 1.5), 4 / (MAD_SCALE * 1.5)])
        np.testing.assert_allclose(scaled[8], scaled[9])
        # Wells without matched controls stay empty (NaN) instead of borrowing another plate's baseline.
        self.assertTrue(np.isnan(scaled[10:]).all())
        # The audit explains each decision.
        self.assertEqual([row["decision"] for row in audits],
                         ["retained", "redundant_control_correlation", "retained", "zero_mad_on_at_least_one_plate"])
        self.assertEqual(sum(row["status"] == "fitted" for row in plates), 2)
        self.assertEqual(fits[1]["feature_median"], [50, 50])
        # Make the treated wells 5000 times larger: the fit and the kept measurements must stay identical,
        # because treated wells never influence the control-based choices.
        values[8:] *= 5000
        _, _, changed_names, _, _, changed_fits = fit_plate_features(wells, features, values)
        self.assertEqual(changed_names, names)
        self.assertEqual(changed_fits, fits)

    def test_whitened_distance_equals_regularized_covariance_distance(self):
        """Distance after whitening equals distance measured with the regularised control covariance."""
        # Four control wells with two measurements.
        controls = np.array([[1, 2], [2, 5], [3, 4], [4, 8]], dtype=float)
        # Fit the whitening map.
        center, covariance, spectrum, whitening = zca_fit(controls)
        np.testing.assert_allclose(center, controls.mean(axis=0))
        np.testing.assert_allclose(whitening, whitening.T)
        self.assertTrue(np.all(spectrum >= 0))
        # A difference between two profiles.
        delta = np.array([3.0, 1.0])
        # Reference answer: the squared distance with the regularised covariance.
        expected = delta @ np.linalg.solve(covariance + ZCA_RIDGE * np.eye(2), delta)
        # The whitened length squared equals that reference.
        self.assertAlmostEqual(np.linalg.norm(delta @ whitening) ** 2, expected)

    def test_aggregation_preserves_dose_groups_and_requires_two_valid_wells(self):
        """Repeat wells are averaged within one dose group, and a group needs two usable wells."""
        # Four treated wells: two repeats at dose 3.33 on different plates, and two at dose 10 (one has missing numbers).
        wells = [well("P1", "T1", "candidate"), well("P2", "T1", "candidate"),
                 well("P2", "T2", "candidate", dose=10), well("P3", "T3", "candidate", dose=10)]
        # Their transformed vectors; the last well has no usable numbers (NaN).
        samples = np.array([[2, 0], [4, 0], [10, 5], [np.nan, np.nan]])
        accepted, audits, _ = aggregate_profiles(wells, samples)
        # Only the 3.33 µM pair becomes a profile: two usable wells on two plates, averaging to (3, 0).
        self.assertEqual(len(accepted), 1)
        self.assertEqual(accepted[0].context, CONTEXT)
        self.assertEqual(accepted[0].plate_count, 2)
        self.assertAlmostEqual(accepted[0].replicate_cosine_median, 1)
        np.testing.assert_allclose(accepted[0].vector, [3, 0])
        # The dose-10 group stays as a record with its reason.
        self.assertEqual(audits[1]["status"], "fewer_than_two_valid_wells")

    def test_reference_scores_exclude_compound_and_mismatched_dose(self):
        """The query compound and references measured at another dose are left out of the comparison."""
        # The query, one reference at the same dose, a reference at another dose and a stress reference.
        query = profile(KEY_A, "egfr_reference", CONTEXT, [3.0, 0.0])
        other = profile(KEY_B, "egfr_reference", CONTEXT, [1.0, 0.0])
        wrong_dose = profile(KEY_C, "egfr_reference", OTHER_DOSE, [0.0, 5.0])
        stress = profile(KEY_D, "stress_reference", CONTEXT, [0.0, 1.0])
        # Score the query.
        row = reference_scores([query, other, wrong_dose, stress])[0]
        # Only one valid EGFR reference remains: the query itself and the other-dose reference are excluded.
        self.assertEqual(row["egfr_reference_n"], 1)
        self.assertEqual(row["egfr_reference_inchikeys"], KEY_B)
        self.assertAlmostEqual(row["egfr_reference_cosine"], 1)
        self.assertAlmostEqual(row["egfr_reference_covariance_distance"], 2)
        self.assertAlmostEqual(row["stress_reference_cosine"], 0)
        self.assertEqual(row["stress_reference_follow_up"], "comparison_mixed_or_egfr_closer")

    def test_stress_follow_up_requires_both_measures_and_available_references(self):
        """The stress follow-up flag needs a win on both measures and both reference groups."""
        # A query that points like the stress reference and away from the EGFR reference.
        query = profile(KEY_A, "candidate", CONTEXT, [0.0, 2.0])
        egfr = profile(KEY_B, "egfr_reference", CONTEXT, [3.0, 0.0])
        stress = profile(KEY_C, "stress_reference", CONTEXT, [0.0, 1.0])
        # Both references present, stress closer on both measures: flag set.
        match = reference_scores([query, egfr, stress])[0]
        self.assertEqual(match["stress_reference_follow_up"], "stress_reference_closer_on_both_measures")
        # Only the stress reference present: the flag stays blank.
        only_stress = reference_scores([query, stress])[0]
        self.assertIsNone(only_stress["stress_reference_follow_up"])
        # A distant stress reference: its cosine is higher but its distance is longer, so the comparison is mixed.
        far_stress = profile(KEY_C, "stress_reference", CONTEXT, [0.0, 10.0])
        mixed = reference_scores([query, egfr, far_stress])[0]
        self.assertEqual(mixed["stress_reference_follow_up"], "comparison_mixed_or_egfr_closer")

    def test_exact_original_shortlist_hash_and_order(self):
        """The shortlist must be the exact frozen file: twenty rows, original order, same bytes."""
        # The real shortlist loads with twenty rows.
        fields, rows = shortlist_rows(SHORTLIST)
        self.assertEqual(len(rows), 20)
        self.assertEqual(fields[:3], ["maxmin_rank", "compound_id", "identity"])
        # Add one extra byte to a copy: the fingerprint no longer matches and the file is refused.
        with TemporaryDirectory() as temp:
            changed = Path(temp) / "modified.csv"
            changed.write_bytes(SHORTLIST.read_bytes() + b"\n")
            with self.assertRaisesRegex(ValueError, "exact frozen"):
                shortlist_rows(changed)

    def test_join_requires_full_key_and_measured_context(self):
        """The shortlist join needs the full InChIKey and a profile in the requested context."""
        # One fake shortlist hit and its identity-audit record.
        hit = {"identity": KEY_A, "maxmin_rank": "1", "compound_id": "one", "smiles": "C"}
        audit = {"inchikey": KEY_A, "maxmin_rank": "1", "compound_id": "one", "smiles": "C",
                 "exact_inchikey_hit_count": "0", "connectivity_hit_count": "1", "lincs_audit_status": "fixture"}
        # A profile of a related compound (its key differs in the last block) and a profile of the hit itself at another dose.
        related = profile(KEY_B, "candidate", CONTEXT, [1.0, 0.0])
        own_wrong_dose = profile(KEY_A, "candidate", OTHER_DOSE, [1.0, 0.0])
        scores = reference_scores([related, own_wrong_dose])
        # No exact identity in the audit: status "no exact identity".
        unmatched = annotate_shortlist([hit], [audit], scores, {KEY_B}, CONTEXT)[0]
        self.assertEqual(unmatched["phenotype_evidence_status"], "no_exact_identity_in_available_lincs_keys")
        self.assertIsNone(unmatched["phenotype_egfr_reference_cosine"])
        # With an exact hit but a profile at another context only, the status says so.
        audit["exact_inchikey_hit_count"] = "1"
        wrong_context = annotate_shortlist([hit], [audit], scores, {KEY_A, KEY_B}, CONTEXT)[0]
        self.assertEqual(wrong_context["phenotype_evidence_status"], "no_usable_profile_in_selected_measured_context")
        # Asking for the context that exists gives an exact profile match.
        matched = annotate_shortlist([hit], [audit], scores, {KEY_A, KEY_B}, OTHER_DOSE)[0]
        self.assertEqual(matched["phenotype_evidence_status"], "exact_profile_match_in_selected_measured_context")
        self.assertEqual(matched["measured_dose_uM"], 10)
        self.assertEqual({field: matched[field] for field in hit}, hit)


class UmapTests(unittest.TestCase):
    """Tests for the small UMAP: graph properties, gradient accuracy and repeatability."""
    def test_graph_gradient_and_seeded_full_objective(self):
        """The graph is valid, the gradient matches a numerical estimate, and a fixed seed repeats the map."""
        # Twelve random points and their cosine distances.
        source = np.random.default_rng(11).normal(size=(12, 3))
        distances = np.maximum(cdist(source, source, metric="cosine"), 0)
        np.fill_diagonal(distances, 0)
        # Build the fuzzy graph with 5 neighbours; it must be symmetric with values from 0 to 1.
        graph, rho, sigma = fuzzy_graph(distances, 5)
        np.testing.assert_allclose(graph, graph.T)
        np.testing.assert_array_equal(np.diag(graph), np.zeros(len(graph)))
        self.assertTrue(np.all((graph >= 0) & (graph <= 1)))
        self.assertTrue(np.all((rho > 0) & (sigma > 0)))

        # Gradient check: compare the analytic gradient with a numerical estimate at a random point.
        rows, cols = np.triu_indices(len(graph), k=1)
        memberships = graph[rows, cols]
        options = (rows, cols, memberships, 1.58, 0.90)
        positions = np.random.default_rng(7).normal(size=2 * len(graph))
        error = check_grad(lambda x: layout_objective(x, *options)[0],
                           lambda x: layout_objective(x, *options)[1], positions)
        self.assertLess(error, 1e-6)

        # The same seed twice gives the same map and diagnostics.
        first, _, evidence = embed(distances, k=5, seed=42)
        repeated, _, repeated_evidence = embed(distances, k=5, seed=42)
        self.assertEqual(first.shape, (12, 2))
        np.testing.assert_allclose(first, repeated, atol=1e-10)
        self.assertEqual(evidence, repeated_evidence)
        # 12 profiles give 12 x 11 / 2 = 66 pairs, and the optimiser lowers the loss.
        self.assertEqual(evidence["evaluated_pairs"], 66)
        self.assertLess(evidence["mean_cross_entropy_final"], evidence["mean_cross_entropy_initial"])


class FrozenOutputsTests(unittest.TestCase):
    """Checks of the saved lesson outputs against the original shortlist."""
    def test_candidate_artifact_preserves_every_cell_from_original_twenty(self):
        """The saved table keeps every cell of the original twenty rows and the documented evidence status."""
        # Read the saved lesson table.
        output = EPISODE / "data/analysis/egfr_20_hits_moa.csv"
        with output.open(newline="") as file:
            observed = list(csv.DictReader(file))
        # Its original columns equal the frozen shortlist, cell for cell.
        columns, original = shortlist_rows(SHORTLIST)
        self.assertEqual([{key: row[key] for key in columns} for row in observed], original)
        self.assertTrue(all(row["phenotype_evidence_status"] == "no_exact_identity_in_available_lincs_keys" for row in observed))
        self.assertTrue(all(row["phenotype_egfr_reference_cosine"] == "" and row["phenotype_stress_reference_cosine"] == "" for row in observed))
        self.assertTrue(all(row["phenotype_stress_reference_follow_up"] == "" for row in observed))
        with output.with_name("reference_similarity.csv").open(newline="") as file:
            profiles = list(csv.DictReader(file))
        # Doxorubicin at 3.33 µM shows the stress-closer flag.
        sample = next(row for row in profiles if row["compound_name"] == "doxorubicin" and row["dose_uM"] == "3.33")
        self.assertEqual(sample["stress_reference_follow_up"], "stress_reference_closer_on_both_measures")


if __name__ == "__main__":
    unittest.main()
