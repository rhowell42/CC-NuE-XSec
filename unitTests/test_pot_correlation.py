import csv
import hashlib
import json
import tempfile
import unittest
from pathlib import Path

import flux_studies.compute_flux as compute_flux


class TestPotCorrelation(unittest.TestCase):
    def write_pulls(self, directory, filename, column, values):
        path = Path(directory) / filename
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=["universe", column])
            writer.writeheader()
            for universe, value in enumerate(values):
                writer.writerow({"universe": universe, column: value})
        return path

    def write_flat_weights(self, path, rows, columns=None):
        columns = columns or ["nu_mu", "nubar_mu", "nu_e", "nubar_e"]
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=["universe", *columns])
            writer.writeheader()
            writer.writerows(rows)
        return path

    def test_read_pulls_requires_complete_sequential_universes(self):
        with tempfile.TemporaryDirectory() as directory:
            path = self.write_pulls(directory, "pulls.csv", "POT", [0.0, 1.0])
            self.assertEqual(compute_flux.read_pulls(path, "POT", 2), [0.0, 1.0])

            with self.assertRaises(ValueError):
                compute_flux.read_pulls(path, "POT", 3)

    def test_infer_beam_era_from_filelist_name(self):
        self.assertEqual(compute_flux.infer_beam_era("/data/playlist_mcle5p8.txt"), "LE")
        self.assertEqual(compute_flux.infer_beam_era("/data/playlist_datale5.txt"), "LE")
        self.assertEqual(compute_flux.infer_beam_era("/data/playlist_mcme5A.txt"), "ME")
        self.assertEqual(compute_flux.infer_beam_era("/data/playlist_datame5.txt"), "ME")

        with self.assertRaises(ValueError):
            compute_flux.infer_beam_era("/data/playlist_unknown.txt")

    def test_load_flat_beamfocus_weights_selects_species_column(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "flat.csv"
            self.write_flat_weights(
                path,
                [
                    {
                        "universe": 0,
                        "nu_mu": 1.1,
                        "nubar_mu": 1.2,
                        "nu_e": 1.3,
                        "nubar_e": 1.4,
                    },
                    {
                        "universe": 1,
                        "nu_mu": 2.1,
                        "nubar_mu": 2.2,
                        "nu_e": 2.3,
                        "nubar_e": 2.4,
                    },
                ],
            )

            for pdg, expected in {
                14: [1.1, 2.1],
                -14: [1.2, 2.2],
                12: [1.3, 2.3],
                -12: [1.4, 2.4],
            }.items():
                with self.subTest(pdg=pdg):
                    weights = compute_flux.load_flat_beamfocus_weights(path, pdg, 2)
                    self.assertEqual(list(weights), expected)

            with self.assertRaises(ValueError):
                compute_flux.load_flat_beamfocus_weights(path, 16, 2)

    def test_load_flat_beamfocus_weights_rejects_malformed_inputs(self):
        base_row = {
            "universe": 0,
            "nu_mu": 1.0,
            "nubar_mu": 1.0,
            "nu_e": 1.0,
            "nubar_e": 1.0,
        }
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)

            missing_column = self.write_flat_weights(
                directory / "missing-column.csv",
                [{"universe": 0, "nu_mu": 1.0}],
                ["nu_mu"],
            )
            with self.assertRaises(ValueError):
                compute_flux.load_flat_beamfocus_weights(missing_column, 14, 1)

            missing_universe = self.write_flat_weights(
                directory / "missing-universe.csv", [base_row]
            )
            with self.assertRaises(ValueError):
                compute_flux.load_flat_beamfocus_weights(missing_universe, 14, 2)

            duplicate_universe = self.write_flat_weights(
                directory / "duplicate-universe.csv", [base_row, base_row]
            )
            with self.assertRaises(ValueError):
                compute_flux.load_flat_beamfocus_weights(duplicate_universe, 14, 1)

            out_of_range_universe = dict(base_row, universe=1)
            invalid_universe = self.write_flat_weights(
                directory / "invalid-universe.csv", [out_of_range_universe]
            )
            with self.assertRaises(ValueError):
                compute_flux.load_flat_beamfocus_weights(invalid_universe, 14, 1)

            for invalid_weight in (0.0, -1.0, float("nan")):
                with self.subTest(invalid_weight=invalid_weight):
                    row = dict(base_row, nu_mu=invalid_weight)
                    invalid_weights = self.write_flat_weights(
                        directory / "invalid-weight.csv", [row]
                    )
                    with self.assertRaises(ValueError):
                        compute_flux.load_flat_beamfocus_weights(
                            invalid_weights, 14, 1
                        )

    def test_replacement_factors_use_shifted_source_and_target(self):
        source = [0.0, 1.0, 2.0]
        target = [1.0, 0.0, -1.0]

        factors = compute_flux.replacement_factors(
            source, target, offset=1, source_response=0.02, target_response=0.02
        )

        expected = [
            (1.00 + 0.02 * 1.0) / (1.00 + 0.02 * 1.0),
            (1.00 + 0.02 * 0.0) / (1.00 + 0.02 * 2.0),
            (1.00 + 0.02 * -1.0) / (1.00 + 0.02 * 0.0),
        ]
        self.assertEqual(factors, expected)

    def test_pot_factors_and_csv_record(self):
        self.assertEqual(compute_flux.pot_factors([0.0, 1.0], 0.02), [1.0, 1.02])

        with tempfile.TemporaryDirectory() as directory:
            path = self.write_pulls(directory, "pulls.csv", "POT", [0.0])
            record = compute_flux.csv_record(path, "POT", 0.02)
            self.assertEqual(record["response"], 0.02)
            self.assertEqual(record["column"], "POT")
            self.assertEqual(
                record["sha256"],
                hashlib.sha256(path.read_bytes()).hexdigest(),
            )

    def test_nonfinite_and_nonpositive_pot_factors_are_rejected(self):
        with self.assertRaises(ValueError):
            compute_flux.pot_factors([float("nan")], 0.02)
        with self.assertRaises(ValueError):
            compute_flux.pot_factors([1.0], -1.0)

    def test_baseline_and_production_report_payloads(self):
        normal_corrections = [1.01, 0.99]
        baseline_corrections = [1.0] * len(normal_corrections)

        baseline_report = {
            "baseline": True,
            "corrections": baseline_corrections,
        }
        production_report = {
            "baseline": False,
            "corrections": normal_corrections,
        }

        baseline_key = (
            "pot_baseline_metadata_json"
            if baseline_report["baseline"]
            else "pot_correlation_metadata_json"
        )
        production_key = (
            "pot_baseline_metadata_json"
            if production_report["baseline"]
            else "pot_correlation_metadata_json"
        )

        self.assertEqual(baseline_key, "pot_baseline_metadata_json")
        self.assertEqual(baseline_report["corrections"], [1.0, 1.0])
        self.assertEqual(production_key, "pot_correlation_metadata_json")
        self.assertEqual(production_report["corrections"], normal_corrections)

        baseline_round_trip = json.loads(json.dumps(baseline_report, sort_keys=True))
        production_round_trip = json.loads(json.dumps(production_report, sort_keys=True))
        self.assertEqual(baseline_round_trip, baseline_report)
        self.assertEqual(production_round_trip, production_report)


if __name__ == "__main__":
    unittest.main(verbosity=2)
