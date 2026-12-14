import csv
import hashlib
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

    def test_read_pulls_requires_complete_sequential_universes(self):
        with tempfile.TemporaryDirectory() as directory:
            path = self.write_pulls(directory, "pulls.csv", "POT", [0.0, 1.0])
            self.assertEqual(compute_flux.read_pulls(path, "POT", 2), [0.0, 1.0])

            with self.assertRaises(ValueError):
                compute_flux.read_pulls(path, "POT", 3)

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


if __name__ == "__main__":
    unittest.main(verbosity=2)
