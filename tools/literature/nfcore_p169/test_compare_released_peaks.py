"""Verify BED multiset and base-coverage comparisons using released yeast outputs and small boundary cases."""
import gzip
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from zipfile import ZipFile

from compare_released_peaks import COLUMNS, compare_beds, compare_manifest


ROOT = Path(__file__).resolve().parents[3]
BUNDLE = ROOT / "docs/literature/nfcore-atacseq121-development/controls.zip"
CATALOG = ROOT / "docs/literature/nfcore-p169/EGA-DATASETS.json"


class PeakComparisonTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.folder = Path(self.temp.name)

    def test_original_broad_peaks_against_basewise_reference(self):
        with ZipFile(BUNDLE) as archive:
            files = sorted(k for k in archive.namelist() if k.startswith("execution/published-tables/bwa/mergedLibrary/")
                           and k.endswith("_peaks.broadPeak"))
            self.assertGreaterEqual(len(files), 2)
            left, right = self.folder/"left.bed", self.folder/"right.bed"
            left.write_bytes(archive.read(files[0]))
            right.write_bytes(archive.read(files[1]))
        result = compare_beds(left, right, hashlib.sha256(left.read_bytes()).hexdigest())
        masks = []
        for path in (left, right):
            coverage = {}
            for line in path.read_bytes().splitlines():
                chrom, start, end = line.split(b"\t")[:3]
                start, end = int(start), int(end)
                array = coverage.setdefault(chrom, bytearray())
                if len(array) < end:
                    array.extend(bytes(end-len(array)))
                array[start:end] = bytes([1])*(end-start)
            masks.append(coverage)
        expected = sum(sum(x & y for x,y in zip(masks[0][chrom], masks[1][chrom]))
                       for chrom in masks[0].keys() & masks[1].keys())
        self.assertGreater(expected, 0)
        self.assertEqual(result["shared_covered_bases"], expected)
        self.assertEqual(result["original_covered_bases"], sum(sum(v) for v in masks[0].values()))
        self.assertEqual(result["reconstructed_covered_bases"], sum(sum(v) for v in masks[1].values()))

    def test_duplicates_scores_and_compression(self):
        left, right = self.folder/"left.bed.gz", self.folder/"right.bed"
        data = b"chr1\t0\t3\ta\nchr1\t0\t3\ta\nchr1\t3\t5\tb\nchr2\t0\t1\tc\n"
        left.write_bytes(gzip.compress(data))
        right.write_bytes(b"track name=example\n" + data.replace(b"\ta\n", b"\tx\n", 1))
        got = compare_beds(left, right, hashlib.sha256(left.read_bytes()).hexdigest())
        self.assertTrue(got["all_coordinates_match"])
        self.assertFalse(got["all_complete_rows_match"])
        self.assertEqual((got["exact_coordinate_matches"], got["exact_complete_rows"], got["shared_covered_bases"]), (4,3,6))
        right.write_bytes(b"\n".join(reversed(data.splitlines())) + b"\n")
        got = compare_beds(left, right)
        self.assertTrue(got["all_complete_rows_match"])
        self.assertFalse(got["ordered_complete_rows_match"])
        self.assertFalse(got["decompressed_files_byte_identical"])

    def test_release_hash_and_explicit_mapping(self):
        original, new = self.folder/"original.bed", self.folder/"new.bed"
        for path in (original,new):
            path.write_bytes(b"chr1\t5\t10\tpeak1\n")
        catalog = json.loads(CATALOG.read_bytes())
        record = catalog["datasets"]["EGAD50000000296"]
        accession = next(iter(record["bed_files"]))
        pairs = self.folder/"pairs.tsv"
        values = [accession, "SW403", "ATAC", "build1", "build1", original.name, new.name]
        pairs.write_text("\t".join(COLUMNS)+"\n"+"\t".join(values)+"\n")
        with self.assertRaisesRegex(ValueError, "EGA's unencrypted SHA-256"):
            compare_manifest(pairs, catalog, False)
        # Only this in-memory fixture replaces an EGA identity. The command always uses the published catalog.
        record["bed_files"][accession] = {"unencrypted_sha256": hashlib.sha256(original.read_bytes()).hexdigest(),
                                         "bytes": original.stat().st_size}
        self.assertEqual(compare_manifest(pairs, catalog, False)["status"], "PASS")
        with self.assertRaisesRegex(ValueError, "1 of 44"):
            compare_manifest(pairs, catalog, True)
        values[4] = "another-build"
        pairs.write_text("\t".join(COLUMNS)+"\n"+"\t".join(values)+"\n")
        with self.assertRaisesRegex(ValueError, "different reference assemblies"):
            compare_manifest(pairs, catalog, False)


if __name__ == "__main__":
    unittest.main()
