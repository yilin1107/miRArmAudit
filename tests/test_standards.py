"""Offline standards checks built from artificial labels and counts."""

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
with mock.patch.object(sys, "path", [str(ROOT / "armcheck"), *sys.path]):
    import mra_standards as standards


def annotations():
    # Made-up tags, four distinct strings, two nominal ratios.
    lines = ["ratio.seqID\tnew.seqID\tsequence\tratio.A\tratio.B"]
    for pair, base in [("one", "A"), ("two", "G")]:
        for arm, tail in [("5p", "T"), ("3p", "C")]:
            tag = (base + tail) * 4
            target = "2x" if (pair, arm) == ("one", "5p") else "1x"
            lines.append(f"{pair}-{arm}\t{pair}{arm}\t{tag}\t{target}\t1x")
    return "\n".join(lines).encode()


class StandardChecks(unittest.TestCase):
    def test_pooling_lanes_and_filtering_low_counts(self):
        data, meta = {}, []
        # The first two lanes belong to one library. Each lane alone fails the cutoff.
        for i, (pool, x, y, z) in enumerate(
            [("SynthA", 10, 5, 8), ("SynthA", 10, 5, 8), ("SynthB", 10, 10, 9)]
        ):
            path = f"data/lane{i}"
            data[path] = f"{x} one5p\n{y} one3p\n{z} two5p\n10 two3p\n".encode()
            meta.append(
                {
                    "Lab": "X",
                    "lib.method.detail": "K",
                    "pool.ID": pool,
                    "replicate": "a",
                    "file.path": "./" + path,
                }
            )
        cells = standards.libraries(data, meta)
        self.assertEqual(len(cells["X", "K"]), 2)
        targets, truth = standards.references(annotations())
        self.assertEqual(truth, {"one": 1.0, "two": 0.0})
        # log2(20 / 10) minus log2(10 / 10) exactly equals the expected contrast.
        self.assertEqual(standards.estimate(cells, targets, truth), {("X", "K"): {"one": 0.0}})

    def test_shared_sets_and_error_precision(self):
        values = {
            ("X", "K"): {"one": 0.1, "two": 0.2, "extra": 0.8},
            ("Y", "K"): {"one": 0.25, "two": 0.25},
            ("Y", "L"): {"two": 0.0},
        }
        subset = [("X", "K"), ("Y", "K")]
        coverage, errors, shared, checksum = standards.summarize(values, subset)
        self.assertEqual(coverage, [("X", "K", 3), ("Y", "K", 2), ("Y", "L", 1)])
        self.assertEqual(shared, 1)
        self.assertEqual(errors, [("X", "K", 2, "0.1500000"), ("Y", "K", 2, "0.2500000")])
        self.assertEqual(standards.summarize(values, subset[::-1])[-1], checksum)
        values["Y", "K"]["one"] += 0.01
        self.assertNotEqual(standards.summarize(values, subset)[-1], checksum)
        with tempfile.TemporaryDirectory() as tmp:
            svg = Path(tmp) / "plot.svg"
            standards.chart(svg, coverage, errors, 3, shared)
            plot = ET.parse(svg)
            self.assertEqual(len(plot.findall(".//{*}circle")), 2)
            self.assertEqual(len(plot.findall(".//{*}rect")), 4)

    def test_rejects_edited_metadata_without_network(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            metadata = folder / standards.METADATA
            metadata.parent.mkdir()
            metadata.write_bytes(b"changed")
            with mock.patch.object(standards.urllib.request, "urlopen") as request:
                with self.assertRaisesRegex(ValueError, "Metadata checksum"):
                    standards.run(folder / "output", folder)
                request.assert_not_called()
            self.assertFalse((folder / "output").exists())

    def test_rejects_existing_output_before_download(self):
        with (
            tempfile.TemporaryDirectory() as tmp,
            mock.patch.object(standards.urllib.request, "urlopen") as request,
        ):
            with self.assertRaisesRegex(ValueError, "new output directory"):
                standards.run(Path(tmp))
            request.assert_not_called()

    def test_rejects_unsafe_paths(self):
        for path in ["../file", "data/../file", "data/C:/file", "data/\\file"]:
            with self.assertRaisesRegex(ValueError, "Invalid upstream path"):
                standards.read_source(path, Path("."))

    def test_cli_version(self):
        response = subprocess.check_output(
            [sys.executable, "-B", str(ROOT / "armcheck/mra_standards.py"), "--version"],
            text=True,
        )
        self.assertEqual(response.strip(), standards.VERSION)


if __name__ == "__main__":
    unittest.main()
