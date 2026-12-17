"""Offline checks of the reference builder with invented names and sequences."""

import contextlib
import csv
import gzip
import hashlib
import io
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "armcheck"))
try:
    import mirarmaudit as m
    import mra_references as ref
finally:
    sys.path.pop(0)


def synthetic():
    """Two versioned records, two identical loci and several exclusion cases."""
    mature, precursors, rc, mapping = [], [], [], []

    def products(key, five, three, precursor=None):
        pair = "hsa-toy-" + key
        mature.append(f">{pair}-5p X{key}5\n{five}\n")
        if three:
            mature.append(f">{pair}-3p X{key}3\n{three}\n")
            precursors.append(f">{pair.lower()}-1\n{precursor or five + 'G' + three}\n")

    def candidate(key, five, three):
        for arm, seq in (("5p", five), ("3p*", three)):
            urs = f"toy{len(rc)}"
            rc.append(f">{urs}_9606 test\n{seq}\n")
            mapping.append(f"{urs}\tMIRGENEDB\t{key}_{arm}\t9606\tmiRNA\n")

    a, b = "AU" * 9, "C" * 18
    products("A", a, b)
    candidate("Toy-A-v1", a, b)
    candidate("Toy-A-v2", a + "G", b[1:])
    products("B", "U" * 18, "A" * 18)
    for key in ("Toy-B-1", "Toy-B-2"):
        candidate(key, "U" * 18, "A" * 18)
    products("C", "GA" * 9, "AC" * 9)
    products("D", "UG" * 9, None)
    products("E", "UG" * 9, "CU" * 9, "CU" * 9 + "UG" * 9)
    products("F", "UC" * 9, "CG" * 9)
    candidate("Toy-F-v2", "UC" * 9, "CG" * 9)
    # These two product names differ in case. Do not merge their stems.
    mature.extend([">hsa-toy-L-5p XG5\nUUG\n", ">hsa-toy-l-3p XG3\nUGC\n"])
    return {
        "mature": "".join(mature).encode(),
        "hairpin": "".join(precursors).encode(),
        "rc_fasta": gzip.compress("".join(rc).encode(), mtime=0),
        "rc_table": "".join(mapping).encode(),
    }


def read(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class ReferenceBuilder(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        self.names = self.root / "names.txt"
        self.names.write_text("hsa-toy-A\nhsa-toy-B\n", encoding="utf-8-sig")
        self.local = {}
        self.options = ["--offline"]
        pins = {}
        for key, data in synthetic().items():
            path = self.root / key
            path.write_bytes(data)
            self.local[key] = path
            self.options.extend(["--" + key.replace("_", "-"), str(path)])
            pins[key] = ("https://example.invalid/" + key, hashlib.sha256(data).hexdigest())
        for mock in (patch.dict(ref.SOURCES, pins),
                     patch.object(ref.urllib.request, "urlopen", side_effect=AssertionError)):
            mock.start()
            self.addCleanup(mock.stop)

    def invoke(self, policy, *args):
        out = self.root / policy
        with contextlib.redirect_stdout(io.StringIO()) as screen:
            ref.main([*self.options, "--out", str(out), "--policy", policy, *args])
        info = json.loads((out / "build.json").read_text(encoding="utf-8"))
        self.assertEqual(json.loads(screen.getvalue()), info)
        for f, digest in info["outputs_sha256"].items():
            self.assertEqual(m.sha(out / f), digest)
        return out, info

    def test_panel_and_version_sensitivity(self):
        p, meta = self.invoke("primary", "--names", str(self.names))
        self.assertEqual(meta["MirGeneDB_pairs"], 2)
        self.assertEqual(meta["pairs_with_version_filtering"], 1)
        self.assertEqual(meta["pairs_with_different_sequences_before_filter"], 1)
        rows = read(p / "crosswalk.tsv")
        self.assertEqual(rows[0]["ids"], "Toy-A-v1")
        self.assertEqual(rows[0]["MirGeneDB"], "AT" * 9)
        self.assertEqual(rows[2]["ids"], "Toy-B-1|Toy-B-2")
        self.assertEqual(len(m.reference(p / "panel.tsv")[0]), 8)
        with patch.object(sys, "stdin", io.StringIO(self.names.read_text(encoding="utf-8"))):
            s, info = self.invoke("strict", "--names", "-")
        self.assertEqual(info["status"], {"matched": 1, "conflicting_sequences": 1})
        self.assertEqual(len(m.reference(s / "panel.tsv")[0]), 6)
        self.assertEqual(read(s / "crosswalk.tsv")[0]["MirGeneDB"], "NA")
        self.assertEqual([r["assigned"] for r in read(s / "candidates.tsv")],
                         ["0", "0", "1", "1"])

    def test_all_paired_human_products_and_missing_cases(self):
        out, info = self.invoke("primary", "--all-human")
        self.assertEqual(info["miRBase_pairs"], 5)
        self.assertEqual(info["MirGeneDB_pairs"], 2)
        self.assertEqual(info["status"], {
            "matched": 2, "no_candidate": 1, "no_compatible_precursor": 1,
            "no_primary_candidate": 1,
        })
        self.assertNotIn("hsa-toy-D", {r["pair"] for r in read(out / "panel.tsv")})
        self.assertEqual(len(read(out / "panel.tsv")), 14)

    def test_missing_product_is_explicit(self):
        self.names.write_text("hsa-toy-D\nhsa-toy-Z\nhsa-toy-B\n", encoding="utf-8")
        out, info = self.invoke("primary", "--names", str(self.names))
        self.assertEqual(info["status"], {"matched": 1, "missing_mature_arm": 2})
        self.assertEqual(len(read(out / "crosswalk.tsv")), 6)
        self.assertEqual(len(read(out / "panel.tsv")), 4)

    def test_core_can_read_and_score_generated_panel(self):
        out, _ = self.invoke("primary", "--names", str(self.names))
        data = read(out / "panel.tsv")
        counts = {r["sequence"]: 20 if r["arm"] == "5p" else 10 for r in data}
        m.emit(self.root / "counts.tsv", "sequence count", counts.items())
        manifest = self.root / "manifest.tsv"
        m.emit(manifest, "sample group path", [("toy", "red", "counts.tsv")])
        audit = self.root / "audit"
        subprocess.run([sys.executable, "-B", str(ROOT / "armcheck" / "mirarmaudit.py"),
                        "--panel", str(out / "panel.tsv"), "--manifest", str(manifest),
                        "--out", str(audit)], capture_output=True, check=True)
        ratios = read(audit / "ratios.tsv")
        self.assertEqual(len(ratios), 4)
        self.assertTrue(all(r["status"] == "ok" for r in ratios))
        self.assertEqual({r["rule"] for r in ratios}, {"miRBase", "MirGeneDB"})

    def test_offline_missing_and_incorrect_files(self):
        out = self.root / "panel"
        with self.assertRaisesRegex(ValueError, "all four"):
            ref.build(None, out, "primary", {}, offline=True)
        self.local["mature"].write_bytes(b"invalid")
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            ref.build(None, out, "primary", self.local, offline=True)
        self.assertFalse(out.exists())

    def test_names_and_output_protection(self):
        for names in ("", "hsa-toy-A-5p", "hsa-toy-A\nhsa-toy-A", "hsa-toy-A\tfoo"):
            with self.subTest(names=names), self.assertRaises(ValueError):
                ref.read_names(names)
        with self.assertRaisesRegex(ValueError, "new or empty"):
            ref.build(None, self.root, "primary", self.local, offline=True)
        with self.assertRaisesRegex(ValueError, "No paired"):
            ref.build(["hsa-toy-Z"], self.root / "absent", "primary", self.local,
                      offline=True)
        self.assertTrue((self.root / "absent/decisions.tsv").exists())


if __name__ == "__main__":
    unittest.main()
