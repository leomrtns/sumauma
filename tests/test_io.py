"""No downloads, external executables or model runtimes are needed."""

from hashlib import sha256
import json
from pathlib import Path
import runpy
import sys
import tempfile
import unittest
from unittest.mock import patch

from sumauma import io


class StructuralIO(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.aa = self.root / "in_aa.fa"
        self.ss = self.root / "in_3di.fa"
        self.aa.write_text(">one_A long name\nMK\nA\n>two\nIX\n")
        self.ss.write_text(">two\nDx\n>one_A\nacv\n")

    def test_tracks(self):
        rows = io.read_paired(self.aa, self.ss)
        self.assertEqual(list(rows), ["one_A", "two"])
        self.assertEqual(rows["one_A"], io.Tracks("MKA", "acv"))
        for invalid in ("", ">two\nDx", ">one_A\nacv\n>another\nDx", ">one_A\nacv\n>two\nDx\n>third\nV",
                        ">two\nDx\n>two\nDx", ">two\nDx\n>one_A\nac", ">two\nDx\n>one_A\nabc",
                        ">two\nDx\n>one_A\na-v"):
            self.ss.write_text(invalid)
            with self.subTest(states=invalid), self.assertRaises(ValueError):
                io.read_paired(self.aa, self.ss)

    def test_gap_masks(self):
        for invalid in ("D-x", "Dxx", "D-", "--"):
            self.ss.write_text(f">one_A\nacv\n>two\n{invalid}\n")
            with self.subTest(states=invalid), self.assertRaises(ValueError):
                io.read_paired(self.aa, self.ss, aligned=True)

    def test_guide(self):
        original = io.read_paired(self.aa, self.ss)
        self.aa.write_text(">one_A\nMKA\n>two\nI-X")
        self.ss.write_text(">two\nD-x\n>one_A\nACV")
        guide = self.root / "in.nw"
        text = "('one_A':0.1,two);\n"
        guide.write_text(text)
        try:
            rows, tree = io.read_foldmason(self.root / "in", source=original)
        except NotImplementedError:
            self.skipTest("Curupixa Newick component omitted")
        self.assertEqual(tree, text)
        self.assertEqual(rows["two"], ("I-X", "D-x"))
        altered = dict(original, two=io.Tracks("IX", "ay"))
        with self.assertRaises(ValueError):
            io.read_foldmason(self.root / "in", source=altered)
        for invalid in ("(two,two);", "(two,three);", "(two,one_A,three);", "(missing;"):
            guide.write_text(invalid)
            with self.subTest(tree=invalid), self.assertRaises(ValueError):
                io.read_foldmason(self.root / "in")

    def test_foldseek_intervals(self):
        src = io.read_paired(self.aa, self.ss)
        path = self.root / "result.tsv"
        fields = "one_A two 2 3 1 2 K-A IX- c-v Dx-".split()
        path.write_text("\t".join(fields))
        actual, = io.read_foldseek(path, queries=src, targets=src)
        self.assertEqual(actual, (io.Segment("one_A", 1, 3, "K-A", "c-v"),
                                  io.Segment("two", 0, 2, "IX-", "Dx-")))
        for idx, bad in ((0, "absent"), (2, "0"), (3, "4"), (4, "x"), (6, "M-A"),
                         (7, "IX"), (8, "cV-"), (9, "Dy-")):
            wrong = fields.copy()
            wrong[idx] = bad
            path.write_text("\t".join(wrong))
            with self.subTest(fields=wrong), self.assertRaises(ValueError):
                list(io.read_foldseek(path, queries=src, targets=src))
        path.write_text("\t".join(fields[:6] + ["KA-", "IX-", "cv-", "Dx-"]))
        with self.assertRaisesRegex(ValueError, "double gap"):
            list(io.read_foldseek(path))

    def test_explicit_download(self):
        def simulate(tool, command, *options, **kwargs):
            if command == "version":
                return "abcdef\n"
            if options == ("--tsv", "1"):
                return "PDB\tAminoacid\ttrue\thttps://www.rcsb.org\n"
            self.assertEqual(options[0], "PDB")
            self.assertEqual(options[3:], ("--threads", "1"))
            Path(options[1]).write_bytes(b"test")
        target = self.root / "foldseek data"
        with patch.object(io, "_run", side_effect=simulate):
            for name, licence in (("PDB", ""), ("unlisted", "example")):
                with self.assertRaises(ValueError):
                    io.fetch_database(name, target, licence=licence)
            self.assertFalse(target.exists())
            db = io.fetch_database("PDB", target, licence="test terms")
            self.assertEqual(db, target / "db")
            info = json.loads((target / "manifest.json").read_text())
            self.assertEqual(info["source"], "https://www.rcsb.org")
            self.assertEqual(info["licence"], "test terms")
            self.assertEqual(info["sha256"], {"db": sha256(b"test").hexdigest()})
            with self.assertRaises(FileExistsError):
                io.fetch_database("PDB", target, licence="test terms")
            pin = target / "manifest.json"
            io.fetch_database("PDB", self.root / "copy", licence="test terms", expected=pin)
            with self.assertRaisesRegex(ValueError, "licence"):
                io.fetch_database("PDB", self.root / "changed", licence="other", expected=pin)
            info["sha256"]["db"] = "0" * 64
            pin.write_text(json.dumps(info))
            with self.assertRaisesRegex(ValueError, "SHA-256"):
                io.fetch_database("PDB", self.root / "mismatch", licence="test terms", expected=pin)

    def test_external_prediction(self):
        def simulate(tool, command, *options, **kwargs):
            if command == "createdb" and options == ("-h",):
                return "--modernprost-model --prostt5-model"
            if command == "version":
                return "test version"
            if command == "convert2fasta":
                out = options[1]
                out.write_bytes((self.aa if out.name.endswith("_aa.fa") else self.ss).read_bytes())
        weights = self.root / "model.gguf"
        weights.write_bytes(b"model")
        for model in ("ProstT5", "ModernProst"):
            target = self.root / model
            with patch.object(io, "_run", side_effect=simulate) as run:
                rows = io.foldseek_tracks(self.aa, target, model=model, weights=weights)
            self.assertEqual(rows, io.read_paired(self.aa, self.ss))
            commands = [call.args for call in run.call_args_list]
            self.assertEqual(commands[2][-2:], ("--" + model.lower() + "-model", weights.resolve()))
            self.assertEqual(any(c[1] == "profile2consensus" for c in commands), model == "ModernProst")
            self.assertEqual(json.loads((target / "manifest.json").read_text())["model"], model)


class RamanIO(unittest.TestCase):
    def test_spectral_axis_and_lag(self):
        try:
            import h5py
            import numpy as np
        except ImportError:
            self.skipTest("optional Raman dependencies unavailable")
        script = Path(__file__).resolve().parents[1] / "benchmarks" / "raman.py"
        with patch.object(sys, "path", [str(script.parent), *sys.path]):
            example = runpy.run_path(str(script))
        ref = np.zeros(100)
        ref[30:33] = [1, 2, 1]
        for shift in (-3, 0, 4):
            lag, score = example["register"](ref, np.roll(ref, shift))
            self.assertEqual(lag, shift)
            self.assertAlmostEqual(score, 1)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / example["catalogue"]()["raman-points"]["filename"]
            with h5py.File(path, "w") as f:
                groups = f.create_group("MEASUREMENTS")
                for i in range(12):
                    m = groups.create_group(str(i))
                    m.attrs.update(TYPE=np.bytes_("RamanSpectrum"), Timestamp=12-i,
                                   XUnits=np.bytes_("cm-1"), XIncrement=2.0, XStart=100.0)
                    m.create_dataset("DATA", data=np.full(2000, i))
            axis, points = example["acquire"](path, False)
            self.assertEqual((axis[0], axis[-1]), (900, 1100))
            self.assertEqual(points[:, 0].tolist(), list(reversed(range(12))))
            with h5py.File(path, "a") as f:
                f["MEASUREMENTS/0"].attrs["XIncrement"] = 3.0
            with self.assertRaisesRegex(ValueError, "inconsistent"):
                example["acquire"](path, False)
            with self.assertRaisesRegex(ValueError, "unexpected bytes"):
                example["dataset"](Path(folder), False, False)


if __name__ == "__main__":
    unittest.main()
