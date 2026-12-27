"""Round-trip one set of fixtures through both readers, including damaged files."""

from array import array
from binascii import crc32
from io import StringIO
import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest

from sumauma import align
from sumauma.store import Store, write_store


C_READER = None
INFO = {"model": "toy", "layer": 2, "source": "synthetic \u2014 test"}
FIRST = ("zeta", "Mc", [[-2.5, 0, 1], [0, 3, 0]], "ad")


class TestStore(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name, "features.sma")
        f32 = memoryview(array("f", [1, 2, 1.5])).cast("B").cast("f", (1, 3))
        records = [FIRST, ("beta", "T", f32, None), ("long", "A" * 701, [[0, 0, -1.25]] * 701, "c" * 701)]
        write_store(self.path, iter(records), INFO)

    def check_c(self, mode):
        if C_READER:
            subprocess.run([C_READER, mode, self.path], check=True)

    def test_roundtrip(self):
        self.check_c("ok")
        with Store(self.path) as store:
            self.assertEqual(list(store), ["zeta", "beta", "long"])
            self.assertEqual(store.metadata, INFO)
            self.assertEqual(store.dimensions, 3)
            self.assertIn("beta", store)
            self.assertIsNone(store["beta"].three_di)
            with self.assertRaises(KeyError):
                store["missing"]
            with self.assertRaises(ValueError):
                store.write_fasta(StringIO(), three_di=True)
            a = store["zeta"]
            self.assertEqual((a.sequence, a.vectors.tolist(), a.three_di), FIRST[1:])
            self.assertTrue(a.vectors.readonly)
        with self.assertRaises(ValueError):
            store["zeta"]
        self.assertAlmostEqual(align("Mc", "Mc", embeddings=(a.vectors, a.vectors)).score, 2)

    def test_fasta_and_copy(self):
        copy = self.path.with_name("copy.sma")
        with Store(self.path) as src:
            write_store(copy, [("sample", *src["zeta"])], src.metadata)
        with Store(copy) as store:
            out = StringIO()
            store.write_fasta(out)
            store.write_fasta(out, three_di=True)
            self.assertEqual(out.getvalue(), ">sample\nMc\n>sample\nad\n")

    @unittest.skipUnless(os.environ.get("SUMAUMA_CLI"), "CLI not built")
    def test_cli_store(self):
        # Identical labels would favour 0,1 under the letter-only tie rule.
        x = [[1, 0], [0, 1]]
        y = [[-1, 0], [0, -1]]
        write_store(self.path, [("q'", "AA", x, None), ("t", "AA", y, None), ("u", "AA", x, None)], INFO)
        cli = os.environ["SUMAUMA_CLI"]
        msa = subprocess.run([cli, "greedy", "--store", self.path], capture_output=True, text=True, check=True)
        self.assertEqual(msa.stdout, ">q'\nAA\n>t\nAA\n>u\nAA\n")
        self.assertEqual(msa.stderr, "('t',('q''','u'));\n")
        peaks = subprocess.run([cli, "peaks", self.path, "q'", "u"], capture_output=True, text=True, check=True)
        header, best, *_ = peaks.stdout.splitlines()
        self.assertEqual(header, "lag\toverlap\tcosine_sum\tscore")
        lag, overlap, total, score = best.split("\t")
        self.assertEqual((lag, overlap), ("0", "2"))
        self.assertAlmostEqual(float(total), 2)
        self.assertAlmostEqual(float(score), 2 ** 0.5)

    def test_failed_write_preserves_file(self):
        original = self.path.read_bytes()
        for record in [FIRST, (" ", "A", [[1, 1, 1]], None), ("b", "-", [[1, 1, 1]], None),
                       ("b", "A", [[1, 1, 1]], "xy"), ("b", "A", [[1]], None),
                       ("b", "A", [[1, 1, 1e100]], None), ("b", "A", [[0, 0, 0]], None),
                       ("b", "A", [[0, 1, float("nan")]], None), ("b", "AC", [[1], [2, 3]], None)]:
            with self.assertRaises((ValueError, OverflowError)):
                write_store(self.path, [FIRST, record], INFO)
            self.assertEqual(self.path.read_bytes(), original)
        with self.assertRaises(ValueError):
            write_store(self.path, [], INFO)

    def test_malformed_index(self):
        data = self.path.read_bytes()
        offset = struct.unpack_from("<Q", data, 20)[0]
        start = 32 + struct.unpack_from("<I", data, 16)[0]
        for sample in [data[:30], data[:-1], data + b"\0", data[:32] + b"X" + data[33:]]:
            self.path.write_bytes(sample)
            with self.assertRaises(ValueError):
                Store(self.path)
            self.check_c("index")
        # Recompute the directory CRC to isolate bounds, flags and duplicate ID checks.
        for at, patch in [(offset + 2, b"\2"), (offset + 4, b"\xff" * 4), (offset + 12, b"beta")]:
            damaged = bytearray(data)
            damaged[at:at + len(patch)] = patch
            check = crc32(damaged[:28] + damaged[32:start] + damaged[offset:])
            struct.pack_into("<I", damaged, 28, check)
            self.path.write_bytes(damaged)
            with self.assertRaises(ValueError):
                Store(self.path)
            self.check_c("index")

    def test_payload_corruption_is_local(self):
        data = bytearray(self.path.read_bytes())
        start = 32 + struct.unpack_from("<I", data, 16)[0]
        data[start] = ord("Q")
        self.path.write_bytes(data)
        with Store(self.path) as store:
            self.assertEqual(store["beta"].sequence, "T")
            with self.assertRaisesRegex(ValueError, "checksum"):
                store["zeta"]
        self.check_c("record")


if __name__ == "__main__":
    if len(sys.argv) > 1 and Path(sys.argv[1]).is_file():
        C_READER = sys.argv.pop(1)
    unittest.main()
