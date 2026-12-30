"""Check verified-cache behaviour without network or benchmark dependencies."""
import importlib.util
import io
import json
from hashlib import sha256
from pathlib import Path
import tempfile
import subprocess
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('benchmark_datasets', ROOT/'benchmarks/datasets.py')
data = importlib.util.module_from_spec(spec)
spec.loader.exec_module(data)
spec = importlib.util.spec_from_file_location('release_metadata', ROOT/'cmake/release.py')
release = importlib.util.module_from_spec(spec)
spec.loader.exec_module(release)


class BenchmarkDataTests(unittest.TestCase):
    def test_download_cache_and_failure(self):
        payload = b'ACGT\n' * 300000
        entry = dict(kind='download', url='https://example.invalid/input', size=len(payload),
                     sha256=sha256(payload).hexdigest(), licence='test', role='test')
        with tempfile.TemporaryDirectory() as directory, patch.object(data, 'catalogue', return_value={'test':entry}):
            path = Path(directory)/'cache/input'
            with patch.object(data, 'urlopen', return_value=io.BytesIO(payload)):
                data.fetch('test',path)
            self.assertEqual(data.fingerprint(path)['size'],len(payload))
            with patch.object(data, 'urlopen', side_effect=AssertionError('offline cache must not download')):
                data.fetch('test',path,download=False)
            source = json.loads(path.with_name('input.provenance.json').read_text())
            self.assertEqual(source['source']['url'],entry['url'])
            path.write_bytes(b'corrupt')
            with self.assertRaises(ValueError):
                data.fetch('test',path)
            self.assertEqual(path.read_bytes(),b'corrupt')
            path.unlink()
            with patch.object(data, 'urlopen', return_value=io.BytesIO(b'wrong')):
                with self.assertRaises(ValueError):
                    data.fetch('test',path)
            self.assertFalse(path.exists())
            self.assertEqual([p.name for p in path.parent.iterdir()],['input.provenance.json'])
            with self.assertRaises(FileNotFoundError):
                data.fetch('test',path,download=False)

    def test_catalogue(self):
        for key, entry in data.catalogue().items():
            with self.subTest(dataset=key):
                self.assertTrue(entry['role'])
                self.assertTrue(entry['licence'])
                self.assertTrue(entry['citation'])
                if entry['kind']=='download':
                    self.assertTrue(entry['url'].startswith('https://'))
                    self.assertRegex(entry['sha256'],r'^[0-9a-f]{64}$')
                    self.assertTrue(entry['revision'])

    def test_runner_records_failed_workflow(self):
        # A tiny stand-in isolates runner behaviour from scientific runtimes.
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            scripts=root/'benchmarks'
            scripts.mkdir()
            for name in ('run.py','datasets.py','datasets.json'):
                (scripts/name).write_bytes((ROOT/'benchmarks'/name).read_bytes())
            (scripts/'simulator.py').write_text('import sys; print("controlled failure"); sys.exit(3)\n')
            result=subprocess.run([sys.executable,str(scripts/'run.py'),'simulator',str(root/'result'),'--'],
                                  capture_output=True,text=True)
            self.assertEqual(result.returncode,3,result.stderr)
            report=json.loads((root/'result/run.json').read_text())
            self.assertEqual(report['returncode'],3)
            self.assertIn('controlled failure',(root/'result/stdout.log').read_text())
            self.assertEqual(report['script'],data.fingerprint(scripts/'simulator.py'))
            again=subprocess.run([sys.executable,str(scripts/'run.py'),'simulator',str(root/'result')],
                                 capture_output=True,text=True)
            self.assertNotEqual(again.returncode,0)
            self.assertEqual(json.loads((root/'result/run.json').read_text()),report)

    def test_release_synchronisation(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory)
            (root/'CMakeLists.txt').write_text('project(sumauma VERSION 1.2.3 LANGUAGES C)\n')
            citation=root/'CITATION.cff'
            citation.write_text('title: Test\nversion: 1.2.2\ndate-released: 2020-01-01\nauthors: []\n')
            with self.assertRaises(ValueError):
                release.citation_metadata(root)
            release.citation_metadata(root,write=True)
            self.assertNotIn('date-released',citation.read_text())
            self.assertIn('title: Test',citation.read_text())
            release.citation_metadata(root,write=True,released='2026-12-30',tag='v1.2.3')
            self.assertEqual(release.citation_metadata(root),'1.2.3')
            with self.assertRaises(ValueError):
                release.citation_metadata(root,tag='v1.2.2')
            with self.assertRaises(ValueError):
                release.citation_metadata(root,released='2026-02-30')


if __name__=='__main__':
    unittest.main()
