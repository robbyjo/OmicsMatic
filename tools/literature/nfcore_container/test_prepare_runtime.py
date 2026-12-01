"""Input, scope and refusal controls for the exact original nf-core provider kit."""
import argparse
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[3]
SOURCE = ROOT / 'src/main/resources/org/jlinalg/omics/nfcore-container-setup/prepare_runtime.py'
spec = importlib.util.spec_from_file_location('nfcore_provider', SOURCE)
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)


class ProviderTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lock, cls.inventory, cls.metadata = m.load()

    def test_exact_original_inputs_and_complete_inventory(self):
        self.assertEqual(350, len(self.inventory))
        self.assertEqual(163798052, sum(x.get('bytes', 0) for x in self.inventory.values()))
        self.assertEqual(22, len(self.lock['dependencies'])); self.assertEqual(9, len(self.metadata))
        self.assertEqual('1.5.5-1\n', self.lock['version_stdout'])
        self.assertEqual('apptainer-1.5.5-1.x86_64.rpm', self.lock['archive']['name'])
        self.assertFalse(any(x.get('mode', 0) & 0o6000 for x in self.inventory.values()))

    def test_plan_is_readonly_and_lists_complete_cost_and_prerequisites(self):
        value = m.plan(self.lock)
        self.assertEqual(55226080, value['download_bytes'])
        self.assertEqual(350, value['exact_runtime_entries'])
        self.assertEqual(set(m.HELPERS), set(value['helpers']))
        self.assertFalse(value['scientific_analysis_executed']); self.assertFalse(value['image_health_executed'])
        self.assertIn('SKIP3/exit3', value['required_action']); self.assertIn('FAIL2/exit2', value['required_action'])

    def test_actual_standalone_plan_never_installs(self):
        result = subprocess.run([sys.executable, '-B', str(SOURCE), '--plan'], capture_output=True, check=True)
        value = json.loads(result.stdout)
        self.assertEqual('PLAN_ONLY_EXACT_NFCORE_CONTAINER_PROVIDER', value['status'])
        self.assertFalse(value['scientific_analysis_executed']); self.assertEqual(b'', result.stderr)

    def test_missing_offline_artifact_cannot_download_implicitly(self):
        with tempfile.TemporaryDirectory() as tmp:
            with patch.object(m.urllib.request, 'urlopen', side_effect=AssertionError('Network must not run')):
                with self.assertRaises(m.Unavailable): m.artifact(self.lock['archive'], Path(tmp), None, False)
            self.assertEqual([], list(Path(tmp).iterdir()))

    def test_corrupt_cache_never_gets_refreshed(self):
        row = self.lock['archive']
        with tempfile.TemporaryDirectory() as tmp:
            cache = Path(tmp); target = cache / row['sha256']; target.write_bytes(b'bad')
            with patch.object(m.urllib.request, 'urlopen', side_effect=AssertionError('No repair download')):
                with self.assertRaises(ValueError): m.artifact(row, cache, None, True)
            self.assertEqual(b'bad', target.read_bytes()); self.assertEqual(1, len(list(cache.iterdir())))

    def test_offline_source_is_used_without_mutation_or_copy(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp); cache = base / 'cache'; cache.mkdir(); archive = base / 'archive'; archive.mkdir()
            original = archive / 'selected.rpm'; original.write_bytes(b'original')
            row = dict(name=original.name, url='https://example.invalid/selected.rpm', **m.pin(original))
            with patch.object(m.urllib.request, 'urlopen', side_effect=AssertionError('No network')):
                self.assertEqual(original, m.artifact(row, cache, archive, False))
            self.assertEqual(b'original', original.read_bytes()); self.assertEqual([], list(cache.iterdir()))

    def test_oversized_download_is_retained_but_never_admitted(self):
        class Response(io.BytesIO):
            status = 200
        with tempfile.TemporaryDirectory() as tmp:
            row = dict(name='a.rpm', url='https://example.invalid/a.rpm', bytes=1, sha256=hashlib.sha256(b'a').hexdigest())
            with patch.object(m.urllib.request, 'urlopen', return_value=Response(b'aa')):
                with self.assertRaises(ValueError): m.artifact(row, Path(tmp), None, True)
            self.assertFalse((Path(tmp) / row['sha256']).exists())
            self.assertTrue((Path(tmp) / (row['sha256'] + '.part')).exists())

    def test_existing_partial_is_preserved_without_network_retry(self):
        row = self.lock['archive']
        with tempfile.TemporaryDirectory() as tmp:
            partial = Path(tmp) / (row['sha256'] + '.part'); partial.write_bytes(b'partial')
            with patch.object(m.urllib.request, 'urlopen', side_effect=AssertionError('No network')):
                with self.assertRaises(ValueError): m.artifact(row, Path(tmp), None, True)
            self.assertEqual(b'partial', partial.read_bytes())

    def test_every_original_installer_url_is_explicitly_mapped(self):
        for bad in ['https://unlisted.invalid/foo.rpm', 'http://unlisted.invalid/']:
            with tempfile.TemporaryDirectory() as tmp:
                folder = Path(tmp); mapping = folder / 'map.json'; mapping.write_text('{}')
                shim = folder / 'curl.py'; shim.write_text(m.OFFLINE_CURL.replace('PYTHON', sys.executable).replace('MAPPING', repr(str(mapping))))
                result = subprocess.run([sys.executable, '-B', str(shim), '-Ls', bad], capture_output=True)
                self.assertEqual(2, result.returncode); self.assertEqual(b'', result.stdout)
                self.assertIn(b'unpinned URL', result.stderr)

    def test_offline_curl_checks_full_payload_before_publishing_bytes(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp); raw = folder / 'raw'; raw.write_bytes(b'exact')
            mapping = folder / 'map.json'; url = 'https://mirror.invalid/original.rpm'
            mapping.write_text(json.dumps({url: dict(file=str(raw), **m.pin(raw))}))
            shim = folder / 'curl.py'; shim.write_text(m.OFFLINE_CURL.replace('PYTHON', sys.executable).replace('MAPPING', repr(str(mapping))))
            result = subprocess.run([sys.executable, '-B', str(shim), '-Ls', url], capture_output=True)
            self.assertEqual(0, result.returncode); self.assertEqual(b'exact', result.stdout)
            raw.write_bytes(b'changed')
            result = subprocess.run([sys.executable, '-B', str(shim), '-Ls', url], capture_output=True)
            self.assertEqual(2, result.returncode); self.assertEqual(b'', result.stdout)

    def test_paths_for_runtime_and_original_inputs_cannot_overlap(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            for paths in [[base, base], [base, base / 'nested'], [base / 'nested', base]]:
                with self.assertRaises(ValueError): m.disjoint(paths)
            m.disjoint([base / 'a', base / 'b', base / 'c'])

    def test_complete_inventory_rejects_added_and_missing_members(self):
        with tempfile.TemporaryDirectory() as tmp:
            home = Path(tmp); original = home / 'original'; original.write_bytes(b'payload')
            wanted = m.inventory_of(home); self.assertEqual({'original'}, set(wanted))
            extra = home / 'extra'; extra.write_bytes(b'x'); self.assertNotEqual(wanted, m.inventory_of(home))
            extra.unlink(); self.assertEqual(wanted, m.inventory_of(home))
            original.unlink(); self.assertNotEqual(wanted, m.inventory_of(home))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('--out', type=Path, required=True); args = parser.parse_args()
    result = unittest.TextTestRunner(verbosity=2).run(unittest.defaultTestLoader.loadTestsFromTestCase(ProviderTests))
    if not result.wasSuccessful(): sys.exit(1)
    record = dict(status='PASS_EXACT_NFCORE_CONTAINER_PREPARATION_INPUT_AND_REFUSAL_TESTS', tests=result.testsRun,
        failures=0, errors=0, skipped=0, source_files={str(p.relative_to(ROOT)).replace('\\', '/'): m.pin(p) for p in [SOURCE, Path(__file__).resolve()]},
        original_runtime_installed=False, original_namespace_or_image_health_executed=False, new_catalog_family_credit=0, whole_goal_complete=False)
    m.write(args.out, record); print(json.dumps(record))
