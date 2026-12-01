"""Archive-boundary and prerequisite/refusal tests; no original-runtime credit."""
import hashlib
import contextlib
import importlib.util
import io
import json
from pathlib import Path
import tarfile
import tempfile
import unittest
from unittest.mock import patch

SPEC = importlib.util.spec_from_file_location('bolt_prepare', Path(__file__).with_name('prepare_reference_runtime.py'))
PREP = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(PREP)


class RuntimePreparationTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.diagnostics = io.StringIO()
        self.stderr = contextlib.redirect_stderr(self.diagnostics)
        self.stderr.__enter__()
        self.addCleanup(self.stderr.__exit__, None, None, None)
        self.root = Path(self.temp.name).resolve()

    def test_original_comma_banner_and_complete_edition_boundary(self):
        self.assertTrue(PREP.correct_banner('| BOLT-LMM, v2.1 /_ / |', '2.1'))
        self.assertTrue(PREP.correct_banner('| BOLT-LMM, v2.3.4 /_ / |', '2.3.4'))
        self.assertFalse(PREP.correct_banner('BOLT-LMM, v2.1.1', '2.1'))
        self.assertFalse(PREP.correct_banner('BOLT-LMM, v2.3.4', '2.1'))

    def archive(self, names):
        path = self.root / 'input.tar.gz'
        with tarfile.open(path, 'w:gz') as archive:
            for name, kind, raw in names:
                info = tarfile.TarInfo(name)
                info.type = kind
                if kind == tarfile.REGTYPE:
                    info.size = len(raw)
                    archive.addfile(info, io.BytesIO(raw))
                else:
                    info.linkname = 'outside'
                    archive.addfile(info)
        return path, dict(PREP.pin(path), root='BOLT-LMM_v2.1')

    def test_only_locked_files_extracted_and_whole_archive_checked(self):
        path, spec = self.archive([('BOLT-LMM_v2.1/bolt', tarfile.REGTYPE, b'locked'),
            ('BOLT-LMM_v2.1/example/private.fam', tarfile.REGTYPE, b'not requested')])
        out = self.root / 'runtime'
        out.mkdir()
        wanted = dict(bytes=6, sha256=hashlib.sha256(b'locked').hexdigest())
        self.assertEqual({'bolt': wanted}, PREP.extract(path, spec, {'bolt': wanted}, out))
        self.assertEqual([out / 'bolt'], list(out.rglob('*')))
        path.write_bytes(path.read_bytes() + b'x')
        with self.assertRaisesRegex(ValueError, 'Full local archive fingerprint'):
            PREP.extract(path, spec, {}, out)

    def test_member_content_and_missing_dependency_refused(self):
        path, spec = self.archive([('BOLT-LMM_v2.1/bolt', tarfile.REGTYPE, b'locked')])
        out = self.root / 'runtime'
        out.mkdir()
        with self.assertRaisesRegex(ValueError, 'content differs'):
            PREP.extract(path, spec, {'bolt': dict(bytes=6, sha256='0' * 64)}, out)
        with self.assertRaisesRegex(ValueError, 'Missing locked'):
            PREP.extract(path, spec, {'license.txt': dict(bytes=0, sha256='0' * 64)}, out)

    def test_unsafe_unselected_members_also_refused(self):
        for number, name in enumerate(['../outside', '/outside', 'BOLT-LMM_v2.1/../outside',
                'BOLT-LMM_v2.1//outside', 'BOLT-LMM_v2.1/./outside', 'BOLT-LMM_v2.1/back\\slash',
                'BOLT-LMM_v2.1/line\nbreak', 'other/bolt']):
            with self.subTest(name=name):
                path, spec = self.archive([(name, tarfile.REGTYPE, b'bad')])
                out = self.root / ('out' + str(number))
                out.mkdir()
                with self.assertRaises(ValueError):
                    PREP.extract(path, spec, {}, out)
        self.assertFalse((self.root / 'outside').exists())

    def test_links_and_duplicate_members_refused(self):
        for number, rows in enumerate([
                [('BOLT-LMM_v2.1/link', tarfile.SYMTYPE, b'')],
                [('BOLT-LMM_v2.1/link', tarfile.LNKTYPE, b'')],
                [('BOLT-LMM_v2.1/bolt', tarfile.REGTYPE, b'a'), ('BOLT-LMM_v2.1/bolt', tarfile.REGTYPE, b'a')]]):
            path, spec = self.archive(rows)
            out = self.root / ('out' + str(number))
            out.mkdir()
            with self.assertRaises(ValueError):
                PREP.extract(path, spec, {}, out)

    def test_noncommercial_acknowledgement_and_windows_skip_before_download(self):
        for number, args in enumerate([['--edition', '2.1'], ['--edition', '2.1', '--academic-noncommercial'], ['--edition', '2.3.4']]):
            out = self.root / ('skip' + str(number))
            with patch.object(PREP.platform, 'system', return_value='Windows'), patch.object(PREP, 'fetch') as download, patch.object(PREP.subprocess, 'run') as execute:
                self.assertEqual(3, PREP.main(args + ['--out', str(out)]))
            download.assert_not_called()
            execute.assert_not_called()
            self.assertEqual('SKIP3', json.loads((out / 'FAILURE.json').read_bytes())['status'])
            self.assertFalse((out / 'READY.json').exists())
            self.assertIn('skip dependent', (out / 'WARNINGS.md').read_text())

    def test_arm_host_skip_and_existing_output_preserved(self):
        out = self.root / 'output'
        with patch.object(PREP.platform, 'system', return_value='Linux'), patch.object(PREP.platform, 'machine', return_value='aarch64'), patch.object(PREP, 'fetch') as download:
            self.assertEqual(3, PREP.main(['--edition', '2.3.4', '--out', str(out)]))
        download.assert_not_called()
        before = {p.name: p.read_bytes() for p in out.iterdir()}
        self.assertEqual(2, PREP.main(['--edition', '2.3.4', '--out', str(out)]))
        self.assertEqual(before, {p.name: p.read_bytes() for p in out.iterdir()})

    def test_unsupported_source_provider_edition_is_explicit_skip(self):
        out = self.root / 'source21'
        with patch.object(PREP, 'fetch') as download, patch.object(PREP, 'source_build') as build:
            self.assertEqual(3, PREP.main(['--edition', '2.1', '--provider', 'gnu-openblas-source', '--out', str(out)]))
        download.assert_not_called()
        build.assert_not_called()
        self.assertEqual('SKIP3', json.loads((out / 'FAILURE.json').read_bytes())['status'])

    def test_missing_source_toolchain_never_triggers_implicit_install(self):
        with patch.object(PREP.shutil, 'which', return_value=None), patch.object(PREP.subprocess, 'run') as execute:
            with self.assertRaisesRegex(PREP.Unavailable, 'separately installed'):
                PREP.source_build(None, None, None, self.root)
        execute.assert_not_called()


if __name__ == '__main__':
    unittest.main()
