"""The release writer cannot modify another modality, including by changing IDs."""
import importlib.util
from pathlib import Path
import sqlite3
import unittest
import tempfile
import json
from unittest.mock import patch

PATH = Path(__file__).parents[1]/'altanalyze3/components/rna2lipid/cluster_refresh_20261126/build_release.py'
spec = importlib.util.spec_from_file_location('lipid_database_release', PATH)
release = importlib.util.module_from_spec(spec)
spec.loader.exec_module(release)


class DatabaseWriteBoundary(unittest.TestCase):
    def test_pending_scientific_review_blocks_activation_before_any_write(self):
        spec=importlib.util.spec_from_file_location('lipid_activation_hold',PATH.with_name('activate_release.py'))
        activation=importlib.util.module_from_spec(spec);spec.loader.exec_module(activation)
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);stage=root/'stage';stage.mkdir()
            (root/'ACTIVATION_HOLD.json').write_text(json.dumps({'status':'pending_diagnosis'}))
            with self.assertRaisesRegex(ValueError,'held for unresolved scientific review'):
                activation.activate('local',stage,None)
            self.assertEqual(list(stage.iterdir()),[])

    def test_other_modalities_cannot_be_written_or_reclassified(self):
        db = sqlite3.connect(':memory:')
        db.execute('CREATE TABLE differential(feature_id INTEGER, value REAL)')
        db.executemany('INSERT INTO differential VALUES (?,?)', [(1, 2.), (2, 3.)])
        release.install_write_guards(db, '1')
        for sql in ['DELETE FROM differential WHERE feature_id=2',
                    'UPDATE differential SET value=4 WHERE feature_id=2',
                    'INSERT INTO differential VALUES (2,4)',
                    'UPDATE differential SET feature_id=2 WHERE feature_id=1',
                    'UPDATE differential SET feature_id=1 WHERE feature_id=2']:
            with self.subTest(sql=sql), self.assertRaisesRegex(sqlite3.IntegrityError, 'Non-lipid'):
                db.execute(sql)
        self.assertEqual(db.execute('SELECT * FROM differential').fetchall(), [(1,2.), (2,3.)])
        db.execute('UPDATE differential SET value=5 WHERE feature_id=1')
        db.execute('DELETE FROM differential WHERE feature_id=1')
        db.execute('INSERT INTO differential VALUES (1,6)')
        self.assertEqual(db.execute('SELECT value FROM differential WHERE feature_id=2').fetchone(), (3.,))
        db.close()

    def test_failed_activation_restores_original_files_and_staged_payload(self):
        spec = importlib.util.spec_from_file_location('lipid_activation', PATH.with_name('activate_release.py'))
        activation = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(activation)
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder);stage=root/'stage';backend=root/'backend';molecule=root/'molecule';pb=root/'pb'
            stage.mkdir();backend.mkdir();molecule.mkdir();pb.mkdir()
            (stage/'activation_manifest.json').write_text(json.dumps({'model_sha256':activation.SHA}))
            pairs=[(stage/'fast',backend/'fast'),(stage/'molecule'/activation.PUBLIC,molecule/activation.PUBLIC),(stage/'pseudobulk/lipid',pb/'lipid')]
            for src,dest in pairs:
                src.mkdir(parents=True);dest.mkdir(parents=True)
                (src/'value').write_text('new');(dest/'value').write_text('original')
            for src,dest in [(stage/'pseudobulk/manifest.json',pb/'manifest.json'),(stage/'cellref2_backend.sqlite',backend/'cellref2_backend.sqlite')]:
                src.write_text('new');dest.write_text('original')
            with patch.object(activation,'targets',return_value=(backend,molecule,pb)),patch.object(activation,'validate_payload'):
                with self.assertRaises(sqlite3.DatabaseError):activation.activate('local',stage,None)
            for src,dest in pairs:
                self.assertEqual((src/'value').read_text(),'new');self.assertEqual((dest/'value').read_text(),'original')
            self.assertEqual((backend/'cellref2_backend.sqlite').read_text(),'original')
            self.assertEqual((stage/'cellref2_backend.sqlite').read_text(),'new')


if __name__ == '__main__':
    unittest.main()
