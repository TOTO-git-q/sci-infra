"""M-04: descriptive figure types are never export permission."""
import copy
import json
import os
from pathlib import Path
import tempfile
import unittest
import jsonschema
import module_output
import publication
import server

ROOT = Path(__file__).resolve().parents[1]

class FigureMetadataTests(unittest.TestCase):
    def test_all_modules_declare_finite_types_and_evidence(self):
        schema = json.loads((ROOT/'skills/_shared/schemas/module_output.v1.schema.json').read_text())
        modules = server._modules()
        self.assertEqual(34, len(modules))
        for module in modules:
            contract = module_output.load_contract(module)
            jsonschema.validate(contract, schema)
            for rule in contract['artifacts']:
                if rule['kind'] == 'figure':
                    self.assertIn(rule['figure_type'], module_output.FIGURE_TYPES)
                    self.assertIsNone(rule['min_mark_n'])
                    self.assertTrue(rule['min_mark_n_evidence']['note'])
            bad = copy.deepcopy(contract)
            figure = next(r for r in bad['artifacts'] if r['kind'] == 'figure')
            figure['figure_type'] = 'invented_type'
            with self.assertRaises(jsonschema.ValidationError):
                jsonschema.validate(bad, schema)

    def test_old_calibration_is_rug_new_binned_is_distinct(self):
        for suffix, expected in [('calibration.png','rug'), ('calibration_binned.png','calibration_binned')]:
            self.assertEqual(expected, publication.artifact_metadata('figures/a_'+suffix, 'cpm-pipeline')['figure_type'])
        self.assertEqual('individual_trajectory', publication.artifact_metadata('figures/a_ms_swimmer.png','competing-risks')['figure_type'])
        self.assertEqual('curve_with_histogram', publication.artifact_metadata('a_curve.png','rcs-analysis')['figure_type'])

    def test_sidecar_propagates_to_both_indexes_without_mutating_plot(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); (root/'qc').mkdir(); (root/'figures').mkdir()
            plot = root/'figures/a_calibration_binned.png'; plot.write_bytes(b'synthetic-image-bytes')
            row = {'path':plot.relative_to(root).as_posix(), 'figure_type':'calibration_binned','min_mark_n':10,'evidence':'minimum of released bin n'}
            sidecar = root/'qc/a_figure_metadata.json'
            sidecar.write_text(json.dumps({'schema_version':'medstat.figure-metadata.v1','figures':[row]}))
            records, errors = publication.collect_file_records(tmp, module='cpm-pipeline')
            self.assertFalse(errors)
            record = next(r for r in records if r['kind']=='figure')
            groups, _ = server._scan_artifacts(tmp, 'cpm-pipeline')
            for key in ['figure_type','min_mark_n','min_mark_n_source']:
                self.assertEqual(record[key], groups['figures'][0][key])
            self.assertEqual(10, record['min_mark_n'])
            self.assertEqual(b'synthetic-image-bytes',plot.read_bytes())
            for invalid in [-1, 2.5, True, '10']:
                row['min_mark_n']=invalid
                sidecar.write_text(json.dumps({'schema_version':'medstat.figure-metadata.v1','figures':[row]}))
                meta = next(r for r in publication.collect_file_records(tmp,module='cpm-pipeline')[0] if r['kind']=='figure')
                self.assertEqual('unsupported',meta['figure_type'])
                self.assertIsNone(meta['min_mark_n'])

    def test_ambiguous_or_unrecognized_metadata_withheld(self):
        base=module_output.declared_metadata('a_curve.png','rcs-analysis')
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'sidecar.json'
            row={'path':'a_curve.png','figure_type':'gam_curve_ci','min_mark_n':55,'evidence':'model analysis N'}
            f.write_text(json.dumps({'schema_version':'medstat.figure-metadata.v1','figures':[row,row]}))
            result=module_output.resolve_figure_metadata('a_curve.png',base,[('qc/a_figure_metadata.json',str(f))])
            self.assertEqual('unsupported',result['figure_type'])
            row['figure_type']='made_up'
            f.write_text(json.dumps({'schema_version':'medstat.figure-metadata.v1','figures':[row]}))
            result=module_output.resolve_figure_metadata('a_curve.png',base,[('qc/a_figure_metadata.json',str(f))])
            self.assertEqual('unsupported',result['figure_type'])

    @unittest.skipUnless(os.environ.get('MEDSTAT_SMOKE_OUTPUTS'),'external real smoke mapping required')
    def test_real_smoke_every_image_has_type(self):
        mapping=json.loads(Path(os.environ['MEDSTAT_SMOKE_OUTPUTS']).read_text())
        self.assertEqual(set(server._modules()),set(mapping))
        for module, roots in mapping.items():
            for root in roots:
                records,errors=publication.collect_file_records(root,module=module)
                self.assertFalse(errors)
                for row in records:
                    if Path(row['path']).suffix.lower() in ('.png','.pdf','.svg','.jpg','.jpeg','.tif','.tiff','.eps'):
                        self.assertEqual('figure',row['kind'])
                        self.assertIn(row['figure_type'],module_output.FIGURE_TYPES)
                        self.assertIn('min_mark_n',row)

if __name__=='__main__': unittest.main()
