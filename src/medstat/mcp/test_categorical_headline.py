"""Synthetic four-level exposure: declared headline and reader-only level labels."""
import csv
import json

import content_gate as gate
import content_producer as producer
import headline
import module_output
import publication


def fixture(root):
    (root/'tables').mkdir()
    (root/'qc').mkdir()
    (root/'provenance').mkdir()
    levels=['2','1','3','4']
    rows=[['analysis_id','term','level','effect_type','estimate','ci_low','ci_high','ci_level','p_value','n_unweighted','test_name','notes']]
    for tier in ['model1','model2','model3']:
        for lv in levels:
            rows.append([tier,'bicarb',lv,'OR',1 if lv=='2' else 1.4,'' if lv=='2' else 1.1,'' if lv=='2' else 1.8,.95,'' if lv=='2' else .02,120,'glm','Reference category' if lv=='2' else f'{lv} vs 2 (reference)'])
        rows.append([tier,'bicarb','P overall (joint test)','OR','','','',.95,.03,480,'lrt_glm','Joint test'])
    path=root/'tables/assoc_model_progression.csv'
    with path.open('w',newline='') as f:csv.writer(f).writerows(rows)
    with (root/'tables/assoc_exposure_levels.csv').open('w',newline='') as f:
        csv.writer(f).writerows([['level','definition','n_unweighted','events','role']]+[[lv,'reference level' if lv=='2' else 'level vs reference',120,30,'reference' if lv=='2' else 'contrast'] for lv in levels])
    ctx={'module':'assoc-workflow','var_meta':{'bicarb':{'label':'Bicarbonate category','unit':'','scale':1}},'required_variables':['bicarb'],'labels_supplied':True,'model_levels':{'bicarb':levels},'exposure_variable':'bicarb','level_labels':{'bicarb':{'1':'Low','2':'Normal','3':'High','4':'Very high'}}}
    return path,ctx


def extract(root):
    records,errors=publication.collect_file_records(str(root),module='assoc-workflow')
    assert not errors
    return headline.extract_headline('assoc-workflow',root,records)


def test_declared_level_and_absent_never_fall_back(tmp_path):
    path,ctx=fixture(tmp_path)
    assert extract(tmp_path)['headline_withheld']=='headline_ambiguous:multiple_declared_primary_rows'
    declaration=tmp_path/'provenance/assoc_headline_contrast.json'
    declaration.write_text(json.dumps({'level':'4','reference':'2','exposure':'bicarb'}))
    result=extract(tmp_path)['headline']
    assert result['level']=='4' and result['reference']=='2' and result['estimate']==1.4
    records,_=publication.collect_file_records(str(tmp_path),module='assoc-workflow')
    assert headline.extract_headline('assoc-workflow',tmp_path,records,{'degenerate_estimates':[{'term':'bicarb','level':'4'}]})['headline_withheld']=='declared_headline_level_not_estimable'
    declaration.write_text(json.dumps({'level':'absent','reference':'2','exposure':'bicarb'}))
    assert extract(tmp_path)['headline_withheld']=='declared_headline_level_not_estimable'
    declaration.write_text(json.dumps({'level':'4','reference':'2','exposure':'bicarb'}))
    path.write_text(path.read_text().replace('model3,bicarb,4,OR,1.4','model3,bicarb,4,OR,NA'))
    assert extract(tmp_path)['headline_withheld']=='declared_headline_level_not_estimable'


def test_categorical_reader_tables_pass_unchanged_gate(tmp_path):
    _,ctx=fixture(tmp_path)
    for path in sorted((tmp_path/'tables').glob('*.csv')):
        before=path.read_bytes()
        row=producer.render_table(tmp_path,'assoc-workflow',path,path.with_suffix('.md'),ctx)
        checked=gate.evaluate_artifact(tmp_path,row,ctx)
        assert all(c['status']!='blocked' for c in checked['checks'].values()),checked
        assert path.read_bytes()==before
        text=path.with_suffix('.md').read_text()
        assert 'Normal' in text and 'Very high' in text
        assert 'Very high' in path.with_suffix('.display.csv').read_text()
    assert module_output.declared_metadata('tables/assoc_joint_test.md','assoc-workflow')['kind']=='qc'


def test_subgroup_detail_level_labels_preserve_raw_codes(tmp_path):
    _,ctx=fixture(tmp_path)
    ctx['level_labels']['sex']={'0':'Female','1':'Male'}
    ctx['var_meta']['sex']={'label':'Sex','unit':'','scale':1}
    p=tmp_path/'tables/assoc_subgroup_detail.csv'
    with p.open('w',newline='') as f:
        csv.writer(f).writerows([
            ['analysis_id','term','level','stratum_var','stratum','group','estimate','ci_low','ci_high','ci_level','p_value','n_unweighted','test_name'],
            ['model3','0','','sex','0','sex',1.2,1.1,1.3,.95,.02,120,'glm'],
            ['model3','1','','sex','1','sex',1.4,1.1,1.8,.95,.02,120,'glm']])
    before=p.read_bytes()
    row=producer.render_table(tmp_path,'assoc-workflow',p,p.with_suffix('.md'),ctx)
    checked=gate.evaluate_artifact(tmp_path,row,ctx)
    assert all(c['status']!='blocked' for c in checked['checks'].values()),checked
    text=p.with_suffix('.md').read_text()
    assert 'Level' in text and 'Female' in text and 'Male' in text
    assert p.read_bytes()==before


def test_publication_manifest_schema_accepts_declared_contrast_headline():
    # A declared categorical contrast records level and reference; the manifest schema must accept both.
    import json
    from pathlib import Path
    import jsonschema
    schema = json.loads((Path(__file__).resolve().parents[1] / "skills/_shared/schemas/publication_manifest.v1.schema.json").read_text())
    headline_schema = schema["$defs"]["headline"] if "$defs" in schema and "headline" in schema["$defs"] else None
    if headline_schema is None:
        stack = [schema]
        while stack:
            node = stack.pop()
            if isinstance(node, dict):
                if node.get("title") == "One declared primary estimate":
                    headline_schema = node
                    break
                stack.extend(node.values())
            elif isinstance(node, list):
                stack.extend(node)
    headline = {"analysis_id": "model3", "term": "x", "level": "0", "effect_type": "OR", "estimate": 2.2,
                "ci_low": 2.0, "ci_high": 2.5, "ci_level": 0.95, "p_value": 0.001, "n_unweighted": 100, "n_events": 40,
                "contrast": None, "shape": None, "source_table": "tables/assoc_model_progression.csv",
                "basis": "fully adjusted model (model3)", "reference": "2"}
    jsonschema.validate(headline, headline_schema)


def test_subgroup_detail_fixed_contrast_columns_and_unestimable_stratum_pass_gate(tmp_path):
    # Categorical-route subgroup table: a `contrast` column, per-level counts, a flag, and one stratum
    # whose estimate is empty (no events in the declared level) must render and pass the unchanged gate.
    _,ctx=fixture(tmp_path)
    ctx['level_labels']['site']={'s1':'Site 1','s2':'Site 2','s3':'Site 3'}
    ctx['var_meta']['site']={'label':'Site','unit':'','scale':1}
    p=tmp_path/'tables/assoc_subgroup_detail.csv'
    head=['analysis_id','term','level','effect_type','estimate','ci_low','ci_high','ci_level','p_value','n_unweighted','n_events',
          'stratum_var','stratum','group','p_interaction','row_role','contrast','n_level','n_reference','flag','notes','p_interaction_contrast']
    rows=[head,
        ['model3','Overall','','OR',1.4,1.1,1.8,.95,.02,480,120,'','','','','','4 vs 2',120,120,'','',''],
        ['model3','site','','','','','','','','','','site','','site',.04,'subgroup_header','','','','','',.02],
        ['model3','s1','','OR',1.3,1.0,1.7,.95,.05,160,40,'site','s1','site','','','4 vs 2',40,40,'','',''],
        ['model3','s2','','OR',1.5,1.1,2.0,.95,.01,160,45,'site','s2','site','','','4 vs 2',40,40,'','',''],
        ['model3','s3','','OR','','','','','',160,35,'site','s3','site','','','4 vs 2',40,40,'zero_events_level',
         '4 vs 2 not estimated: the declared level has no events in this stratum.','']]
    with p.open('w',newline='') as f:csv.writer(f).writerows(rows)
    before=p.read_bytes()
    row=producer.render_table(tmp_path,'assoc-workflow',p,p.with_suffix('.md'),ctx)
    checked=gate.evaluate_artifact(tmp_path,row,ctx)
    assert all(c['status']!='blocked' for c in checked['checks'].values()),checked
    text=p.with_suffix('.md').read_text()
    assert 'Site 3' in text and '1.50 (1.10' in text
    assert p.read_bytes()==before
    # the headline never reads a subgroup row: the declared model-progression row stays the only candidate
    (tmp_path/'provenance/assoc_headline_contrast.json').write_text(json.dumps({'level':'4','reference':'2','exposure':'bicarb'}))
    result=extract(tmp_path)
    assert result['headline']['level']=='4' and result['headline']['source_table']=='tables/assoc_model_progression.csv'
