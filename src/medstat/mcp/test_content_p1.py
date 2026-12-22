"""P1 display adapters: synthetic aggregates, complete lineage, no new fits."""
import copy,csv,json
from pathlib import Path
import pytest
import content_columns as columns
import content_gate as gate
import content_producer as producer


def context(module='quantile-regression'):
    return {'module':module,'var_meta':{'arm':{'label':'Treatment','unit':'','scale':1}},
            'required_variables':['arm'],'labels_supplied':True,'model_description':'Quantile regression',
            'model_levels_verified':True,'model_levels':{'arm':['Control','Active']},'confidence_level':.95}


def table(root,rows,ctx=None):
    (root/'tables').mkdir();(root/'qc').mkdir()
    path=root/'tables/estimates.csv'
    with path.open('w',newline='')as f:csv.writer(f).writerows(rows)
    ctx=context()if ctx is None else ctx
    result=producer.render_table(root,ctx['module'],path,path.with_suffix('.md'),ctx)
    return result,ctx


def test_fitted_reference_per_model_and_quantile_has_real_sources(tmp_path):
    row,ctx=table(tmp_path,[['tier','tau','var','level','estimate','ci_low','ci_high','n'],
      ['model1','.1','arm','Active','1.234','.55','1.88','1200'],
      ['model1','.9','arm','Active','2.345','1.55','3.88','1200'],
      ['model2','.1','arm','Active','1.334','.65','1.98','1100']])
    assert len(row['categories'])==3
    for cat in row['categories']:assert cat['display_levels']==['Active','Control']
    checked=gate.evaluate_artifact(tmp_path,row,ctx)
    assert checked['publication_status']in('pass','warning')
    assert all(checked['checks'][r]['status']=='pass'for r in gate.TABLE_RULES if r!='FT-T08')
    text=(tmp_path/row['path']).read_text()
    assert '1,200'in text and text.count('Reference')>=3
    assert '1.23 (0.55, 1.88)'in text
    assert (tmp_path/'tables/estimates.csv').read_text().count('1.234')==1


def test_missing_fitted_level_inventory_is_blocked(tmp_path):
    ctx=context();ctx.update(model_levels_verified=False,model_levels={})
    row,ctx=table(tmp_path,[['var','level','estimate','ci_low','ci_high'],['arm','Active','1.2','1','1.4']],ctx)
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T04']['status']=='blocked'


def test_tampered_reference_level_source_is_blocked(tmp_path):
    row,ctx=table(tmp_path,[['var','level','estimate','ci_low','ci_high'],['arm','Active','1.2','1','1.4']])
    (tmp_path/'qc/model_level_labels.csv').write_text('variable,level\narm,Invented\n')
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T07']['status']=='blocked'


def test_same_k_header_has_module_specific_semantics():
    for module,title in [('latent-class','Classes'),('meta-engine','Studies'),('sample-size','Groups')]:
        selected,_=columns.plan(['k'],[{'k':'3'}],{},module)
        assert selected==[('k',title,'count')]


def test_person_time_is_never_rounded_into_participant_count(tmp_path):
    ctx=context('dose-response-meta');ctx['model_levels']={}
    row,ctx=table(tmp_path,[['study_id','type','n_total'],['S1','ir','1200.55']],ctx)
    text=(tmp_path/row['path']).read_text()
    assert '1200.55'in text and 'Person-time'in text
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T03']['status']=='blocked'


def test_unknown_identifiers_are_not_blindly_humanized(tmp_path):
    row,ctx=table(tmp_path,[['raw_lab_24h','estimate','ci_low','ci_high'],['bad_var_name','1.2','1','1.4']])
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T02']['status']=='blocked'


def test_source_ninety_percent_interval_not_relabelled_as_ninety_five(tmp_path):
    row,ctx=table(tmp_path,[['estimate','ci_low','ci_high','ci_level'],['1.2','1','1.4','.9']])
    assert '90% CI'in (tmp_path/row['path']).read_text()
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T05']['status']=='blocked'


def test_preformatted_p_is_lineage_bound_without_extra_precision(tmp_path):
    row,ctx=table(tmp_path,[['P value'],['P = 0.854'],['<0.001']])
    text=(tmp_path/row['path']).read_text()
    assert '0.854'in text and '<0.001'in text and 'P = 'not in text
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T07']['status']=='pass'


def test_numeric_level_labels_are_not_rounded(tmp_path):
    ctx=context();ctx['model_levels']={}
    row,ctx=table(tmp_path,[['category','n'],['0','1000'],['1','2000']],ctx)
    assert '| 0 | 1,000 |'in (tmp_path/row['path']).read_text()


def test_all_registry_engines_have_shared_content_gate():
    import server
    assert set(server._modules())==set(gate.MODULES)
    root=Path(__file__).resolve().parents[1]
    rules=json.loads((root/'skills/_shared/publication/content_rules_v1.json').read_text())
    assert set(rules['modules'])==set(gate.MODULES)


def test_audit_only_route_cannot_hide_a_reader_table(tmp_path):
    evidence={'schema_version':gate.EVIDENCE_VERSION,'module':'survey-design','var_meta':{},'required_variables':[],'artifacts':[]}
    (tmp_path/'qc').mkdir();(tmp_path/'qc/survey_content_evidence.json').write_text(json.dumps(evidence))
    (tmp_path/'survey_design_audit.json').write_text('{}')
    assert gate.evaluate_run(tmp_path,'survey-design')['status']=='not_applicable'
    (tmp_path/'tables').mkdir();(tmp_path/'tables/extra.md').write_text('Unreviewed table')
    assert gate.evaluate_run(tmp_path,'survey-design')['status']=='blocked'
    assert gate.evaluate_run(tmp_path,'sample-size')['status']=='blocked'


def test_knol_composite_cells_and_footnotes_have_source_lineage(tmp_path):
    ctx=context('interaction-analysis');ctx.update(prefix='case',required_variables=['a','b'],
      var_meta={'a':{'label':'First exposure','unit':'','scale':1},'b':{'label':'Second exposure','unit':'','scale':1}},
      knol={'exposure_a':'a','exposure_b':'b','a_levels':['0','1'],'b_levels':['0','1'],'measure':'OR','mode':'em'})
    (tmp_path/'tables').mkdir();(tmp_path/'qc').mkdir()
    def write(name,rows):
        with(tmp_path/'tables'/('case_'+name+'.csv')).open('w',newline='')as f:csv.writer(f).writerows(rows)
    write('knol_cells',[['a_level','b_level','n_with_outcome','n_without_outcome','is_reference','estimate','ci_low','ci_high','p_value'],
      [0,0,10,90,'TRUE',1,'NA','NA','NA'],[1,0,20,80,'FALSE',2,1.1,3,.02],
      [0,1,30,70,'FALSE',3,2.1,4,.001],[1,1,50,50,'FALSE',8,6,10,.0001]])
    write('knol_strata',[['estimate','ci_low','ci_high','p_value'],[2,1.1,3,.02],[2.5,1.2,4,.01]])
    write('interaction_measures',[['term','estimate','ci_low','ci_high','p_value','test_name'],
      ['multiplicative',1.1,.8,1.5,.3,'Wald test'],['RERI',4,1,7,'NA','Delta method'],
      ['AP',.5,.1,.8,'NA','Delta method'],['SI',2,1,3,'NA','Delta method']])
    row=producer.render_knol(tmp_path,tmp_path/'tables/case_knol_table.md',ctx)
    result=gate.evaluate_artifact(tmp_path,row,ctx)
    assert result['publication_status']in('pass','warning'),result
    assert result['checks']['FT-T07']['status']=='pass'
    assert result['checks']['FT-T04']['status']=='pass'
    path=tmp_path/row['path'];text=path.read_text();assert '1.10 (0.80, 1.50); P = 0.30'in text
    path.write_text(text.replace('1.10 (0.80, 1.50); P = 0.30','1.20 (0.80, 1.50); P = 0.30'))
    row['sha256']=gate.digest(path)
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T07']['status']=='blocked'


def test_templates_cannot_smuggle_numeric_results(tmp_path):
    with pytest.raises(ValueError):gate.format_cell({'format':'template','template':'Estimate 9.8 {0}','parts':[{'format':'literal','value':'Reference'}]},tmp_path,{}, {})


def test_unknown_plain_header_is_not_assumed_to_be_a_readable_quantity(tmp_path):
    row,ctx=table(tmp_path,[['qxz','estimate','ci_low','ci_high'],['1','1.2','1','1.4']])
    assert row['unmapped_headers']==['qxz']
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T02']['status']=='blocked'


def test_exact_replay_catches_sub_float_precision_changes(tmp_path):
    import importlib.util
    path=Path(__file__).resolve().parents[1]/'skills/_shared/tests/replay_m09_p1.py'
    spec=importlib.util.spec_from_file_location('medstat_p1_replay',path)
    replay=importlib.util.module_from_spec(spec);spec.loader.exec_module(replay)
    old=tmp_path/'old';new=tmp_path/'new'
    for root in (old,new):(root/'tables').mkdir(parents=True)
    (old/'tables/estimates.csv').write_text('estimate\n1.00000000000000000001\n')
    (new/'tables/estimates.csv').write_text('estimate\n1.00000000000000000002\n')
    assert not replay.compare_aggregates(old,new)['pass']
    (new/'tables/estimates.csv').write_bytes((old/'tables/estimates.csv').read_bytes())
    assert replay.compare_aggregates(old,new)['pass']


def test_specific_required_label_parser_error_is_a_typed_refusal(tmp_path):
    import importlib.util
    path=Path(__file__).resolve().parents[1]/'skills/_shared/tests/replay_m09_p1.py'
    spec=importlib.util.spec_from_file_location('medstat_p1_replay_refusal',path)
    replay=importlib.util.module_from_spec(spec);spec.loader.exec_module(replay)
    (tmp_path/'receipt.json').write_text(json.dumps({'returncode':1}))
    (tmp_path/'run.log').write_text('Error: MS_INVALID_PARAMETER: missing required argument(s): --labels\nExecution halted\n')
    assert replay.unlabeled_status(tmp_path)['pass']
    (tmp_path/'run.log').write_text('Error: MS_INVALID_PARAMETER: missing required argument(s): --data\n')
    assert not replay.unlabeled_status(tmp_path)['pass']
