"""All 16 M09 rules: synthetic passing artifacts and one failing mutation each."""
import copy
import csv
import json
from pathlib import Path
import pytest
import content_gate as gate


def write_csv(path, values):
    with path.open('w', newline='') as f: csv.writer(f).writerows(values)


@pytest.fixture
def table(tmp_path):
    source = tmp_path/'source.csv'
    write_csv(source, [['level','estimate','low','high','n','p'],['Reference','1','1','1','1000','.12'],['High','1.2','1.1','1.3','1000','.003']])
    levels=tmp_path/'levels.json';levels.write_text(json.dumps({'x':['Reference','High']}))
    ctx={'var_meta':{'x':{'label':'Exposure','unit':'mg/L','scale':5}},'labels_supplied':True}
    headers=['Exposure (per 5 mg/L)','Effect (95% CI)','N','P']
    rows=[['Reference','1.00 (1.00, 1.00)','1,000','0.12'],['High','1.20 (1.10, 1.30)','1,000','0.003']]
    text='**Association estimates**\n\n| '+' | '.join(headers)+' |\n| '+' | '.join(['---']*4)+' |\n'+'\n'.join('| '+' | '.join(r)+' |' for r in rows)+'\n\nCI: confidence interval. Wald test.\n'
    md=tmp_path/'table.md';md.write_text(text);write_csv(tmp_path/'display.csv',[headers]+rows)
    pointer=lambda i,c:{'path':'source.csv','row':i,'column':c}
    cells=[[{'format':'text','sources':[pointer(i,'level')]},{'format':'effect_ci','sources':[pointer(i,c) for c in ['estimate','low','high']]},{'format':'count','sources':[pointer(i,'n')]},{'format':'p','sources':[pointer(i,'p')]}] for i in (1,2)]
    row={'path':'table.md','kind':'table','sha256':gate.digest(md),'variables':['x'],'scale_roles':{'x':'per_original_units'},'categories':[{'variable':'x','model_levels_path':'levels.json','display_levels':['Reference','High'],'reference':'Reference'}], 'cells':cells,'source_hashes':{'source.csv':gate.digest(source),'levels.json':gate.digest(levels)},'display_csv':'display.csv','abbreviations':{'CI':'confidence interval'},'test_methods':['Wald test'],'adjustment_variables':[],'summary':'This table shows the association of exposure with outcome.'}
    return tmp_path,row,ctx


@pytest.mark.parametrize('rule',gate.TABLE_RULES)
def test_each_table_rule_positive(table,rule):
    root,row,ctx=table
    assert gate.evaluate_artifact(root,row,ctx)['checks'][rule]['status']=='pass'


@pytest.mark.parametrize('rule',gate.TABLE_RULES)
def test_each_table_rule_negative(table,rule):
    root,row,ctx=table;md=root/'table.md';text=md.read_text()
    if rule=='FT-T01':text=text.replace('**Association estimates**','**Table 1 Association estimates**')
    elif rule=='FT-T02':ctx['labels_supplied']=False
    elif rule=='FT-T03':text=text.replace('per 5 mg/L','per scaled unit')
    elif rule=='FT-T04':row['categories'][0]['display_levels']=['High']
    elif rule=='FT-T05':text=text.replace('1,000','1000')
    elif rule=='FT-T06':row['abbreviations']={}
    elif rule=='FT-T07':text=text.replace('1.20 (1.10, 1.30)','1.21 (1.10, 1.30)')
    elif rule=='FT-T08':text=text.replace('Exposure (per 5 mg/L)','Very long '+'readable '*24+'exposure (per 5 mg/L)')
    elif rule=='FT-T09':row['summary']=''
    md.write_text(text);row['sha256']=gate.digest(md)
    assert gate.evaluate_artifact(root,row,ctx)['checks'][rule]['status'] in ('blocked','warning')


@pytest.fixture
def figure(tmp_path):
    # A real vector PDF and real PNG preview, with independently measured text.
    fitz=pytest.importorskip('fitz')
    pdf=tmp_path/'figure.pdf';doc=fitz.open();p=doc.new_page(width=432,height=288)
    p.draw_line((50,240),(390,240));p.draw_line((50,40),(50,240))
    p.insert_text((150,275),'Exposure (mg/L)',fontsize=12)
    p.insert_text((12,150),'Outcome',fontsize=10,rotate=90)
    p.draw_line((120,180),(320,90));p.draw_line((120,190),(320,100));p.draw_line((120,170),(320,80))
    doc.save(pdf);p.get_pixmap().save(tmp_path/'figure.png');doc.close()
    write_csv(tmp_path/'curve.csv',[['low','high'],['1.1','1.3']])
    caption={'what':'Association between exposure and outcome.','model':'Linear model.','reference':'Reference value is zero.','n':'N = 100 participants.'}
    (tmp_path/'caption.md').write_text(' '.join(caption.values()))
    row={'path':'figure.png','kind':'figure','sha256':gate.digest(tmp_path/'figure.png'),'variables':['x'],'pdf':'figure.pdf','png':'figure.png','plot_title':'','plot_caption':'','figure_type':'forest','estimate_drawn':True,'interval_geoms':['GeomErrorbar'],'interval_source':[{'low':{'path':'curve.csv','row':1,'column':'low'},'high':{'path':'curve.csv','row':1,'column':'high'}}],'interval_extent':{'count':1,'low':1.1,'high':1.3},'caption':caption,'caption_path':'caption.md','source_hashes':{n:gate.digest(tmp_path/n) for n in ['curve.csv','figure.pdf','figure.png']}}
    ctx={'labels_supplied':True,'var_meta':{'x':{'label':'Exposure','unit':'mg/L','scale':1}}}
    return tmp_path,row,ctx


@pytest.mark.parametrize('rule',gate.FIGURE_RULES)
def test_each_figure_rule_positive(figure,rule):
    root,row,ctx=figure
    assert gate.evaluate_artifact(root,row,ctx)['checks'][rule]['status']=='pass'


@pytest.mark.parametrize('rule',gate.FIGURE_RULES)
def test_each_figure_rule_negative(figure,rule):
    root,row,ctx=figure
    if rule=='FT-F01':row['plot_title']='Figure 1'
    elif rule=='FT-F02':ctx['var_meta']['x']['label']='Raw wrong label'
    elif rule=='FT-F03':
        import fitz
        p=root/'figure.pdf';doc=fitz.open(p);doc[0].insert_text((151,274),'Overlapping axis',fontsize=12);doc.save(root/'overlap.pdf');doc.close();row['pdf']='overlap.pdf';row['source_hashes']['overlap.pdf']=gate.digest(root/'overlap.pdf')
    elif rule=='FT-F04':row['interval_geoms']=[]
    elif rule=='FT-F05':row['caption']['model']=''
    elif rule=='FT-F06':row['figure_type']='rug'
    elif rule=='FT-F07':row['pdf']='missing.pdf'
    assert gate.evaluate_artifact(root,row,ctx)['checks'][rule]['status']=='blocked'


def test_all_rules_run_and_digest_tampering_blocks(table):
    root,row,ctx=table
    assert gate.evaluate_artifact(root,row,ctx)['publication_status']=='pass'
    (root/'source.csv').write_text('estimate\n999\n')
    assert 'FT-T07' in gate.evaluate_artifact(root,row,ctx)['ft_rules']


def test_no_arbitrary_numeric_literals_or_scale_division(table):
    root,row,ctx=table
    with pytest.raises(ValueError):gate.format_cell({'format':'literal','value':'1.2'},root,{},ctx['var_meta'])
    cell=copy.deepcopy(row['cells'][1][1]);cell.update(multiplier=.2,variable='x',scale_role='to_original')
    with pytest.raises(ValueError):gate.format_cell(cell,root,row['source_hashes'],ctx['var_meta'])


def test_metadata_is_closed_and_finite():
    for bad in [{'x':{'label':'Exposure','unit':'mg','scale':0}},{'x':{'label':'Exposure','unit':'mg','scale':True}},{'x':{'label':'Exposure','unit':'','scale':5}},{'x':{'label':'Exposure','unit':'mg','scale':1,'guess':True}}]:
        with pytest.raises(ValueError):gate.normalize_var_meta(bad)


def test_cannot_opt_estimate_family_out_of_interval_check(figure):
    root,row,ctx=figure;row['estimate_drawn']=False;row['interval_geoms']=[]
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F04']['status']=='blocked'


def test_readable_pdf_hyphen_variants_are_not_false_raw_variable_failures():
    assert gate.typography('Recurrence−free\nsurvival')==gate.typography('Recurrence-free survival')


def test_escaped_pipes_and_outer_whitespace():
    _,headers,rows,_=gate.markdown_table('**Summary**\n\n| Label |\n| --- |\n| A\\|B |\n\nSummary.')
    assert headers==['Label'] and rows==[['A|B']]


def test_malformed_evidence_and_unlabeled_module_fail_closed(tmp_path):
    import json
    (tmp_path/'tables').mkdir();(tmp_path/'qc').mkdir()
    (tmp_path/'tables'/'x.md').write_text('**Counts**\n\n| N |\n| --- |\n| 1 |\n')
    for artifacts in [None,{},['invalid']]:
        (tmp_path/'qc'/'x_content_evidence.json').write_text(json.dumps({'schema_version':gate.EVIDENCE_VERSION,'module':'assoc-workflow','artifacts':artifacts}))
        result=gate.evaluate_run(tmp_path,'assoc-workflow')
        assert result['status']=='blocked'
        assert 'FT-T02' in result['artifacts'][0]['ft_rules']


def test_publication_recomputes_content_and_cannot_human_waive_it(tmp_path):
    import publication
    (tmp_path/'tables').mkdir();(tmp_path/'tables'/'raw.md').write_text('raw_variable\n')
    records,_=publication.collect_file_records(str(tmp_path),module='assoc-workflow')
    review=publication.build_review(outdir=str(tmp_path),run_id='11111111-1111-4111-8111-111111111111',
        module='assoc-workflow',exit_code=0,timed_out=False,artifact_count=1,study_contract=None,
        contract_errors=[],effect_validation={'canonical':[],'files':[],'errors':[]},qc={'triggered':[]},
        integrity_findings=[],output_records=records,reviewer_decisions={'FT-T02':{'decision':'accepted','decided_at':'2026-10-16T00:00:00Z','reviewer':'synthetic reviewer','evidence_locations':['tables/raw.md'],'evidence_sha256':{'tables/raw.md':gate.digest(tmp_path/'tables/raw.md')}}},value_map={})
    assert review['status']=='blocked'
    assert any(x['rule_id']=='FT-T02' and x['blocking'] for x in review['findings'])


def test_source_traversal_forbidden(tmp_path):
    for bad in ['../source.csv','/tmp/source.csv','a\\b.csv']:
        with pytest.raises(ValueError):gate.confined(tmp_path,bad)


def test_source_symlink_and_traversal_forbidden(tmp_path):
    import errno
    (tmp_path/'source.csv').write_text('n\n1\n')
    try:
        (tmp_path/'linked.csv').symlink_to(tmp_path/'source.csv')
    except OSError as exc:
        if getattr(exc, 'winerror', None) == 1314 or exc.errno in {errno.EPERM, errno.EACCES}:
            pytest.skip('This environment refuses symlink creation permission: '+str(exc))
        raise
    with pytest.raises(ValueError):gate.confined(tmp_path,'linked.csv')


def test_thin_p_formats_match_real_R_gold():
    import os
    path=os.environ.get('MEDSTAT_FORMATTER_GOLD')
    if not path:pytest.skip('set MEDSTAT_FORMATTER_GOLD to real shared R formatter output')
    with __import__('tempfile').TemporaryDirectory() as directory:
        root=Path(directory)
        for group in json.loads(Path(path).read_text()):
            for i,(p,expected) in enumerate(zip(group['p'],group['formatted']),1):
                write_csv(root/'p.csv',[['p'],['NA' if p is None else p]])
                item={'format':'p','sources':[{'path':'p.csv','row':1,'column':'p'}],'style':group['style']}
                assert gate.format_cell(item,root,{'p.csv':gate.digest(root/'p.csv')},{})==('--' if expected is None else expected)


def test_categorical_reference_row_comes_from_fitted_levels(tmp_path):
    from content_producer import render_table
    (tmp_path/'qc').mkdir()
    source=tmp_path/'coefficients.csv'
    write_csv(source,[['term','estimate','ci_low','ci_high','p_value','n_unweighted'],['grade=II',1.5,1.1,2.0,.03,100]])
    context={'var_meta':{'grade':{'label':'Tumour grade','unit':'','scale':1}},'labels_supplied':True,
      'required_variables':['grade'],'model_levels':{'grade':['I','II']}}
    row=render_table(tmp_path,'cpm-pipeline',source,tmp_path/'table.md',context)
    result=gate.evaluate_artifact(tmp_path,row,context)
    assert result['publication_status']=='pass'
    assert 'Reference' in (tmp_path/'table.md').read_text()
    assert source.read_text().splitlines()[1].startswith('grade=II,1.5,')
    # An aliased/missing level must still block; never silently delete it.
    context['model_levels']['grade'].append('III')
    row=render_table(tmp_path,'cpm-pipeline',source,tmp_path/'table.md',context)
    assert gate.evaluate_artifact(tmp_path,row,context)['checks']['FT-T04']['status']=='blocked'


def test_scaled_cutpoints_convert_but_effect_ratios_do_not(tmp_path):
    from content_producer import render_table
    context={'var_meta':{'x':{'label':'Exposure','unit':'mg/L','scale':5}},
      'labels_supplied':True,'required_variables':['x'],'exposure_variable':'x'}
    source=tmp_path/'quantile_detail.csv'
    write_csv(source,[['quartile','cutpoint_low','cutpoint_high','n_unweighted','weighted_pct','trend_score'],
                     ['Q1',1,2,100,.25,1.5]])
    row=render_table(tmp_path,'assoc-workflow',source,tmp_path/'quantiles.md',context)
    _,headers,rows,_=gate.markdown_table((tmp_path/'quantiles.md').read_text())
    assert rows[0][headers.index('Lower cut-point')]=='5.00'
    assert rows[0][headers.index('Upper cut-point')]=='10.00'
    assert rows[0][headers.index('Trend score')]=='7.50'
    assert gate.evaluate_artifact(tmp_path,row,context)['publication_status']=='pass'
    # A display left on analysis scale is blocked against its source conversion.
    p=tmp_path/'quantiles.md';p.write_text(p.read_text().replace('5.00','1.00'))
    row['sha256']=gate.digest(p)
    assert gate.evaluate_artifact(tmp_path,row,context)['checks']['FT-T07']['status']=='blocked'
    write_csv(source,[['term','estimate','ci_low','ci_high','n_unweighted'],['x',1.5,1.1,2,100]])
    row=render_table(tmp_path,'assoc-workflow',source,tmp_path/'effects.md',context)
    assert '1.50 (1.10, 2.00)' in (tmp_path/'effects.md').read_text()
    assert 'Exposure (per 5 mg/L)' in (tmp_path/'effects.md').read_text()


def test_scaled_distribution_keeps_dimensionless_rows_unchanged(tmp_path):
    from content_producer import render_table
    source=tmp_path/'estimates.csv'
    write_csv(source,[['group','statistic','grid','estimate','ci_lower','ci_upper','n'],
      ['A','mean','NA',2,1,3,100],['A','smd','NA',.2,.1,.3,100],
      ['A','proportion_difference','NA',.2,.1,.3,100],['A','cdf',2,.2,.1,.3,100]])
    context={'var_meta':{'x':{'label':'Score','unit':'points','scale':5}},'labels_supplied':True,
      'required_variables':['x'],'outcome_variable':'x'}
    row=render_table(tmp_path,'descriptive-distribution',source,tmp_path/'table.md',context)
    _,headers,rows,_=gate.markdown_table((tmp_path/'table.md').read_text())
    assert rows[0][3]=='10.00 (5.00, 15.00)'
    assert all(r[3]=='0.20 (0.10, 0.30)' for r in rows[1:])
    assert rows[-1][2]=='10.00'
    assert gate.evaluate_artifact(tmp_path,row,context)['publication_status']=='pass'


@pytest.mark.parametrize('target',['qc/content_gate.json','outputs.json'])
def test_content_and_outputs_participate_in_atomic_rollback(tmp_path,target):
    from unittest import mock
    import publication
    from test_publication import base_manifest,valid_contract
    root=tmp_path/'11111111-1111-4111-8111-111111111111';root.mkdir()
    (root/'tables').mkdir();(root/'tables/x.csv').write_text('n\n1\n')
    registry=tmp_path/'registry';registry.mkdir()
    effects={'ok':True,'canonical':[],'invalid_named':[],'local':[],'files':[],'errors':[]}
    first=publication.finalize_run(base_manifest(str(root),root.name),study_contract=valid_contract(),
      effect_validation=effects,software_versions={},input_base=str(root))
    publication.write_registry(str(registry),first)
    before={r:(root/r).read_bytes() for r in publication.PUBLICATION_DYNAMIC}
    registry_before=(registry/(root.name+'.json')).read_bytes()
    candidate=publication.finalize_run(first,study_contract=valid_contract(),effect_validation=effects,
      software_versions={},input_base=str(root),write_manifest=False)
    original=publication.write_json
    def fail_after_write(path,value):
        original(path,value)
        if Path(path)==root/target:raise OSError('synthetic content transaction fault')
    with mock.patch.object(publication,'write_json',side_effect=fail_after_write):
        with pytest.raises(OSError,match='synthetic content transaction fault'):
            publication.commit_manifest_and_registry(str(registry),candidate,expected_previous_digest=json.loads(registry_before)['manifest_digest'])
    assert all((root/r).read_bytes()==value for r,value in before.items())
    assert (registry/(root.name+'.json')).read_bytes()==registry_before


def test_orphan_display_csv_cannot_escape_reader_gate(tmp_path):
    (tmp_path/'tables').mkdir();(tmp_path/'tables/summary.display.csv').write_text('N\n1\n')
    result=gate.evaluate_run(tmp_path,'assoc-workflow')
    assert result['status']=='blocked'
    assert result['artifacts'][0]['path']=='tables/summary.display.csv'
    assert set(result['artifacts'][0]['ft_rules'])==set(gate.TABLE_RULES)


def test_compound_panel_cannot_borrow_another_panels_confidence_interval(figure):
    root,row,ctx=figure
    row['panel_intervals_covered']=[True,False]
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F04']['status']=='blocked'
    row['panel_intervals_covered']=[True,True]
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F04']['status']=='pass'

@pytest.mark.parametrize('family',['dca_curve','nomogram','flow_diagram','distribution','histogram','roc_curve'])
def test_formal_boundary_ci_exemption_keeps_other_rules(figure,family):
    root,row,ctx=figure
    row.update(figure_type=family,interval_geoms=[],interval_source=[],estimate_drawn=True)
    result=gate.evaluate_artifact(root,row,ctx)
    assert result['checks']['FT-F04']['status']=='pass'
    assert result['checks']['FT-F06']['status']=='pass'
    row['plot_title']='Figure 1'
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F01']['status']=='blocked'
    row['caption']['reference']=''
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F04']['status']=='blocked'

@pytest.mark.parametrize('family',sorted(gate.CI_REQUIRED_TYPES))
def test_effect_families_cannot_waive_confidence_intervals(figure,family):
    root,row,ctx=figure
    row.update(figure_type=family,estimate_drawn=False,interval_geoms=[],interval_source=[])
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F04']['status']=='blocked'


def test_only_declared_legacy_cpm_rug_is_excluded(tmp_path):
    import module_output
    (tmp_path/'figures').mkdir()
    (tmp_path/'figures/case_calibration.png').write_bytes(b'diagnostic-only synthetic attachment')
    result=gate.evaluate_run(tmp_path,'cpm-pipeline')
    assert result['diagnostic_attachments']==['figures/case_calibration.png']
    assert not result['submission_figures']
    assert result['artifacts'][0]['submission_eligible'] is False
    assert not module_output.declared_metadata('figures/case_calibration.png','cpm-pipeline')['exportable']
    (tmp_path/'figures/case_dca.png').write_bytes(b'cannot hide missing producer evidence')
    result=gate.evaluate_run(tmp_path,'cpm-pipeline')
    assert result['status']=='blocked'
    assert next(a for a in result['artifacts'] if a['path'].endswith('dca.png'))['publication_status']=='blocked'
    distribution=module_output.declared_metadata('figures/score_distribution.png','diagnostic-accuracy')
    assert distribution['figure_type']=='distribution' and distribution['submission_scope']=='supplementary'


def test_count_flow_no_axes_requires_explicit_structural_evidence_and_context(figure):
    root,row,ctx=figure
    row.update(figure_type='flow_diagram',variables=[],axis_variables_verified=True,
               interval_geoms=[],interval_source=[])
    ctx['required_variables']=['x']
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F02']['status']=='pass'
    row['axis_variables_verified']=False
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F02']['status']=='blocked'
    row['axis_variables_verified']=True;ctx['var_meta']={}
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F02']['status']=='blocked'
