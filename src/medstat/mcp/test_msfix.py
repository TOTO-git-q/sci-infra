"""Synthetic regressions for reader summaries and execution cache boundaries."""
import csv
import json
from pathlib import Path
from unittest import mock

import pytest
import content_gate as gate
import content_producer as producer
import server
from test_content_gate import figure, write_csv
from test_review_round2_scheme import case
from test_scheme import build_scheme, step


@pytest.mark.parametrize('value,expected', [
    ('0 (0.0%)', '0 (0.0%)'), ('17 (42%)', '17 (42.0%)'),
    ('1,234 (62.5%)', '1,234 (62.5%)'), ('17 (42.37%)', '17 (42.4%)'),
    ('17 (42.3)', '17 (42.3%)'), ('<10', '<10'), ('< 10 (0.5%)', '<10 (0.5%)'),
    ('<10 (0%)', '<10 (0.0%)'), ('0', '0'), ('1,234', '1,234'),
    ('NA', '--'), ('', '--'), ('17 (100%)', '17 (100.0%)'),
])
def test_baseline_summary_formats(tmp_path, value, expected):
    source = tmp_path/'summary.csv'
    write_csv(source, [['overall'], [value]])
    cell = producer.cell(source.name, 1, 'overall', 'aggregate_summary', summary_stat='n_pct')
    assert gate.format_cell(cell, tmp_path, {source.name: gate.digest(source)}, {}) == expected


@pytest.mark.parametrize('value', [
    '-1 (2%)', '1.5 (2%)', '1,,234 (2%)', '12,34 (2%)', '1 (2..3%)',
    '1 (-2%)', '1 (101%)', '1 (NaN%)', '1 (Inf%)', '1 (2%) extra',
    '<0', '<-10', '<1.5', '10%', '1 ()', '1 (2%%)', 'unknown',
])
def test_baseline_malformed_summaries_rejected(tmp_path, value):
    source = tmp_path/'summary.csv'
    write_csv(source, [['overall'], [value]])
    with pytest.raises(ValueError):
        gate.format_cell(producer.cell(source.name, 1, 'overall', 'aggregate_summary', summary_stat='n_pct'),
                         tmp_path, {source.name: gate.digest(source)}, {})


@pytest.mark.parametrize('stat,scale', [('n_pct',1), ('mean_sd',100), ('median_iqr',100)])
def test_baseline_missing_row_produces_reader_evidence(tmp_path, stat, scale):
    (tmp_path/'qc').mkdir()
    source = tmp_path/'table1_data.csv'
    write_csv(source, [['variable','level','row_type','var_type','summary_stat','overall'],
                      ['arm','NA','label','categorical','n_pct','NA'],
                      ['arm','Yes','level','categorical','n_pct','41 (82%)'],
                      ['arm','NA','missing','categorical',stat,'1,234']])
    ctx = {'var_meta': {'arm': {'label':'Treatment','unit':'mg' if scale!=1 else '', 'scale':scale}},
           'required_variables':['arm'], 'labels_supplied':True}
    row = producer.render_table(tmp_path, 'baseline-table', source, source.with_suffix('.md'), ctx)
    assert '1,234' in source.with_suffix('.md').read_text()
    assert gate.evaluate_artifact(tmp_path, row, ctx)['checks']['FT-T07']['status'] == 'pass'


@pytest.mark.parametrize('reference', ['0','2','3'])
@pytest.mark.parametrize('mapped', [False, True])
def test_categorical_reference_and_contrasts_in_any_display_order(tmp_path, reference, mapped):
    (tmp_path/'qc').mkdir()
    levels = ['0','1','2','3']
    fitted = [reference] + [v for v in levels if v != reference]
    mapping = {v: 'Category '+v for v in levels} if mapped else {}
    source = tmp_path/'assoc_model_progression.csv'
    rows = [['term','level','analysis_id','estimate','ci_low','ci_high','p_value','n_unweighted','stratum_var']]
    # Include a missing stratum_var, as in actual canonical output, and repeated
    # model blocks. Display order deliberately differs from fitted-level order.
    for model in ('model1','model2'):
        for level in levels:
            rows.append(['arm', level, model, 1 if level == reference else 1.5,
                         'NA' if level == reference else 1.1,
                         'NA' if level == reference else 2, 'NA' if level == reference else .02, 120, 'NA'])
    write_csv(source, rows)
    ctx = {'var_meta': {'arm': {'label':'Treatment','unit':'','scale':1}},
           'required_variables':['arm'], 'labels_supplied':True, 'model_levels':{'arm':fitted},
           'level_labels':{'arm':mapping}}
    row = producer.render_table(tmp_path, 'assoc-workflow', source, source.with_suffix('.md'), ctx)
    title, headers, display, foot = gate.markdown_table(source.with_suffix('.md').read_text())
    for i in (levels.index(reference), 4+levels.index(reference)):
        assert display[i][headers.index('Effect (95% CI)')] == 'Reference'
    assert gate.evaluate_artifact(tmp_path, row, ctx)['checks']['FT-T04']['status'] == 'pass'
    # Changing a level still blocks, even with new artifact hashes.
    p = source.with_suffix('.md')
    p.write_text(p.read_text().replace('| '+mapping.get('1','1')+' |', '| Wrong category |', 1))
    row['sha256'] = gate.digest(p)
    assert gate.evaluate_artifact(tmp_path, row, ctx)['checks']['FT-T04']['status'] == 'blocked'


@pytest.mark.parametrize('status', ['not_requested','not_estimable'])
def test_withheld_infinite_interval_preserves_scaled_estimate(tmp_path, status):
    source = tmp_path/'source.csv'
    write_csv(source, [['estimate','ci_low','ci_high','ci_status'], [2,'-Inf','Inf',status]])
    cell = {'format':'summary_ci', 'sources':[producer.pointer(source.name,1,c) for c in ('estimate','ci_low','ci_high')],
            'digits':3, 'multiplier':100, 'variable':'x', 'scale_role':'to_original'}
    hashes = {source.name:gate.digest(source)}
    meta = {'x':{'label':'Exposure','unit':'mg','scale':100}}
    assert gate.format_cell(cell,tmp_path,hashes,meta) == '200.000 (NR)'
    source.write_text(source.read_text().replace('2,-Inf', 'Inf,-Inf'))
    hashes[source.name] = gate.digest(source)
    with pytest.raises(ValueError, match='nonfinite value'):
        gate.format_cell(cell,tmp_path,hashes,meta)
    source.write_text(source.read_text().replace('Inf,-Inf', '2,-Inf'))
    hashes[source.name] = gate.digest(source)
    cell['multiplier'] = 10
    with pytest.raises(ValueError, match='unbound unit conversion'):
        gate.format_cell(cell,tmp_path,hashes,meta)


@pytest.mark.parametrize('texts,ok', [(['Observed values','improved'],False),
                                      (['Observed values','Counterfactual'],True),
                                      (['Estimate with','95% CI'],True)])
def test_exterior_blocks_checked_before_line_exemptions(figure, texts, ok):
    import fitz
    root, row, ctx = figure
    doc = fitz.open(root/row['pdf'])
    for i, text in enumerate(texts):
        doc[0].insert_text((80,22+i*12), text, fontsize=8)
    path = root/'exterior.pdf'
    doc.save(path); doc.close()
    assert gate.pdf_title_caption_audit(path, ctx['var_meta'], {}, set())['ok'] == ok


@pytest.mark.parametrize('changed', ['engine','image','publication'])
def test_scheme_execution_changes_get_new_directory(case, changed):
    scheme = build_scheme(case.data,[step('s1')])
    with mock.patch.object(server,'_scheme_engine_head',return_value='a'*40), mock.patch.object(server.linux_runner,'image',return_value='engine:one'):
        first = server.run_scheme(scheme,engine='native')
        old = {p.relative_to(first['scheme_dir']):p.read_bytes() for p in Path(first['scheme_dir']).rglob('*') if p.is_file()}
        target, attr, value = ((server,'_scheme_engine_head',lambda:'b'*40) if changed=='engine' else
                               (server.linux_runner,'image',lambda:'engine:two') if changed=='image' else
                               (server.publication,'MANIFEST_VERSION','next-publication-version'))
        with mock.patch.object(target,attr,value):
            second = server.run_scheme(scheme,engine='native')
        assert second['scheme_dir'] != first['scheme_dir']
        assert len(case.calls) == 2
        assert all((Path(first['scheme_dir'])/p).read_bytes() == data for p,data in old.items())


def test_identical_execution_reuse_is_recorded(case):
    scheme = build_scheme(case.data,[step('s1')])
    first = server.run_scheme(scheme,engine='native')
    second = server.run_scheme(scheme,engine='native')
    assert len(case.calls) == 1
    assert second['engine_head'] and second['image'] == server.linux_runner.image()
    assert second['reused_from'] == str(Path(first['scheme_dir'])/'scheme_manifest.json')
    assert json.loads(Path(second['reused_from']).read_text())['reused_from'] == second['reused_from']


def test_archive_identity_hashes_code_content(tmp_path, monkeypatch):
    monkeypatch.setattr(server,'SUITE',str(tmp_path))
    for tree in ('skills','mcp'):
        (tmp_path/tree).mkdir()
        (tmp_path/tree/'source').write_text(tree)
    with mock.patch.object(server.subprocess,'run',side_effect=OSError):
        first = server._scheme_engine_head()
        assert server._scheme_engine_head() == first
        (tmp_path/'skills/source').write_text('changed')
        assert server._scheme_engine_head() != first


@pytest.mark.parametrize('short', [False, True])
def test_spec_only_legacy_directories_remain_untouched(case, short):
    scheme = build_scheme(case.data,[step('s1')])
    legacy = Path(case.runs)/'schemes'/(scheme['frozen_hash'][:16] if short else scheme['frozen_hash'])
    legacy.mkdir(parents=True)
    old = json.dumps({'frozen_hash':scheme['frozen_hash'], 'scheme_id':scheme['scheme_id']})
    (legacy/'scheme_manifest.json').write_text(old)
    first = server.run_scheme(scheme,engine='native')
    assert Path(first['scheme_dir']) != legacy
    assert (legacy/'scheme_manifest.json').read_text() == old
    assert not (legacy/'scheme_identity.json').exists()


@pytest.mark.parametrize('journal,rct', [('ama',False), ('generic',False), ('generic',True)])
def test_table1_preserves_module_reader_decisions(tmp_path, journal, rct):
    """Synthetic R capture: factor order, unweighted headers and row masks survive M09."""
    (tmp_path/'qc').mkdir()
    source = tmp_path/'table1_table1_data.csv'
    cols = ['variable','level','row_type','summary_stat','test_name','p_value','p_adjusted',
            'smd','overall','grp_Control','grp_Treatment','reader_label','reader_p_value','reader_p_adjusted']
    rows = [
        ['sex','NA','label','n_pct','fisher.test',.023,.046,.12,'33 (55%)','15 (50%)','18 (60%)','Sex: Alpha','.023'],
        ['cat6','NA','label','n_pct','fisher.test',.017,.034,.15,'NA','NA','NA','Clinical category','.017'],
        ['cat6','A','level','n_pct','fisher.test','NA','NA',.15,'36 (60%)','18 (60%)','18 (60%)','  Category A',''],
        ['cat6','B','level','n_pct','fisher.test','NA','NA',.15,'24 (40%)','12 (40%)','12 (40%)','  Category B',''],
        ['bmi_sim','NA','label','mean_sd','t.test',.4,.4,.03,'2 (0.3)','2 (0.3)','2 (0.3)','Body mass index','.4'],
        ['bmi_sim','NA','missing','mean_sd','t.test','NA','NA',.03,'3','1','2','  Missing',''],
    ]
    for r in rows:r.append(r[6])
    if rct:
        for r in rows:r[5]=r[6]='NA';r[-1]=r[-2]=''
    write_csv(source, [cols]+rows)
    p = '*P*' if journal=='ama' else 'P'
    layout = {'reader_label':'Characteristic','overall':'Overall (N = 60)',
              'grp_Control':'Control (unweighted N = 30)', 'grp_Treatment':'Treatment (unweighted N = 30)', 'smd':'SMD'}
    if not rct:layout.update(p_value=p,p_adjusted='BH-adjusted '+p)
    note = ('Binary variables show the count/percentage of one level only; the displayed level is stated in that variable\'s own row label. '
            + ('Per CONSORT 2010 Item 15, formal hypothesis testing was not performed.' if rct else 'Raw P values are reported alongside BH-adjusted values.'))
    meta = {v:{'label':l,'unit':u,'scale':s} for v,l,u,s in
            [('sex','Sex','',1),('cat6','Clinical category','',1),('bmi_sim','Body mass index','kg/m2',10)]}
    ctx = {'var_meta':meta,'labels_supplied':True,'required_variables':list(meta),'journal':journal,
           'table_layouts':{source.name:layout},'table_notes':{source.name:note}}
    target = tmp_path/'table1_table1.md'
    artifact = producer.render_table(tmp_path,'baseline-table',source,target,ctx)
    text = target.read_text()
    _,headers,display,foot = gate.markdown_table(text)
    assert headers == list(layout.values())
    assert '|   Missing | 3 | 1 | 2 |' in text
    assert 'Sex: Alpha' in text and 'Zeta' not in text
    assert not any(v in text for v in ('sex','cat6','bmi_sim','grp_'))
    assert display[4][1] == '20.00 (3.00)'
    assert display[5][1:4] == ['3','1','2']  # Missing counts never scale.
    assert all(r[headers.index('SMD')]=='' for r in (display[2],display[3],display[5]))
    if rct:
        assert 'CONSORT' in foot and not any('P'==h for h in headers)
    else:
        assert display[1][headers.index(p)] == ('.02' if journal=='ama' else '0.02')
        assert display[2][headers.index(p)] == ''
        assert display[0][headers.index('BH-adjusted '+p)] == ('.05' if journal=='ama' else '0.05')
    checks = gate.evaluate_artifact(tmp_path,artifact,ctx)['checks']
    assert {k:v for k,v in checks.items() if v['status']=='blocked'} == {}
    # The R capture cannot replace numeric source lineage with its own values.
    source.write_text(source.read_text().replace('0.023','0.9',1))
    assert gate.evaluate_artifact(tmp_path,artifact,ctx)['checks']['FT-T07']['status']=='blocked'


def test_table1_failed_p_decision_and_empty_column_omission(tmp_path):
    source=tmp_path/'table1_data.csv'
    write_csv(source,[['variable','row_type','summary_stat','reader_label','reader_p_value','p_value','smd','overall'],
                      ['arm','label','n_pct','Treatment','NC','NA','NA','4 (100%)']])
    ctx={'var_meta':{'arm':{'label':'Treatment','unit':'','scale':1}},'required_variables':['arm'],
         'labels_supplied':True,'table_layouts':{source.name:{'reader_label':'Characteristic','overall':'Overall (N = 4)','p_value':'P','smd':'SMD'}}}
    artifact=producer.render_table(tmp_path,'baseline-table',source,source.with_suffix('.md'),ctx)
    text=source.with_suffix('.md').read_text()
    assert '| Treatment | 4 (100.0%) | NC |' in text
    assert artifact['omitted_columns']==['SMD']
    assert 'Empty columns omitted: SMD.' in text
    assert gate.evaluate_artifact(tmp_path,artifact,ctx)['checks']['FT-T07']['status']=='pass'


@pytest.mark.parametrize('mapped', [False,True])
def test_assoc_subgroup_headers_and_stratum_effects_are_not_exposure_levels(tmp_path, mapped):
    (tmp_path/'qc').mkdir()
    source=tmp_path/'aw_subgroup_detail.csv'
    cols=['term','level','stratum_var','stratum','row_role','estimate','ci_low','ci_high','p_value','n_unweighted']
    rows=[['Overall','NA','NA','NA','NA',1.2,1.1,1.4,.01,120]]
    for variable in ('sex','smoke'):
        rows.append([variable,'NA',variable,'NA','subgroup_header','NA','NA','NA','NA','NA'])
        for level in ('0','1'):rows.append([level,'NA',variable,level,'NA',1.3,1.1,1.5,.02,60])
    write_csv(source,[cols]+rows)
    ctx={'var_meta':{v:{'label':l,'unit':'','scale':1} for v,l in [('bmi','Body mass index'),('sex','Sex'),('smoke','Smoking status')]},
         'required_variables':['bmi','sex','smoke'],'exposure_variable':'bmi','labels_supplied':True,
         'model_levels':{'sex':['0','1'],'smoke':['0','1']},
         'level_labels':{'sex':{'0':'Female','1':'Male'},'smoke':{'0':'Never','1':'Ever'}} if mapped else {}}
    target=source.with_suffix('.md')
    artifact=producer.render_table(tmp_path,'assoc-workflow',source,target,ctx)
    assert artifact['categories']==[]
    assert 'Reference' not in target.read_text()
    checks=gate.evaluate_artifact(tmp_path,artifact,ctx)['checks']
    assert {k:v for k,v in checks.items() if v['status']=='blocked'}=={}


@pytest.mark.parametrize('value,decision,expected', [('NA','NC','NC'),('NA','',''),('.04','.04','0.04')])
def test_table1_trend_p_decision_flows_through_produce(tmp_path, value, decision, expected):
    source=tmp_path/'table1_table1_data.csv'
    write_csv(source,[['variable','row_type','summary_stat','reader_label','overall','p_trend','reader_p_trend'],
                      ['arm','label','n_pct','Treatment','5 (100%)',value,decision]])
    target=tmp_path/'table1_table1.md'
    target.write_text('Original R-rendered table\n')
    capture={'module':'baseline-table','prefix':'table1','var_meta':{'arm':{'label':'Treatment','unit':'','scale':1}},
             'required_variables':['arm'],'labels_supplied':True,
             'table_layouts':{source.name:{'reader_label':'Characteristic','overall':'Overall (N = 5)','p_trend':'P for trend'}},
             'table_notes':{source.name:'Trend tests use the declared group order.'}}
    evidence=producer.produce(tmp_path,capture)
    assert len(evidence['artifacts'])==1
    artifact=evidence['artifacts'][0]
    _,headers,display,foot=gate.markdown_table(target.read_text())
    if expected:
        assert display[0][headers.index('P for trend')]==expected
    else:
        assert 'P for trend' in artifact['omitted_columns']
    assert 'Trend tests use the declared group order.' in foot
    assert gate.evaluate_artifact(tmp_path,artifact,evidence)['checks']['FT-T07']['status']=='pass'


@pytest.mark.parametrize('value,decision', [('NA','invented'),('1.1','NC'),('-0.2',''),('invalid','')])
def test_table1_p_decision_cannot_invent_or_hide_invalid_values(tmp_path, value, decision):
    source=tmp_path/'table1.csv'
    write_csv(source,[['p_value','reader_p_value'],[value,decision]])
    item=producer.cell(source.name,1,'p_value','table1_p')
    item['sources'].append(producer.pointer(source.name,1,'reader_p_value'))
    with pytest.raises(ValueError):gate.format_cell(item,tmp_path,{source.name:gate.digest(source)}, {})


@pytest.mark.parametrize('ticks', [('0.5', '1', '2'), ('1',)])
def test_forest_ticks_are_separate_from_variable_axis_title(figure, ticks):
    import fitz
    root, row, ctx = figure
    doc = fitz.open(root/row['pdf'])
    page = doc[0]
    title = 'OR for Body mass index (kg/m2)'
    # The centered null tick and title have the same font size and a small
    # vertical gap, like the real subgroup forest emitted by the R renderer.
    for tick in ticks:
        center = {'0.5':100, '1':220, '2':340}[tick]
        page.insert_text((center-fitz.get_text_length(tick, fontsize=8)/2, 260), tick, fontsize=8)
    page.insert_text((220-fitz.get_text_length(title, fontsize=8)/2, 272), title, fontsize=8)
    path = root/'forest_ticks.pdf'
    doc.save(path); doc.close()
    meta = {**ctx['var_meta'], 'bmi':{'label':'Body mass index','unit':'kg/m2','scale':1}}
    assert gate.pdf_title_caption_audit(path, meta, {}, set())['ok']
    # Separating ticks must not rescue an adjacent two-line exterior sentence.
    doc = fitz.open(path)
    for i, text in enumerate(('Observed values', 'improved')):
        doc[0].insert_text((80, 22+i*12), text, fontsize=8)
    sentence = root/'forest_sentence.pdf'
    doc.save(sentence); doc.close()
    audit = gate.pdf_title_caption_audit(sentence, meta, {}, set())
    assert not audit['ok']
    assert 'Observed values improved' in audit['unexpected_margin_or_caption_text']


@pytest.mark.parametrize('shape', ['collapsed', 'distinct', 'renamed'])
def test_table1_overall_collision_uses_exact_r_display_layout(tmp_path, shape):
    source = tmp_path/'table1_table1_data.csv'
    write_csv(source, [['variable','row_type','summary_stat','reader_label','overall','grp_Overall','grp_Treated'],
                       ['age','label','mean_sd','Age','50 (10)','40 (8)','60 (9)']])
    # Last assignment wins when R's out[[header]] collides. A separately named
    # overall column (including a renamed header) must retain its own source.
    layout = {'reader_label':'Characteristic'}
    if shape != 'collapsed':
        layout['overall'] = 'Overall (all participants, N = 20)' if shape == 'renamed' else 'Overall (N = 20)'
    layout.update(grp_Overall='Overall (N = 10)', grp_Treated='Treated (N = 10)')
    ctx = {'var_meta':{'age':{'label':'Age','unit':'','scale':1}}, 'labels_supplied':True,
           'required_variables':['age'], 'table_layouts':{source.name:layout}}
    artifact = producer.render_table(tmp_path,'baseline-table',source,source.with_suffix('.md'),ctx)
    _, headers, display, _ = gate.markdown_table(source.with_suffix('.md').read_text())
    assert headers == list(layout.values())
    assert display[0] == (['Age','40.00 (8.00)','60.00 (9.00)'] if shape == 'collapsed' else
                          ['Age','50.00 (10.00)','40.00 (8.00)','60.00 (9.00)'])
    checks = gate.evaluate_artifact(tmp_path, artifact, ctx)['checks']
    assert not {k:v for k,v in checks.items() if v['status']=='blocked'}


@pytest.mark.parametrize('texts,ok', [
    (['P-overall < 0.001','P-nonlinear < 0.001'], True),
    (['P for interaction = 0.02','P for trend < 0.001'], True),
    (['P = 0.02 (Egger)','P = 0.03 (Begg-Mazumdar)'], True),
    (['P-overall < 0.001','improved'], False),
    (['P for trend < 0.001 improved','P = 0.02'], False),
])
def test_statistical_annotation_blocks(figure, texts, ok):
    import fitz
    root, row, ctx = figure
    doc = fitz.open(root/row['pdf'])
    for i, text in enumerate(texts):
        doc[0].insert_text((80,100+i*12), text, fontsize=8)
    path = root/'annotations.pdf'
    doc.save(path); doc.close()
    assert gate.pdf_title_caption_audit(path, ctx['var_meta'], {}, set())['ok'] == ok


@pytest.mark.parametrize('rct', [False, True])
def test_table1_definitions_include_r_notes_and_methods_are_not_repeated(tmp_path, rct):
    source = tmp_path/'table1_table1_data.csv'
    write_csv(source, [['variable','row_type','summary_stat','reader_label','overall','test_name'],
                       ['icu','label','n_pct','ICU category','12 (60%)','t.test']])
    note = ('Data are presented as mean (SD), median (Q1, Q3), and n (%).\n'
            + ('Per CONSORT 2010 Item 15, formal hypothesis testing was not performed.\n' if rct else
               'P values are two-sided. Between-group comparisons used Student t test, as appropriate.\n')
            + '-- = not applicable/not computed at this row.')
    ctx = {'var_meta':{'icu':{'label':'ICU category','unit':'','scale':1}},
           'required_variables':['icu'],'labels_supplied':True,
           'table_layouts':{source.name:{'reader_label':'Characteristic','overall':'Overall (N = 20)'}},
           'table_notes':{source.name:note}}
    artifact = producer.render_table(tmp_path,'baseline-table',source,source.with_suffix('.md'),ctx)
    foot = gate.markdown_table(source.with_suffix('.md').read_text())[3]
    assert note in foot
    for abbreviation in ('SD','Q1','Q3','ICU'):
        assert producer.ABBREVIATIONS[abbreviation] in foot
        assert abbreviation in artifact['abbreviations']
    if not rct: assert foot.count('Student t test') == 1
    assert gate.evaluate_artifact(tmp_path,artifact,ctx)['checks']['FT-T06']['status'] == 'pass'
    # Footnote definitions remain a gate requirement after regeneration.
    target = source.with_suffix('.md')
    target.write_text(target.read_text().replace('standard deviation',''))
    artifact['sha256'] = gate.digest(target)
    assert gate.evaluate_artifact(tmp_path,artifact,ctx)['checks']['FT-T06']['status'] == 'blocked'


@pytest.mark.parametrize('effect,null', [('beta',0), ('OR',1), ('HR',1), ('RR',1), ('IRR',1)])
def test_model_reference_null_binds_to_source_effect_type(tmp_path, effect, null):
    source = tmp_path/'assoc_model_progression.csv'
    write_csv(source, [['term','level','effect_type','estimate','ci_low','ci_high','contrast'],
                       ['arm','A',effect,null,'NA','NA','reference'],
                       ['arm','B',effect,.5,.2,.8,'vs_reference']])
    ctx = {'var_meta':{'arm':{'label':'Treatment','unit':'','scale':1}},
           'required_variables':['arm'],'labels_supplied':True,'model_levels':{'arm':['A','B']}}
    artifact = producer.render_table(tmp_path,'assoc-workflow',source,source.with_suffix('.md'),ctx)
    assert 'Reference' in source.with_suffix('.md').read_text()
    assert gate.evaluate_artifact(tmp_path,artifact,ctx)['checks']['FT-T07']['status'] == 'pass'
    source.write_text(source.read_text().replace(f'A,{effect},{null}',f'A,{effect},{1-null}'))
    hashes = {source.name:gate.digest(source),'qc/model_levels.json':gate.digest(tmp_path/'qc/model_levels.json')}
    reference = next(c for c in artifact['cells'][0] if c.get('format')=='model_effect')
    with pytest.raises(ValueError, match='invalid reference effect'):
        gate.format_cell(reference,tmp_path,hashes,ctx['var_meta'])
