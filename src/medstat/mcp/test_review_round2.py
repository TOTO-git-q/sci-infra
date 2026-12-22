"""Round-two reviewer regressions; expected display values are independently fixed."""
import copy,csv,json
from pathlib import Path
import pytest
import content_gate as gate
from test_content_gate import figure, table, write_csv

@pytest.mark.parametrize('status,reported,expected',[
 ('ok','TRUE','200.000 (100.000, 300.000)'),
 ('not_requested','TRUE','200.000 (NR)'),
 ('not_estimable','TRUE','200.000 (NR)'),
 ('not_requested','FALSE','NR'),
 ('ok','FALSE','NR'),
])
def test_scaled_summary_precision_independent_oracle(tmp_path,status,reported,expected):
    p=tmp_path/'source.csv'
    write_csv(p,[['estimate','ci_low','ci_high','ci_status','reported'],[2,1,3,status,reported]])
    cell={'format':'summary_ci','sources':[{'path':p.name,'row':1,'column':c} for c in ('estimate','ci_low','ci_high')],
          'digits':3,'multiplier':100,'variable':'x','scale_role':'to_original'}
    assert gate.format_cell(cell,tmp_path,{p.name:gate.digest(p)},{'x':{'label':'Exposure','unit':'mg','scale':100}})==expected


def test_missing_interval_gate_rejects_consistently_wrong_unscaled_display(table):
    root,row,ctx=table
    source=root/'source.csv'
    write_csv(source,[['level','estimate','low','high','n','p','ci_status'],['Reference',2,1,3,1000,.12,'not_requested'],['High',2,1,3,1000,.003,'not_requested']])
    row['source_hashes']['source.csv']=gate.digest(source)
    ctx['var_meta']['x']['scale']=100
    for cells in row['cells']:
        cells[1].update(format='summary_ci',digits=3,multiplier=100,variable='x',scale_role='to_original')
        # CI columns use the actual names recognized by the source contract.
        for ptr in cells[1]['sources'][1:]:ptr['column']={'low':'ci_low','high':'ci_high'}[ptr['column']]
    source.write_text(source.read_text().replace('low,high','ci_low,ci_high'))
    row['source_hashes']['source.csv']=gate.digest(source)
    for expected,status in [('200.000 (NR)','pass'),('2.00 (NR)','blocked')]:
        # Deliberately do NOT ask the producer or format_cell for expected cells.
        headers=['Exposure (per 100 mg/L)','Summary (95% CI)','N','P']
        rows=[['Reference',expected,'1,000','0.12'],['High',expected,'1,000','0.003']]
        write_csv(root/'display.csv',[headers]+rows)
        (root/'table.md').write_text('**Association estimates**\n\n| '+' | '.join(headers)+' |\n| --- | --- | --- | --- |\n'+'\n'.join('| '+' | '.join(r)+' |'for r in rows)+'\n\nCI: confidence interval. NR: not reported. Wald test.\n')
        row['sha256']=gate.digest(root/'table.md')
        assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-T07']['status']==status

@pytest.mark.parametrize('position,border',[((90,120),False),((80,22),True)])
def test_sentence_is_blocked_inside_plot_or_with_large_border(figure,position,border):
    root,row,ctx=figure
    import fitz
    doc=fitz.open(root/row['pdf']);page=doc[0]
    if border:page.draw_rect(fitz.Rect(8,8,424,280))
    page.insert_text(position,'This exposure was associated with the outcome',fontsize=9)
    path=root/'injected.pdf';doc.save(path);doc.close()
    row['pdf']=path.name;row['source_hashes'][path.name]=gate.digest(path)
    row.update(plot_title='',plot_caption='')
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F01']['status']=='blocked'


def test_interior_wrapped_short_words_are_not_assumed_to_be_panel_labels(figure):
    root,row,ctx=figure
    import fitz
    doc=fitz.open(root/row['pdf']);p=doc[0]
    for n,word in enumerate(['This','is','a','long','title']):p.insert_text((80,110+n*12),word,fontsize=8)
    path=root/'wrapped.pdf';doc.save(path);doc.close()
    row['pdf']=path.name;row['source_hashes'][path.name]=gate.digest(path)
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F01']['status']=='blocked'


def test_original_study_label_is_hash_bound_not_an_arbitrary_whitelist(figure):
    root,row,ctx=figure
    (root/'tables').mkdir();source=root/'tables/study.csv'
    write_csv(source,[['study','year'],['Invented study label',2026]])
    ctx['artifacts']=[{'kind':'table','source_hashes':{'tables/study.csv':gate.digest(source)}}]
    labels=gate.figure_source_labels(root,ctx)
    assert 'invented study label (2026)'in labels
    source.write_text('study,year\nForged source,2026\n')
    with pytest.raises(ValueError,match='hash mismatch'):gate.figure_source_labels(root,ctx)


def test_only_actual_symlink_permission_errors_skip(monkeypatch,tmp_path):
    import test_content_gate
    def permission(*a,**kw):
        exc=OSError('synthetic Windows privilege refusal');exc.winerror=1314;raise exc
    monkeypatch.setattr(Path,'symlink_to',permission)
    with pytest.raises(pytest.skip.Exception):test_content_gate.test_source_symlink_and_traversal_forbidden(tmp_path)
    test_content_gate.test_source_traversal_forbidden(tmp_path)
    def other(*a,**kw):raise OSError('unexpected filesystem error')
    monkeypatch.setattr(Path,'symlink_to',other)
    with pytest.raises(OSError,match='unexpected'):test_content_gate.test_source_symlink_and_traversal_forbidden(tmp_path)


def test_display_csv_cannot_supply_its_own_figure_label_whitelist(tmp_path):
    (tmp_path/'tables').mkdir();p=tmp_path/'tables/forged.display.csv'
    write_csv(p,[['study'],['This unclassified title must be blocked']])
    ctx={'var_meta':{},'artifacts':[{'kind':'figure','source_hashes':{'tables/forged.display.csv':gate.digest(p)}}]}
    assert not gate.figure_source_labels(tmp_path,ctx)

@pytest.mark.parametrize('module,stem,inputs,expected',[
 ('its-analysis','its_counterfactual',{'intervention_label':'the','intervention_time':'2004-12'}, {'the (2004-12)'}),
 ('self-controlled','x_design_schematic',{'exposure_variable':'x','exposure_label':'MMR'}, {'mmr','start of mmr','start of subsequent mmr'}),
])
def test_resolved_role_labels_are_module_figure_and_hash_bound(tmp_path,module,stem,inputs,expected):
    (tmp_path/'provenance').mkdir();p=tmp_path/'provenance/run_figure_role_inputs.json'
    doc={'schema_version':'medstat.figure-role-inputs.v1','module':module,'inputs':inputs}
    p.write_text(json.dumps(doc));row={'pdf':'figures/'+stem+'.pdf','figure_role_inputs_path':p.relative_to(tmp_path).as_posix()}
    row['source_hashes']={row['figure_role_inputs_path']:gate.digest(p)};ctx={'module':module,'var_meta':{'x':{'label':'MMR vaccination','unit':'','scale':1}}}
    assert gate.figure_role_labels(tmp_path,row,ctx)==expected
    assert not gate.figure_role_labels(tmp_path,dict(row,pdf='figures/arbitrary_title.pdf'),ctx)
    with pytest.raises(ValueError,match='module mismatch'):gate.figure_role_labels(tmp_path,row,dict(ctx,module='assoc-workflow'))
    p.write_text(json.dumps(dict(doc,inputs=dict(inputs,allowed_titles=['An arbitrary scientific title']))))
    with pytest.raises(ValueError,match='hash mismatch'):gate.figure_role_labels(tmp_path,row,ctx)
    row['source_hashes'][row['figure_role_inputs_path']]=gate.digest(p)
    with pytest.raises(ValueError,match='role fields|role variable'):gate.figure_role_labels(tmp_path,row,ctx)


def test_cif_legend_uses_only_actual_event_and_stratum_pairs(tmp_path):
    (tmp_path/'provenance').mkdir();(tmp_path/'tables').mkdir()
    p=tmp_path/'provenance/cr_figure_role_inputs.json'
    p.write_text(json.dumps({'schema_version':'medstat.figure-role-inputs.v1','module':'competing-risks',
       'inputs':{'event_labels':{'1':'PCM','2':'Death','3':'Unused event'},'strata_labels':{'high':'high','low':'low'}}}))
    q=tmp_path/'tables/cr_cif_plot_support.csv';write_csv(q,[['outcome','strata'],['1','high'],['2','low']])
    row={'pdf':'figures/cr_cif_curves.pdf','figure_role_inputs_path':p.relative_to(tmp_path).as_posix(),
         'source_hashes':{p.relative_to(tmp_path).as_posix():gate.digest(p),q.relative_to(tmp_path).as_posix():gate.digest(q)}}
    assert gate.figure_role_labels(tmp_path,row,{'module':'competing-risks'})=={'pcm (high)','death (low)'}
    q.write_text('outcome,strata\n3,high\n')
    with pytest.raises(ValueError,match='support hash mismatch'):gate.figure_role_labels(tmp_path,row,{'module':'competing-risks'})


def test_role_binding_does_not_whitelist_nearby_prose(figure):
    root,row,ctx=figure
    import fitz
    labels={'the (2004-12)','start of subsequent mmr','pcm (high)'}
    doc=fitz.open(root/row['pdf']);page=doc[0]
    page.insert_text((80,110),'the (2004-12)',fontsize=8)
    page.insert_text((80,150),'The intervention improved every outcome',fontsize=8)
    path=root/'role-and-prose.pdf';doc.save(path);doc.close()
    result=gate.pdf_title_caption_audit(path,ctx['var_meta'],{},labels)
    assert not result['ok']
    assert 'the (2004-12)' not in result['unexpected_margin_or_caption_text']
    assert 'The intervention improved every outcome' in result['unexpected_margin_or_caption_text']


def test_adjacent_legends_remain_separate_bound_identities(figure):
    root,row,ctx=figure
    import fitz
    labels={'pcm (high)','pcm (low)','death (high)','death (low)'}
    doc=fitz.open(root/row['pdf']);page=doc[0]
    for i,text in enumerate(['PCM (high)','PCM (low)','Death (high)','Death (low)']):
        page.insert_text((80,110+i*12),text,fontsize=8)
    path=root/'adjacent-legends.pdf';doc.save(path);doc.close()
    assert gate.pdf_title_caption_audit(path,ctx['var_meta'],{},labels)['ok']


@pytest.mark.parametrize('alignment',['left','center','right'])
@pytest.mark.parametrize('variant',['exact','changed_word','extra_word','disconnected','missing_word'])
def test_wrapped_identity_requires_complete_exact_contiguous_text(figure,alignment,variant):
    root,row,ctx=figure
    import fitz
    labels={'start of subsequent mmr vaccination'}
    texts=['Start of subsequent MMR','vaccination']
    if variant=='changed_word':texts[1]='infection'
    if variant=='extra_word':texts.append('worked')
    if variant=='missing_word':texts.pop()
    doc=fitz.open(root/row['pdf']);page=doc[0]
    for i,text in enumerate(texts):
        width=fitz.get_text_length(text,fontsize=8)
        x=100 if alignment=='left' else 200-width/(2 if alignment=='center' else 1)
        y=110+i*(50 if variant=='disconnected' else 12)
        page.insert_text((x,y),text,fontsize=8)
    path=root/'wrapped-identity.pdf';doc.save(path);doc.close()
    result=gate.pdf_title_caption_audit(path,ctx['var_meta'],{},labels)
    assert result['ok']==(variant=='exact'),result


@pytest.mark.parametrize('alignment',['center','right'])
def test_centered_or_right_aligned_short_word_title_is_blocked(figure,alignment):
    root,row,ctx=figure
    import fitz
    doc=fitz.open(root/row['pdf']);page=doc[0]
    for i,text in enumerate(['This','is','a','long','title']):
        width=fitz.get_text_length(text,fontsize=8)
        x=200-width/(2 if alignment=='center' else 1)
        page.insert_text((x,110+i*12),text,fontsize=8)
    path=root/'aligned-title.pdf';doc.save(path);doc.close()
    assert not gate.pdf_title_caption_audit(path,ctx['var_meta'],{},())['ok']


@pytest.mark.parametrize('texts,labels',[
    (['N','600','600','600'],set()),
    (['Control','Events'],{'control'}),
    (['Study','atm','hpm','Overall'],{'atm','hpm'}),
    (['Weight','Training'],{'training'}),
    (['Excluded','n = 0'],set()),
])
def test_aligned_forest_cells_and_flow_counts_are_structural(figure,texts,labels):
    root,row,ctx=figure
    import fitz
    doc=fitz.open(root/row['pdf']);page=doc[0]
    for i,text in enumerate(texts):
        x=200-fitz.get_text_length(text,fontsize=8)
        page.insert_text((x,110+i*12),text,fontsize=8)
    path=root/'structural-column.pdf';doc.save(path);doc.close()
    assert gate.pdf_title_caption_audit(path,ctx['var_meta'],{},labels)['ok']
