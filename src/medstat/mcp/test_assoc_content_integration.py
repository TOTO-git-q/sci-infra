"""Optional assoc tables retain scientific meaning after M09 projection."""
import csv,hashlib
import content_gate as gate
import content_producer as producer


def render(root,name,rows,headers=None):
    (root/'tables').mkdir();(root/'qc').mkdir()
    p=root/'tables'/name
    with p.open('w',newline='')as f:csv.writer(f).writerows(rows)
    digest=hashlib.sha256(p.read_bytes()).hexdigest()
    ctx={'module':'assoc-workflow','var_meta':{'arm':{'label':'Treatment','unit':'','scale':1}},'required_variables':['arm'],'labels_supplied':True,'model_levels':{},'reader_headers':{name:headers or {}}}
    row=producer.render_table(root,'assoc-workflow',p,p.with_suffix('.md'),ctx)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==digest
    return row,ctx,p.with_suffix('.md').read_text()


def test_ninety_percent_equivalence_keeps_tost_verdict_and_source_level(tmp_path):
    row,ctx,text=render(tmp_path,'q1_ni.csv',[
      ['term','estimate','ci_low','ci_high','ci_level','p_tost','verdict','margin','margin_lower','framing','model'],
      ['arm','.08','-.03','.19','.9','.004','equivalence was demonstrated','.5','-.5','equivalence','Model 3']])
    assert '90% CI'in text and '95% CI'not in text and 'TOST P'in text
    assert 'equivalence was demonstrated'in text and 'Lower margin'in text
    checked=gate.evaluate_artifact(tmp_path,row,ctx)
    assert checked['checks']['FT-T05']['status']=='blocked' # Formal95% rule is NOT relaxed.
    assert checked['checks']['FT-T07']['status']=='pass'


def test_ni_keeps_one_sided_p_margin_and_verdict(tmp_path):
    row,ctx,text=render(tmp_path,'n1_ni.csv',[
      ['term','estimate','ci_low','ci_high','ci_level','p_noninferiority','verdict','margin','direction'],
      ['arm','.08','-.03','.19','.9','.0008','non-inferiority was demonstrated','.3','higher-is-worse']])
    assert '90% CI'in text and 'Non-inferiority P'in text and 'higher-is-worse'in text
    assert 'non-inferiority was demonstrated'in text
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T07']['status']=='pass'


def test_rate_cluster_quantile_columns_are_source_bound_and_not_dropped(tmp_path):
    row,ctx,text=render(tmp_path,'rate_quantile_detail.csv',[
      ['quartile','n_unweighted','events','non_events','exposure_time','incidence_density','rate_unit','offset_unit_label','n_clusters_represented'],
      ['Q1','120','30','90','1250','24','1000','device-days','18']],
      {'exposure_time':'Device exposure, device-days','incidence_density':'Incidence density per 1000 device-days','n_clusters_represented':'Clusters represented (Hospital)'})
    for value in ['Device exposure, device-days','Incidence density per 1000 device-days','Clusters represented (Hospital)','Non-events','Events']:assert value in text
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T07']['status']=='pass'
    # Re-rendering the already transformed reader file is deterministic.
    p=tmp_path/'tables/rate_quantile_detail.csv';producer.render_table(tmp_path,'assoc-workflow',p,p.with_suffix('.md'),ctx)
    assert p.with_suffix('.md').read_text()==text


def test_binary_quantile_suppression_note_is_preserved(tmp_path):
    row,ctx,text=render(tmp_path,'binary_quantile_detail.csv',[
      ['quartile','note'],['(not applicable)','Binary exposure (0/1): no quantile table is produced; use the exposed versus unexposed contrast.']])
    assert 'Binary exposure (0/1)'in text and 'Q1'not in text
    assert gate.evaluate_artifact(tmp_path,row,ctx)['checks']['FT-T07']['status']=='pass'
