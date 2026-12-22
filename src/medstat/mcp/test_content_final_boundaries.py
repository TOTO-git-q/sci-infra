"""Final 0815Z boundary decision: applicability is not a scientific CI waiver."""
import copy,json
import pytest
import content_gate as gate
import module_output
from test_content_gate import figure

@pytest.mark.parametrize('family',['box','heatmap','network','balance','funnel','dca_curve'])
def test_explicit_ci_exempt_formal_family(figure,family):
    root,row,ctx=figure;row.update(figure_type=family,interval_geoms=[],interval_source=[],estimate_drawn=False)
    result=gate.evaluate_artifact(root,row,ctx)
    assert result['publication_status']=='pass',result

@pytest.mark.parametrize('line',[True,False,None])
def test_scatter_point_errorbars_cannot_cover_estimate_line(figure,line):
    root,row,ctx=figure;row.update(figure_type='scatter',estimate_line_drawn=line)
    result=gate.evaluate_artifact(root,row,ctx)
    assert (result['checks']['FT-F04']['status']=='pass') is (line is False)
    if line is True:
        row['interval_geoms']=['GeomRibbon']
        assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F04']['status']=='pass'

def test_composite_checks_each_panel_separately(figure):
    root,row,ctx=figure;panel=copy.deepcopy(row)
    row.update(figure_type='composite',panels=[panel,dict(figure_type='balance')])
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F04']['status']=='pass'
    row['panels'][1]=dict(figure_type='trend',estimate_drawn=True,interval_geoms=[],interval_source=[])
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F04']['status']=='blocked'
    row['panels']=[]
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F04']['status']=='blocked'
    row['panels']=[dict(figure_type='unknown')]
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F04']['status']=='blocked'

@pytest.mark.parametrize('module,path,scope',[
 ('corr-structure','figures/test_scree.png','diagnostic_only'),
 ('its-analysis','figures/test_residual_diagnostics.png','diagnostic_only'),
 ('cpm-pipeline','figures/test_calibration.png','diagnostic_only'),
 ('mendelian-randomization','figures/test_scatter.png','non_submission'),
 ('recurrent-events','figures/test_dual_panel.png','non_submission'),
 ('meta-engine','figures/bubble_age.png','non_submission')])
def test_suite_owned_exclusions_are_explicit_and_not_submission(tmp_path,module,path,scope):
    p=tmp_path/path;p.parent.mkdir();p.write_bytes(b'retained diagnostic')
    report=gate.evaluate_run(tmp_path,module)
    assert report['status']=='pass'
    assert report['submission_figures']==[]
    row=report['artifacts'][0]
    assert row['submission_scope']==scope and row['exclusion_reason']
    assert module_output.declared_metadata(path,module)['exportable'] is False

def test_producer_cannot_exclude_arbitrary_submission(figure):
    root,row,ctx=figure;row.update(submission_scope='non_submission',exclusion_reason='hide bad figure',interval_geoms=[])
    assert gate.evaluate_artifact(root,row,ctx)['checks']['FT-F04']['status']=='blocked'
    (root/'qc').mkdir();doc=dict(ctx,schema_version=gate.EVIDENCE_VERSION,module='assoc-workflow',required_variables=['x'],artifacts=[row])
    (root/'qc/test_content_evidence.json').write_text(json.dumps(doc))
    report=gate.evaluate_run(root,'assoc-workflow')
    assert report['status']=='blocked'
    assert not report['non_submission_figures']

def test_box_formality_preserves_actual_marks_and_unknown_support():
    meta=module_output.declared_metadata('figures/nma_transitivity_boxplots.png','network-meta')
    assert meta['figure_type']=='box' and meta['individual_marks'] is True
    assert meta['mark_unit']=='study_or_summary_unit' and meta['min_mark_n'] is None
    # The target-trial chart is aggregated percentile ranges, no outlier points.
    meta=module_output.declared_metadata('figures/weights_by_time.png','target-trial')
    assert meta['figure_type']=='distribution' and meta['min_mark_n'] is None
