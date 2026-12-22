"""M09 blocks publication readiness without invalidating completed science."""
import json
from unittest import mock

import publication
import server
from test_publication import base_manifest, valid_contract, complete_versions, observed_repository_versions


def test_finalizer_separates_content_gate_from_scientific_validation(tmp_path):
    (tmp_path/'tables').mkdir()
    (tmp_path/'tables/sample_size.md').write_text('| N |\n| --- |\n| 100 |\n')
    # Isolate finalizer wiring; other scientific/integrity checks retain their findings.
    content={'schema_version':'medstat.content-gate.v1','status':'blocked','module':'sample-size',
             'artifacts':[{'path':'tables/sample_size.md','publication_status':'blocked','ft_rules':['FT-T02'],
                           'checks':{'FT-T02':{'status':'blocked','detail':'missing label'}}}]}
    manifest=base_manifest(str(tmp_path))
    with mock.patch.object(publication.content_gate,'evaluate_run',return_value=content):
        result=publication.finalize_run(manifest,study_contract=valid_contract(),
                                       effect_validation={'ok':True,'canonical':[],'files':[],'errors':[]},
                                       software_versions=complete_versions(observed_repository_versions()),input_base=str(tmp_path))
    review=json.loads((tmp_path/result['publication_review']).read_text())
    assert result['scientific_validation_status']=='passed'
    assert result['content_gate']['status']=='blocked'
    assert result['status']=='blocked'
    assert server._step_status(result)=='completed'
    assert any(f['rule_id']=='FT-T02' and f['blocking'] for f in review['findings'])


def test_content_gate_never_masks_engine_failure():
    assert server._step_status({'exit_code':1,'content_gate':{'status':'blocked'}})=='failed'
    assert server._step_status({'exit_code':0,'timed_out':True,'content_gate':{'status':'pass'}})=='failed'


def test_display_derivative_is_not_an_effect_table_candidate(tmp_path):
    (tmp_path/'tables').mkdir()
    (tmp_path/'tables/rcs_effect_table.csv').write_text('term,estimate,ci_low,ci_high' + chr(10) + 'x,1.1,1.0,1.2' + chr(10))
    (tmp_path/'tables/rcs_effect_table_display.display.csv').write_text('Term,OR (95% CI)' + chr(10) + 'x,1.10 (1.00-1.20)' + chr(10))
    found=publication.find_effect_table_candidates(str(tmp_path))
    assert 'tables/rcs_effect_table_display.display.csv' not in found['invalid_named']
    assert 'tables/rcs_effect_table_display.display.csv' not in found['canonical']
