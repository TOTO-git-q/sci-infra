"""Design-only scheme routing, bounded diagnostics and full-hash directory identity."""
import copy,json,os
from pathlib import Path
from unittest import mock
import pytest
import server
import test_scheme as scheme_tests
from test_scheme import build_scheme,step

@pytest.fixture
def case():
    test=scheme_tests.SchemeUnitTests('test_steps_run_in_order_with_data_default_and_scheme_owned_outdir')
    test.setUp()
    try:yield test
    finally:test.tearDown();test.doCleanups()

def test_design_only_step_does_not_gain_data_but_explicit_data_is_not_silently_removed(case):
    p=step('ss',module='sample-size')
    assert 'data' not in server._scheme_step_args(p,case.data,case.data+'.snapshot')
    p['args']['data']=case.data
    assert server._scheme_step_args(p,case.data,case.data+'.snapshot')['data']==case.data+'.snapshot'
    p=step('fit',module='assoc-workflow')
    assert server._scheme_step_args(p,case.data,case.data+'.snapshot')['data']==case.data+'.snapshot'

@pytest.mark.parametrize('force',[False,True])
def test_short_hash_collision_refuses_before_runner_or_idempotent_return(case,force):
    first=build_scheme(case.data,[step('s1')]);done=server.run_scheme(first,engine='native')
    second=build_scheme(case.data,[step('s1')],scheme_id='different-full-identity')
    before=len(case.calls)
    with mock.patch.object(server,'_scheme_dir',return_value=done['scheme_dir']):
        with pytest.raises(server.SchemeRefusal,match='MS_SCHEME_HASH_COLLISION'):
            server.run_scheme(second,engine='native',force=force)
    assert len(case.calls)==before
    assert json.loads((Path(done['scheme_dir'])/'scheme_manifest.json').read_text())['frozen_hash']==first['frozen_hash']

def test_short_path_keeps_full_hash_and_review_lookup_and_legacy(case):
    scheme=build_scheme(case.data,[step('s1')]);done=server.run_scheme(scheme,engine='native')
    assert Path(done['scheme_dir']).name==done['execution_hash'][:16]
    assert done['frozen_hash']==scheme['frozen_hash'] and len(done['frozen_hash'])==64
    assert server._resolve_scheme_dir(scheme['frozen_hash'])==done['scheme_dir']
    assert server._resolve_scheme_dir(scheme['scheme_id'])==done['scheme_dir']
    legacy=Path(done['scheme_dir']).parent/scheme['frozen_hash']
    Path(done['scheme_dir']).rename(legacy)
    assert server._scheme_dir(scheme['frozen_hash'])==done['scheme_dir']
    assert server._resolve_scheme_dir(scheme['frozen_hash'])==str(legacy)
    rerun=server.run_scheme(scheme,engine='native')
    assert rerun['scheme_dir']==done['scheme_dir'] and not rerun.get('idempotent_return')
    assert (legacy/'scheme_manifest.json').is_file()

def test_missing_or_corrupt_identity_cannot_reuse_old_directory(case):
    scheme=build_scheme(case.data,[step('s1')]);directory=Path(server._scheme_dir(scheme['frozen_hash']));directory.mkdir(parents=True)
    (directory/'unrelated.csv').write_text('private old work')
    with pytest.raises(server.SchemeRefusal,match='MS_SCHEME_HASH_COLLISION'):server.run_scheme(scheme,engine='native')
    assert case.calls==[]

def test_failed_step_carries_redacted_engine_tail_not_input_rows(case):
    case.plan={'s1':{'exit_code':1}}
    original=server._execute_run
    raw='row_id,patient,lab\n123,InventedPerson,999\nError: MS_UNSUPPORTED_OPTION: /private/data.csv token=SECRET\nExecution halted'
    def fail(*args,**kw):
        result=original(*args,**kw);result['stderr_tail']=raw;return result
    with mock.patch.object(server,'_execute_run',fail):
        done=server.run_scheme(build_scheme(case.data,[step('s1')]),engine='native')
    record=done['steps'][0]
    assert record['status']=='failed' and record['stderr_redacted']
    assert 'MS_UNSUPPORTED_OPTION' in record['stderr_tail'] and 'Execution halted' in record['stderr_tail']
    assert all(secret not in record['stderr_tail'] for secret in ('InventedPerson','123','999','data.csv','SECRET','row_id'))
    assert len(server._scheme_stderr_tail(raw*1000))<=2000


def test_console_data_cannot_impersonate_public_reason_code():
    assert "MS_PRIVATE_PATIENT_123" not in server._scheme_stderr_tail("Error: MS_PRIVATE_PATIENT_123")


@pytest.mark.skipif(not os.path.isfile(os.environ.get('MEDSTAT_TEST_RSCRIPT','')),reason='Caller-owned native R required')
def test_actual_design_scheme_matches_standalone_tables_and_reports_explicit_data_refusal(tmp_path,monkeypatch):
    from test_publication import valid_contract
    runs=tmp_path/'runs';runs.mkdir();data=tmp_path/'synthetic.csv';data.write_text('a,b\n1,2\n')
    monkeypatch.setattr(server,'RUNS_ROOT',str(runs));monkeypatch.setattr(server,'RUN_REGISTRY',str(runs/'registry'))
    monkeypatch.setattr(server,'ALLOWED_ROOTS',list(server.ALLOWED_ROOTS)+[str(tmp_path)])
    monkeypatch.setattr(server,'NATIVE_RSCRIPT',os.environ['MEDSTAT_TEST_RSCRIPT'])
    args={'design':'prop_2sample','p1':.3,'p2':.2,'alpha':.05,'power':.8}
    single=server._execute_run('sample-size',dict(args,outdir=str(runs/'single')),'native',valid_contract())
    scheme=build_scheme(str(data),[step('ss','sample-size',args=args)])
    result=server.run_scheme(scheme,engine='native')
    assert single['exit_code']==0 and result['status']=='completed'
    assert len(Path(result['scheme_dir']).name)==16 and len(result['frozen_hash'])==64
    source=Path(single['outdir'])/'tables';target=Path(result['steps'][0]['outdir'])/'tables'
    assert source.is_dir() and target.is_dir()
    names={p.name for p in source.glob('*.csv')};assert names
    assert names=={p.name for p in target.glob('*.csv')}
    for name in names:assert (source/name).read_bytes()==(target/name).read_bytes(),name
    # Explicit unsupported participant data remains refused, not silently dropped.
    bad=build_scheme(str(data),[step('ss','sample-size',args=dict(args,data=str(data)))])
    refused=server.run_scheme(bad,engine='native')['steps'][0]
    assert refused['exit_code']!=0 and refused['status']=='failed'
    assert 'MS_UNSUPPORTED_OPTION' in refused['stderr_tail']
    assert str(data) not in refused['stderr_tail'] and '1,2' not in refused['stderr_tail']
