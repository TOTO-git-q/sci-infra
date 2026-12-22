#!/usr/bin/env python3
"""Synthetic tests that the replay audit refuses geometry failures and waivers."""
import json
from pathlib import Path
import tempfile
import unittest
from replay_m09_display_repairs import audit, CASES, ENGINEERING

class DisplayReplayTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name);reports={}
        for module,pattern,blocked,additional in CASES:
            for ext in ('png','pdf'):
                name=pattern.replace('*','synthetic').rsplit('.',1)[0]+'.'+ext
                checks={x:{'status':'blocked' if x in blocked else 'pass'}
                        for x in ENGINEERING|additional|blocked}
                reports.setdefault(module,[]).append({'path':'figures/'+name,
                    'checks':checks,'submission_eligible':not blocked})
        for module,rows in reports.items():
            p=self.root/module/'artifacts/qc/content_gate.json';p.parent.mkdir(parents=True)
            p.write_text(json.dumps({'artifacts':rows}))
    def mutate(self,rule,value):
        p=self.root/'network-meta/artifacts/qc/content_gate.json';d=json.loads(p.read_text())
        row=next(a for a in d['artifacts'] if 'network_graph' in a['path'])
        row['checks'][rule]['status']=value;p.write_text(json.dumps(d))
    def test_repaired_engineering_and_retained_blocks(self):
        r=audit(self.root);self.assertTrue(r['pass']);self.assertEqual(r['artifact_checks'],28)
    def test_geometry_regression_is_rejected(self):
        self.mutate('FT-F03','blocked');self.assertFalse(audit(self.root)['pass'])
    def test_unresolved_family_waiver_is_rejected(self):
        self.mutate('FT-F04','pass');self.assertFalse(audit(self.root)['pass'])

if __name__=='__main__':unittest.main()
