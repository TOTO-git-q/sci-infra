"""M-05: actual --help output, not a fabricated flag list."""
from pathlib import Path
import os
import re
import subprocess
import unittest
import server
ROOT=Path(__file__).resolve().parents[1]
PUBLIC={'data','outdir','prefix','seed','lang','labels','labels-file','spec','force'}
class CLIConventionsTests(unittest.TestCase):
    def test_bool_placeholder_accepts_angle_types(self):
        self.assertEqual({'force','switch'},server._parse_bool_flags('--force <BOOL> value\n--switch true|false value\n--seed <INT> integer'))

    @unittest.skipUnless(os.environ.get('MEDSTAT_RSCRIPT'),'actual Rscript required')
    def test_target_trial_rejected_examples_are_not_advertised_flags(self):
        script=ROOT/'skills/target-trial/scripts/run_tte.R'
        run=subprocess.run([os.environ['MEDSTAT_RSCRIPT'],str(script),'--help'],capture_output=True,text=True,timeout=120)
        self.assertEqual(0,run.returncode,run.stderr)
        flags=set(re.findall(r'^\s*--([A-Za-z0-9][A-Za-z0-9-]*)\s+\S+',run.stdout,re.M))
        for flag in ('nonsense','overwrit'):
            self.assertNotIn(flag,flags)
            refused=subprocess.run([os.environ['MEDSTAT_RSCRIPT'],str(script),'--'+flag,'true'],capture_output=True,text=True,timeout=120)
            self.assertNotEqual(0,refused.returncode)
            self.assertIn('MS_INVALID_CONFIG',refused.stdout+refused.stderr)

    @unittest.skipUnless(os.environ.get('MEDSTAT_RSCRIPT'),'actual Rscript required')
    def test_every_real_help_lists_public_flags_and_booleans(self):
        for module,entry in server._modules().items():
            with self.subTest(module=module):
                run=subprocess.run([os.environ['MEDSTAT_RSCRIPT'],str(ROOT/'skills'/module/entry),'--help'],capture_output=True,text=True,timeout=120)
                self.assertEqual(0,run.returncode,run.stderr)
                flags=set(re.findall(r'^\s*--([A-Za-z0-9][A-Za-z0-9-]*)\s+\S+',run.stdout,re.M))
                self.assertFalse(PUBLIC-flags, f'{module}: missing {PUBLIC-flags}')
                self.assertIn('force',server._parse_bool_flags(run.stdout))
                for line in run.stdout.splitlines():
                    match=re.match(r'^\s*--([\w-]+)\s+(?:true\|false|false\|true|BOOL|<BOOL>)\b',line)
                    if match:self.assertIn(match[1],server._parse_bool_flags(run.stdout))

if __name__=='__main__':unittest.main()
