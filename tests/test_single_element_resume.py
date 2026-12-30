"""Offline tests; fake ChemSpider responses only, no network or API keys."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import json
import sys
import unittest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "collection"))
import collect_chemspider_by_element as m

class FakeClient:
    def __init__(self, formulas=None, keys=None):
        self.keys = keys or ['FAKE_AUTHORIZED_KEY']
        self.index = 0
        self.generation = 0
        self.on_key_change = None
        self.rows = formulas or {}
        self.req = None
        self.forb = None
    def start(self, required, forbidden):
        self.req = set(required); self.forb = set(forbidden)
        return 'fake-query-id'
    def match(self):
        ret = []
        for rid, formula in self.rows.items():
            group, _ = m.parse_formula(formula)
            if group and self.req.issubset(group) and self.forb.isdisjoint(group):
                ret.append(rid)
        return ret
    def count(self, *_):
        return len(self.match())
    def ids(self, qid, n, page, generation):
        v = self.match()
        return v, len(v)!=n
    def formulas(self, ids):
        return {rid:self.rows[rid] for rid in ids}

class CollectorTests(unittest.TestCase):
    def test_formula_is_de_stoichiometrized(self):
        self.assertEqual(m.parse_formula('Sc2O3')[0], ('O','Sc'))
        self.assertEqual(m.parse_formula('ScO')[0], ('O','Sc'))
        self.assertEqual(m.parse_formula('Sc(NO3)3')[0], ('N','O','Sc'))
        self.assertEqual(m.parse_formula('ScD3')[0], None)
        self.assertEqual(m.parse_formula('ScT2')[0], None)
        self.assertEqual(m.parse_formula('Sc[2H]2')[0], None)
        self.assertEqual(m.parse_formula('Sc2')[0], None)

    def test_no_other_element_excluded_in_initial_filter(self):
        children=m.choose_partition(('Sc',),(),10)
        self.assertEqual(len(children),2)
        self.assertEqual(children[0][0], ('O','Sc'))
        self.assertEqual(children[1][1], ('O',))

    def test_small_branch_all_in_scope_sets_are_written(self):
        client=FakeClient({1:'Sc2O3',2:'ScO',3:'ScCl3',4:'ScTiO3',5:'ScD3',6:'Sc2',7:'ScOg4'})
        with TemporaryDirectory() as d:
            out=Path(d)/'Sc_compositions.txt'; cp=Path(d)/'Sc_compositions.progress.json'
            result=m.collect_one(client,element='Sc',output=out,checkpoint=cp,cap=10)
            self.assertFalse(result['paused'])
            self.assertEqual(out.read_text().splitlines(), ['Cl,Sc','O,Sc','O,Sc,Ti'])
            self.assertFalse(cp.exists())

    def test_checkpoint_pause_and_resume_without_repeating_completed_branch(self):
        client=FakeClient({1:'Sc2O3',2:'ScCl3'})
        with TemporaryDirectory() as d:
            out=Path(d)/'Sc_compositions.txt'; cp=Path(d)/'Sc_compositions.progress.json'
            r=m.collect_one(client,element='Sc',output=out,checkpoint=cp,cap=10,stop_after_branches=1)
            self.assertTrue(r['paused']); self.assertTrue(cp.exists());self.assertFalse(out.exists())
            self.assertEqual(json.loads(cp.read_text())['pending'], [])
            r=m.collect_one(FakeClient(),element='Sc',output=out,checkpoint=cp,cap=10)
            self.assertFalse(r['paused']); self.assertFalse(cp.exists()); self.assertEqual(len(r['compositions']),2)

    def test_failure_preserves_branch_and_no_final_file(self):
        client=FakeClient()
        with TemporaryDirectory() as d:
            out=Path(d)/'out.txt'; cp=Path(d)/'cp.json'
            with patch.object(m,'query_ids',side_effect=m.ExtractionError('test network error')):
                with self.assertRaisesRegex(m.ExtractionError,'network'):
                    m.collect_one(client,element='Sc',output=out,checkpoint=cp)
            s=json.loads(cp.read_text()); self.assertEqual(s['branches'],0)
            self.assertEqual(s['pending'][0][0],['Sc']);self.assertFalse(out.exists())

    def test_103_element_universe_and_exact_candidates(self):
        req=('Sc','O'); forbidden=tuple(sorted(m.UNIVERSE_SET-set(req)))
        self.assertEqual(len(forbidden),101)
        self.assertEqual(m.exact_candidates(req,forbidden,10),[('O','Sc')])

    def test_terminal_branch_probes_and_commits(self):
        req=['O','Sc']; forbidden=sorted(m.UNIVERSE_SET-set(req))
        with TemporaryDirectory() as d:
            out=Path(d)/'out.txt'; cp=Path(d)/'cp.json'
            cp.write_text(json.dumps({'version':1, 'signature':m.state_signature('Sc',10,1000),
                     'element':'Sc','compositions':[['Cl','Sc']],
                     'pending':[[req,forbidden]],'branches':42,'probes':0,
                     'records_inspected':3,'ignored':{},'key_index':0}),encoding='utf-8')
            with patch.object(m,'query_ids',return_value=(10000,None)), \
                 patch.object(m,'inspect_exact_candidate',return_value=True) as probe:
                result=m.collect_one(FakeClient(),element='Sc',output=out,checkpoint=cp)
            self.assertEqual(probe.call_count,1)
            self.assertEqual(result['compositions'],{('Cl','Sc'),('O','Sc')})
            self.assertFalse(cp.exists()); self.assertEqual(out.read_text().splitlines(),['Cl,Sc','O,Sc'])

    def test_terminal_probe_error_keeps_checkpoint(self):
        req=['O','Sc']; forbidden=sorted(m.UNIVERSE_SET-set(req))
        with TemporaryDirectory() as d:
            out=Path(d)/'out.txt';cp=Path(d)/'cp.json'
            cp.write_text(json.dumps({'version':1,'signature':m.state_signature('Sc',10,1000),
                     'element':'Sc','compositions':[], 'pending':[[req,forbidden]],
                     'branches':42,'probes':0,'records_inspected':0,'ignored':{},'key_index':0}))
            with patch.object(m,'query_ids',return_value=(10000,None)), \
                 patch.object(m,'inspect_exact_candidate',side_effect=m.ExtractionError('inconclusive')):
                with self.assertRaisesRegex(m.ExtractionError,'inconclusive'):
                    m.collect_one(FakeClient(),element='Sc',output=out,checkpoint=cp)
            self.assertEqual(json.loads(cp.read_text())['branches'],42)
            self.assertFalse(out.exists())

    def test_override_key_from_checkpoint(self):
        with TemporaryDirectory() as d:
            out=Path(d)/'out.txt';cp=Path(d)/'cp.json'
            cp.write_text(json.dumps({'version':1,'signature':m.state_signature('Sc',10,1000),
                     'element':'Sc','compositions':[], 'pending':[[['Sc'],[]]],
                     'branches':1,'probes':0,'records_inspected':0,'ignored':{},'key_index':0}))
            client=FakeClient(keys=['k1','k2'])
            m.collect_one(client,element='Sc',output=out,checkpoint=cp,start_key=2)
            self.assertEqual(client.index,1)

    def test_partial_export_only_reads_checkpoint(self):
        with TemporaryDirectory() as d:
            out=Path(d)/'out.txt';cp=Path(d)/'cp.json'
            cp.write_text(json.dumps({'version':1,'signature':m.state_signature('Sc',10,1000),
                     'element':'Sc','compositions':[['O','Sc']], 'pending':[[['Sc'],[]]],
                     'branches':1,'probes':0,'records_inspected':0,'ignored':{},'key_index':0}))
            before=cp.read_bytes()
            rc=m.main(['--element','Sc','--output',str(out),'--checkpoint',str(cp),'--export-partial'])
            self.assertEqual(rc,0)
            self.assertEqual(out.with_suffix('.partial.txt').read_text(),'O,Sc\n')
            self.assertEqual(before,cp.read_bytes())

    def test_api_quota_rotation_without_429_rate_evade(self):
        class Response:
            def __init__(self,status,text,content):
                self.status_code=status;self.text=text;self.content=content
                self.headers={}; self.ok=(status==200)
            def json(self):return self.content
        class Session:
            def __init__(self):self.n=0
            def request(self,*a,**kw):
                self.n+=1
                if self.n==1:return Response(403,'daily quota exceeded',None)
                return Response(200,'',{'queryId':'q'})
        client=m.ChemSpider(['fake1','fake2'],interval=0,session=Session())
        self.assertEqual(client.start(('Sc',),()),'q')
        self.assertEqual(client.index,1)

if __name__=='__main__':
    unittest.main(verbosity=2)
