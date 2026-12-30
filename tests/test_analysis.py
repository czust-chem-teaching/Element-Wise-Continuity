"""Small synthetic checks, not a replacement for the complete 103/78 dataset run."""
from pathlib import Path
import sys
import tempfile
import unittest
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from continuity_core import read_compositions, traceable_elements, summary, apply_additions
from masking_benchmark import benchmark
from frequency_preserving_null import prepare, decode, mix_layer, frequency_signature
from reproduce_repairs import candidates


class ContinuityTests(unittest.TestCase):
    def test_deep_gap_not_visible_from_parent_count(self):
        records={tuple(sorted(x)) for x in [
            ('C','H'),('H','N'),('N','O'),
            ('C','H','N'),('C','H','O'),('C','N','O'),('H','N','O'),
            ('C','H','N','O')]}
        base=traceable_elements(records)
        target=('C','H','N','O')
        self.assertEqual(base[target],frozenset(target))
        after=traceable_elements(records-{('C','H')})
        self.assertNotIn('C',after[target])
        stats=benchmark(records,rank=False,progress=0)
        self.assertGreaterEqual(stats['unchanged_parent_events'],1)

    def test_read_canonical_and_duplicate_rejection(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/'a.txt'
            p.write_text('O,Sc\nSc,Cl\n',encoding='utf-8')
            self.assertEqual(read_compositions(p),{('O','Sc'),('Cl','Sc')})
            p.write_text('O,Sc\nSc,O\n',encoding='utf-8')
            with self.assertRaises(ValueError):read_compositions(p)

    def test_tier_candidate_list_from_si(self):
        tiers=candidates(ROOT/'validation'/'literature_candidates.csv')
        self.assertEqual([len(tiers[x]) for x in ('A','B','C')],[10,5,1])

    def test_null_swap_preserves_every_element_by_order(self):
        records={tuple(sorted(x)) for x in [
            ('C','H'),('C','N'),('C','O'),('H','N'),('H','O'),('N','O'),
            ('C','H','N'),('C','H','O'),('C','N','O'),('H','N','O')]}
        elements,states=prepare(records)
        for k,state in states.items():
            mix_layer(*state,1000,20261129+k)
        shuffled=decode(elements,states)
        self.assertEqual(len(shuffled),len(records))
        self.assertEqual(frequency_signature(shuffled),frequency_signature(records))

    def test_additions_restore(self):
        records={('C','N'),('C','H','N')}
        result=apply_additions(records,{('H','N')})
        self.assertEqual(result['restored'],1)

if __name__=='__main__':unittest.main()
