"""Offline tests; no network and no ChemSpider credentials required."""
import importlib.util
import os
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "collection"))
import collect_chemspider_by_element as cs
import merge_composition_files as merge


class StubResponse:
    def __init__(self, status, body, headers=None):
        self.status_code = status
        self.ok = 200 <= status < 300
        self._body = body
        self.text = str(body)
        self.headers = headers or {}

    def json(self):
        return self._body


class StubSession:
    def __init__(self, responses):
        self.responses = iter(responses)
        self.calls = []

    def request(self, *args, **kwargs):
        self.calls.append((args, kwargs))
        return next(self.responses)


class FormulaTests(unittest.TestCase):
    def test_same_element_set_different_stoichiometry(self):
        a, msg = cs.parse_formula("Sc2O3")
        b, msg2 = cs.parse_formula("ScO")
        self.assertEqual((a, b), (("O", "Sc"), ("O", "Sc")))
        self.assertEqual((msg, msg2), ("ok", "ok"))

    def test_brackets_and_multiple_elements(self):
        self.assertEqual(cs.parse_formula("Sc(NO3)3")[0], ("N", "O", "Sc"))

    def test_isotope_labels_filtered(self):
        for f in ("ScD3", "ScT2", "Sc[2H]2", "^3HScO"):
            with self.subTest(f=f):
                self.assertIsNone(cs.parse_formula(f)[0])

    def test_valid_multiletter_element_symbols(self):
        self.assertEqual(cs.parse_formula("ScTiO3")[0], ("O", "Sc", "Ti"))
        self.assertEqual(cs.parse_formula("ScTe2")[0], ("Sc", "Te"))
        self.assertEqual(cs.parse_formula("ScMnO3")[0], ("Mn", "O", "Sc"))

    def test_elemental_substances_filtered(self):
        for formula in ("Sc", "Sc2"):
            self.assertIsNone(cs.parse_formula(formula)[0])

    def test_branch_partitions(self):
        branches = cs.split_branch(("Sc",), tuple(), 10)
        self.assertEqual(len(branches), 2)
        included, excluded = branches
        self.assertIn("Sc", included[0])
        split_element = (set(included[0]) - {"Sc"}).pop()
        self.assertIn(split_element, excluded[1])

    def test_key_rotates_on_explicit_quota(self):
        sess = StubSession([
            StubResponse(403, "daily request limit exceeded"),
            StubResponse(200, {"queryId": "abc"}),
        ])
        client = cs.ChemSpider(["not-real-key-1", "not-real-key-2"],
                               interval=0, session=sess)
        self.assertEqual(client.start(("Sc",), tuple()), "abc")
        self.assertEqual(client.index, 1)
        self.assertEqual(len(sess.calls), 2)

    def test_single_output_atomic_and_sorted(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "Sc_compositions.txt"
            cs.save_one_file(target, {("O", "Sc"), ("N", "O", "Sc"), ("Cl", "Sc")})
            self.assertEqual(target.read_text().splitlines(),
                             ["Cl,Sc", "O,Sc", "N,O,Sc"])
            self.assertEqual(len(list(Path(tmp).iterdir())), 1)

    def test_merge_removes_duplicates(self):
        with tempfile.TemporaryDirectory() as tmp:
            a, b = Path(tmp) / "a.txt", Path(tmp) / "b.txt"
            a.write_text("O,Sc\nCl,Sc\n", encoding="utf-8")
            b.write_text("O,Sc\nN,O,Sc\n", encoding="utf-8")
            self.assertEqual(merge.read_compositions([a, b]),
                             [("Cl", "Sc"), ("O", "Sc"), ("N", "O", "Sc")])


if __name__ == "__main__":
    unittest.main()
