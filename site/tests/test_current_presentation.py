"""Regression checks for a single current, reproducible reader account."""
from pathlib import Path
import importlib.util
import tempfile
import unittest
import json

SITE = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("current_presentation", SITE / "current_presentation.py")
presentation = importlib.util.module_from_spec(spec)
spec.loader.exec_module(presentation)


class CurrentPresentationTests(unittest.TestCase):
    @staticmethod
    def rank6_inventory():
        return {
            'rank6_edition': {'date': '2026-12-04', 'revision': '20261204f', 'models': 61},
            'documents': [{'path': 'manuscripts/rank6.pdf',
                           'kind': 'mathematical_manuscript', 'pages': 612}],
            'document_counts': {'mathematical_manuscripts': 12, 'verification_guides': 3,
                                'research_status_reports': 1},
            'totals': {'mathematical_manuscript': 1100, 'mathematical_manuscripts_and_guides': 1118,
                       'all_distinct_documents': 1125},
        }

    def test_consolidation_is_idempotent_and_keeps_current_routes(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "dist").mkdir()
            for name in ("index.html", "review.html", "unresolved.html"):
                (root / "dist" / name).write_bytes((SITE / "dist" / name).read_bytes())
            (root/'dist/downloads').mkdir(exist_ok=True)
            inventory = {
                'document_counts': {'mathematical_manuscripts': 12, 'verification_guides': 3,
                                    'research_status_reports': 1},
                'totals': {'mathematical_manuscript': 675, 'mathematical_manuscripts_and_guides': 693,
                           'all_distinct_documents': 700},
            }
            (root/'dist/downloads/current_manuscript_page_counts.json').write_text(json.dumps(inventory))
            presentation.apply(root)
            first = {p.name: p.read_bytes() for p in (root / "dist").glob("*.html")}
            presentation.apply(root)
            self.assertEqual(first, {p.name: p.read_bytes() for p in (root / "dist").glob("*.html")})
            home = (root / "dist/index.html").read_text()
            review = (root / "dist/review.html").read_text()
            self.assertIn("12 mathematical manuscripts: 675 pages; with 3 verification guides: 693; "
                          "with the current research-status report: 700.", home)
            self.assertEqual(home.count('id="frontier-update"'), 1)
            self.assertNotIn('id="correctness-update"', home)
            self.assertNotIn("Earlier manuscript inventory", home)
            self.assertIn("Current classification · 6 open questions", review)
            self.assertIn("4,404 general exclusions", review)
            self.assertIn("3,508 exclusions", review)
            self.assertNotIn("Seven rings remain open", review)
            self.assertNotIn("prepublication-review-2026-10-27.pdf", review)
            for route in ("./papers/frontier.pdf", "./downloads/current_remaining_cases.py",
                          "./downloads/Fusion-Ring-Frontier-Proofs-and-Checks.zip"):
                self.assertIn(route, review)
            self.assertIn(presentation.PROOFS, review)
            for identifier in ("R6_4_155", "R6_8_1660", "R8_3_928", "R8_3_941", "R8_3_1154", "R9_2_137"):
                self.assertIn("case.html?id=" + identifier, review)

    def test_rank6_edition_is_idempotent_and_separates_current_scope(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / 'dist/downloads').mkdir(parents=True)
            for name in ('index.html', 'review.html', 'unresolved.html'):
                (root / 'dist' / name).write_bytes((SITE / 'dist' / name).read_bytes())
            (root / 'dist/downloads/current_manuscript_page_counts.json').write_text(
                json.dumps(self.rank6_inventory()))
            self.assertEqual(presentation.apply(root), 3)
            first = {p.name: p.read_bytes() for p in (root / 'dist').glob('*.html')}
            self.assertEqual(presentation.apply(root), 3)
            self.assertEqual(first, {p.name: p.read_bytes() for p in (root / 'dist').glob('*.html')})
            home = (root / 'dist/index.html').read_text()
            review = (root / 'dist/review.html').read_text()
            unresolved = (root / 'dist/unresolved.html').read_text()
            self.assertIn('including the preserved historical frontier report: 1125.', home)
            self.assertIn('Rank six · complete classification', home)
            self.assertNotIn('id="rank6-frontier-rows"', home)
            self.assertEqual(home.count('id="frontier-update"'), 1)
            self.assertIn('Current frontier: three unresolved rings.', home)
            self.assertIn('Rank six · unrestricted classification', review)
            self.assertIn('612-page merged manuscript', review)
            self.assertIn('Research status · 4 December 2026 · edition 20261204f', review)
            self.assertIn('id="edition-date">4 DEC 2026</span>', home)
            self.assertIn('Research snapshot · 4 December 2026', home)
            self.assertIn('61 based rings', review)
            self.assertIn('href="./papers/rank6.pdf#nameddest=theorem.1.1">Theorem 1.1</a>', review)
            self.assertIn('href="./papers/rank6.pdf#nameddest=table.1.2">Table 1.2</a>', review)
            self.assertIn('25,421 rings: 25,362 exclusions and 59 realized rings', review)
            self.assertIn('Current classification · 3 open questions', review)
            self.assertIn('4,404 general exclusions, 94 unitary models and 2 unresolved cases', review)
            self.assertIn('3,508 exclusions, 17 unitary models and 2 unresolved', review)
            self.assertIn('Historical frontier-stage report · PDF', review)
            self.assertIn('All 3 open fusion tensors', review)
            self.assertIn('all three open fusion tensors', unresolved)
            open_section = review.split('<h2>The three remaining questions</h2>', 1)[1].split(
                '<h2>Completed ranges</h2>', 1)[0]
            for identifier in ('R8_3_928', 'R8_3_1154', 'R9_2_137'):
                self.assertIn('case.html?id=' + identifier, open_section)
            for identifier in ('R6_4_155', 'R6_8_1660', 'R8_3_941'):
                self.assertNotIn(identifier, open_section)
                self.assertIn('case.html?id=' + identifier, review)

    def test_corrected_rank_seven_in_both_presentations(self):
        for inventory in ({}, self.rank6_inventory()):
            review = presentation.review_body(inventory)
            self.assertEqual(review.count('id="rank-seven-m5"'), 1)
            self.assertIn("9,978 admit no complex categorification and 28 have unitary models", review)
            for identifier in ("R7_4_35", "R7_4_2665", "R7_4_2", "R7_4_2019"):
                self.assertIn(f'case.html?id={identifier}"', review)
        self.assertIn("1,433,508 exclusions, 529 unitary models", review)
        inventory = self.rank6_inventory()
        inventory["rank7_correction"] = {"date": "2026-12-13"}
        review = presentation.review_body(inventory)
        self.assertIn("Research status · 13 December 2026 · rank-seven correction", review)
        self.assertIn('./downloads/rank7-corrected-through-m5.zip', review)

    def test_rank6_edition_requires_one_verified_canonical_page_count(self):
        for pages in (None, 0, -1, 612.0, True, '612'):
            with self.subTest(pages=pages):
                inventory = self.rank6_inventory()
                inventory['documents'][0]['pages'] = pages
                with self.assertRaisesRegex(ValueError, 'canonical rank-six page count'):
                    presentation.review_body(inventory)
        for copies in (0, 2):
            with self.subTest(copies=copies):
                inventory = self.rank6_inventory()
                inventory['documents'] *= copies
                with self.assertRaisesRegex(ValueError, 'canonical rank-six page count'):
                    presentation.review_body(inventory)


if __name__ == "__main__":
    unittest.main()
