"""Render the single current reader account after all publication stages.

This module changes presentation only. Accepted ledgers and proof archives
remain the responsibility of their publication modules.
"""
from datetime import date
from pathlib import Path
import re,json,sys,html
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"tools"))
from frontier import FINDINGS,REMAINING

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from revised_series import apply as apply_revised, read_series

PROOFS = "https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/evidence/frontier/README.md"


RANK_SEVEN_SECTION = """<section id="rank-seven-m5"><details class="review-details" open><summary>Rank seven · complete through multiplicity five</summary>
      <p>Of the 10,006 supplied rings, 9,978 admit no complex categorification and 28 have unitary models. At exact multiplicity four, only <a href="./case.html?id=R7_4_2">R7_4_2</a> and <a href="./case.html?id=R7_4_2019">R7_4_2019</a> have models.</p>
      <p><strong>Correction · 13 December 2026.</strong> The actions used in the former Theorems 38 and 39 fix the quotient generator. Both realization claims have been withdrawn. The revised manuscript excludes <a href="./case.html?id=R7_4_35">R7_4_35</a> and <a href="./case.html?id=R7_4_2665">R7_4_2665</a> by an independent argument using twist orders in the Drinfeld center.</p>
      <p>Independent checks covered tensor validity and uniqueness. Completeness rests on the producer’s completion record. The full enumeration was not repeated.</p>
      <p><a href="./papers/rank7.pdf">Rank-seven manuscript →</a> · <a href="./downloads/rank7-corrected-through-m5.zip" download>Corrected supplement · ZIP</a> · <a href="./records.html?rank=7&amp;m=4&amp;status=realized">Models at multiplicity four →</a></p>
    </details></section>"""


def rank6_review_body(inventory, rank5_section):
    """Render the merged edition without changing the earlier frontier account."""
    papers = [row for row in inventory.get("documents", [])
              if row["path"] == "manuscripts/rank6.pdf"
              and row["kind"] == "mathematical_manuscript"]
    if len(papers) != 1 or type(papers[0]["pages"]) is not int or papers[0]["pages"] < 1:
        raise ValueError("Expected one current canonical rank-six page count")
    body = '''
    <nav class="review-nav" aria-label="Research navigation"><a href="./">← Ring atlas</a><a href="./unresolved.html">Open cases</a><a href="./#papers">Manuscripts</a><a href="./constructions.html">New fusion categories</a><a href="./theory.html">Theory &amp; definitions</a></nav>
    <p class="review-meta">Research status · RANK6_DATE · edition RANK6_REVISION</p>
    <h1>Research status<br><em>&amp; verification</em></h1>
    <p class="lead">One current account of the classification, its remaining questions, and what the available checks establish.</p>
    <aside class="review-panel" aria-labelledby="caution-heading"><h2 id="caution-heading">AI-generated research · verification pending</h2><p>The proofs and computations have not yet received independent human verification or Lean formalization. Exact checks establish their stated computational scope; they do not replace the categorical arguments.</p></aside>
    RANK5_EDITION
    <section class="review-panel" id="rank-six"><h2>Rank six · unrestricted classification</h2><p>The current RANK6_PAGE_COUNT-page merged manuscript, <cite>Grothendieck rings of complex fusion categories: rank 6</cite>, proves that every complex fusion category of rank six admits a spherical structure and classifies exactly <strong>61 based rings</strong> up to isomorphism in <a href="./papers/rank6.pdf#nameddest=theorem.1.1">Theorem 1.1</a>. <a href="./papers/rank6.pdf#nameddest=table.1.2">Table 1.2</a> identifies the four new realizations. Its thirteen chapters combine the general reduction, classification, categorical constructions and exact certificates in one paper.</p><p>The historical census through multiplicity nine contains <strong>25,421 rings: 25,362 exclusions and 59 realized rings, with no unresolved case</strong>. Of those 59 models, 58 are unitary; R6_2_124 has no pseudo-unitary categorification. The two additional unitary models, the half-E₆ extension at multiplicity sixteen and the C₅+40 near-group category at multiplicity forty, lie outside that census. The sharp maxima <strong>μ = 40</strong> and <strong>FPdim = 810 + 360√5</strong> follow from the completed classification; they are not independent cutoffs for the historical enumeration.</p><p><a href="./papers/rank6.pdf">Current merged paper · PDF</a> · <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/rank6.tex">LaTeX source ↗</a> · <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/supplements/rank6/merged/README.md">Exact replay and reading guide ↗</a> · <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/hexagon/rank6-revision-letter.pdf">Revision letter ↗</a></p></section>
    <section class="review-panel" id="current-frontier"><h2>Current classification · 3 open questions</h2><p>The merged manuscript constructs unitary realizations of <a href="./case.html?id=R6_4_155">R6_4_155</a> and <a href="./case.html?id=R6_8_1660">R6_8_1660</a>, and the rank-eight Morita model <a href="./case.html?id=R8_3_941">R8_3_941</a>. These three cases have left the unresolved list.</p><p>The remaining cases are <strong>R8_3_928, R8_3_1154 and R9_2_137</strong>. Their necessary structural constraints do not yet give a categorical construction or a general exclusion.</p><p><a href="./unresolved.html">Explore the three open cases →</a> · <a href="./papers/frontier.pdf">Historical frontier-stage report · PDF</a> · <a href="PROOFS">Preserved frontier proofs and exact commands ↗</a> · <a href="./downloads/Fusion-Ring-Frontier-Proofs-and-Checks.zip" download>Historical frontier proofs and checks · ZIP</a></p></section>
    <div class="review-panel" id="review-outcome"><h2>Classification counts and scope</h2><p>Rank eight through multiplicity three has <strong>4,404 general exclusions, 94 unitary models and 2 unresolved cases</strong>. Exact multiplicity three contributes 3,508 exclusions, 17 unitary models and 2 unresolved.</p><p>Rank nine through multiplicity two has 2,148 general exclusions, 76 unitary models and one unresolved case. Exact multiplicity two contributes 2,046 exclusions, 36 models and one unresolved.</p><p>The <strong>1,434,042 rings</strong> in the bounded census comprise 1,433,508 exclusions, 529 unitary models, one other realized ring, one pseudo-unitary model whose unitarity is unproved, and three unresolved cases. The two additional rank-six models are recorded separately because they lie outside the historical census.</p><p><a href="./records.html">Full census and individual records →</a> · <a href="./#classification">Classification by rank →</a></p></div>
    <h2>The three remaining questions</h2>
    <section id="rank-eight-m3"><details class="review-details"><summary>Rank eight · two remaining cases</summary><p><a href="./case.html?id=R8_3_928"><strong>R8_3_928.</strong></a> FINDING_R8_3_928 <a href="https://anyonatlas.org/data/B20-02148" target="_blank" rel="noopener">B20-02148 in The Anyon Atlas ↗</a></p><p><a href="./case.html?id=R8_3_1154"><strong>R8_3_1154.</strong></a> FINDING_R8_3_1154</p><p><a href="./papers/rank8.pdf">Rank-eight background manuscript →</a> · <a href="./papers/rank6.pdf">New Morita realization in the merged rank-six paper →</a></p></details></section>
    <section id="rank-nine-m2"><details class="review-details"><summary>Rank nine · R9_2_137</summary><p>FINDING_R9_2_137</p><p><a href="./case.html?id=R9_2_137">Case record and proof →</a> · <a href="./papers/rank9-m2.pdf">Unified rank-nine multiplicity-two manuscript</a></p></details></section>
    <h2>Completed ranges</h2>
    <p>Ranks two through six have unrestricted classification claims. Higher ranks retain the explicit census bounds shown in the Atlas; completeness outside those bounds is not asserted.</p>
    RANK_SEVEN_SECTION
    <section id="rank-ten-m1"><details class="review-details"><summary>Rank ten · multiplicity one complete</summary><p>All 194 rings are decided: 136 general exclusions and 58 unitary models. R10_1_189 is identified in the classical SU(4)_6 conformal-embedding module category by matching all 1,000 tensor coefficients.</p><p><a href="./papers/rank9-rank10-m1.pdf">Ranks nine–ten manuscript →</a></p></details></section>
    <section id="rank-eleven-m1"><details class="review-details"><summary>Rank eleven · multiplicity one complete</summary><p>All 182 supplied rings are decided: 155 general exclusions and 27 unitary models.</p><p><a href="./papers/rank11.pdf">Rank-eleven manuscript →</a></p></details></section>
    <section id="rank-twelve"><details class="review-details"><summary>Rank twelve · multiplicity one complete</summary><p>All 632 supplied rings are decided: 480 general exclusions and 152 models. Exactly 151 models are known unitary. R12_1_623 has a complex and pseudo-unitary realization; its unitarity remains unproved.</p><p><a href="./papers/rank12.pdf">Rank-twelve manuscript →</a></p></details></section>
    <h2>What has been verified</h2>
    <p>The project distinguishes categorical hypotheses and cited theorems from tensor identities, finite-domain certificates, source hashes and publication checks. Passing scalar or matrix checks does not establish a missing categorical premise.</p>
    <p>The rank-six replay checks all 61 model tensors and their pairwise distinctions, the 25,421-row census overlay, and the exact C₅+40 reconstruction data. The near-group check regenerates the tensor, verifies linear and Gram identities in characteristic zero, and checks the complete defining equation families with certified finite-field evaluation and an integer-height bound. A <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/supplements/rank6/merged/certification/round_e/dense_reconstruction.json">second implementation</a> tests all 6,553,600 external cubic entries at each of 256 evaluations over four split primes. The reconstruction theorem and the global exhaustion arguments are given in the manuscript.</p>
    <p>The preserved frontier stage records 28 finite checks, including the six rational separators for the R8_3_1768 exclusion, nine exact certificates excluding the positive TY sign for R9_2_137, and the complete B20-02148 modular-data comparison. These records retain their historical scope. The negative-sign rational witness remains a necessary-system witness, and the inherited general-complex gates and center-domain theorems remain explicit dependencies.</p>
    <details class="review-details"><summary>Proof repairs and reproducibility</summary><p>For R8_3_436, the earlier unitarity-dependent parameterization premise remains withdrawn; its general exclusion uses an independent spherical-equivariantization and formal-codegree proof. The rank-eight manuscript also includes the R8_2_24 rigidity argument.</p><p>Original evidence retains its source context. The published runners check current tensors, source bindings and saved certificates without treating an obsolete research snapshot as a new classification decision. The earlier frontier PDF and archive retain their original bytes; the current merged rank-six paper supplies the later constructions.</p><p><a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/supplements/rank6/merged/README.md">Rank-six commands and dependencies ↗</a> · <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/docs/VERIFY.md">Complete verification guide ↗</a></p></details>
    <h3>Read and reproduce</h3><p><a href="./#papers">Current manuscripts</a> · <a href="./data/current_publication_revision.json" download>Publication checksums</a> · <a href="./downloads/current_remaining_cases.py" download>All 3 open fusion tensors</a> · <a href="./downloads/Fusion-Ring-Frontier-Proofs-and-Checks.zip" download>Historical frontier proof archive</a></p>
    <p>If you find an error, a <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/issues">repository issue</a> naming the ring, theorem and failing step will support a precise mathematical review.</p>
    <hr><nav class="review-nav" aria-label="Continue reading"><a href="./#papers">Read the manuscripts →</a><a href="./records.html">Explore case records →</a><a href="./unresolved.html">Open questions →</a></nav>
    '''.replace("RANK_SEVEN_SECTION", RANK_SEVEN_SECTION).replace("PROOFS", PROOFS).replace("RANK5_EDITION", rank5_section).replace("RANK6_PAGE_COUNT", str(papers[0]["pages"]))
    stamp = date.fromisoformat(inventory.get("rank7_correction", inventory["rank6_edition"])["date"])
    if inventory.get("rank7_correction"):
        body = body.replace(" · edition RANK6_REVISION", " · rank-seven correction")
    body = body.replace("RANK6_DATE", f"{stamp.day} {stamp:%B %Y}")
    body = body.replace("RANK6_REVISION", html.escape(inventory["rank6_edition"]["revision"]))
    for rid in ("R8_3_928", "R8_3_1154", "R9_2_137"):
        marker = "FINDING_" + rid
        if body.count(marker) != 1:
            raise ValueError("Missing current case paragraph: " + rid)
        body = body.replace(marker, html.escape(FINDINGS[rid][0]))
    return body


def review_body(inventory):
    rank5_active = inventory.get("rank5_edition", {}).get("date") == "2026-11-24"
    rank5_section = ""
    if rank5_active:
        papers = [row for row in inventory.get("documents", [])
                  if row["path"] == "manuscripts/rank5.pdf"
                  and row["kind"] == "mathematical_manuscript"]
        if len(papers) != 1 or type(papers[0]["pages"]) is not int or papers[0]["pages"] < 1:
            raise ValueError("Expected one current canonical rank-five page count")
        rank5_section = f'''<section class="review-panel" id="rank-five"><h2>Rank five · unrestricted classification</h2><p>The current {papers[0]["pages"]}-page paper, <cite>Grothendieck rings of complex fusion categories: rank 5</cite>, proves that every complex fusion category of rank five has a pseudo-unitary Galois conjugate and admits a spherical structure. Exactly seventeen based rings occur, each with a unitary realization. The sharp bounds are <strong>μ ≤ 4</strong> and <strong>FPdim ≤ 48 + 24√3</strong>.</p><p>The exact replay checks eighteen structural calculations and the bounded census: 269 rings, 114 within both sharp bounds, 97 exclusions and seventeen model identifications. The categorical reductions are proved in the paper. The earlier multiplicity-twenty census remains historical evidence: 40,999 rings, 40,982 exclusions and seventeen models.</p><p><a href="./papers/rank5.pdf">Current paper · PDF</a> · <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/rank5.tex">LaTeX source ↗</a> · <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/manuscripts/rank5/README.md">Reading guide ↗</a> · <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/supplements/rank5/sharp/README.md">Exact replay ↗</a> · <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/raw/refs/heads/main/manuscripts/hexagon/rank5-publication-package.zip" download>Paper, sources and replay · ZIP</a></p></section>'''
    if inventory.get("rank6_edition"):
        return rank6_review_body(inventory, rank5_section)
    body = '''
    <nav class="review-nav" aria-label="Research navigation"><a href="./">← Ring atlas</a><a href="./unresolved.html">Open cases</a><a href="./#papers">Manuscripts</a><a href="./constructions.html">New fusion categories</a><a href="./theory.html">Theory &amp; definitions</a></nav>
    <p class="review-meta">Research status · 29 October 2026</p>
    <h1>Research status<br><em>&amp; verification</em></h1>
    <p class="lead">One current account of the classification, its remaining questions, and what the available checks establish.</p>
    <aside class="review-panel" aria-labelledby="caution-heading"><h2 id="caution-heading">AI-generated research · verification pending</h2><p>The proofs and computations have not yet received independent human verification or Lean formalization. Exact checks establish their stated computational scope; they do not replace the categorical arguments.</p></aside>
    RANK5_EDITION
    <section class="review-panel" id="current-frontier"><h2>Current classification · 6 open questions</h2><p><strong>R8_3_1768 is excluded from complex fusion categorification.</strong> A pivotal conjugation-pairing lemma forces even multiplicities that contradict its complete necessary indicator system. The proof uses the established sphericalization/Galois existence reduction. Six exact separation certificates have been replayed.</p><p>The remaining cases are <strong>R6_4_155, R6_8_1660, R8_3_928, R8_3_941, R8_3_1154 and R9_2_137</strong>. Their strengthened restrictions supply neither another general exclusion nor a new model.</p><p><a href="./unresolved.html">Explore the six open cases →</a> · <a href="./papers/frontier.pdf">Current proofs and research report · PDF</a> · <a href="PROOFS">Proof notes and exact commands ↗</a> · <a href="./downloads/Fusion-Ring-Frontier-Proofs-and-Checks.zip" download>Proofs and checks · ZIP</a></p></section>
    <div class="review-panel" id="review-outcome"><h2>Classification counts and scope</h2><p>Rank eight through multiplicity three has <strong>4,404 general exclusions, 93 unitary models and 3 unresolved cases</strong>. Exact multiplicity three contributes 3,508 exclusions, 16 unitary models and 3 unresolved.</p><p>Rank nine through multiplicity two has 2,148 general exclusions, 76 unitary models and one unresolved case. Exact multiplicity two contributes 2,046 exclusions, 36 models and one unresolved.</p><p>The full census remains <strong>1,434,042 rings</strong>, within its published rank and multiplicity bounds. Changing a categorification decision does not add or remove a census ring.</p><p><a href="./records.html">Full census and individual records →</a> · <a href="./#classification">Classification by rank →</a></p></div>
    <h2>The six remaining questions</h2>
    <details class="review-details"><summary>Rank six · R6_4_155</summary><p>FINDING_R6_4_155</p><p><a href="./case.html?id=R6_4_155">Case record and proof →</a></p></details>
    <details class="review-details"><summary>Rank six · R6_8_1660</summary><p>FINDING_R6_8_1660</p><p><a href="./case.html?id=R6_8_1660">Case record and proof →</a></p></details>
    <section id="rank-eight-m3"><details class="review-details"><summary>Rank eight · three remaining cases</summary><p><a href="./case.html?id=R8_3_928"><strong>R8_3_928.</strong></a> FINDING_R8_3_928 <a href="https://anyonatlas.org/data/B20-02148" target="_blank" rel="noopener">B20-02148 in The Anyon Atlas ↗</a></p><p><a href="./case.html?id=R8_3_941"><strong>R8_3_941.</strong></a> FINDING_R8_3_941</p><p><a href="./case.html?id=R8_3_1154"><strong>R8_3_1154.</strong></a> FINDING_R8_3_1154</p><p><a href="./papers/rank8.pdf">Unified rank-eight manuscript →</a></p></details></section>
    <section id="rank-nine-m2"><details class="review-details"><summary>Rank nine · R9_2_137</summary><p>FINDING_R9_2_137</p><p><a href="./case.html?id=R9_2_137">Case record and proof →</a> · <a href="./papers/rank9-m2.pdf">Unified rank-nine multiplicity-two manuscript</a></p></details></section>
    <h2>Completed ranges</h2>
    <p>Ranks two through four have unrestricted classification claims. Higher ranks retain the explicit multiplicity bounds shown in the Atlas; completeness outside those bounds is not asserted.</p>
    RANK_SEVEN_SECTION
    <section id="rank-ten-m1"><details class="review-details"><summary>Rank ten · multiplicity one complete</summary><p>All 194 rings are decided: 136 general exclusions and 58 unitary models. R10_1_189 is identified in the classical SU(4)_6 conformal-embedding module category by matching all 1,000 tensor coefficients.</p><p><a href="./papers/rank9-rank10-m1.pdf">Ranks nine–ten manuscript →</a></p></details></section>
    <section id="rank-eleven-m1"><details class="review-details"><summary>Rank eleven · multiplicity one complete</summary><p>All 182 supplied rings are decided: 155 general exclusions and 27 unitary models.</p><p><a href="./papers/rank11.pdf">Rank-eleven manuscript →</a></p></details></section>
    <section id="rank-twelve"><details class="review-details"><summary>Rank twelve · multiplicity one complete</summary><p>All 632 supplied rings are decided: 480 general exclusions and 152 models. Exactly 151 models are known unitary. R12_1_623 has a complex and pseudo-unitary realization; its unitarity remains unproved.</p><p><a href="./papers/rank12.pdf">Rank-twelve manuscript →</a></p></details></section>
    <h2>What has been verified</h2>
    <p>The project distinguishes categorical hypotheses and cited theorems from tensor identities, finite-domain certificates, source hashes and publication checks. Passing scalar or matrix checks does not establish a missing categorical premise.</p>
    <p>The current R1768 exclusion has two separate agent proof reviews and a complete replay of the six required rational certificates. All 28 current finite checks passed, including nine exact certificates excluding the positive TY sign for R137 and the complete B20-02148 modular-data comparison. The negative-sign rational witness remains a necessary-system witness. The inherited general-complex gates and center-domain theorems remain explicit mathematical dependencies.</p>
    <details class="review-details"><summary>Proof repairs and reproducibility</summary><p>For R8_3_436, the earlier unitarity-dependent parameterization premise remains withdrawn; its current general exclusion uses an independent spherical-equivariantization and formal-codegree proof. The rank-eight manuscript also includes the R8_2_24 rigidity argument. Current manuscripts incorporate the accepted proof repairs.</p><p>Original evidence retains its source context. The published runner checks current tensors, source bindings and saved certificates without treating an obsolete research snapshot as a new classification decision.</p><p><a href="PROOFS">Current commands and dependencies ↗</a> · <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/docs/VERIFY.md">Complete verification guide ↗</a></p></details>
    <h3>Read and reproduce</h3><p><a href="./#papers">Current manuscripts</a> · <a href="./data/current_publication_revision.json" download>Publication checksums</a> · <a href="./downloads/current_remaining_cases.py" download>All 6 open fusion tensors</a> · <a href="./downloads/Fusion-Ring-Frontier-Proofs-and-Checks.zip" download>Current proof archive</a></p>
    <p>If you find an error, a <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/issues">repository issue</a> naming the ring, theorem and failing step will support a precise mathematical review.</p>
    <hr><nav class="review-nav" aria-label="Continue reading"><a href="./#papers">Read the manuscripts →</a><a href="./records.html">Explore case records →</a><a href="./unresolved.html">Open questions →</a></nav>
    '''.replace("RANK_SEVEN_SECTION", RANK_SEVEN_SECTION).replace("PROOFS", PROOFS).replace("RANK5_EDITION", rank5_section)
    if rank5_active:
        body = body.replace("Research status · 29 October 2026", "Research status · 24 November 2026")
        body = body.replace(
            "Ranks two through four have unrestricted classification claims. Higher ranks retain the explicit multiplicity bounds",
            "Ranks two through five have unrestricted classification claims. Higher ranks retain the explicit census bounds")
    for rid in REMAINING:
        marker="FINDING_"+rid
        if body.count(marker)!=1:raise ValueError("Missing current case paragraph: "+rid)
        body=body.replace(marker,html.escape(FINDINGS[rid][0]))
    return body



def apply(site=HERE):
    site = Path(site)
    dist = site / "dist"
    inventory=json.loads((dist/'downloads/current_manuscript_page_counts.json').read_text())
    rank6_active = bool(inventory.get("rank6_edition"))
    path = dist / "review.html"
    html = path.read_text()
    html, n = re.subn(r'(<main id="review"[^>]*>).*?(</main>)',
                      lambda m: m[1] + review_body(inventory) + m[2], html, flags=re.S)
    if n != 1:
        raise ValueError("Expected one research-status main region")
    path.write_text(html)
    path = dist / "index.html"
    html = path.read_text()
    totals=inventory['totals']
    counts=inventory['document_counts']
    report_scope = "including the preserved historical frontier report" if rank6_active else "with the current research-status report"
    document_scope = "Each listed document is counted once. " if rank6_active else "Each distinct current document is counted once. "
    page_summary=(f"{counts['mathematical_manuscripts']} mathematical manuscripts: {totals['mathematical_manuscript']} pages; "
                  f"with {counts['verification_guides']} verification guides: {totals['mathematical_manuscripts_and_guides']}; "
                  f"{report_scope}: {totals['all_distinct_documents']}. {document_scope}")
    html=re.sub(r'(<p class="scope-note" id="current-manuscript-page-summary">).*?(<a href=)',lambda m:m[1]+page_summary+m[2],html,flags=re.S)
    if inventory.get("rank5_edition", {}).get("date") == "2026-11-24":
        html=html.replace(
            "unrestricted in fusion multiplicity for ranks 2–4, with explicit bounds in higher ranks.",
            "unrestricted in fusion multiplicity for ranks 2–5, with explicit census bounds in higher ranks.")
    if rank6_active:
        html = html.replace(
            "unrestricted in fusion multiplicity for ranks 2–4, with explicit bounds in higher ranks.",
            "unrestricted in fusion multiplicity for ranks 2–6, with explicit census bounds in higher ranks.")
        html = html.replace(
            "unrestricted in fusion multiplicity for ranks 2–5, with explicit census bounds in higher ranks.",
            "unrestricted in fusion multiplicity for ranks 2–6, with explicit census bounds in higher ranks.")

    html = re.sub(r'<p class="scope-note" id="(?:frontier-update|correctness-update)">.*?</p>\s*', '', html, flags=re.S)
    notice = '<p class="scope-note" id="frontier-update"><strong>Current frontier: six unresolved rings.</strong> Three R928 center patterns and the positive TY branch for R137 are excluded. R928’s surviving positive spherical center must have rank 40: Sem⁻ ⊠ B, with B of rank 20 (or the conjugate orientation). Anyon Atlas B20-02148 supplies candidate data for B; full-data uniqueness is unproved. <a href="./review.html#rank-eight-m3">Center decomposition and remaining questions →</a></p>'
    if rank6_active:
        notice = '<p class="scope-note" id="frontier-update"><strong>Current frontier: three unresolved rings.</strong> R8_3_928, R8_3_1154 and R9_2_137 remain open. The merged rank-six manuscript completes its unrestricted classification of 61 based rings and also realizes R8_3_941. <a href="./review.html#current-frontier">Current results and remaining questions →</a></p>'
    anchor = '<p class="scope-note" id="fusion-census-status" hidden></p>'
    if anchor not in html:
        raise ValueError("Missing census-status presentation anchor")
    html = html.replace(anchor, anchor + '\n' + notice, 1)
    html = html.replace('EARLIER RESEARCH UPDATE', 'CURRENT CLASSIFICATION').replace('Earlier research details ↗', 'Current research scope ↗').replace('Earlier rank-six to rank-eight research', 'Current research scope')
    html = re.sub(r'<div class="paper-review-note"><p><strong>A concise introduction to the project\.</strong>.*?</div>', '<div class="paper-review-note"><p><strong>A concise introduction to the project.</strong> The Hexagon overview introduces the classification programme and constructions catalogue. The rank manuscripts and current research report give the latest results.</p><a href="https://hexagonmath.org/2610.00300" target="_blank" rel="noopener">Hexagon · 2610.00300 ↗</a> · <a href="./papers/announcement.pdf" target="_blank" rel="noopener">Research announcement · PDF ↗</a></div>', html, flags=re.S)
    html = html.replace('./downloads/theoretical-continuation-2026-10-24.zip', './downloads/Fusion-Ring-Frontier-Proofs-and-Checks.zip')
    html = re.sub(r'<details class="reading-panel"><summary>Earlier manuscript inventory</summary>.*?</details>', '', html, flags=re.S)
    html = re.sub(r'<p class="scope-note">Every <a href="\./records.html">individual case record</a>.*?</p>', '<p class="scope-note">Every <a href="./records.html">individual case record</a> includes a fusion tensor download. The <a href="./downloads/current_remaining_cases.py" download>six open fusion tensors · Python ↓</a> use their original source bases and checksums.</p>', html, flags=re.S)
    html = html.replace('All 7 open rings', 'All 6 open rings').replace('Current manuscript · 26 October 2026', 'Hexagon project overview')
    if rank6_active:
        stamp = date.fromisoformat(inventory.get("rank7_correction", inventory["rank6_edition"])["date"])
        html = re.sub(r'(<span id="edition-date">)[^<]*(</span>)',
                      lambda m: f"{m[1]}{stamp.day} {stamp.strftime('%b').upper()} {stamp.year}{m[2]}", html)
        html = re.sub(r'(<span id="snapshot-date">)[^<]*(</span>)',
                      lambda m: f"{m[1]}Research snapshot · {stamp.day} {stamp:%B %Y}{m[2]}", html)
        html = html.replace('six open fusion tensors', 'three open fusion tensors').replace('All 6 open rings', 'All 3 open rings')
        html = html.replace('The rank manuscripts and current research report give the latest results.', 'The rank manuscripts and current research-status page give the latest results.')
        rank6_summary = '<details id="rank6-frontier" class="frontier-panel"><summary>Rank six · complete classification</summary><p>The merged manuscript classifies <strong>61 based rings</strong> without a multiplicity restriction and proves that every complex rank-six fusion category admits a spherical structure. The historical census through multiplicity nine contains 25,362 exclusions and 59 realized rings, with no unresolved case. Two further unitary models have multiplicities sixteen and forty and lie outside that census.</p><p><a href="./papers/rank6.pdf">Current merged rank-six paper · PDF</a> · <a href="./review.html#rank-six">Classification, constructions and verification scope →</a></p></details>'
        html, n = re.subn(r'<details id="rank6-frontier"[^>]*>.*?</details>', lambda m: rank6_summary, html, flags=re.S)
        if n != 1:
            raise ValueError("Expected one rank-six classification presentation region")
        html = html.replace('Rank-six residual tensors JSON', 'Historical rank-six residual tensors JSON')
    path.write_text(html)
    path = dist / "unresolved.html"
    html = path.read_text()
    html = re.sub(r'<noscript><p class="static-note">.*?</p></noscript>', '<noscript><p class="static-note">This directory uses JavaScript. Download <a href="./downloads/current_remaining_cases.py">all six open fusion tensors</a>, or read the <a href="' + PROOFS + '">current case summaries and proofs</a>.</p></noscript>', html, flags=re.S)
    if rank6_active:
        html = html.replace('all six open fusion tensors', 'all three open fusion tensors')
        html = html.replace('<a href="' + PROOFS + '">current case summaries and proofs</a>', '<a href="./review.html#current-frontier">current case summaries and verification scope</a>')
    path.write_text(html)
    series = read_series(site.parent)
    if series:
        apply_revised(site, series)
        return 1 if "8" in series else 3
    return 3 if rank6_active else 6


if __name__ == "__main__":
    count = apply()
    what = "open case" if count == 1 else "open cases"
    print(f"Current Atlas presentation consolidated: {count} {what}, current manuscripts and scoped proof routes.")
