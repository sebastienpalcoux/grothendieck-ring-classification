"""Render the current classification papers without changing the census."""

import html
import json
from pathlib import Path
import re

METADATA = Path("manuscripts/revised/hexagon/metadata.json")
GITHUB = "https://github.com/sebastienpalcoux/grothendieck-ring-classification"
PAPERS = f"{GITHUB}/blob/main/manuscripts/revised"
COUNTS = {"2": 2, "3": 5, "4": 15, "5": 17, "6": 61, "7": 33, "8": 134}
COMPANIONS = ("6companion", "hecke", "spider", "obstruction")


def read_series(repo):
    path = Path(repo) / METADATA
    if not path.is_file():
        return None
    records = json.loads(path.read_text())["papers"]
    papers = {record["key"]: record for record in records}
    if len(records) != len(papers) or set(papers) != set(COUNTS) | set(COMPANIONS):
        raise ValueError("Unexpected revised-series paper inventory")
    for record in papers.values():
        slug = record["slug"]
        rank_seven_revision = record["key"] == "7" and slug == "rank7-v4"
        if ((not rank_seven_revision and not re.fullmatch(r"rank[2-8](?:-[a-z]+)?", slug))
                or record["pdf"] != slug + ".pdf"):
            raise ValueError("Invalid revised-series paper path")
        if type(record["pages"]) is not int or record["pages"] < 1:
            raise ValueError("Invalid revised-series page count")
    return papers


def pdf(record, text):
    return f'<a href="{PAPERS}/{record["pdf"]}">{html.escape(text)}</a>'


def replace_once(source, pattern, replacement):
    result, count = re.subn(pattern, lambda _: replacement, source, flags=re.S)
    if count != 1:
        raise ValueError("Expected one presentation region: " + pattern)
    return result


def paper_library(papers):
    rows = []
    for rank, rings in COUNTS.items():
        record = papers[rank]
        pages = record["pages"]
        slug = record["slug"]
        rows.append(
            f'<tr><th scope="row">Rank {rank}</th><td>{rings}</td><td>{pages}</td>'
            f'<td>{pdf(record, f"Rank {rank} PDF")} '
            f'<a href="{PAPERS}/{slug}.tex" aria-label="Rank {rank} LaTeX source">LaTeX</a></td></tr>'
        )
    companions = "".join(
        f'<li>{pdf(papers[key], papers[key]["title"])} '
        f'<span class="series-pages">{papers[key]["pages"]} pages</span></li>'
        for key in COMPANIONS
    )
    return f"""      <div id="revised-editions" class="series-library">
        <h3>Grothendieck rings of complex fusion categories</h3>
        <p>The seven papers classify {sum(COUNTS.values())} based rings in ranks 2–8 with no multiplicity bound. The proofs in ranks 2–5 can be read by hand. The proofs in ranks 6–8 include exact finite calculations.</p>
        <table class="series-table">
          <thead><tr><th scope="col">Rank</th><th scope="col">Rings</th><th scope="col">Pages</th><th scope="col">Read the paper</th></tr></thead>
          <tbody>
            {chr(10).join(rows)}
          </tbody>
        </table>
        <p>The rank-seven revision uses Frobenius divisibility. All 33 rings keep their numbers.
        <a href="{PAPERS}/verification/rank7-v4/README.md">Reproduce the calculations</a> ·
        <a href="{PAPERS}/verification/rank7-v4/concordance.tsv">Compare theorem numbers</a> ·
        <a href="https://hexagonmath.org/2612.01766v3">Hexagon v3, cited in rank eight</a>.</p>
        <p>The <a href="{PAPERS}/rank8.pdf">rank-eight paper by Sébastien Palcoux and Kai Wang</a> includes the <a href="./constructions.html#Rank8-H40">Fibonacci and semion construction</a> missing from <a href="https://hexagonmath.org/2612.04377v3">Hexagon v3</a>. See the <a href="./review.html#rank-eight-m3">verification status</a>, <a href="{PAPERS}/verification/rank8/PROOFS.md">proof index by ring</a> and <a href="{PAPERS}/verification/rank8/README.md">code and certificates</a>.</p>
        <h3 class="series-companion-title">Two independent papers</h3>
        <ul class="series-companions">
          <li><a href="{PAPERS}/local-integrality-brauer/Local_Integrality_and_Brauer_Theory.pdf">Local integrality and Brauer theory for modular categories</a> <span class="series-pages">85 pages</span><br>Each classification restates the results it uses from <a href="https://hexagonmath.org/2612.06459v2">v2</a>. <a href="{PAPERS}/local-integrality-brauer/README.md">Source and calculations</a></li>
          <li><a href="{PAPERS}/rank8-subfactors/Seven_subfactors.pdf">New rank-eight fusion categories from new supertransitive subfactors</a> <span class="series-pages">31 pages</span><br>Seven inclusions realize eight rank-eight models in four Morita classes. <a href="./constructions.html#seven-subfactors">Principal and dual principal graphs</a> · <a href="{PAPERS}/rank8-subfactors/README.md">Graphs and verification</a></li>
        </ul>
        <h3 class="series-companion-title">Companion papers</h3>
        <ul class="series-companions">{companions}</ul>
        <p class="series-resources"><a href="{PAPERS}/README.md#data-and-verification">Catalogues and exact checks</a> <a href="{PAPERS}/README.md">All source ZIPs and reading guides</a> <a href="{GITHUB}/blob/main/manuscripts/hexagon/README.md">Hexagon versions</a></p>
      </div>"""


def home_page(source, papers):
    description = (
        "Classifications of 267 Grothendieck rings in ranks 2–8 and census records "
        "through rank 12. AI-generated research. Human verification is pending."
    )
    for attribute in ('name="description"', 'property="og:description"'):
        source = replace_once(
            source, rf'<meta {attribute} content="[^"]*">',
            f'<meta {attribute} content="{description}">',
        )
    release = paper_library(papers)
    if 'id="revised-editions"' in source:
        source = replace_once(
            source, r'      <!-- revised-series -->.*?      <!-- /revised-series -->',
            "      <!-- revised-series -->\n" + release + "\n      <!-- /revised-series -->",
        )
    else:
        source = replace_once(
            source,
            r'      <div id="paper-grid" class="paper-grid"></div>\s*'
            r'<p class="scope-note" id="rank-five-edition">.*?</p>',
            f"""      <!-- revised-series -->
{release}
      <!-- /revised-series -->
      <details id="atlas-paper-archive" class="reading-panel">
        <summary>Earlier Atlas editions and papers for ranks 8–12</summary>
        <div id="paper-grid" class="paper-grid"></div>
      </details>""",
        )
    css = '  <link rel="stylesheet" href="./revised-series.css">'
    if 'href="./revised-series.css' not in source:
        source = source.replace("</head>", css + "\n</head>", 1)
    source = replace_once(
        source, r'<p class="intro-text">.*?</p>(?:\s*<p class="intro-resource">.*?</p>)*',
        '<p class="intro-text">The revised papers classify '
        f'<strong>{sum(COUNTS.values())} based rings</strong> over ℂ in ranks 2–8. '
        'Rank eight accounts for <a href="./index.html?rank=8#rings"><strong>134 rings</strong></a>. '
        'Explore the census through rank twelve.</p>',
    )
    source = replace_once(
        source, r'<a href="#(?:papers|revised-editions)">Read the (?:manuscripts|revised papers) <span aria-hidden="true">↘</span></a>',
        '<a href="#revised-editions">Read the revised papers <span aria-hidden="true">↘</span></a>',
    )
    source = source.replace('href="#classification">Classification</a>', 'href="#classification">Coverage</a>')
    source = source.replace('href="#rings">Ring catalogue</a>', 'href="#rings">Models</a>')
    for label in ('New constructions', 'Constructions'):
        source = source.replace(f'href="./constructions.html">{label}</a>', 'href="./constructions.html">New fusion categories</a>')
    source = source.replace('href="./unresolved.html">Unresolved cases</a>', 'href="./unresolved.html">Open cases</a>')
    source = source.replace('href="./theory.html">Theory &amp; definitions</a>', 'href="./theory.html">Theory</a>')
    band_note = (
        '<p id="atlas-coverage" class="scope-note series-coverage"><strong>Rank seven in the Atlas.</strong> '
        'The published census indexes 28 realized rings through multiplicity five. '
        f'The {pdf(papers["7"], "unrestricted classification")} gives 33 rings overall. '
        'The count table and model catalogue include all 33. '
        f'<a href="{PAPERS}/catalogues/rank7.json">All 33 multiplication tables</a>.</p>'
    )
    if 'id="atlas-coverage"' in source:
        source = replace_once(source, r'<p id="atlas-coverage"[^>]*>.*?</p>', band_note)
    else:
        source = source.replace('<div class="atlas-reading-actions">', band_note + '\n      <div class="atlas-reading-actions">', 1)
    source = replace_once(
        source, r'<h2 id="classification-heading">.*?</h2>',
        '<h2 id="classification-heading">Classification and census coverage</h2>',
    )
    source = replace_once(
        source, r'<p><strong>(?:What “complete” means here|Reading the scope cards)\.</strong>.*?</p>',
        '<p><strong>Reading the scope cards.</strong> The '
        '<a href="#revised-editions">rank-two through rank-eight papers</a> give unrestricted classifications. '
        'Census counts cover the listed multiplicity ranges. A ring is counted up to based-ring isomorphism.</p>',
    )
    source = replace_once(
        source, r'<p class="scope-note" id="frontier-update">.*?</p>',
        '<p class="scope-note" id="frontier-update"><strong>One open case in the released census.</strong> '
        '<a href="./case.html?id=R9_2_137">R9_2_137</a>. '
        '<a href="./unresolved.html">View the open-case directory →</a></p>',
    )
    source = replace_once(
        source, r'<details id="rank6-frontier"[^>]*>.*?</details>',
        '<details id="rank6-frontier" class="frontier-panel"><summary>Rank six · complete classification</summary>'
        f'<p>The {pdf(papers["6"], "95-page classification")} gives 61 based rings and constructs the four new '
        f'models. The {pdf(papers["6companion"], "companion")} studies braidings, centers and Morita equivalences.</p></details>',
    )
    source = replace_once(
        source, r'<div class="paper-review-note"><p><strong>Current manuscripts and verification materials\.</strong>.*?</div></div>',
        '<div class="paper-review-note"><p><strong>Earlier Atlas release and verification.</strong> '
        'The page inventory below describes the earlier Atlas manuscript shelf. The revised papers have their own '
        f'<a href="{PAPERS}/README.md#data-and-verification">verification packages</a>.</p>'
        '<div class="paper-current-links"><a href="./downloads/Fusion-Ring-Frontier-Proofs-and-Checks.zip" download>'
        'Historical frontier proofs and checks · ZIP ↓</a><br><a href="./review.html">Research status and verification →</a></div></div>',
    ) if "Current manuscripts and verification materials." in source else source
    source = source.replace("Current page inventory and checksums ↓", "Earlier page inventory and checksums ↓")
    source = source.replace("Ranks 2–8 · realized rings JSON", "Ranks 2–8 · released model profiles JSON")
    source = source.replace("Ranks 2–8 · Grothendieck counts CSV", "Ranks 2–8 · released Grothendieck count snapshot CSV")
    if 'id="rank7-catalogue-download"' not in source:
        source = source.replace(
            '<a href="./data/rank9_rank10_m1.json" download>',
            f'<a id="rank7-catalogue-download" href="{PAPERS}/catalogues/rank7.json">'
            'Rank 7 · all 33 multiplication tables ↗</a><a href="./data/rank9_rank10_m1.json" download>',
            1,
        )
    rank8 = (
        '<p id="rank-eight-coverage" class="scope-note series-coverage"><strong>Rank eight.</strong> '
        'All 4,500 rings through multiplicity three are classified. There are 4,404 exclusions and 96 unitary models, '
        'including the quaternion ring <a href="./case.html?id=R8_3_928">R8_3_928</a> and the Hecke dual '
        'H₄ <a href="./case.html?id=R8_3_1154">R8_3_1154</a>. Above that cutoff the paper gives 38 further models, including <a href="./index.html?ring=Rank8-H40">No. 103 over Fibonacci and semion</a>. '
        f'<a href="{PAPERS}/catalogues/rank8.json">All 134 multiplication tables</a> · '
        '<a href="./review.html#rank-eight-m3">Proof and review status</a>. Complete human verification is pending.</p>'
    )
    if 'id="rank-eight-coverage"' in source:
        source = replace_once(source, r'<p id="rank-eight-coverage"[^>]*>.*?</p>', rank8)
    else:
        source = source.replace(band_note, band_note + "\n      " + rank8, 1)
    source = source.replace("Model, ring ID or #128…", "Model, ring ID or #103…")
    source = source.replace("Find model or ring ID…", "Model, ring ID or #103…")
    source = source.replace("Search realized rings by name or identifier", "Search by name, identifier or rank-eight table number")
    if 'id="rank8-catalogue-download"' not in source:
        source = source.replace(
            '<a href="./data/rank9_rank10_m1.json" download>',
            f'<a id="rank8-catalogue-download" href="{PAPERS}/catalogues/rank8.json">'
            'Rank 8 · multiplication tables and candidates ↗</a>'
            f'<a href="{PAPERS}/catalogues/rank8-atlas.json">Rank 8 · 96 basis maps ↗</a>'
            '<a href="./data/rank8_models.json" download>Rank 8 · Hecke model and 32 additional records ↓</a>'
            '<a href="./data/rank9_rank10_m1.json" download>', 1)
    source = source.replace("current_remaining_cases.py", "census-open-cases.py")
    source = re.sub(r"(?:multiplication tables and candidates|all (?:131|133) multiplication tables) ↗", "all 134 multiplication tables ↗", source)
    source = re.sub(r"(?:Hecke model and 32 additional records|two updated profiles and (?:35|37) further models) ↓", "two updated profiles and 38 further models ↓", source)
    source = re.sub(r"(?:three open fusion tensors|two open census tensors) · Python ↓</a> use their original source bases and checksums.",
                    "open census tensor · Python ↓</a> retains its original basis and checksum.", source)
    source = re.sub(r"(?:All 3 open rings|Both open census rings) · Python tensors", "Open census case · Python tensor", source)
    source = re.sub(r"Current classification · [23] open cases", "Current classification · 1 open case", source)
    source = source.replace("Ranks 2–8 · status JSON", "Ranks 2–8 · earlier status JSON").replace(
        "Ranks 2–8 · released model profiles JSON", "Ranks 2–8 · earlier model profiles JSON")
    for prior in ("A ≥ sign marks a lower bound in a band containing unresolved fusion rings; the eventual total could be larger.",
                  "A ≥ sign marks a lower bound. This includes the rank-eight models above multiplicity three and the open band at rank nine."):
        source = source.replace(prior, "Counts in ranks 2–8 are exact. The ≥ sign marks the open rank-nine band.")
    source = source.replace("Current rank-six proofs and exact checks", "Rank-six proofs and exact checks")
    source = replace_once(source, r'(<span id="edition-date">).*?</span>', '<span id="edition-date">28 DEC 2026</span>')
    source = replace_once(source, r'<span id="snapshot-date">.*?</span>', '<span id="snapshot-date">Research snapshot · 28 December 2026</span>')
    return source


def rank_eight_review(source, papers):
    source = replace_once(source, r'<p class="review-meta">.*?</p>',
                          '<p class="review-meta">Research status · 28 December 2026 · classifications in ranks 2–8</p>')
    source = replace_once(
        source, r'<section class="review-panel" id="current-frontier">.*?(?=<section id="rank-nine-m2">)',
        f'''<section class="review-panel" id="current-frontier"><h2>Current classification · 1 open question in the census</h2>
      <p>The only open case in the released census is <a href="./case.html?id=R9_2_137">R9_2_137</a>, at rank nine and multiplicity two. All 96 earlier rank-eight profiles have unitary models.</p>
      <p><a href="./unresolved.html">View the open case →</a> · <a href="./downloads/census-open-cases.py" download>Download its tensor</a> ·
      <a href="./papers/frontier.pdf">Historical frontier-stage report · PDF</a> · <a href="{GITHUB}/blob/main/evidence/frontier/README.md">Earlier proofs and commands</a></p></section>
    <div class="review-panel" id="review-outcome"><h2>Classification counts and scope</h2>
      <p>Through multiplicity three, rank eight has <strong>4,404 exclusions, 96 unitary models and no open cases</strong>. At multiplicity three alone there are 3,508 exclusions and 19 unitary models.</p>
      <p>Through multiplicity two, rank nine has 2,148 exclusions, 76 unitary models and one open case. At multiplicity two alone the counts are 2,046, 36 and one.</p>
      <p>Of the <strong>1,434,042 rings</strong> in the bounded census, 1,433,508 are excluded, 533 are realized and one remains open. Of the 533, 531 have unitary models. R6_2_124 has a spherical realization and admits no pseudo-unitary one. R12_1_623 has a pseudo-unitary realization, with unitarity open.</p>
      <p>The model catalogue also includes rank two and the higher-multiplicity examples in ranks six, seven and eight. These lie outside the bounded census.</p>
      <p><a href="./records.html">Full census and individual records →</a> · <a href="./#classification">Classification by rank →</a></p></div>
    <h2>Rank eight and the remaining census question</h2>
    <section id="rank-eight-m3"><details class="review-details" open><summary>Rank eight · 134 realized rings</summary>
      <p>The {pdf(papers["8"], "joint paper")} by Sébastien Palcoux and Kai Wang gives 134 rings, of which 99 are commutative and 35 noncommutative. Its proof uses no census, multiplicity bound or pivotality assumption. Table 1 includes 38 models above the census limit. Complete human verification is pending.</p>
      <p><strong>No. 103 · <a href="./index.html?ring=Rank8-H40">Fibonacci and semion</a>.</strong> Huixuan He identified an error involving the odd quadratic character at two in Proposition 38.7 of <a href="https://hexagonmath.org/2612.04377v3">Hexagon v3</a>. The <a href="./constructions.html#Rank8-H40">additional model</a> has maximum multiplicity five. <a href="{PAPERS}/rank8.pdf#page=292">Theorem 38.10</a> gives a unitary construction. The <a href="{PAPERS}/verification/rank8/checks/he40.py">exact check</a> verifies the pentagon and the positive metric. The <a href="{PAPERS}/verification/rank8/PROOFS.md">proof index</a> relates all 134 numbers to the previous edition.</p>
      <p><strong>No. 94 · <a href="./case.html?id=R8_3_928">R8_3_928</a>.</strong> A unitary associator realizes the quaternion ring, formerly A1. The <a href="{PAPERS}/verification/rank8/checks/a1.py">exact check</a> certifies the approximation used in the construction. The profile indices map to [0, 3, 7, 2, 6, 5, 1, 4] in the paper.</p>
      <p><strong>No. 96 · <a href="./case.html?id=R8_3_1154">R8_3_1154</a>.</strong> Theorem 26.1 supplies the Hecke dual H₄, formerly No. 95. The profile indices map to [0, 4, 7, 1, 2, 3, 6, 5]. The <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6679ca09c6c6eacda6356a4a9bbb8edab2ca6f32/manuscripts/revised/rank7.tex#L14922-L14933">unitary Hecke source in rank 7 v3</a> and <a href="https://doi.org/10.1112/jlms.70532">Corollary 5.13 of Chen et al.</a> give a unitary realization.</p>
      <p>The other three former candidates are also realized. The <a href="{PAPERS}/verification/rank8/checks/a2.py">graph construction</a> gives <a href="./index.html?ring=Rank8-R15">No. 127</a> at multiplicity 15. Its <a href="{PAPERS}/verification/rank8/checks/a3.py">Morita dual</a> gives <a href="./index.html?ring=Rank8-R">No. 131</a> at multiplicity 21. The <a href="{PAPERS}/verification/rank8/checks/a4.py">near-group construction C₇ + 42</a> gives <a href="./index.html?ring=Rank8-C7m42">No. 134</a>.</p>
      <p><strong>No. 98 · <a href="./index.html?ring=Rank8-D10P">The fixed point construction</a>.</strong> The even part in <a href="https://arxiv.org/pdf/1507.06030v3#page=50">Liu’s third graph</a> gives a unitary model. <a href="{PAPERS}/rank8.pdf#page=425">Theorem 59.17</a> determines its duality and gives another construction from <a href="https://arxiv.org/pdf/1608.04119#page=9">Xu’s conformal embedding example</a>.</p>
      <p><strong><a href="./constructions.html#seven-subfactors">Seven subfactors.</a></strong> The <a href="{PAPERS}/rank8-subfactors/Seven_subfactors.pdf">construction paper</a> gives the principal and dual principal graphs and determines the <a href="{PAPERS}/rank8-subfactors/Seven_subfactors.pdf#page=28">four Morita classes</a> among the eight models. The rank-eight paper <a href="{PAPERS}/rank8.pdf#page=929">identifies their fusion rules</a> with Nos. 102, 121–124, 128, 129 and 133. The <a href="{PAPERS}/verification/rank8/evenparts/README.md">exact checks</a> include both orders of multiplication for No. 129.</p>
      <p><strong>No. 129 · <a href="./index.html?ring=Rank8-Q17">A noncommutative Morita partner</a>.</strong> The <a href="{PAPERS}/rank8-subfactors/Seven_subfactors.pdf#page=17">bimodules over 1 + U₇</a> realize the ring of <a href="{PAPERS}/rank8.pdf#page=1011">Theorem 209.2</a> at maximum multiplicity 17. It shares the <a href="{PAPERS}/rank8.pdf#page=1011">rank-26 center</a> of Nos. 124 and 128. The <a href="{PAPERS}/verification/rank8/rank26.json">induction and restriction tables</a> give all three decompositions. The <a href="{PAPERS}/rank8.pdf#page=599">induction calculation</a> explains the multiplicity of two. The <a href="{GITHUB}/blob/main/docs/RANK8_CHANGES.md">correction guide</a> explains the numbering.</p>
      <p>Of the 134 rings, 116 admit a proper nontrivial fusion subcategory and 18 are simple. <a href="{PAPERS}/verification/rank8/pending.tex">Table 2</a> lists the thirteen degree-eight fields excluded in the even-norm case. The <a href="{PAPERS}/rank8.pdf#page=2155">last step of the proof</a> shows that No. 48 is the only ring with dimension field of degree eight.</p>
      <p><a href="./index.html?rank=8#rings">Browse all 134 models</a> · <a href="./records.html?rank=8">Census records</a> · <a href="{PAPERS}/catalogues/rank8.json">Multiplication tables</a> · <a href="{PAPERS}/catalogues/rank8-atlas.json">96 exact basis maps</a> · <a href="{PAPERS}/verification/rank8-reproduction.zip">Proofs and computation files</a></p>
    </details></section>
    ''')
    source = source.replace('Publication checksums</a>', 'Earlier publication checksums</a>') if 'Earlier publication checksums' not in source else source
    return source.replace('href="./downloads/current_remaining_cases.py" download>All 3 open fusion tensors',
                          'href="./downloads/census-open-cases.py" download>Open census tensor').replace("Both open census tensors", "Open census tensor")


def review_page(source, papers):
    source = rank_eight_review(source, papers)
    source = source.replace("The rank-eight manuscript also includes the R8_2_24 rigidity argument.",
                            "The earlier rank-eight census paper also includes the R8_2_24 rigidity argument.")
    rank5 = papers["5"]
    rank5_link = pdf(rank5, f"{rank5['pages']}-page paper")
    rank5_panel = (
        '<section class="review-panel" id="rank-five"><h2>Rank five · unrestricted classification</h2>'
        f'<p>The {rank5_link} classifies 17 based rings, '
        'each with a unitary realization. Every complex rank-five fusion category has a pseudo-unitary '
        'Galois conjugate and admits a spherical structure. The sharp bounds are '
        '<strong>μ ≤ 4</strong> and <strong>FPdim ≤ 48 + 24√3</strong>.</p>'
        f'<p><a href="{PAPERS}/{rank5["slug"]}.tex">LaTeX source</a> · '
        f'<a href="{PAPERS}/catalogues/rank5.json">Catalogue</a> · '
        f'<a href="{PAPERS}/verification/rank5-reproduction.zip">Reproduction package</a></p>'
        f'<p>The <a href="{GITHUB}/blob/main/supplements/rank5/sharp/README.md">earlier census replay</a> '
        'records 269 rings, with 114 within both sharp bounds, 97 exclusions and 17 model identifications. '
        'The earlier multiplicity-twenty census records 40,999 rings, with 40,982 exclusions and 17 models.</p>'
        '</section>'
    )
    if 'id="rank-five"' in source:
        source = replace_once(source, r'<section class="review-panel" id="rank-five">.*?</section>', rank5_panel)
    else:
        rank6_start = '<section class="review-panel" id="rank-six">'
        source = source.replace(rank6_start, rank5_panel + "\n    " + rank6_start, 1)
    source = replace_once(
        source, r'<p(?: id="review-classification-scope")?>'
        r'(?:Ranks two through \w+ have unrestricted classification claims\.|'
        r'The revised papers classify every multiplicity).*?</p>',
        '<p id="review-classification-scope">The revised papers classify every multiplicity in '
        '<a href="./#revised-editions">ranks 2–8</a>. The Atlas reports ranks 9–12 '
        'within the listed census ranges.</p>',
    )
    source = source.replace('href="./#papers"', 'href="./#revised-editions"')
    source = source.replace(
        'The merged manuscript constructs unitary realizations',
        'The earlier merged rank-six manuscript constructs unitary realizations',
    ).replace(
        'the current merged rank-six paper supplies the later constructions',
        'the earlier merged rank-six paper contains the later constructions',
    )
    source = replace_once(
        source, r'<section class="review-panel" id="rank-six">.*?</section>',
        '<section class="review-panel" id="rank-six"><h2>Rank six · unrestricted classification</h2>'
        f'<p>The {pdf(papers["6"], "95-page paper")} proves sphericality and classifies 61 based rings. '
        'It constructs all four new models and proves the sharp limits μ ≤ 40 and FPdim ≤ 810 + 360√5. '
        f'The {pdf(papers["6companion"], "rank-six companion")} develops the results on braidings, '
        'centers, Morita equivalences and arithmetic.</p>'
        '<p>The bounded census through multiplicity nine contains 25,421 tensors, with 59 realized rings '
        f'and 25,362 exclusions. <a href="{PAPERS}/verification/rank6-reproduction.zip">Read the proofs and reproduce the finite checks</a>.</p>'
        '</section>',
    )
    introduction = (
        '<p id="rank-seven-unrestricted">The '
        f'{pdf(papers["7"], "unrestricted rank-seven paper")} classifies 33 rings, including three noncommutative cases. '
        'Five have multiplicity above the published census cutoff. '
        '<a href="./index.html?rank=7#atlas">Browse all rank-seven counts</a> · '
        f'<a href="{PAPERS}/catalogues/rank7.json">Full catalogue</a> · '
        f'<a href="{PAPERS}/verification/rank7-v4-reproduction.zip">Proofs and exact checks</a> · '
        f'<a href="{PAPERS}/verification/rank7-v4/CHANGES.md">Changes from v3</a>. '
        'The 156-page GitHub proof uses Frobenius divisibility. For citations in rank eight, '
        'use the <a href="https://hexagonmath.org/2612.01766v3">193-page Hexagon v3</a>. '
        'The figures below describe the published census through multiplicity five.</p>'
    )
    if 'id="rank-seven-unrestricted"' in source:
        return replace_once(source, r'<p id="rank-seven-unrestricted">.*?</p>', introduction)
    return replace_once(
        source,
        r'(<section id="rank-seven-m5"><details class="review-details" open><summary>).*?(</summary>)',
        '<section id="rank-seven-m5"><details class="review-details" open>'
        '<summary>Rank seven · classification and census</summary>\n      ' + introduction,
    ).replace('href="./papers/rank7.pdf">Rank-seven manuscript →', 'href="./papers/rank7.pdf">Census manuscript through multiplicity five →')


def apply(site, papers):
    site = Path(site)
    if (site.parent / "manuscripts/revised/catalogues/rank7.json").is_file():
        from rank7_models import build

        build(site)
    if (site.parent / "manuscripts/revised/catalogues/rank8.json").is_file():
        from rank8_models import build as build_eight
        build_eight(site)
    render_pages(site, papers)


def render_pages(site, papers):
    """Refresh reader text without reprocessing any census records."""
    dist = Path(site) / "dist"
    records = dist / "records.html"
    if records.is_file():
        contents = records.read_text()
        contents = re.sub(r'The <a href="\./index.html#rings">model catalogue</a> also gives five rank-seven and (?:35|37) rank-eight rings above the published cutoffs\.',
            'The model catalogue adds <a href="./index.html?rank=7#rings">five rank-seven rings</a> and '
            '<a href="./index.html?rank=8#rings">38 rank-eight rings</a> above the published cutoffs.', contents)
        contents = contents.replace(">37 rank-eight rings</a>", ">38 rank-eight rings</a>")
        records.write_text(contents)
    unresolved = dist / "unresolved.html"
    if unresolved.is_file():
        contents = unresolved.read_text()
        if 'src="./census.js' not in contents:
            contents = contents.replace('  <script src="./cases.js',
                                        '  <script src="./vendor/fflate-0.8.2.js" defer></script>\n'
                                        '  <script src="./census.js" defer></script>\n  <script src="./cases.js', 1)
        contents = contents.replace("all three open fusion tensors", "the open census tensor").replace("both open census tensors", "the open census tensor")
        contents = contents.replace("current_remaining_cases.py", "census-open-cases.py")
        contents = replace_once(contents, r'<p class="case-hero-description">.*?</p>',
            '<p class="case-hero-description">The only open case in the bounded census is <a href="./case.html?id=R9_2_137">R9_2_137</a>. '
            '<a href="./review.html#rank-eight-m3">Rank eight is classified for all multiplicities</a>. <a href="./index.html?rank=8#rings">Browse all 134 models</a>.</p>')
        unresolved.write_text(contents)
    for name, renderer in (("index.html", home_page), ("review.html", review_page)):
        path = dist / name
        path.write_text(renderer(path.read_text(), papers))
    theory = dist / "theory.html"
    if theory.is_file():
        source = theory.read_text()
        note = (
            '<p id="series-proof-scope">An unrestricted classification covers every possible fusion multiplicity. '
            'The <a href="./index.html#revised-editions">rank-two through rank-eight papers</a> give '
            'such classifications. For example, the <a href="./records.html?rank=8">rank-eight census</a> '
            'contains 96 realized rings through multiplicity three. The <a href="./index.html?rank=8#rings">full catalogue</a> '
            'includes 38 more, for a total of 134. The <a href="./review.html#rank-eight-m3">proof of completeness</a> '
            'does not use the census. Each of the seven papers states the results it uses from '
            f'<a href="{PAPERS}/local-integrality-brauer/Local_Integrality_and_Brauer_Theory.pdf">local integrality and Brauer theory</a>. '
            'The <a href="./constructions.html#seven-subfactors">seven subfactors</a> illustrate how one inclusion can give '
            'different Grothendieck rings on its two sides.</p>'
        )
        if 'id="series-proof-scope"' in source:
            source = replace_once(source, r'<p id="series-proof-scope">.*?</p>', note)
        else:
            source = source.replace('<p><strong>Realized</strong>', note + '\n        <p><strong>Realized</strong>', 1)
        theory.write_text(source)
