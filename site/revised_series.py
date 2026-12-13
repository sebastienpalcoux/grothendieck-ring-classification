"""Render the current classification papers without changing the census."""

import html
import json
from pathlib import Path
import re

METADATA = Path("manuscripts/revised/hexagon/metadata.json")
GITHUB = "https://github.com/sebastienpalcoux/grothendieck-ring-classification"
PAPERS = f"{GITHUB}/blob/main/manuscripts/revised"
COUNTS = {"2": 2, "3": 5, "4": 15, "5": 17, "6": 61, "7": 33}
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
        if not re.fullmatch(r"rank[2-7](?:-[a-z]+)?", slug) or record["pdf"] != slug + ".pdf":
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
        <h3>Unrestricted classifications</h3>
        <p>Six papers classify {sum(COUNTS.values())} based rings. The proofs in ranks 2–5 can be read by hand. The rank-six and rank-seven proofs include exact finite calculations.</p>
        <table class="series-table">
          <thead><tr><th scope="col">Classification</th><th scope="col">Rings</th><th scope="col">Pages</th><th scope="col">Read the paper</th></tr></thead>
          <tbody>
            {chr(10).join(rows)}
          </tbody>
        </table>
        <h3 class="series-companion-title">Companion papers</h3>
        <ul class="series-companions">{companions}</ul>
        <p class="series-resources"><a href="{PAPERS}/README.md#data-and-verification">Catalogues and exact checks</a> <a href="{PAPERS}/README.md">All source ZIPs and reading guides</a></p>
      </div>"""


def home_page(source, papers):
    description = (
        "Unrestricted classifications of Grothendieck rings in ranks 2–7, with census records "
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
        f'<strong>{sum(COUNTS.values())} based rings</strong> over ℂ in ranks 2–7. '
        'Explore models, exclusions and open cases in census ranges through rank twelve.</p>',
    )
    source = replace_once(
        source, r'<a href="#(?:papers|revised-editions)">Read the (?:manuscripts|revised papers) <span aria-hidden="true">↘</span></a>',
        '<a href="#revised-editions">Read the revised papers <span aria-hidden="true">↘</span></a>',
    )
    source = source.replace('href="#classification">Classification</a>', 'href="#classification">Coverage</a>')
    source = source.replace('href="#rings">Ring catalogue</a>', 'href="#rings">Models</a>')
    source = source.replace('href="./constructions.html">New constructions</a>', 'href="./constructions.html">Constructions</a>')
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
        '<a href="#revised-editions">rank-two through rank-seven papers</a> give unrestricted classifications. '
        'Census counts cover the listed multiplicity ranges. A ring is counted up to based-ring isomorphism.</p>',
    )
    source = replace_once(
        source, r'<p class="scope-note" id="frontier-update">.*?</p>',
        '<p class="scope-note" id="frontier-update"><strong>Three open cases in the released census.</strong> '
        '<a href="./case.html?id=R8_3_928">R8_3_928</a>, <a href="./case.html?id=R8_3_1154">R8_3_1154</a> and '
        '<a href="./case.html?id=R9_2_137">R9_2_137</a>. '
        '<a href="./unresolved.html">View the open-case directory →</a></p>',
    )
    source = replace_once(
        source, r'<details id="rank6-frontier"[^>]*>.*?</details>',
        '<details id="rank6-frontier" class="frontier-panel"><summary>Rank six · complete classification</summary>'
        f'<p>The {pdf(papers["6"], "98-page classification")} gives 61 based rings and constructs the four new '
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
    return source


def review_page(source, papers):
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
        '<a href="./#revised-editions">ranks 2–7</a>. The Atlas reports ranks 8–12 '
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
        f'<p>The {pdf(papers["6"], "98-page paper")} proves sphericality and classifies 61 based rings. '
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
        f'<a href="{PAPERS}/verification/rank7-reproduction.zip">Proofs and exact checks</a>. '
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
    dist = site / "dist"
    if (site.parent / "manuscripts/revised/catalogues/rank7.json").is_file():
        from rank7_models import build

        build(site)
    for name, renderer in (("index.html", home_page), ("review.html", review_page)):
        path = dist / name
        path.write_text(renderer(path.read_text(), papers))
    theory = dist / "theory.html"
    if theory.is_file():
        source = theory.read_text()
        note = (
            '<p id="series-proof-scope">An unrestricted classification covers every possible fusion multiplicity. '
            'The <a href="./index.html#revised-editions">rank-two through rank-seven papers</a> give '
            'such classifications. The case directory reports the individual tensors in the released census ranges.</p>'
        )
        if 'id="series-proof-scope"' in source:
            source = replace_once(source, r'<p id="series-proof-scope">.*?</p>', note)
        else:
            source = source.replace('<p><strong>Realized</strong>', note + '\n        <p><strong>Realized</strong>', 1)
        theory.write_text(source)
