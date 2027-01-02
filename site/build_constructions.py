#!/usr/bin/env python3
"""Build the static fusion category catalogue, including the manuscript models."""
import argparse
import hashlib
import html
import json
import re
from pathlib import Path
from string import Template
from urllib.parse import quote, urlencode

ROOT = Path(__file__).resolve().parents[1]
DIST = ROOT / "site/dist"
DATA = DIST / "data"
OUTPUT = DIST / "constructions.html"
EDITION = "https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6679ca09c6c6eacda6356a4a9bbb8edab2ca6f32/manuscripts/revised/"
PAPERS = {r: EDITION + f"rank{r}.pdf" for r in range(2, 9)}
RANK7_REVISION = "https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/1bda6932e3ed735729ba85fffc55866071026ae4/manuscripts/revised/rank7-v4.pdf"
PAPERS[7] = RANK7_REVISION
GITHUB = "https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/"
esc = html.escape


def read(name):
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def asset(name):
    digest = hashlib.sha256((DIST / name).read_bytes()).hexdigest()[:12]
    return f"./{name}?v={digest}"


def models():
    records = {r["id"]: r for r in read("realized_rings.json")["records"]}
    for filename in ("rank9_rank10_m1.json", "rank11_m1.json", "rank9_m2.json", "rank12_m1.json"):
        for r in read(filename)["cases"]:
            if r.get("status") in ("realized", "unitarily_realized", "pseudo_unitarily_realized"):
                records[r["id"]] = r
    # Printed row numbers move between editions. Link by stable model ID.
    supplement = {}
    for rank in (7, 8):
        for r in read(f"rank{rank}_models.json")["records"]:
            assert r["rank"] == rank and r["status"] in ("unitarily_realized", "realized")
            assert r["id"] not in records
            records[r["id"]] = r
            if r.get("outside_census"):
                supplement[r["id"]] = r
    return records, supplement


def ring_facts(props):
    facts = ["Commutative" if props["commutative"] else "Noncommutative",
             "integral" if props["integral"] else
             "strictly weakly integral" if props["weakly_integral"] else "nonintegral FPdim",
             "simple" if props["simple"] else "nonsimple"]
    for key, word in (("perfect", "perfect"), ("pointed", "pointed"), ("self_dual", "self-dual"),
                      ("multiplicity_free", "multiplicity-free")):
        if props[key]:
            facts.append(word)
    return " · ".join(facts)


def link(url, text):
    return f'<a href="{esc(url)}">{esc(text)}</a>'


# One disclosure can contain several inclusions and auxiliary graphs.
# Keep each index, key and reference with the corresponding diagram(s).
ROOT_KEY = "★ Root   ○ Even   ● Odd"
HLP = "https://hexagonmath.org/pdf/2612.01445v2#page="
# The two diagrams are worked out in v3. Keep their original page references.
R7_V3 = EDITION + "rank7.pdf#page="
EH = "https://arxiv.org/pdf/1810.06076#page="

SF = EDITION + "rank8-subfactors/Seven_subfactors.pdf#page="

GRAPH_GROUPS = {
    "q16": ("Subfactor · Index 4 + √13 ≈ 7.605551", ROOT_KEY,
            "The even parts have ranks 8 and 12. Matching odd labels denote dual objects.",
               (SF + "8", "Subfactors · Fig. 2")),
    "b27": ("Subfactor · Index 8 cos²(π/7) ≈ 6.493959", ROOT_KEY,
            "Even duality exchanges 5 and 6 on each side. Odd labels match across the pair.",
               (SF + "4", "Subfactors · Fig. 1")),
    "silver": ("Subfactor · Index 4 + √2 ≈ 5.414214", ROOT_KEY,
               "The two even parts are 𝒮₁ and 𝒮₅. Matching odd labels denote dual objects.",
               (SF + "12", "Subfactors · Fig. 3")),
    "cup": ("Subfactor · Index 11 + 6√2 ≈ 19.485281", ROOT_KEY,
            "Both sectors have incidence matrix N₁. In this common drawing odd duality exchanges 2 with 3 and 4 with 5. The two copies of 7 share a double edge.",
               (SF + "15", "Subfactors · Fig. 4")),
    "q10": ("Subfactor · Index 12 + 3√13 ≈ 22.816654", ROOT_KEY,
            "The six odd labels match by duality. The inclusion is exactly 2-supertransitive.",
            (SF + "20", "Subfactors · Fig. 5")),
    "q17": ("Subfactor · Index 19 + 5√13 ≈ 37.027756", ROOT_KEY,
            "The six odd labels match by duality. The inclusion is exactly 2-supertransitive.",
            (SF + "22", "Subfactors · Fig. 6")),
    "s3": ("Subfactor · Index 8 + 5√2 ≈ 15.071068", ROOT_KEY,
            "The six odd labels match by duality. The inclusion is exactly 2-supertransitive.",
            (SF + "24", "Subfactors · Fig. 7")),
    "candidate": ("Construction graphs · Candidate principal pair", ROOT_KEY,
                  "These graphs enter the construction of ℛ₁₅. Realizing them as a subfactor principal pair would require the proposed algebra 1 ⊕ X. Its existence remains open in §326.", None),
    "quat": ("Fusion graphs · Left and right multiplication", "Blue lines carry one arrow each way. Orange adds the indicated arrows. Each loop counts once.",
             "The search for an associator used a connection between these directed graphs. They are not subfactor principal graphs.",
             (EDITION + "rank8.tex#L120624-L120635", "Rank 8 · §321")),
    "star": ("Action and fusion graphs", "A double-headed edge carries one arrow each way. Each loop counts once.",
             "The two near-group actions share the star. The A₂ spider gives a second construction of the same category. Neither diagram is a subfactor principal graph.",
             (R7_V3 + "181", "Rank 7 v3 · §17.4")),
    "h2": ("Subfactor · Index (7 + 3√5)/2 ≈ 6.854102", ROOT_KEY,
           "The orange arc pairs x₅ with x₆. When the two rooted graphs are identified, odd duality exchanges m₂ and m₅ and fixes the other positions.",
           ("https://hexagonmath.org/pdf/2612.01122v1#page=23", "Noncommutative rank 7 · Fig. 1")),
    "h4": ("Subfactor · Index 7 + 3√5 ≈ 13.708204", "★ Root   ○ Simples of H₂   ● Right B-modules",
           "For B = 1 ⊕ X₅, the connected induction graph gives the principal graph on the H₂ side by Q-system reconstruction. The six filled vertices label simple B-modules. H₄ is the dual even part.",
           (HLP + "18", "He–Liu–Palcoux · Props. 8.1–8.2")),
    "hecke": ("Fibonacci–Hecke module action", "Each coloured arrow i → j represents an undirected edge and a loop at j in that colour.",
              "This is a module action. The arrows do not represent a subfactor principal graph.",
              (HLP + "12", "He–Liu–Palcoux · Thm. 6.1")),
    "aux": ("Auxiliary graph · Commutation with X", "Undirected edges with explicit loops",
            "The graph of X uses the same ten vertices as the module action above. Its adjacency matrix commutes with all three generators. It is not a principal graph.",
            (R7_V3 + "171", "Rank 7 v3 · §17.2")),
    "eh12": ("Extended Haagerup subfactor · Index ≈ 4.377203", ROOT_KEY,
             "The principal even part is EH₂. The dual even part is EH₁.", (EH + "5", "Extended Haagerup · §2")),
    "ehmods": ("Graph planar algebra embeddings", "○ EH₂ₖ   ● EH₁ₖ",
               "These module graphs yield EH₃ and EH₄ as dual categories. The corresponding subfactor principal graphs appear separately below.",
               (EH + "45", "Extended Haagerup · §4")),
    "eh22": ("Subfactor · Index ≈ 13.330483", ROOT_KEY,
             "Both even parts are EH₂. In this identification, even duality exchanges A and B, and odd duality exchanges P and Q.",
             (EH + "6", "Extended Haagerup · (2.1)")),
    "eh33": ("Subfactor · Index ≈ 7.028296", ROOT_KEY,
             "Both even parts are EH₃. In this identification, even duality exchanges X and X̄, and odd duality exchanges Y₁ and Y₂.",
             (EH + "7", "Extended Haagerup · (2.2)")),
    "eh23": ("Subfactor · Index ≈ 14.330483", ROOT_KEY,
             "The Q-system on 1 ⊕ f⁽⁶⁾ in EH₂ gives EH₃ as the dual even part. Odd labels match across the pair. The double edge at W has multiplicity two.",
             (EH + "8", "Extended Haagerup · (2.3)")),
    "eh34": ("Subfactor · Index ≈ 8.028296", ROOT_KEY,
             "The Q-system on 1 ⊕ U in EH₃ gives EH₄ as the dual even part. Matching odd labels denote dual objects.",
             (EH + "9", "Extended Haagerup · (2.4)")),
}

ENTRY_GRAPHS = {
    "Rank40": (("star", "rank40-star", "rank40-spider"),),
    "R8_3_928": (("quat", "quat-left", "quat-right"),),
    "Rank8-118": (("s3", "s3-principal", "s3-dual"),),
    "Rank8-121": (("q10", "q10r-principal", "q10r-dual"),),
    "Rank8-Q17": (("q17", "q17n-principal", "q17n-dual"),),
    "Rank8-124": (("q16", "q16r-principal", "q16r-dual"),),
    "Rank8-127": (("b27", "b27-principal", "b27-dual"),),
    "Rank8-R15": (("candidate", "r15-k", "r15-h"),),
    "Rank8-100": (("silver", "s1", "s5"),),
    "Rank8-119": (("cup", "s4"),),
    "Rank8-120": (("silver", "s5", "s1"),),
    "Exceptional": (("h2", "h2-principal"), ("hecke", "h2-module")),
    "R8_3_1154": (("h4", "h4-induction"), ("hecke", "h4-module")),
    "Rank8-125": (("hecke", "h8-module"),),
    "HeckeDual": (("hecke", "h10-module"), ("aux", "h10-auxiliary")),
    "R6_7_2274": (("eh12", "eh1", "eh2"),),
    "Rank8-98": (("eh12", "eh2", "eh1"), ("eh22", "eh22"), ("eh23", "eh23", "eh32")),
    "Rank8-114": (("ehmods", "eh3", "eh4"), ("eh33", "eh33"), ("eh34", "eh34", "eh43"), ("eh23", "eh32", "eh23")),
    "Rank8-99": (("ehmods", "eh4", "eh3"), ("eh34", "eh43", "eh34")),
}

GRAPH_CAPTIONS = {
    "rank40-star": ("Action graph · Five-vertex star", "Four loops at o"),
    "rank40-spider": ("Fusion graph · A₂ spider", "Right multiplication by Y"),
    "quat-left": ("Left fusion graph", "i ↦ c ⊗ i"),
    "quat-right": ("Right fusion graph", "i ↦ i ⊗ c"),
    "h2-principal": ("Common principal and dual principal graph · H₂", "Root x₀"),
    "h4-induction": ("Principal graph · Induction from H₂", "Xᵢ ↦ Xᵢ ⊗ B"),
    "h2-module": ("Module graph · H₂", "2 simple objects"),
    "h4-module": ("Module graph · H₄", "4 simple objects"),
    "h8-module": ("Module graph · H₈", "Up to exchanging Y₁ and Y₃"),
    "h10-module": ("Module graph · H₁₀", "10 simple objects"),
    "h10-auxiliary": ("Auxiliary graph X", "13 edges and 3 loops"),
    "eh22": ("Common principal and dual principal graph · EH₂", "1 ⊕ P"),
    "eh33": ("Common principal and dual principal graph · EH₃", "1 ⊕ Y₂"),
    "eh23": ("Principal graph · EH₂", "1 ⊕ f⁽⁶⁾"),
    "eh32": ("Dual principal graph · EH₃", "1 ⊕ V"),
    "eh34": ("Principal graph · EH₃", "1 ⊕ U"),
    "eh43": ("Dual principal graph · EH₄", "1 ⊕ G"),
    "s3-principal": ("Principal graph · 𝒮₅", "Even duality (2 3)(4 5)"),
    "s3-dual": ("Dual principal graph · 𝒮₃", "Even duality (1 2)"),
    "q10r-principal": ("Principal graph · 𝒰", "Rank 12 · Even duality (3 4)(10 11)"),
    "q10r-dual": ("Dual principal graph · 𝒬₁₀,ᴿ", "Rank 8 · All even vertices are self-dual"),
    "q17n-principal": ("Principal graph · 𝒰", "Rank 12 · Even duality (3 4)(10 11)"),
    "q17n-dual": ("Dual principal graph · 𝒬₁₇,ᴺ", "Rank 8 · Even duality (4 5)"),
    "q16r-principal": ("Principal graph · 𝒬₁₆,ᴿ", "Rank 8 · All even vertices are self-dual"),
    "q16r-dual": ("Dual principal graph · 𝒰", "Rank 12 · Even duality (3 4)(10 11)"),
    "b27-principal": ("Principal graph · ℬ₂₇", "e joins 1 and 6, f joins 1 and 5"),
    "b27-dual": ("Dual principal graph · ℬ₂₇", "e joins 1 and 5, f joins 1 and 6"),
    "s1": ("Principal graph · 𝒮₁", "Even duality (6 7)"),
    "s4": ("Common principal and dual principal graph · 𝒮₄", "Even duality (2 3)(4 5)"),
    "s5": ("Dual principal graph · 𝒮₅", "Even duality (2 3)(4 5)"),
    "r15-k": ("Construction graph K", "Incidence matrix B"),
    "r15-h": ("Construction graph H", "Exchange Y with gY and Z with gZ"),
    "eh1": ("Γ₁ · Dual principal graph", "EH₁ · All even vertices are self-dual"),
    "eh2": ("Γ₂ · Principal graph", "EH₂ · A and B are dual"),
    "eh3": ("Γ₃ · Module graph", "Dual category EH₃"),
    "eh4": ("Γ₄ · Module graph", "Dual category EH₄"),
}


def graph_figure(name):
    heading, detail = GRAPH_CAPTIONS[name]
    path = f"graphs/{name}.svg"
    url = asset(path)
    svg = (DIST / path).read_text(encoding="utf-8")
    description = re.search(r'<desc id="description">(.+?)</desc>', svg)[1]
    return f'''                    <figure>
                      <figcaption><strong>{esc(heading)}</strong> <span>{esc(detail)}</span></figcaption>
                      <a href="{url}" target="_blank" rel="noopener" aria-label="Enlarge {esc(heading)} (opens in a new tab)">
                        <img loading="lazy" src="{url}" alt="{esc(html.unescape(description))}">
                      </a>
                    </figure>'''


def graph_group(group, *names):
    heading, legend, note, source = GRAPH_GROUPS[group]
    legend = esc(legend).replace("★", '<span class="graph-root">★</span>')
    figures = "\n".join(graph_figure(name) for name in names)
    citation = " " + link(*source) if source else ""
    return f'''                  <div class="graph-group" data-graph="{group}">
                    <div class="graph-key"><strong>{esc(heading)}</strong> <span>{legend}</span></div>
{figures}
                    <p>{esc(note)}{citation}</p>
                  </div>'''


def graph_disclosure(key):
    groups = ENTRY_GRAPHS.get(key)
    if not groups:
        return ""
    noun = "graph" if sum(len(g) - 1 for g in groups) == 1 else "graphs"
    body = "\n".join(graph_group(*g) for g in groups)
    return f'''
              <details class="graph-disclosure">
                <summary><span>Show {noun}</span><span>Hide {noun}</span></summary>
                <div class="graph-panel">
                  <div class="graph-help">Select a graph to enlarge it. Crossings are not vertices.</div>
{body}
                </div>
              </details>'''



def render():
    data = read("constructions.json")
    assert data["schema"] == "fusion-category-constructions/v2"
    entries = data["entries"]
    names = {e["id"]: e["title"] for e in entries}
    assert len(names) == len(entries), "Duplicate construction ID"
    records, supplement = models()
    flags = read("ring_property_flags.json")["records"]
    directory = ROOT / "manuscripts/revised/catalogues"
    matches = json.loads((directory / "rank8-atlas.json").read_text())["matches"]
    numbers = {r["atlas_id"]: int(r["row"]) for r in matches}
    numbers.update({r["id"]: int(r["number"]) for r in supplement.values() if r["rank"] == 8})
    groups = {i: [] for i in range(1, len(data["levels"]) + 1)}
    for entry in entries:
        assert bool(entry.get("earlier")) == (entry["level"] == 4)
        key = entry["id"]
        record = records[key]
        rank, mu = record["rank"], record["multiplicity"]
        assert (rank, mu) == (entry["rank"], entry["multiplicity"]), key
        assert record["existence"] in ("unitary", "realized", "unitarily_realized", "pseudo-unitary", "complex"), key
        census_name = re.fullmatch(r"R(\d+)_(\d+)_(\d+)", key)
        if census_name:
            assert tuple(map(int, census_name.groups()[:2])) == (rank, mu), key
        if rank == 8:
            assert entry["row"] == numbers[key], key
        if key in supplement:
            tensor = record["fusion_tensor"]
            encoded = json.dumps(tensor, separators=(",", ":")).encode()
            assert hashlib.sha256(encoded).hexdigest() == record["tensor_sha256"], key
            assert max(x for m in tensor for v in m for x in v) == mu
            props = record["properties"]
        else:
            assert flags[key]["tensor_sha256"] == record["tensor_sha256"], key
            props = flags[key]["properties"]
        assert len(props) == 8 and all(type(v) is bool for v in props.values()), key
        assert not props["integral"] or props["weakly_integral"]
        links = [link("./index.html?" + urlencode({"ring": key}), "Fusion rules")]
        if key not in supplement:
            url = "./case.html?" + urlencode({"rank": rank, "m": mu, "id": key})
            links.append(link(url, "Case record"))
        if entry.get("source"):
            path = (ROOT / entry["source"]).resolve()
            assert path.is_relative_to(ROOT) and path.is_file(), path
        for ref in entry["links"]:
            assert ref["url"].startswith("https://")
            if ref["url"].startswith(GITHUB):
                path = (ROOT / ref["url"][len(GITHUB):].split("#")[0]).resolve()
                assert path.is_relative_to(ROOT) and path.is_file(), path
            elif ref["url"].startswith(RANK7_REVISION + "#page="):
                assert (ROOT / "manuscripts/revised/rank7-v4.pdf").is_file()
                assert 1 <= int(ref["url"].split("#page=")[1]) <= 156
            elif ref["url"].startswith(EDITION):
                path = (ROOT / "manuscripts/revised" / ref["url"][len(EDITION):].split("#")[0]).resolve()
                assert path.is_relative_to(ROOT) and path.is_file(), path
            links.append(link(ref["url"], ref["text"] + " ↗"))
        scope = ""
        if key in supplement:
            scope = '<p>Supplementary model outside the bounded Atlas census.</p>'
        elif record.get("census_membership"):
            scope = f'<p>Atlas coverage · {esc(record["census_membership"])}. No census identifier is assigned.</p>'
        related = [link("#" + quote(k, safe=""), names[k]) for k in entry["related"]]
        related_html = '<div class="related">Compare ' + " · ".join(related) + "</div>" if related else ""
        row = f'<span>Paper no. {entry["row"]}</span>' if entry.get("row") else ""
        search = " ".join([entry["keywords"], *[ref["text"] for ref in entry["links"]]])
        credit = ""
        if entry.get("earlier"):
            assert entry["links"], f"Missing source for {key}"
            search = "Earlier work " + search
            credit = '<span class="earlier">Earlier work</span>'
        groups[entry["level"]].append(ROW.substitute(
            credit=credit, graphs=graph_disclosure(key),
            identifier=esc(key), fragment=quote(key, safe=""), number=entry["level"], rank=rank, mu=mu,
            title=esc(entry["title"]), dimension=esc(entry["dimension"]), row=row,
            search=esc(search), properties=esc(json.dumps(props, sort_keys=True, separators=(",", ":"))),
            construction=esc(entry["construction"]), links="".join(links), scope=scope,
            facts=esc(ring_facts(props)), related=related_html,
            related_label=" and related categories" if related else ""))
    menu, sections, options = [], [], []
    for number, level in enumerate(data["levels"], 1):
        rows = groups[number]
        assert rows, f"Empty section {number}"
        menu.append(MENU.substitute(number=number, total=len(rows), nav=esc(level["nav"])))
        options.append(f'<option value="{number}">{number} · {esc(level["nav"])}</option>')
        core = sum(e["level"] == number and e["rank"] <= 8 for e in entries)
        body = "\n".join(rows[:core])
        if core < len(rows):
            body += "\n" + MORE.substitute(more_count=len(rows) - core, rows="\n".join(rows[core:]))
        sections.append(SECTION.substitute(number=number, total=len(rows), title=esc(level["title"]),
                                           subtitle=esc(level["subtitle"]), guide=GUIDE if number == 4 else "",
                                           rows=body))
    ranks = "".join(f'<option value="{r}">{r}</option>' for r in sorted({e["rank"] for e in entries}))
    papers = "".join(link(slug if slug.startswith("https://") else "https://hexagonmath.org/" + slug, f"Rank {r}") for r, slug in PAPERS.items())
    return PAGE.substitute(
        new_count=sum(not e.get("earlier") for e in entries),
        count=len(entries), menu="".join(menu), sections="\n".join(sections), papers=papers,
        meaning=esc(data["meaning"]), coverage=esc(data["coverage"]), options="".join(options), ranks=ranks,
        base_css=asset("styles.css"), page_css=asset("constructions.css"), responsive_css=asset("responsive.css"),
        properties_js=asset("properties.js"), page_js=asset("constructions.js"), responsive_js=asset("responsive.js"))


MENU = Template('''<a href="#level-$number" data-jump="$number"><span class="nav-index">$number</span><span>$nav</span><span class="nav-total">$total</span></a>''')

ROW = Template('''            <article class="construction-entry" id="$identifier" data-id="$identifier" data-level="$number" data-rank="$rank" data-multiplicity="$mu" data-search="$search" data-properties="$properties" aria-labelledby="title-$identifier">
              <div class="entry-heading">
                <h3 id="title-$identifier"><a href="#$fragment">$title</a></h3>
                <a class="permalink" href="#$fragment" aria-label="Link to $identifier">$identifier</a>
              </div>
              <p class="entry-metrics"><span>Rank <b>$rank</b></span><span>μ <b>$mu</b></span><span>FPdim <b>$dimension</b></span>$row$credit</p>
              <p class="construction-description">$construction</p>
              <div class="construction-links">$links</div>$graphs
              <details class="more"><summary>Ring properties$related_label</summary>
                <p>$facts</p>$scope$related
              </details>
            </article>''')

MORE = Template('''            <details class="atlas-additions">
              <summary>Further Atlas examples in ranks 9 and 12 <span class="more-count">$more_count entries</span></summary>
$rows
            </details>''')

GUIDE = '''
              <aside class="morita-note" id="extended-haagerup" aria-labelledby="eh-title">
                <h3 id="eh-title">The Extended Haagerup Morita class</h3>
                <p><a href="https://arxiv.org/pdf/0909.4099#page=18">Bigelow, Morrison, Peters and Snyder</a> constructed the planar algebra whose even parts are <a href="#R6_7_2274">EH₁</a> and <a href="#Rank8-98">EH₂</a>. Two further graph planar algebra embeddings yield module categories with duals <a href="#Rank8-114">EH₃</a> and <a href="#Rank8-99">EH₄</a>.</p>
                <p>For comparison, the Haagerup and Asaeda–Haagerup Morita classes each contain an Izumi quadratic category. <a href="https://arxiv.org/pdf/1810.06076#page=2">Grossman, Morrison, Penneys, Peters and Snyder</a> ask what might play a comparable role here.</p>
                <details>
                  <summary>Distinguish the four fusion rings</summary>
                  <p>All four have the same FPdim, the largest root of <span>t³ − 585t² + 8450t − 21125</span>. Only EH₁ has rank six. In rank eight, the dimension of either member of the unique non-self-dual pair distinguishes the three rings.</p>
                  <dl>
                    <div><dt>EH₁</dt><dd>All self-dual</dd></div>
                    <div><dt>EH₂</dt><dd>≈ 3.6511</dd></div>
                    <div><dt>EH₃</dt><dd>≈ 2.6511</dd></div>
                    <div><dt>EH₄</dt><dd>≈ 6.3022</dd></div>
                  </dl>
                  <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6679ca09c6c6eacda6356a4a9bbb8edab2ca6f32/manuscripts/revised/rank8.pdf#page=561">Rank 8 · Thm. 77.1 ↗</a>
                </details>
              </aside>'''

SECTION = Template('''          <section class="level level-$number" id="level-$number" data-level="$number" aria-labelledby="level-title-$number">
            <header class="chapter">
              <div class="level-line"><span>Section $number</span><span class="chapter-count">$total entries</span></div>
              <h2 id="level-title-$number">$title</h2>
              <p>$subtitle</p>$guide
            </header>
$rows
            <a class="top-link" href="#catalogue">Back to the catalogue ↑</a>
          </section>''')

PAGE = Template('''<!doctype html>
<!-- Generated from the curated examples by site/build_constructions.py. -->
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <meta name="theme-color" content="#0d1325">
  <meta name="description" content="New fusion categories from the Grothendieck ring classification, with fusion rules and original sources. The final section explores the Extended Haagerup Morita class.">
  <title>New fusion categories</title>
  <link rel="canonical" href="https://sebastienpalcoux.github.io/grothendieck-ring-classification/constructions.html">
  <link rel="stylesheet" href="$base_css">
  <link rel="stylesheet" href="$responsive_css">
  <link rel="stylesheet" href="$page_css">
  <script src="$properties_js" defer></script>
  <script src="$page_js" defer></script>
  <script src="$responsive_js" defer></script>
</head>
<body>
  <a class="skip-link" href="#catalogue">Skip to the catalogue</a>
  <header class="site-header">
    <a class="brand" href="./index.html" aria-label="Fusion and Grothendieck Ring Atlas home"><span class="brand-symbol" aria-hidden="true"><span>FG</span></span><span class="brand-name">FUSION &amp; GROTHENDIECK<span class="brand-sub">RING ATLAS</span></span></a>
    <nav class="top-nav" aria-label="Main navigation"><a href="./index.html#atlas">Explore</a><a href="./records.html">Case records</a><a href="./constructions.html" class="nav-active" aria-current="page">New fusion categories</a><a href="./unresolved.html">Unresolved cases</a><a href="./index.html#papers">Papers</a><a href="./theory.html">Theory &amp; definitions</a></nav>
  </header>
  <main id="construction-main">
    <section class="category-intro" aria-labelledby="page-title">
      <div class="intro-inner">
        <div>
          <p class="kicker">Grothendieck ring classification <span>·</span> $new_count new entries</p>
          <h1 id="page-title">New <em>fusion categories</em></h1>
          <p class="abstract">$meaning</p>
          <nav class="papers" aria-label="Classification manuscripts"><span>Papers by rank</span>$papers</nav>
        </div>
        <svg viewBox="0 0 356 222" class="pentagon" role="img" aria-labelledby="pentagon-title pentagon-desc" xmlns="http://www.w3.org/2000/svg">
          <title id="pentagon-title">The pentagon identity</title>
          <desc id="pentagon-desc">The five binary trees on four objects. The two paths from the left-associated product to the right-associated product agree.</desc>
          <defs>
            <g id="leaves"><circle cx="0" cy="0" r="3"/><circle cx="18" cy="0" r="3"/><circle cx="36" cy="0" r="3"/><circle cx="54" cy="0" r="3"/></g>
            <g id="leftTree"><path d="M0 0 9 14 18 0M9 14 19 28 36 0M19 28 31 44 54 0"/></g>
            <g id="innerTree"><path d="M18 0 27 14 36 0M27 14 17 28 0 0M17 28 31 44 54 0"/></g>
            <marker id="gold-arrow" markerWidth="7" markerHeight="7" refX="6" refY="3" orient="auto"><path d="M0 0 6 3 0 6Z" fill="#efc789"/></marker>
            <marker id="green-arrow" markerWidth="7" markerHeight="7" refX="6" refY="3" orient="auto"><path d="M0 0 6 3 0 6Z" fill="#93d7c5"/></marker>
          </defs>
          <g fill="none" stroke-width="1.5">
            <path stroke="#efc789" marker-end="url(#gold-arrow)" d="M74 77 136 42"/>
            <path stroke="#efc789" marker-end="url(#gold-arrow)" d="M220 42 282 77"/>
            <path stroke="#93d7c5" marker-end="url(#green-arrow)" d="M51 130 78 165"/>
            <path stroke="#93d7c5" marker-end="url(#green-arrow)" d="M128 188H228"/>
            <path stroke="#93d7c5" marker-end="url(#green-arrow)" d="M278 165 305 130"/>
          </g>
          <g fill="none" stroke="#f2ecdf" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round">
            <use href="#leftTree" transform="translate(10 75)"/>
            <path transform="translate(151 9)" d="M0 0 9 18 18 0M36 0 45 18 54 0M9 18 27 44 45 18"/>
            <use href="#leftTree" transform="translate(346 75) scale(-1 1)"/>
            <use href="#innerTree" transform="translate(59 172)"/>
            <use href="#innerTree" transform="translate(297 172) scale(-1 1)"/>
          </g>
          <g fill="#efc789"><use href="#leaves" x="10" y="75"/><use href="#leaves" x="151" y="9"/><use href="#leaves" x="292" y="75"/></g>
          <g fill="#93d7c5"><use href="#leaves" x="59" y="172"/><use href="#leaves" x="243" y="172"/></g>
          <text x="178" y="106" text-anchor="middle" fill="#efe8da" font-size="21" font-family="Georgia,serif" font-style="italic">The pentagon</text>
          <text x="178" y="127" text-anchor="middle" fill="#b4c2d1" font-size="10" letter-spacing="2">IDENTITY</text>
        </svg>
      </div>
    </section>
    <div class="catalogue-layout" id="catalogue">
      <aside class="sidebar" aria-label="Catalogue navigation and filters">
        <nav class="level-nav" aria-label="Jump to a section">$menu</nav>
        <form class="construction-toolbar" role="search" aria-label="Filter fusion categories">
          <div class="keyword"><label for="construction-search">Search the catalogue</label>
            <input id="construction-search" type="search" placeholder="Name, method or ID" maxlength="500" autocomplete="off">
          </div>
          <div><label for="construction-rank">Rank</label><select id="construction-rank"><option value="">All ranks</option>$ranks</select></div>
          <div><label for="construction-m">Max. mult. μ</label><input id="construction-m" type="number" min="1" step="1" placeholder="Any" aria-label="Exact value of the maximum fusion multiplicity"></div>
          <div class="level-select"><label for="construction-level">Section</label><select id="construction-level"><option value="">All sections</option>$options</select></div>
          <div id="construction-property-filters"></div>
          <div class="filter-foot"><span id="construction-count" aria-live="polite">Matching $count of $count entries</span><button id="construction-reset" type="button" disabled>Clear filters</button></div>
        </form>
        <noscript>Expand the Atlas sections to see the higher ranks. Enable JavaScript to filter them.</noscript>
      </aside>
      <div class="category-body">
        <div class="reading-tools">
          <details class="scope" id="meaning-of-new"><summary>What does “new” mean here?</summary>
            <p>$coverage</p>
            <p>Three rank-eight examples illustrate how we identify earlier constructions. <a href="https://arxiv.org/pdf/1909.09843#page=28">Bruillard et al.</a> describe the quotient of two PSU(2)₆ factors (no. 64). <a href="https://orca.cardiff.ac.uk/id/eprint/58819/8/Pugh%20spectral_measures_G2-CMP_submitted.pdf#page=23">Evans and Pugh</a> give the full induced system for the conformal embedding (G₂)₃ ⊂ (E₆)₁ (no. 87). For <a href="./index.html?ring=Rank8-D10P">no. 98</a>, <a href="https://arxiv.org/pdf/1507.06030v3#page=50">Liu’s fixed point construction</a> gives a unitary model. <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6679ca09c6c6eacda6356a4a9bbb8edab2ca6f32/manuscripts/revised/rank8.pdf#page=425">Theorem 59.17</a> determines its duality and gives a second construction starting from <a href="https://arxiv.org/pdf/1608.04119#page=9">Xu’s rank-ten fusion rules</a>. All three appear in the full Atlas.</p>
            <p>The rank counts the simple objects. The number μ is the largest fusion coefficient, and FPdim is the Frobenius–Perron dimension of the category. Here φ = (1 + √5)/2. The ring properties refer to the Grothendieck ring.</p>
            <p>The <a href="./index.html?rank=8#rings">full rank-eight catalogue</a> lists 134 rings, including <a href="#Rank8-H40">no. 103 over Fibonacci and semion</a>. See also the <a href="#seven-subfactors">eight models from seven subfactors</a>. The numbers follow <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6679ca09c6c6eacda6356a4a9bbb8edab2ca6f32/manuscripts/revised/rank8.pdf#page=6">Table 1 of the joint paper by Sébastien Palcoux and Kai Wang</a>. Examples in ranks nine and twelve come from the bounded Atlas census.</p>
          </details>
          <button id="compact" type="button" aria-pressed="false" hidden>Compact view</button>
        </div>
        <p id="construction-empty" hidden>No categories match these filters. Try a different rank or clear the filters.</p>
        <div class="construction-list">
$sections
        </div>
        <section class="reading" id="references" aria-labelledby="sources">
          <p class="kicker">Further reading</p><h2 id="sources">Connections between the papers</h2>
          <p id="seven-subfactors"><strong>Seven subfactors.</strong> The <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6679ca09c6c6eacda6356a4a9bbb8edab2ca6f32/manuscripts/revised/rank8-subfactors/Seven_subfactors.pdf#page=1">seven inclusions</a> yield eight different rank-eight rings. Among these models, nos. <a href="#Rank8-100">102</a>, <a href="#Rank8-118">121</a> and <a href="#Rank8-120">123</a> are Morita equivalent, as are nos. <a href="#Rank8-121">124</a>, <a href="#Rank8-124">128</a> and <a href="#Rank8-Q17">129</a>. Nos. <a href="#Rank8-119">122</a> and <a href="#Rank8-127">133</a> each represent a <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6679ca09c6c6eacda6356a4a9bbb8edab2ca6f32/manuscripts/revised/rank8-subfactors/Seven_subfactors.pdf#page=28">separate Morita class</a>. Open the graphs at each entry to see the principal and dual principal graphs. <a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/6679ca09c6c6eacda6356a4a9bbb8edab2ca6f32/manuscripts/revised/rank8.pdf#page=929">Rank 8 · §184.1</a> identifies the eight rings.</p>
          <p><strong>Fibonacci–Hecke duals.</strong> Starting with <a href="https://arxiv.org/abs/2610.41811">He and Liu’s positive category of type A₃</a>, <a href="https://hexagonmath.org/pdf/2612.01445v2#page=2">He, Liu and Palcoux</a> find seven tensor equivalence classes in its Morita class. Modules of ranks 2, 4, 8 and 10 give the four duals of ranks seven and eight in <a href="?q=Hecke#catalogue">this catalogue</a>. The other members have ranks 12, 12 and 24.</p>
          <p><strong>Near-group categories.</strong> In Cₙ + m the invertible simples form Cₙ and the remaining simple X satisfies X² = ∑<sub>g ∈ Cₙ</sub> g + mX. <a href="https://hexagonmath.org/pdf/2612.04273v1">Peter Zhang</a> obtained the list of possible multiplicities for C₇. The rank-eight paper constructs the cases <a href="#Rank8-123">m = 14</a> and <a href="#Rank8-C7m42">m = 42</a>.</p>
          <p><strong>Graded categories.</strong> <a href="https://hexagonmath.org/2612.03751v1">Kai Wang</a> classifies all 54 rank-eight rings with a nontrivial faithful grading. The October Atlas already recorded four of the examples featured here, nos. <a href="#R8_2_575">51</a>, <a href="#R8_2_239">52</a>, <a href="#R8_2_37">62</a> and <a href="#R8_3_715">83</a>. Each entry links to both treatments.</p>
          <a href="#construction-main" class="top-link">Back to the top ↑</a>
        </section>
      </div>
    </div>
  </main>
  <footer class="site-footer"><div class="footer-main"><span class="footer-brand">FUSION &amp; GROTHENDIECK RING ATLAS</span><a href="./index.html">Research atlas ↑</a><a href="https://github.com/sebastienpalcoux/grothendieck-ring-classification">GitHub source ↗</a></div><p class="footer-caution">The AI-assisted Hexagon manuscripts and Atlas computations await complete human verification. <a href="./review.html">Research status &amp; verification</a></p></footer>
</body>
</html>
''')

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Check the committed page without writing it")
    args = parser.parse_args()
    output = render()
    if args.check:
        committed = OUTPUT.read_text(encoding="utf-8")
        if committed != output:
            i = next((i for i, (a, b) in enumerate(zip(committed, output)) if a != b), min(len(committed), len(output)))
            raise AssertionError(f"Rebuild with python site/build_constructions.py at character {i}. "
                                 f"Found {committed[i:i + 100]!r}, expected {output[i:i + 100]!r}")
        print("Construction catalogue: curated IDs, accepted models, tensor-bound properties, sources and generated page verified")
    else:
        OUTPUT.write_text(output, encoding="utf-8")
        print(f"Wrote {OUTPUT.relative_to(ROOT)}")
