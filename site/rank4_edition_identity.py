"""Authenticate the rank-four publication snapshot and its exact predecessor.

This is an editorial successor only. Other ranks, categorical ledgers, tensor
data, and the earlier edition receipts retain their original bytes and rules.
"""
from __future__ import annotations
import atexit
from copy import deepcopy
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import tempfile
import zipfile
import rank7_edition_identity as rank7

ROOT = Path(__file__).resolve().parents[1]
EDITION = 'data/rank4_publication_revision.json'
ARCHIVE = 'data/manuscript_editions/2026-12-08/rank4'
RECEIPT = ARCHIVE + '/receipt.json'
_views = {}
ALLOWED_FILES = frozenset({
    'README.md', 'data/atlas.json', 'data/current_document_revision.json',
    'data/current_manuscript_page_counts.json', 'data/current_publication_revision.json',
    'data/manuscript_page_counts.json', 'data/rank4_publication_revision.json',
    'docs/VERIFY.md', 'manuscripts/README.md', 'manuscripts/hexagon/README.md',
    'manuscripts/hexagon/hexagon-rank-4-source.zip',
    'manuscripts/hexagon/rank4-source-identities.json',
    'manuscripts/rank4.pdf', 'manuscripts/rank4.tex', 'manuscripts/rank4/README.md',
    'site/dist/app.js', 'site/dist/data/atlas.json',
    'site/dist/data/current_document_revision.json',
    'site/dist/data/current_publication_revision.json',
    'site/dist/downloads/current_manuscript_page_counts.json',
    'site/dist/downloads/manuscript_page_counts.json',
    'site/dist/index.html', 'site/dist/papers/rank4.pdf',
    'site/rank4_edition_identity.py', 'site/rank6_edition.py', 'site/build_snapshot.py',
    'site/check_cases.mjs', 'site/check_rank9_m2.mjs',
})
IDENTICAL_COPIES = {
    'manuscripts/rank4.pdf': 'site/dist/papers/rank4.pdf',
    'data/atlas.json': 'site/dist/data/atlas.json',
    'data/current_document_revision.json': 'site/dist/data/current_document_revision.json',
    'data/current_publication_revision.json': 'site/dist/data/current_publication_revision.json',
    'data/manuscript_page_counts.json': 'site/dist/downloads/manuscript_page_counts.json',
    'data/current_manuscript_page_counts.json': 'site/dist/downloads/current_manuscript_page_counts.json',
}


def read(path):
    return json.loads(Path(path).read_text())


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def need(condition, message):
    if not condition:
        raise ValueError(message)


def active(repo=ROOT):
    p = Path(repo) / EDITION
    return p.is_file() and read(p).get('schema') == 'rank4-publication/v1'


def predecessor_bytes(repo, item):
    content = gzip.decompress((Path(repo) / item['predecessor']).read_bytes())
    need(hashlib.sha256(content).hexdigest() == item['before_sha256'], 'Rank-four predecessor identity')
    return content


def _project(name, value):
    value = deepcopy(value)
    value.pop('rank4_edition', None)
    if name.endswith('atlas.json'):
        for key in ('current_documents', 'current_publication_documents'):
            for field in ('date', 'sha256'):
                value[key].pop(field, None)
        value['reader_resources']['files']['manuscript_page_counts.json'].pop('sha256', None)
        value['reader_resources'].pop('page_totals', None)
    else:
        value.pop('date', None)
        if name.endswith('page_counts.json'):
            value['documents'] = [row for row in value['documents'] if row['path'] != 'manuscripts/rank4.pdf']
            value.pop('totals', None)
        else:
            for path in ('manuscripts/rank4.tex', 'manuscripts/rank4.pdf', 'manuscripts/hexagon/hexagon-rank-4-source.zip'):
                value['documents'].pop(path, None)
            if 'base_document_manifest' in value:
                value['base_document_manifest'].pop('sha256', None)
                value['base_document_manifest'].pop('bytes', None)
    return value


def validate_editorial(repo=ROOT):
    """Check the staged editorial files, preserving all unrelated JSON fields."""
    if rank7.active(repo):
        return validate_editorial(rank7.predecessor_view(repo))
    repo = Path(repo)
    edition = read(repo / EDITION)
    receipt = read(repo / RECEIPT)
    need(receipt['schema'] == 'rank4-editorial-successor/v1', 'Rank-four receipt schema')
    need(receipt['base_commit'] == '4903bd632a2a8da466087553a00b09b64c59a485', 'Pinned series predecessor')
    need(set(receipt['files']) == ALLOWED_FILES, 'Only the fixed rank-four editorial paths may change')
    need(receipt['identical_copies'] == IDENTICAL_COPIES, 'Exact publication copy map')
    for name, item in receipt['files'].items():
        need(digest(repo / name) == item['after_sha256'], 'Current rank-four publication identity: ' + name)
        if item.get('predecessor'):
            old = predecessor_bytes(repo, item)
            if name in ('data/atlas.json', 'data/current_document_revision.json', 'data/current_publication_revision.json', 'data/manuscript_page_counts.json', 'data/current_manuscript_page_counts.json'):
                need(_project(name, json.loads(old)) == _project(name, read(repo / name)), 'Only rank-four editorial JSON changes: ' + name)
    tex = (repo / 'manuscripts/rank4.tex').read_bytes()
    source = tex.decode()
    need(source.count(edition['title']) == 2, 'Two series-title substitutions')
    need(hashlib.sha256(source.replace(edition['title'], edition['upstream']['title']).encode()).hexdigest() == edition['upstream']['source_sha256'], 'Title-only derivation from authoritative source')
    need('\\revisionmarksfalse' in source and '\\revisionmarkstrue' not in source, 'Clean publication source')
    with zipfile.ZipFile(repo / 'manuscripts/hexagon/hexagon-rank-4-source.zip') as z:
        need(z.namelist() == ['main.tex'] and z.read('main.tex') == tex, 'Exact standalone submission source')
    for name, item in edition['documents'].items():
        need(digest(repo / name) == item['sha256'] and (repo / name).stat().st_size == item['bytes'], 'Rank-four document identity: ' + name)
    for source_path, copy_path in receipt['identical_copies'].items():
        need((repo / source_path).read_bytes() == (repo / copy_path).read_bytes(), 'Publication copy: ' + copy_path)
    for name in ('data/manuscript_page_counts.json', 'data/current_manuscript_page_counts.json'):
        counts = read(repo / name)
        row = next(r for r in counts['documents'] if r['path'] == 'manuscripts/rank4.pdf')
        need(row['pages'] == edition['pages'], 'Rank-four page count')
        for kind in ('mathematical_manuscript', 'verification_guide', 'research_status_report'):
            need(counts['totals'][kind] == sum(r['pages'] for r in counts['documents'] if r['kind'] == kind), 'Publication page total')
    need(read(repo / 'manuscripts/hexagon/rank4-source-identities.json') == edition, 'Source provenance copy')
    return receipt


def validate(repo=ROOT):
    if rank7.active(repo):
        return validate(rank7.predecessor_view(repo))
    receipt = validate_editorial(repo)
    for name, expected in receipt['immutable_decisions'].items():
        need(digest(Path(repo) / name) == expected, 'Unchanged mathematical evidence: ' + name)
    return receipt


def predecessor_view(repo=ROOT):
    """Supply unchanged previous validators with their authenticated old bytes."""
    if rank7.active(repo):
        return predecessor_view(rank7.predecessor_view(repo))
    repo = Path(repo).resolve()
    receipt = validate(repo)
    if repo in _views:
        return _views[repo][1]
    temp = tempfile.TemporaryDirectory(prefix='rank4-predecessor-')
    atexit.register(temp.cleanup)
    shadow = Path(temp.name)
    excluded = {'.git', '.cache', 'node_modules', '__pycache__'}
    for folder, dirs, files in os.walk(repo):
        rel = Path(folder).relative_to(repo)
        dirs[:] = [d for d in dirs if d not in excluded and (rel / d).as_posix() != ARCHIVE]
        for filename in files:
            name = (rel / filename).as_posix()
            item = receipt['files'].get(name)
            if item and not item.get('predecessor'):
                continue
            target = shadow / name
            target.parent.mkdir(parents=True, exist_ok=True)
            if item:
                target.write_bytes(predecessor_bytes(repo, item))
            elif name.endswith('.py'):
                target.write_bytes((repo / name).read_bytes())
            else:
                target.symlink_to(repo / name)
    _views[repo] = (temp, shadow)
    return shadow


def predecessor_module(repo=ROOT):
    shadow = predecessor_view(repo)
    sys.path.insert(0, str(shadow / 'site'))
    spec = importlib.util.spec_from_file_location('_rank4_predecessor_rank6', shadow / 'site/rank6_edition.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def check(repo=ROOT, exact=False, legacy=True):
    result = predecessor_module(repo).check(exact=exact, legacy=legacy)
    result['rank4_publication'] = {'date': '2026-12-08', 'status': 'PASS', 'scope': 'Title-only source derivation and editorial publication identities; earlier mathematical checks unchanged'}
    if rank7.active(repo):
        rank7.validate(repo)
        result["rank7_correction"] = dict(status="PASS", unchanged_tensors=10006, unchanged_decisions=10004, excluded=9978, realized=28)
    return result


def matches(relative, expected, repo=ROOT):
    if rank7.active(repo):
        directory = rank7.predecessor_view(repo)
        item = read(Path(repo) / rank7.RECEIPT)['files'].get(relative)
        if item and digest(Path(repo) / relative) != item['after_sha256']:
            return False
        if item and item.get('before_sha256') == expected:
            return True
        return matches(relative, expected, directory)
    receipt = validate(repo)
    item = receipt['files'].get(relative)
    if item and expected == item.get('before_sha256'):
        return True
    module = predecessor_module(repo)
    return module.matches(relative, expected, module.ROOT)


def publication_documents(repo=ROOT):
    module = predecessor_module(repo)
    module.check(exact=False, legacy=True)
    return {name: (Path(repo) / name).read_text() for name in module.PUBLICATION_DOCUMENTS}
