"""Check the December rank-seven correction and recover the earlier publication.

The original ledgers, catalogue and receipts have independent SHA-256 bindings.
Earlier validators run on a read-only view of their own edition.
"""
import atexit
from collections import Counter
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import tempfile

ARCHIVE = 'data/manuscript_editions/2026-12-13/rank7'
RECEIPT = ARCHIVE + '/receipt.json'
LEDGER = 'supplements/rank7/output/rank7_ledger.json'
BUNDLE = 'supplements/rank7/release/rank7-corrected-through-m5.zip'
BASE = 'f3a41d206fa897a356453121f2a83d3ce72d384e'
CURRENT = 'f1e53ae84207b9cfcb0e33cd86f2fa241c898d0a03c9278b1235d23ffe3f7a31'
OLD = '577d5796f92966900def5aaa934f95a4508461967937c4c6d7f7aaab4826e279'
_views = {}


def active(repo):
    return (Path(repo) / RECEIPT).is_file()


def need(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def validate(repo):
    repo = Path(repo).resolve()
    receipt = read(repo / RECEIPT)
    need(receipt['schema'] == 'rank7-correction/v1' and receipt['base_commit'] == BASE,
         'Rank-seven correction predecessor')
    files = receipt['files']
    need(files[LEDGER]['before_sha256'] == OLD and files[LEDGER]['after_sha256'] == CURRENT,
         'Rank-seven ledger identities')
    for name, item in files.items():
        need(sha(repo / name) == item['after_sha256'], 'Rank-seven publication identity: ' + name)
    spec = importlib.util.spec_from_file_location('_rank7_publication', repo / 'tools/rank7_publication.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.historical_sources(repo)  # includes the exact old prefix and all 10,006 decisions
    rows = read(repo / LEDGER)
    positive = [r for r in rows if r['status'] == 'unitarily_realized']
    need(Counter(r['multiplicity'] for r in positive) == {1:13, 2:10, 3:2, 4:2, 5:1}
         and sum(r['status'] == 'excluded' for r in rows) == 9978
         and {r['id'] for r in positive if r['multiplicity'] == 4} == {'R7_4_2', 'R7_4_2019'},
         'Corrected rank-seven partition')
    manifest = read(repo / 'supplements/rank7/MANIFEST.json')
    need(manifest['ledger_sha256'] == CURRENT, 'Release ledger binding')
    for mode in ('normal', 'optimized'):
        p = repo / f'supplements/rank7/output/m5/replay_{mode}.json'
        replay = read(p)
        need(replay['ledger_sha256'] == CURRENT and replay['status'] == 'PASS'
             and replay['mode'] == 'full_exact_replay' and replay['new_exclusions_replayed'] == 5804
             and replay['optimized_python'] == (mode == 'optimized')
             and sha(p) == manifest[mode + '_replay_sha256'], 'Rank-seven full replay: ' + mode)
        prior = read(repo / 'supplements/rank7/data/history_20261020' / p.name)
        need(prior['ledger_sha256'] == OLD, 'Historical receipt binding: ' + mode)
    atlas = read(repo / 'data/atlas.json')
    release = atlas['upper_rank_releases']['7']
    need(atlas['rank7_correction']['ledger_sha256'] == CURRENT
         and release['archive']['sha256'] == sha(repo / BUNDLE)
         and release['manuscript']['sha256'] == sha(repo / 'manuscripts/rank7/papers/manuscript.pdf'),
         'Rank-seven public archive and paper')
    for key in ('archive', 'manuscript', 'historical_archive'):
        need(sha(repo / 'site/dist' / release[key]['path']) == release[key]['sha256'], key)
    for key in ('current_documents', 'current_publication_documents'):
        ref = atlas[key]
        need(sha(repo / ref['path']) == ref['sha256'], key)
        docs = read(repo / ref['path'])
        for path, identity in docs['documents'].items():
            if '/rank7/' in path:
                need(sha(repo / path) == identity['sha256'] and
                     (repo / path).stat().st_size == identity['bytes'], path)
    for path in ('atlas', 'classification_status', 'grothendieck_counts',
                 'current_document_revision', 'current_publication_revision'):
        name = f'data/{path}.json'
        need(sha(repo / name) == sha(repo / 'site/dist' / name), name)
    return receipt


def predecessor_view(repo):
    repo = Path(repo).resolve()
    if repo in _views:
        return _views[repo][1]
    receipt = validate(repo)
    tmp = tempfile.TemporaryDirectory(prefix='rank7-predecessor-')
    atexit.register(tmp.cleanup)
    root = Path(tmp.name)
    skip = {'.git', '.cache', 'node_modules', '__pycache__'}
    for folder, dirs, names in os.walk(repo):
        rel = Path(folder).relative_to(repo)
        dirs[:] = [d for d in dirs if d not in skip and
                   (rel / d).as_posix() not in {ARCHIVE, 'site/dist/data/full-census'}]
        for name in names:
            path = (rel / name).as_posix()
            item = receipt['files'].get(path)
            dest = root / path
            if item and not item.get('before_sha256'):
                continue
            dest.parent.mkdir(parents=True, exist_ok=True)
            if item:
                digest = item['before_sha256']
                old = gzip.decompress((repo / ARCHIVE / 'prior' / (digest + '.gz')).read_bytes())
                need(hashlib.sha256(old).hexdigest() == digest, 'Predecessor bytes: ' + path)
                dest.write_bytes(old)
            elif path.endswith('.py'):
                dest.write_bytes((repo / path).read_bytes())
            else:
                dest.symlink_to(repo / path)
    _views[repo] = tmp, root
    return root
