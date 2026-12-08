#!/usr/bin/env python3
"""Publish the December rank-six edition as an explicit successor.

The bounded census and mathematical evidence retain their original bytes.
Only three accepted existence decisions change. Two further rank-six models
lie outside the old multiplicity-nine census. Exact predecessor reader files
are archived before any current view is changed.
"""
from __future__ import annotations
import argparse, ast, atexit, csv, gzip, hashlib, importlib.util, json, os, shutil, subprocess, sys, tempfile
from collections import Counter
from copy import deepcopy
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DIST = ROOT / 'site/dist'
ARCHIVE = 'data/manuscript_editions/2026-12-03'
BASE = '15beb1bf74e8299faa4e173536c512c715ae1623'
DECISION_DATE = '2026-12-03'
DATE = '2026-12-04'
REVISION = '20261204g'
EDITION_ARCHIVE = Path('data/manuscript_editions') / DATE
RECEIPT = EDITION_ARCHIVE / REVISION / 'status_receipt.json'
PACKAGE = 'supplements/rank6/merged'
MODEL_SOURCE = PACKAGE + '/census/rank6_models.json'
REMAINING = ['R8_3_928', 'R8_3_1154', 'R9_2_137']
NEW_IDS = ['Half-E6-m16', 'C5+40']
TRANSITIONS = {
    'R6_4_155': ('Dual-pair Klein category R-prime(4)', 'thm:r9-klein-realized'),
    'R6_8_1660': ('Ising extension, Morita dual of the half-E6 extension', 'thm:r9-ising-bridge'),
    'R8_3_941': ('Rank-eight Morita dual of the half-E6 extension at 1+g*y', 'thm:r9-rank-eight-realization'),
}
MODEL_LABELS = {
    'Half-E6-m16': ('Half-E6 extension of multiplicity sixteen', 'thm:r9-half-realized'),
    'C5+40': ('Unitary near-group category C5+40', 'thm:r12-near40-realized'),
    **TRANSITIONS,
}
PROFILE_FILES = ('realized_rings.json', 'unresolved_cases.json', 'resolved_cases.json',
                 'rank9_rank10_m1.json', 'rank11_m1.json', 'rank9_m2.json', 'rank12_m1.json')
COUNT_FILES = ('classification_status.json', 'classification_summary_all_ranks.json', 'grothendieck_counts.json')
PUBLICATION_DOCUMENTS = ('docs/CASE_INVENTORY.md','docs/RESEARCH_STATUS.md',
    'docs/PREPUBLICATION_REVIEW.md','docs/PROVENANCE.md','docs/VERIFY.md',
    'manuscripts/README.md','supplements/README.md','supplements/rank7/README.md',
    'supplements/rank8/README.md','oeis/README.md','oeis/update_2026-10-02.txt')
URL = 'https://github.com/sebastienpalcoux/grothendieck-ring-classification/blob/main/'

def read(path):
    return json.loads(Path(path).read_text())

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def tensor_digest(tensor):
    return hashlib.sha256(json.dumps(tensor, separators=(',', ':')).encode()).hexdigest()

def write(path, value, compact=True):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=None if compact else 2,
                              separators=(',', ':') if compact else None) + '\n')

def info(path):
    path = Path(path)
    return {'sha256': digest(path), 'bytes': path.stat().st_size}

def need(value, message):
    if not value:
        raise ValueError(message)

def active(repo=ROOT):
    path = Path(repo) / 'data/rank6_merged_revision.json'
    return path.is_file() and read(path).get('revision') == REVISION

def _baseline():
    base = read(ROOT / ARCHIVE / 'baseline.json')
    additions = ROOT / EDITION_ARCHIVE / 'additional_predecessors.json'
    if additions.is_file():
        base['files'].update(read(additions)['files'])
    return base

def _ignored_predecessors():
    """Only released payload outputs may be absent from the pinned Git tree."""
    entry=_baseline()['files'].get('data/large_files_manifest.json')
    if entry:
        raw=(ROOT/entry['prior_path']).read_bytes()
        if entry['compressed']:raw=gzip.decompress(raw)
        need(hashlib.sha256(raw).hexdigest()==entry['before_sha256'],'Pinned payload-manifest predecessor')
    else:
        raw=subprocess.check_output(['git','show',BASE+':data/large_files_manifest.json'],cwd=ROOT)
    return {item['path']:item for item in json.loads(raw)['files']}

def archive(path):
    """Capture the actual pinned predecessor, even after another editor's change."""
    path = str(path); base = _baseline()
    if path in base['files']:
        return base['files'][path]
    raw = subprocess.run(['git', 'show', BASE + ':' + path], cwd=ROOT, capture_output=True)
    tracked = raw.returncode == 0
    if tracked:
        content = raw.stdout
    else:
        item=_ignored_predecessors().get(path)
        if item is None:return None
        chunks=[]
        for part in item['parts']:
            content=(ROOT/part['path']).read_bytes()
            need(len(content)==part['bytes'] and hashlib.sha256(content).hexdigest()==part['sha256'],'Pinned payload part: '+part['path'])
            chunks.append(content)
        content=b''.join(chunks)
        if item['encoding']=='gzip':content=gzip.decompress(content)
        need(len(content)==item['bytes'] and hashlib.sha256(content).hexdigest()==item['sha256'],'Pinned payload output: '+path)
    stored = (EDITION_ARCHIVE / 'prior' / path).as_posix()
    compressed = len(content) > 1_000_000
    if compressed: stored += '.gz'
    target = ROOT / stored; target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(gzip.compress(content, mtime=0) if compressed else content)
    entry = {'prior_path': stored, 'before_sha256': hashlib.sha256(content).hexdigest(),
             'before_bytes': len(content), 'compressed': compressed,
             'base_git_blob': hashlib.sha1(b'blob ' + str(len(content)).encode() + b'\0' + content).hexdigest() if tracked else None}
    extra = ROOT / EDITION_ARCHIVE / 'additional_predecessors.json'
    additions = read(extra) if extra.is_file() else {'schema': 'rank6-additional-predecessors/v1', 'commit': BASE, 'files': {}}
    additions['files'][path] = entry
    write(extra, additions)
    return entry

def predecessor_bytes(path):
    entry = archive(path)
    if entry is None: raise FileNotFoundError(path)
    raw = (ROOT / entry['prior_path']).read_bytes()
    raw = gzip.decompress(raw) if entry['compressed'] else raw
    need(hashlib.sha256(raw).hexdigest() == entry['before_sha256'], 'Predecessor bytes: ' + path)
    return raw

def predecessor(path):
    return json.loads(predecessor_bytes(path))

def initialize():
    names = ['data/atlas.json', 'site/dist/data/atlas.json', 'site/categorification_scope.json',
             'site/dist/data/constructions.json', 'site/dist/data/ring_properties.json',
             'site/dist/data/ring_property_flags.json', 'site/census_sources.json', 'data/large_files_manifest.json',
             'data/current_remaining_cases.py', 'data/remaining_cases.py',
             'data/current_document_revision.json', 'data/current_publication_revision.json',
             'data/manuscript_page_counts.json', 'data/current_manuscript_page_counts.json',
             'site/dist/index.html', 'site/dist/unresolved.html', 'site/dist/review.html']
    names += ['data/' + n for n in COUNT_FILES]
    names += ['site/dist/data/' + n for n in PROFILE_FILES]
    for name in names: archive(name)
    preserve_inherited_document_context()

def preserve_inherited_document_context():
    """Recover the exact November files named by the inherited receipts.

    The November 25 byline commit replaced three rank-five document files
    without refreshing their manifests. Current bytes remain untouched; the
    prior manifest's exact document bytes provide the historical replay view.
    """
    manifest=ROOT/ARCHIVE/'inherited_document_context.json'
    if manifest.is_file():
        for path,item in read(manifest)['files'].items():
            need(info(ROOT/item['path'])=={'sha256':item['sha256'],'bytes':item['bytes']},'Inherited document context: '+path)
        return
    commit=subprocess.check_output(['git','rev-parse','226c8726'],cwd=ROOT,text=True).strip()
    documents=predecessor('data/current_document_revision.json')['documents'];files={}
    for path in ('manuscripts/rank5.tex','manuscripts/rank5.pdf','manuscripts/hexagon/hexagon-rank-5-source.zip'):
        old=subprocess.check_output(['git','show',commit+':'+path],cwd=ROOT)
        expected=documents[path]
        need(len(old)==expected['bytes'] and hashlib.sha256(old).hexdigest()==expected['sha256'],'Exact inherited rank-five document: '+path)
        target=ROOT/ARCHIVE/'document_context'/path;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(old)
        files[path]={'path':target.relative_to(ROOT).as_posix(),**expected,'current_at_base':info(ROOT/path)}
    write(manifest,{'schema':'inherited-document-context/v1','source_commit':commit,
        'reason':'The November25 byline commit changed three rank-five artifacts while retaining the November24 manifest. Current artifacts are preserved; their current manifest identities are refreshed. Frozen validators use these exact originally bound bytes.',
        'files':files},False)

def source(label):
    return {'label': MODEL_LABELS[label][0], 'path': 'manuscripts/rank6.tex',
            'url': URL + 'manuscripts/rank6.tex', 'sha256': digest(ROOT/'manuscripts/rank6.tex'),
            'locator': MODEL_LABELS[label][1]}

def accepted_overlay():
    out = {'schema': 'rank6-merged-publication/v1', 'date': DATE, 'revision': REVISION,
           'title': 'Grothendieck rings of complex fusion categories: rank 6',
           'publication_receipt': RECEIPT.as_posix(), 'decision_date': DECISION_DATE, 'base_commit': BASE, 'code_commit': BASE, 'manuscript': 'manuscripts/rank6.pdf',
           'source': 'manuscripts/rank6.tex', 'source_url': URL+'manuscripts/rank6.tex', 'verification': PACKAGE + '/README.md',
           'hexagon_status': 'working edition; published 2611.01078 unchanged',
           'classification_scope': 'unrestricted', 'models': 61,
           'maximum_multiplicity': 40, 'maximum_dimension': '810+360*sqrt(5)',
           'non_pseudo_unitary_ring': 'R6_2_124', 'remaining_ids': REMAINING,
           'rank6_census': {'rings':25421, 'excluded':25362, 'realized':59, 'unresolved':0},
           'rank8_census': {'rings':4500, 'excluded':4404, 'realized':94, 'unresolved':2},
           'transitions': [{'id': rid, 'before': 'unresolved', 'after': 'unitarily_realized',
                            'model': title, 'theorem': label} for rid,(title,label) in TRANSITIONS.items()],
           'additional_models': [{'id':rid, 'atlas_id':None, 'rank':6,
                                   'multiplicity':16 if rid==NEW_IDS[0] else 40,
                                   'model':MODEL_LABELS[rid][0], 'theorem':MODEL_LABELS[rid][1],
                                   'census_membership': 'outside the historical multiplicity-nine census'} for rid in NEW_IDS]}
    write(ROOT/'data/rank6_merged_revision.json',out,False)
    return out

def profiles():
    from build_realized import tensor_checks, invariants
    from build_cases import additional_invariants, write_literal, exact_json_integers
    from build_full_census import isomorphism
    realized = predecessor('site/dist/data/realized_rings.json')
    opened = predecessor('site/dist/data/unresolved_cases.json')
    resolved = predecessor('site/dist/data/resolved_cases.json')
    scopes = predecessor('site/categorification_scope.json')
    by_id = {r['id']:r for r in opened['cases']}
    basis_maps = {}
    models = read(ROOT/MODEL_SOURCE)['rings']
    model_by_id = {r.get('atlas_id'):r for r in models}
    for rid in TRANSITIONS:
        row = deepcopy(by_id[rid]); ref = source(rid)
        row.update(name=MODEL_LABELS[rid][0], status='unitarily_realized', existence='unitary',
                   summary='A unitary categorical model is constructed in the merged rank-six manuscript, ' + ref['locator'] + '.',
                   model_reference=MODEL_LABELS[rid][0] + '; ' + ref['locator'],
                   model_reference_url=ref['url'], source_file=ref['path'], source_location=ref['locator'],
                   source_url=ref['url'], construction_proof_file=ref['path'])
        scope = deepcopy(row['categorification_scope'])
        scope.update(general_status='realized', level_status={k:'realized' for k in ('general','pivotal','spherical','pseudo_unitary','unitary')},
                     strongest_excluded=None, notes=[row['summary']], audit_sources=[ref],model_sources=[ref])
        row['categorification_scope']=scope
        row['research']=[{**item,'historical':True} for item in row.get('research',[])]+[
            {'title':'Constructed categorical model','source':ref['path'],'url':ref['url'],
             'source_sha256':ref['sha256'],'data':{'theorem':ref['locator'],'model':row['name']}}]
        row['evidence']=row.get('evidence',[])+[ref]
        scopes['cases'].pop(rid); scopes.setdefault('realized_cases',{})[rid]=scope
        if rid in model_by_id:
            permutation = isomorphism(row['fusion_tensor'], model_by_id[rid]['N'])
            need(permutation is not None,'Merged registry identification: '+rid)
            basis_maps[rid]={'source_tensor_sha256':row['tensor_sha256'], 'source_to_registry':permutation,
                            'registry_tensor_sha256':tensor_digest(model_by_id[rid]['N'])}
        realized['records'].append(row)
        resolved['cases'].append({**deepcopy(row),'existence':{'general':'realized','unitary':'realized'}})
    resolved['scope']='Decided case histories. Each record gives the accepted exclusion or categorical realization.'
    opened['scope']='Unresolved cases at ranks two through eight. Higher-rank cases are published in their rank-specific datasets.'
    opened['cases']=[r for r in opened['cases'] if r['id'] not in TRANSITIONS]
    for rid in NEW_IDS:
        item = model_by_id['C5+40'] if rid=='C5+40' else next(r for r in models if r.get('atlas_id') is None)
        tensor=item['N']; tensor_checks(tensor); inv=invariants(tensor); inv.update(additional_invariants(tensor,inv))
        ref=source(rid)
        row={'id':rid,'atlas_id':None,'identifier_note':'Website model identifier; no historical census number is assigned.',
             'rank':6,'multiplicity':item['maximum_multiplicity'],'name':MODEL_LABELS[rid][0],
             'status':'unitarily_realized','existence':'unitary','fusion_tensor':tensor,
             'tensor_sha256':tensor_digest(tensor),'basis':item.get('simple_labels',[f'X{i}' for i in range(6)]),
             'unit_index':0,'model_reference':ref['label']+'; '+ref['locator'],'model_reference_url':ref['url'],
             'source_file':MODEL_SOURCE,'source_location':rid,'source_url':URL+MODEL_SOURCE,
             'invariants':exact_json_integers(inv),'evidence':[ref], 'outside_census':True,
             'construction_proof_file':ref['path'],
             'categorification_scope':{'general_status':'realized','level_status':{k:'realized' for k in ('general','pivotal','spherical','pseudo_unitary','unitary')},'strongest_excluded':None,'audit_sources':[ref]},
             'census_membership':'outside the historical multiplicity-nine census'}
        realized['records'].append(row)
    realized['records'].sort(key=lambda r:(r['rank'],r['multiplicity'],r['id']))
    write(ROOT/'site/categorification_scope.json',scopes,False)
    write(DIST/'data/realized_rings.json',realized)
    write(DIST/'data/unresolved_cases.json',opened)
    write(DIST/'data/resolved_cases.json',resolved)
    write(ROOT/'data/rank6_model_basis_maps.json',basis_maps,False)
    for row in realized['records']:
        if row['id'] in MODEL_LABELS:
            row['download_url']=write_literal(DIST/'downloads/fusion-tensors',row['id'],row['fusion_tensor'],row['rank'],row['tensor_sha256'])
    write(DIST/'data/realized_rings.json',realized)
    # Other dossiers retain their exact tensors and evidence; only the scope-file binding changes.
    scope_sha=digest(ROOT/'site/categorification_scope.json')
    def rebind(v):
        if isinstance(v,dict):
            if v.get('path')=='site/categorification_scope.json' and 'sha256' in v: v['sha256']=scope_sha
            for x in v.values(): rebind(x)
        elif isinstance(v,list):
            for x in v: rebind(x)
    for name in PROFILE_FILES:
        p=DIST/'data'/name; value=read(p);rebind(value);write(p,value)

def count_rows(old):
    rows=deepcopy(old)
    for row in rows:
        if (row['rank'],row['multiplicity']) in ((6,4),(6,8),(8,3)):
            need(row['unresolved_general']>=1,'Predecessor unresolved count')
            row['unresolved_general']-=1;row['realized_unitary']+=1
            if not row['unresolved_general'] and not row['unassessed']:row['classification_coverage']='complete_classification'
    return rows

def write_csv(path,rows):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n');writer.writeheader();writer.writerows(rows)

def counts(edition):
    for name in ('classification_status.json','classification_summary_all_ranks.json'):
        data=predecessor('data/'+name);data['rows']=count_rows(data['rows'])
        data.update(date=DATE,rank6_edition=edition)
        if name=='classification_status.json':
            data['inputs']['rank6'].update(classification_scope='unrestricted',general_classified_through='all',unrestricted_theorem=edition)
        write(ROOT/'data'/name,data,False)
        write_csv(ROOT/'data'/name.replace('.json','.csv'),data['rows'])
        if name=='classification_status.json':
            shutil.copy2(ROOT/'data'/name,DIST/'data'/name)
            shutil.copy2(ROOT/'data'/name.replace('.json','.csv'),DIST/'data'/name.replace('.json','.csv'))
    positive=predecessor('data/grothendieck_counts.json')
    status=read(ROOT/'data/classification_status.json')['rows']
    for row,band in zip(positive['rows'],status):
        row['known_realized']=sum(band[k] for k in ('realized_unitary','realized_other_or_unspecified','realized_spherical_nonpseudounitary'))
        row['unresolved_general']=band['unresolved_general']
        row['count_relation']='unknown' if band['classification_coverage']=='census_only' else 'lower_bound' if band['unresolved_general'] or band['unassessed'] else 'exact'
    positive['additional_models']=edition['additional_models']
    positive['rows'] += [{'rank':6,'multiplicity':m,'known_realized':1,'unresolved_general':0,'unassessed':0,'count_relation':'exact'} for m in (16,40)]
    positive['rows'].sort(key=lambda r:(r['rank'],r['multiplicity']))
    write(ROOT/'data/grothendieck_counts.json',positive);shutil.copy2(ROOT/'data/grothendieck_counts.json',DIST/'data/grothendieck_counts.json')
    write_csv(ROOT/'data/grothendieck_counts.csv',positive['rows'])
    view=[{'rank':r['rank'],'multiplicity':r['multiplicity'],'rings':r['known_realized'],'is_lower_bound':r['count_relation']=='lower_bound'} for r in positive['rows'] if r['known_realized']]
    view.sort(key=lambda r:(r['rank'],r['multiplicity']))
    shutil.copy2(ROOT/'data/grothendieck_counts.csv',DIST/'data/grothendieck_counts.csv')
    atlas=predecessor('data/atlas.json');atlas.update(snapshot=DATE,rank6_edition=edition,remaining_ids=REMAINING)
    atlas['grothendieck_rows']=[{**r,**({'outside_census':True} if r['rank']==6 and r['multiplicity'] in (16,40) else {})} for r in view]
    for row in atlas['scope']:
        if row['rank']==6:row.update(kind='unrestricted',through=None,analyzed_through=9,rings=None,positive=61,unresolved=0,paper=edition['title'],note='Unrestricted classification of 61 based rings; sphericality holds at every multiplicity. Sharp bounds follow from the classification.')
        if row['rank']==8:row.update(positive=94,unresolved=2)
    atlas['rank6_release']['historical']=True
    atlas['rank6_release']['current_successor']='data/rank6_merged_revision.json'
    atlas['frontier_continuation'].update(date=DECISION_DATE,current_unresolved_total=3,new_models=3,remaining_ids=REMAINING,accepted='data/rank6_merged_revision.json')
    restrictions=atlas['frontier_continuation'].get('current_restrictions',{})
    restrictions.update(historical_replay_date=restrictions.get('date'),date=DECISION_DATE,remaining_ids=REMAINING,
                        successor_decisions='data/rank6_merged_revision.json',new_models=3)
    atlas['rank8_m3_update'].update(date=DECISION_DATE,positive=17,unitarily_realized=17,excluded=3508,unresolved=2,remaining_ids=REMAINING[:2],current_rank6_successor='data/rank6_merged_revision.json')
    attempts=predecessor('site/dist/data/rank8_m3_attempts.json')
    attempts.update(date=DECISION_DATE,rows=[r for r in attempts['rows'] if r['id'] in REMAINING])
    write(DIST/'data/rank8_m3_attempts.json',attempts)
    atlas['rank8_m3_update']['attempts'].update(cases=2,sha256=digest(DIST/'data/rank8_m3_attempts.json'))
    metadata=predecessor('site/dist/data/rank8_m3_update.json')
    metadata.update(date=DECISION_DATE,realized=17,unitarily_realized=17,unresolved=2,remaining_ids=REMAINING[:2],
                    accepted_successor='data/rank6_merged_revision.json',
                    ledger_scope='Historical accepted ledger; current statuses additionally apply the three explicit December model transitions.',
                    attempts=atlas['rank8_m3_update']['attempts'])
    metadata['realized_ids']=sorted(set(metadata['realized_ids'])|{'R8_3_941'})
    write(DIST/'data/rank8_m3_update.json',metadata)
    atlas['rank8_m3_update']['metadata_sha256']=digest(DIST/'data/rank8_m3_update.json')
    atlas['rank8_m3_update']['realized']=17
    atlas['rank8_m3_update']['realized_ids']=metadata['realized_ids']
    for p in ('data/atlas.json','site/dist/data/atlas.json'):write(ROOT/p,atlas)
    # The complete source tensors are retained; current downloads contain exactly the three open cases.
    mod=ast.parse(predecessor_bytes('data/current_remaining_cases.py').decode())
    values={n.targets[0].id:ast.literal_eval(n.value) for n in mod.body if isinstance(n,ast.Assign)}
    out='"""Current unresolved fusion tensors. N[i][j][k] is the coefficient of X_k in X_i*X_j; X_0 is the unit."""\n\n'
    for key in ('METADATA','DUALS'):out+=key+' = '+repr({rid:values[key][rid] for rid in REMAINING})+'\n\n'
    for rid in REMAINING:out+=rid+' = '+repr(values['TENSORS'][rid])+'\n\n'
    out+='TENSORS = '+repr({rid:values['TENSORS'][rid] for rid in REMAINING})+'\n'
    for p in ('data/current_remaining_cases.py','data/remaining_cases.py','site/dist/downloads/current_remaining_cases.py','site/dist/downloads/remaining_cases.py'):(ROOT/p).write_text(out.rstrip()+'\n')
    write(DIST/'data/current_remaining_ids.json',REMAINING)

def properties():
    from build_ring_properties import derive
    original=predecessor('site/dist/data/ring_properties.json');value=deepcopy(original)
    records={r['id']:r for name in PROFILE_FILES for r in read(DIST/'data'/name).get('records',read(DIST/'data'/name).get('cases',[]))}
    added={}
    for rid in NEW_IDS:
        row=records[rid]; result=derive(row['fusion_tensor']);entry={'tensor_sha256':row['tensor_sha256'],**result}
        value['records'][rid]=entry;added[rid]=entry
    value['records']=dict(sorted(value['records'].items()))
    value['source_sha256']={name:digest(DIST/'data'/name) for name in PROFILE_FILES}
    write(DIST/'data/ring_properties.json',value)
    flags={**value,'records':{rid:{'tensor_sha256':r['tensor_sha256'],'properties':r['properties']} for rid,r in value['records'].items()}}
    write(DIST/'data/ring_property_flags.json',flags)
    write(ROOT/'data/rank6_additional_model_properties.json',added,False)
    return value

def rebind_reader_sources():
    """Bind mutable reader downloads while retaining every tensor coefficient."""
    paths=('data/remaining_cases.py','data/current_remaining_cases.py',
           'data/current_document_revision.json','data/current_publication_revision.json',
           'site/BRAIDED_CATEGORIFICATION.md','site/CATEGORIFICATION_SCOPE.md')
    bindings={path:digest(ROOT/path) for path in paths}
    def visit(value):
        if isinstance(value,dict):
            path=value.get('path')
            if path in bindings and 'sha256' in value:value['sha256']=bindings[path]
            source_path=value.get('source')
            if isinstance(source_path,str) and source_path in bindings and 'source_sha256' in value:value['source_sha256']=bindings[source_path]
            for child in value.values():visit(child)
        elif isinstance(value,list):
            for child in value:visit(child)
    scopes=read(ROOT/'site/categorification_scope.json');visit(scopes);write(ROOT/'site/categorification_scope.json',scopes,False)
    bindings['site/categorification_scope.json']=digest(ROOT/'site/categorification_scope.json')
    for name in PROFILE_FILES:
        path=DIST/'data'/name;value=read(path);visit(value);write(path,value)

def constructions():
    data=predecessor('site/dist/data/constructions.json');data['updated']=DECISION_DATE
    for rid in MODEL_LABELS:
        data['entries'].append({'id':rid,'rank':8 if rid=='R8_3_941' else 6,
            'multiplicity':{'R6_4_155':4,'R6_8_1660':8,'R8_3_941':3,'Half-E6-m16':16,'C5+40':40}[rid],
            'title':MODEL_LABELS[rid][0], 'construction': 'Categorical realization proved in the merged rank-six manuscript, '+MODEL_LABELS[rid][1]+'.',
            'inputs':'Exact constructions and based-ring identifications; see the theorem and its stated hypotheses.',
            'source':'manuscripts/rank6.tex','source_label':MODEL_LABELS[rid][1], 'selection':'December rank-six merged edition'})
    write(DIST/'data/constructions.json',data,False)

def documents(edition):
    from pypdf import PdfReader
    tex=ROOT/'manuscripts/rank6.tex';pdf=ROOT/'manuscripts/rank6.pdf'
    for _,label in MODEL_LABELS.values():need('\\label{'+label+'}' in tex.read_text(),'Construction theorem: '+label)
    pages=len(PdfReader(pdf).pages)
    edition.update(pages=pages,canonical_documents={str(p.relative_to(ROOT)):info(p) for p in (tex,pdf)})
    write(ROOT/'data/rank6_merged_revision.json',edition,False)
    shutil.copy2(pdf,DIST/'papers/rank6.pdf')
    for name in ('current_document_revision.json','current_publication_revision.json'):
        data=predecessor('data/'+name);data['date']=DATE;data['rank6_edition']=edition
        data['remaining_ids']=REMAINING if 'publication' in name else REMAINING[:2]
        if name=='current_document_revision.json':
            data['remaining_ids_scope']='Ranks 2–8 in this document inventory. The current unresolved total includes all published ranks.'
        data['current_unresolved_total']=len(REMAINING)
        # Keep exact historical document entries; the single new book is canonical.
        for p in (tex,pdf):data['documents'][p.relative_to(ROOT).as_posix()]=info(p)
        data['web_copies']['papers/rank6.pdf']='manuscripts/rank6.pdf'
        for path in data['documents']:
            if (ROOT/path).is_file():data['documents'][path]=info(ROOT/path)
        if 'base_document_manifest' in data:data['base_document_manifest'].update(info(ROOT/'data/current_document_revision.json'))
        write(ROOT/'data'/name,data,False);shutil.copy2(ROOT/'data'/name,DIST/'data'/name)
    for name in ('manuscript_page_counts.json','current_manuscript_page_counts.json'):
        data=predecessor('data/'+name);new=[];historical=list(data.get('historical_documents',[]))
        for row in data['documents']:
            if row['path'].startswith('manuscripts/rank6/'):
                historical.append({**row,'status':'historical','superseded_by':'manuscripts/rank6.pdf'})
                if row['kind']=='mathematical_manuscript':new.append({'title':edition['title'],'kind':'mathematical_manuscript','path':'manuscripts/rank6.pdf','pages':pages,**info(pdf)})
            else:
                if row['kind']=='research_status_report':row={**row,'title':'Historical categorification frontier report','status':'historical proof context; current status is stated in the merged rank-six edition'}
                row={**row,**info(ROOT/row['path']), 'pages':len(PdfReader(ROOT/row['path']).pages)}
                new.append(row)
        data.update(date=DATE,documents=new,historical_documents=historical,rank6_edition=edition)
        data['classification_scope']['rank6']='Unrestricted classification: 61 based rings. Every complex rank-six fusion category admits a spherical structure.'
        kinds={'mathematical_manuscript':'mathematical_manuscripts','verification_guide':'verification_guides','research_status_report':'research_status_reports'}
        data['document_counts']={plural:sum(r['kind']==kind for r in new) for kind,plural in kinds.items()}
        data['totals']={kind:sum(r['pages'] for r in new if r['kind']==kind) for kind in kinds}
        data['totals']['mathematical_manuscripts_and_guides']=data['totals']['mathematical_manuscript']+data['totals']['verification_guide']
        data['totals']['all_distinct_documents']=sum(data['totals'][kind] for kind in kinds)
        write(ROOT/'data'/name,data,False);shutil.copy2(ROOT/'data'/name,DIST/'downloads'/name)
    atlas=read(ROOT/'data/atlas.json');atlas['rank6_edition']=edition
    atlas['current_documents'].update(date=DATE,sha256=digest(ROOT/'data/current_document_revision.json'))
    atlas['current_publication_documents'].update(date=DATE,sha256=digest(ROOT/'data/current_publication_revision.json'))
    atlas['remaining_ids_file']['sha256']=digest(DIST/'data/current_remaining_ids.json')
    atlas['reader_resources']['files']['manuscript_page_counts.json']['sha256']=digest(ROOT/'data/manuscript_page_counts.json')
    atlas['reader_resources']['page_totals']=read(ROOT/'data/manuscript_page_counts.json')['totals']
    atlas['reader_resources']['files']['remaining_cases.py']['sha256']=digest(ROOT/'data/remaining_cases.py')
    for name in PROFILE_FILES:
        p=DIST/'data'/name;value=read(p)
        if 'summary' in value and 'current_documents' in value['summary']:
            value['summary']['current_documents']={'path':'data/current_publication_revision.json','sha256':digest(ROOT/'data/current_publication_revision.json'),'date':DATE}
            write(p,value)
    for p in ('data/atlas.json','site/dist/data/atlas.json'):write(ROOT/p,atlas)
    return edition

def census_configuration():
    data=predecessor('site/census_sources.json')
    data['classification_summary_sha256']=digest(ROOT/'data/classification_summary_all_ranks.json')
    data['classification_overlay']={'path':'data/rank6_merged_revision.json',
        'sha256':digest(ROOT/'data/rank6_merged_revision.json'),
        'scope':'Three formerly unresolved census rings have unitary models. Two additional rank-six profiles lie outside the historical census. Three census cases remain unresolved; raw census tensors are unchanged.'}
    write(ROOT/'site/census_sources.json',data,False)

def package_payloads():
    """Publish new deterministic payload parts without replacing historical ones."""
    # Extend the published chain so readers can upgrade an existing checkout.
    manifest=read(ROOT/'data/large_files_manifest.json')
    for item in manifest['files']:
        target=ROOT/item['path']
        if not target.is_file() or digest(target)==item['sha256']:continue
        need(item['path'].startswith('site/dist/data/'),'Unexpected large source change: '+item['path'])
        raw=target.read_bytes();packed=gzip.compress(raw,mtime=0) if item['encoding']=='gzip' else raw
        name=item['path'].replace('/','__').replace('.','_')
        folder=ROOT/'data/payloads'/('rank6_'+REVISION+'__'+name);folder.mkdir(parents=True,exist_ok=True)
        parts=[]
        for offset in range(0,len(packed),524288):
            path=folder/('part-%03d.bin'%(offset//524288+1));path.write_bytes(packed[offset:offset+524288])
            parts.append({'path':path.relative_to(ROOT).as_posix(),**info(path)})
        item['previous_sha256']=list(dict.fromkeys(item.get('previous_sha256',[])+[item['sha256']]))
        item.update(sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw),parts=parts)
    write(ROOT/'data/large_files_manifest.json',manifest,False)

def refresh_receipt():
    from rank4_edition_identity import active as rank4_active
    if rank4_active(ROOT):raise ValueError("The rank-four successor is active; the prior rank-six receipt is frozen.")
    """Register changed reader surfaces while retaining authenticated predecessors."""
    for path in PUBLICATION_DOCUMENTS:archive(path)
    changed=subprocess.check_output(['git','diff','--name-only',BASE],cwd=ROOT,text=True).splitlines()
    for path in changed:
        if path.startswith(('site/','tools/','docs/','data/')) or path in ('README.md','manuscripts/README.md','manuscripts/hexagon/README.md','supplements/rank6/README.md'):
            if not path.startswith('data/manuscript_editions/'):archive(path)
    base=_baseline();files={}
    for path,item in base['files'].items():
        if (ROOT/path).is_file():files[path]={**item,'after_sha256':digest(ROOT/path),'after_bytes':(ROOT/path).stat().st_size}
    immutable={}
    for receipt in ('evidence/frontier/publication_replacements.json','evidence/frontier_20261027/publication_replacements.json'):
        if (ROOT/receipt).is_file():immutable.update(read(ROOT/receipt).get('immutable_decisions',{}))
    # This reader summary is the explicit successor projection, checked below
    # against exactly three accepted transitions. Its old receipt is retained
    # and validated in the predecessor view; underlying ledgers remain frozen.
    immutable.pop('data/classification_status.json',None)
    immutable['data/counts.json']=hashlib.sha256(subprocess.check_output(['git','show',BASE+':data/counts.json'],cwd=ROOT)).hexdigest()
    write(ROOT/RECEIPT,{'schema':'rank6-current-publication-receipt/v1','base_commit':BASE,'date':DATE,'revision':REVISION,'files':files,'immutable_decisions':immutable},False)

def publication_documents(repo=ROOT):
    """Return the authenticated current editorial sources for the reader guides.

    These guides are maintained as the edition's source documents. The frozen
    renderer remains available in the legacy branch; its original mathematical
    inputs and publication identities are still checked by the successor gate.
    """
    from rank4_edition_identity import active as rank4_active, publication_documents as rank4_documents
    if rank4_active(repo):return rank4_documents(repo)
    need(Path(repo).resolve()==ROOT and active(repo),'Current edition repository identity')
    check(exact=False,legacy=True)
    receipt=read(ROOT/RECEIPT)
    for path in PUBLICATION_DOCUMENTS:
        item=receipt['files'].get(path)
        need(item is not None and digest(ROOT/path)==item['after_sha256'],'Current publication document: '+path)
    return {path:(ROOT/path).read_text() for path in PUBLICATION_DOCUMENTS}

_shadow_temp=None
def predecessor_view():
    """A read-only view for unchanged historical validators, never a rewrite."""
    from rank4_edition_identity import active as rank4_active, predecessor_module as rank4_predecessor
    if rank4_active(ROOT):return rank4_predecessor(ROOT).predecessor_view()
    global _shadow_temp
    if _shadow_temp is not None:return Path(_shadow_temp.name)
    _shadow_temp=tempfile.TemporaryDirectory(prefix='rank6-predecessor-');atexit.register(_shadow_temp.cleanup)
    shadow=Path(_shadow_temp.name);base=_baseline()
    for directory,dirs,files in os.walk(ROOT):
        rel=Path(directory).relative_to(ROOT)
        dirs[:]=[d for d in dirs if d not in ('.git','.cache','node_modules','__pycache__')
                 and rel/d not in (Path(ARCHIVE),EDITION_ARCHIVE) and str(rel/d)!='site/dist/data/full-census']
        for name in files:
            path=(rel/name).as_posix();dest=shadow/path;dest.parent.mkdir(parents=True,exist_ok=True)
            if path=='data/rank6_merged_revision.json':continue
            if path in {'manuscripts/rank6.tex','manuscripts/rank6.pdf','manuscripts/hexagon/rank6-revision-letter.pdf'}:continue
            if path in {f'site/dist/downloads/fusion-tensors/{rid}.txt' for rid in NEW_IDS}:continue
            if path in base['files']:dest.write_bytes(predecessor_bytes(path))
            elif path.endswith('.py'):dest.write_bytes((ROOT/path).read_bytes())
            else:dest.symlink_to(ROOT/path)
    # Historical edition receipts and their archived bytes also remain available.
    for name in ('2026-11-19','2026-11-24'):
        target=shadow/'data/manuscript_editions'/name
        if not target.exists():target.parent.mkdir(parents=True,exist_ok=True);target.symlink_to(ROOT/'data/manuscript_editions'/name,target_is_directory=True)
    for path,item in read(ROOT/ARCHIVE/'inherited_document_context.json')['files'].items():
        context=ROOT/item['path'];need(digest(context)==item['sha256'],'Historical document context: '+path)
        targets=[path]+(['site/dist/papers/rank5.pdf'] if path=='manuscripts/rank5.pdf' else [])
        for target in targets:
            dest=shadow/target
            if dest.is_symlink():dest.unlink()
            dest.write_bytes(context.read_bytes())
    return shadow

def matches(relative,expected,repo=ROOT):
    from rank4_edition_identity import active as rank4_active, matches as rank4_matches
    if rank4_active(repo):return rank4_matches(relative,expected,repo)
    if Path(repo).resolve()!=ROOT or not active(repo):return False
    receipt=read(ROOT/RECEIPT);entry=receipt['files'].get(relative)
    if not entry or digest(ROOT/relative)!=entry['after_sha256']:return False
    if not all(digest(ROOT/p)==h for p,h in receipt['immutable_decisions'].items()):return False
    if expected==entry['before_sha256']:return True
    # Existing validators keep their original rules and run on exact predecessor bytes.
    prior=predecessor_view()
    for module in ('rank5_edition_identity','manuscript_edition_identity'):
        mod=__import__(module)
        if mod.matches(relative,expected,prior):return True
    sys.path.insert(0,str(ROOT/'tools'))
    from frontier import publication_matches
    if publication_matches(relative,expected,prior):return True
    return False

def check(exact=False,legacy=True):
    from rank4_edition_identity import active as rank4_active, check as rank4_check
    if rank4_active(ROOT):return rank4_check(ROOT,exact=exact,legacy=legacy)
    edition=read(ROOT/'data/rank6_merged_revision.json');need(edition['revision']==REVISION,'Edition revision')
    receipt=read(ROOT/RECEIPT)
    for path,item in receipt['files'].items():
        predecessor_bytes(path);need(digest(ROOT/path)==item['after_sha256'],'Current reader identity: '+path)
    for path,sha in receipt['immutable_decisions'].items():need(digest(ROOT/path)==sha,'Immutable evidence: '+path)
    status=read(ROOT/'data/classification_summary_all_ranks.json')['rows']
    need(status==count_rows(predecessor('data/classification_summary_all_ranks.json')['rows']),'Only three accepted count transitions')
    profiles={}
    for name in PROFILE_FILES:
        rows=read(DIST/'data'/name)
        for row in rows.get('records',rows.get('cases',[])):
            old=profiles.get(row['id']);need(old is None or old['tensor_sha256']==row['tensor_sha256'],'Conflicting profile tensor')
            profiles[row['id']]=row
    need(len(profiles)==3464,'Exactly two additional profiles')
    need(sorted(rid for rid,r in profiles.items() if r.get('status')=='unresolved')==sorted(REMAINING),'Three unresolved profiles')
    realized=read(DIST/'data/realized_rings.json')['records']
    need(Counter(r['rank'] for r in realized)[6]==61,'Sixty-one rank-six models')
    need(Counter(r['rank'] for r in realized)[8]==94,'Ninety-four bounded rank-eight models')
    for rid in MODEL_LABELS:
        row=profiles[rid];need(row['existence'] in ('unitary',{'general':'realized','unitary':'realized'}) and row['status']=='unitarily_realized' and row['tensor_sha256']==tensor_digest(row['fusion_tensor']),'New model tensor/status: '+rid)
    properties=read(DIST/'data/ring_properties.json');old=predecessor('site/dist/data/ring_properties.json')
    need({k:v for k,v in properties['records'].items() if k not in NEW_IDS}==old['records'],'All inherited exact property records unchanged')
    flags=read(DIST/'data/ring_property_flags.json')
    need(flags['records']=={rid:{'tensor_sha256':r['tensor_sha256'],'properties':r['properties']} for rid,r in properties['records'].items()},'Exact/browser property projection')
    from build_ring_properties import derive
    for rid,row in profiles.items():
        entry=properties['records'][rid];need(entry['tensor_sha256']==tensor_digest(row['fusion_tensor']),'Property tensor identity: '+rid)
        if exact or rid in NEW_IDS:
            result=derive(row['fusion_tensor']);need(result['properties']==entry['properties'] and result['certificate']==entry['certificate'],'Exact properties: '+rid)
    for name in PROFILE_FILES:need(properties['source_sha256'][name]==digest(DIST/'data'/name),'Profile input binding: '+name)
    for path,value in edition['canonical_documents'].items():need(info(ROOT/path)==value,'Canonical document: '+path)
    need((ROOT/'manuscripts/rank6.pdf').read_bytes()==(DIST/'papers/rank6.pdf').read_bytes(),'Canonical web PDF')
    need(sum(r['rings'] for r in status if r['rank']>=3)==1434042,'Raw bounded census unchanged')
    if legacy:
        prior=predecessor_view()
        command=[sys.executable]+(['-O'] if sys.flags.optimize else [])+[str(prior/'tools/verify_frontier.py'),'--metadata-only','--repo',str(prior)]
        result=subprocess.run(command,cwd=prior,capture_output=True,text=True)
        need(result.returncode==0,'Unchanged historical validator failed:\n'+result.stdout+result.stderr)
    return {'status':'PASS','revision':REVISION,'remaining_ids':REMAINING,'rank6_models':61,'rank8_models':94,'profiles':3464,
            'exact_properties':'all profiles' if exact else 'two new profiles; inherited exact certificates preserved',
            'historical_validator':'unchanged predecessor checks passed' if legacy else 'not requested',
            'historical_census_recomputed':False,'categorical_proofs_replayed':False}

def finalize():
    from rank4_edition_identity import active as rank4_active, check as rank4_check
    if rank4_active(ROOT):return rank4_check(ROOT,exact=False,legacy=True)
    initialize();refresh_receipt();edition=accepted_overlay();profiles();counts(edition);constructions();documents(edition);rebind_reader_sources();properties()
    census_configuration();package_payloads()
    # Bind the simple-ring audit to the refreshed catalogue before sealing its receipt.
    subprocess.run([sys.executable, str(ROOT/'tools/list_simple_multiplicity_one.py'),
                    '--write', '--check'], cwd=ROOT, check=True)
    refresh_receipt()
    return edition

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--finalize-documents',action='store_true')
    parser.add_argument('--check',action='store_true')
    parser.add_argument('--exact-properties',action='store_true')
    parser.add_argument('--skip-legacy',action='store_true')
    args=parser.parse_args()
    if args.finalize_documents:finalize()
    if args.check:print(json.dumps(check(exact=args.exact_properties,legacy=not args.skip_legacy),indent=2))

if __name__=='__main__':main()
