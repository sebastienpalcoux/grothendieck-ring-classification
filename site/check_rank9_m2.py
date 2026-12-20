#!/usr/bin/env python3
"""Verify all M2 publication identities, tensor downloads, model maps and scopes."""
import ast,hashlib,json,zipfile
from collections import Counter
from pathlib import Path
from publication_identity import matches as publication_matches
from check_cases import check_browser_integers,check_braided_scope,implication_closure
ROOT=Path(__file__).resolve().parents[1];DIST=ROOT/'site/dist'
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def need(x,m):
 if not x:raise ValueError(m)
def main():
 import sys
 sys.path.insert(0,str(ROOT/'tools'))
 from frontier_20261027 import active as latest_active, COUNTS, LEDGER
 latest=latest_active(ROOT)
 from rank6_edition import active as rank6_active
 current_count=3 if rank6_active(ROOT) else 6 if latest else 10
 p=read(DIST/'data/rank9_m2.json');summary=p['summary'];E=ROOT/summary['release'];ledger_path=ROOT/summary.get('ledger_path',summary['release']+'/ledger.json');ledger=read(ledger_path);models={r['id']:r for r in read(E/'models.json')};original=read(E/'tensors.json');rows=p['cases'];expected={f'R9_2_{i}'for i in range(1,2084)}
 need(len(rows)==2083 and{r['id']for r in rows}==expected,'Case coverage')
 need([r['id']for r in rows]==[r['id']for r in ledger],'Source case order')
 need(dict(Counter(r['status']for r in rows))==summary['totals']==(COUNTS if latest else {'excluded':2043,'unitarily_realized':36,'unresolved':4}),'Partition')
 need(sha(ledger_path)==summary['ledger_sha256'],'Ledger hash')
 check_browser_integers(p,'rank9_m2');byid={r['id']:r for r in ledger};sources={}
 for r in rows:
  rid=r['id'];T=r['fusion_tensor'];literal=ast.literal_eval((DIST/'downloads/fusion-tensors'/(rid+'.txt')).read_text())
  need(T==literal==original[rid],'Tensor download: '+rid)
  need(hashlib.sha256(json.dumps(T,separators=(',',':')).encode()).hexdigest()==r['tensor_sha256']==byid[rid]['tensor_sha256'],'Tensor hash: '+rid)
  decision=next((x for x in r['research']if x.get('title')=='Current accepted case decision'),None)
  need(r['status']==byid[rid]['status']and decision is not None and decision['data']==byid[rid],'Decision identity: '+rid)
  scope=r['categorification_scope'];level='realized'if r['status']=='unitarily_realized'else r['status'];need(set(scope['level_status'].values())=={level},'Structure scope')
  if rid in models:
   m=models[rid];q=m['basis_map_source_to_model'];N=m['tensor'];need(all(T[i][j][k]==N[q[i]][q[j]][q[k]]for i in range(9)for j in range(9)for k in range(9)),'Model transport')
  if r['status']=='unresolved':
   together=implication_closure(scope['same_category_implications']+scope['existence_implications']);need(('general','pseudo_unitary')in together,'Existence reduction')
   need(('general','unitary')not in together,'Unproved unitary existence')
   check_braided_scope(r,scope['braided'])
  for x in r['evidence']:sources[x['path']]=x
 for name,x in sources.items():need((ROOT/name).is_file()and sha(ROOT/name)==x['sha256'],'Evidence binding: '+name)
 need(sha(E/'replay.zip')==summary['archive']['sha256'],'Replay archive hash')
 with zipfile.ZipFile(E/'replay.zip')as z:
  root='Rank9_M2_Theoretical_Continuation_20261023/';m=json.loads(z.read(root+'SHA256SUMS.json'));need(all(hashlib.sha256(z.read(root+n)).hexdigest()==h for n,h in m.items()),'Archived source hashes')
 need((DIST/'papers/rank9-m2.pdf').read_bytes()==(ROOT/'publications/rank9-m2/paper/rank9-m2.pdf').read_bytes(),'Canonical manuscript copy')
 revision=read(ROOT/'data/current_publication_revision.json');need(len(revision['remaining_ids'])==revision['current_unresolved_total']==current_count,'Project frontier')
 need(set(summary['remaining_ids'])=={r['id']for r in rows if r['status']=='unresolved'},'M2 frontier')
 receipt=read(DIST/'data/rank9_m2_build.json')
 for name,h in receipt['legacy_sha256'].items():need(publication_matches('site/dist/data/'+name,h),'Previous publication changed: '+name)
 for name,h in receipt.get('legacy_case_sha256',{}).items():need(hashlib.sha256(json.dumps(read(DIST/'data'/name)['cases'],sort_keys=True,separators=(',',':')).encode()).hexdigest()==h,'Previous case decision changed')
 mod=ast.parse((ROOT/'data/current_remaining_cases.py').read_text());values={node.targets[0].id:ast.literal_eval(node.value)for node in mod.body if isinstance(node,ast.Assign)};need(set(values['TENSORS'])==set(revision['remaining_ids']),'Current open-tensor download')
 pages=read(ROOT/'data/current_manuscript_page_counts.json');need(sum(d['pages']for d in pages['documents']if d['kind']=='mathematical_manuscript')==pages['totals']['mathematical_manuscript'],'Page inventory')
 front=(ROOT/'README.md').read_text()
 # Rank 9 and multiplicity 9 occur in distinct tables. Check the census row.
 census=front.split('## Census and open cases',1)[-1].split('<!-- current-frontier -->',1)[0]
 rank9=[line for line in census.splitlines() if line.startswith('| 9 |')]
 need(len(rank9)==1 and 'Through 2' in rank9[0] and ('2,148 excluded, 76 realized'if latest else'2,145 excluded, 76 realized') in rank9[0],'Single current rank-nine README row')
 review=(DIST/'review.html').read_text()
 if (DIST/'data/rank8_models.json').is_file():
  actual=read(DIST/'data/rank8_models.json')
  need(set(revision['remaining_ids'])=={'R8_3_928','R8_3_1154','R9_2_137'},'Prior frontier')
  need(actual['remaining_ids']==['R9_2_137'] and
       {r['id']:r['paper_match']['row'] for r in actual['records'] if not r.get('outside_census')
        and r['status']=='unitarily_realized'}=={'R8_3_928':'94','R8_3_1154':'96'},'Updated frontier')
  need('**One case remains open in the released census ranges.**' in front,'Rank-eight README frontier')
  need('Current classification · 1 open question in the census' in review,'Rank-eight reader frontier')
  need('./downloads/census-open-cases.py' in review,'Updated open-case download')
  download=ast.parse((DIST/'downloads/census-open-cases.py').read_text())
  tensors={node.targets[0].id:ast.literal_eval(node.value) for node in download.body if isinstance(node,ast.Assign)
           and node.targets[0].id.startswith('R')}
  need(set(tensors)==set(actual['remaining_ids']),'Open census IDs')
  need(tensors=={rid:values['TENSORS'][rid] for rid in actual['remaining_ids']},'Open census tensor transport')
 else:
  need(f'**{current_count} open cases.**'in front,'Current README frontier')
  need(f'Current classification · {current_count} open questions'in review,'Current review frontier')
  need('./downloads/current_remaining_cases.py'in review,'Current review download')
 need('rank-nine-m2'in review and 'rank-ten-m1'in review and 'rank-eleven-m1'in review,'Current review-page scope')
 need('./data/current_publication_revision.json'in review,'Publication inventory')
 for name,x in revision['documents'].items():
  if name.startswith('publications/rank9-m2/'):need(sha(ROOT/name)==x['sha256'],'Manuscript source identity')
 print('Rank-nine M2: all2083 case/tensor identities, accepted partition,36 model transports, current scopes and every archive hash PASS.')
if __name__=='__main__':main()
