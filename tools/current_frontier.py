"""Current project-wide open identifiers, derived from accepted ledgers."""
from pathlib import Path
import json,re
ROOT=Path(__file__).resolve().parents[1]
def identifiers(repo=ROOT):
 from rank7_publication import remaining_ids
 repo=Path(repo)
 successor=repo/'data/rank6_merged_revision.json'
 if successor.is_file() and json.loads(successor.read_text()).get('schema')=='rank6-merged-publication/v1':
  return list(json.loads(successor.read_text())['remaining_ids'])
 from frontier import active as current_active, REMAINING as current_ids
 if current_active(repo):return list(current_ids)
 ids=set(remaining_ids(repo))
 for name in ('evidence/rank10_m1_exclusions_20261023/accepted_ledger.json','evidence/rank9_m2_20261024/ledger.json'):
  path=repo/name
  if not path.exists():continue
  data=json.loads(path.read_text());rows=data.get('records',[])if isinstance(data,dict)else data
  ids.update(r['id']for r in rows if r['status']=='unresolved')
 from unresolved_retry_20261024 import active as retry_active
 if retry_active(repo):ids.discard('R10_1_189')
 from frontier_20261027 import active as frontier_active, REMAINING
 if frontier_active(repo):return list(REMAINING)
 return sorted(ids,key=lambda x:tuple(map(int,re.findall(r'\d+',x))))
def count(repo=ROOT):return len(identifiers(repo))
