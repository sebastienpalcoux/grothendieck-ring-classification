"""Validate explicitly corrected derived files against preserved release receipts.

The old receipts retain their original expected hashes. Only files registered
by a dated audit's explicit before/after receipt can supersede those bindings.
Canonical old categorical ledgers and tensor sources are never exceptions.
"""
from pathlib import Path
import hashlib,json
ROOT=Path(__file__).resolve().parents[1]
def matches(relative,expected):
 path=ROOT/relative;actual=hashlib.sha256(path.read_bytes()).hexdigest()
 if actual==expected:return True
 from rank6_edition import matches as rank6_matches
 if rank6_matches(relative,expected,ROOT):return True
 from rank5_edition_identity import matches as rank5_matches
 if rank5_matches(relative,expected,ROOT):return True
 from manuscript_edition_identity import matches as edition_matches
 if edition_matches(relative,expected,ROOT):return True
 import sys
 sys.path.insert(0,str(ROOT/"tools"))
 from frontier import publication_matches as current_matches
 if current_matches(relative,expected,ROOT):return True
 from rank12_publication import publication_matches
 if publication_matches(relative,expected,ROOT):return True
 latest=ROOT/'evidence/correctness_20261025/derived_publication_replacements.json'
 if latest.is_file() and relative.startswith('site/dist/data/'):
  d=json.loads(latest.read_text());entry=d['files'].get(relative)
  if entry and expected in entry['prior_sha256'] and actual==entry['after_sha256']:
   return all(hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h for p,h in d['immutable_decisions'].items())
 latest=ROOT/'evidence/research_20261024/derived_publication_replacements.json'
 if latest.is_file() and relative.startswith('site/dist/data/'):
  d=json.loads(latest.read_text());entry=d['files'].get(relative)
  if entry and expected in entry['prior_sha256'] and actual==entry['after_sha256']:
   return all(hashlib.sha256((ROOT/d[k]).read_bytes()).hexdigest()==d[k+'_sha256'] for k in ('rank8_ledger','rank9_ledger'))
 receipt=ROOT/'evidence/audit_20261024/derived_publication_replacements.json'
 if not receipt.is_file():return False
 data=json.loads(receipt.read_text());entry=data['files'].get(relative)
 if entry is None:return False
 if not relative.startswith('site/dist/data/'):return False
 ledger=ROOT/data['corrected_ledger']
 return (entry['before_sha256']==expected and entry['after_sha256']==actual and
         data['corrected_ledger_sha256']==hashlib.sha256(ledger.read_bytes()).hexdigest())
