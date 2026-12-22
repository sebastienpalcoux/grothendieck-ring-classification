#!/usr/bin/env python3
"""Hash-version the shared catalogue's complete, mutually bound data snapshot."""
from pathlib import Path
import argparse,hashlib,json,re
from build_ring_properties import SOURCES
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'site/dist'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rank_eight_index():
    """Bind stable Atlas identifiers to rows of the short, browsable Table 1 source."""
    papers = ROOT / 'manuscripts/revised'
    overlay = json.loads((D / 'data/rank8_models.json').read_bytes())
    matches = json.loads((papers / 'catalogues/rank8-atlas.json').read_bytes())['matches']
    book = json.loads((papers / 'catalogues/rank8.json').read_bytes())['realized']
    identifiers = {int(m['row']): m['atlas_id'] for m in matches}
    for model in overlay['records']:
        row = int(model['number'])
        if identifiers.setdefault(row, model['id']) != model['id']:
            raise ValueError('Conflicting model identifier at row ' + str(row))
    source = (papers / 'verification/rank8/models.tex').read_text().splitlines()
    table = []
    for line_number, line in enumerate(source, 1):
        if '% @ring ' not in line:
            continue
        row = len(table) + 1
        entry = book[row-1]
        if (re.match(r'^\d+', line)[0] != entry['number'] or int(entry['number']) != row
                or line.split('% @ring ')[-1] != entry['key']):
            raise ValueError('Table 1 row does not match the catalogue: ' + str(row))
        table.append([identifiers[row], line_number, entry['mu']])
    if len(table) != 133 or len(set(identifiers.values())) != 133:
        raise ValueError('Incomplete rank-eight table index')
    return json.dumps([overlay['edition'],table],separators=(',',':'))
def main(check=False):
 names=(*SOURCES,'ring_property_flags.json','rank8_models.json')
 fingerprint=hashlib.sha256('\n'.join(name+':'+sha(D/'data'/name)for name in names).encode()).hexdigest()[:20]
 p=D/'catalogue.js';source=p.read_text()
 result=re.sub(r'const dataVersion = "[^"]+";',f'const dataVersion = "{fingerprint}";',source)
 result,count=re.subn(r'const rankEightIndex = \[.*?\];', 'const rankEightIndex = '+rank_eight_index()+';',result)
 if count!=1:raise ValueError('Expected exactly one rank-eight table index')
 if result==source and f'const dataVersion = "{fingerprint}";'not in source:raise ValueError('Catalogue version declaration is missing')
 if check:
  if result!=source:raise ValueError('Refresh catalogue data version')
 else:p.write_text(result)
 asset=sha(p)[:12]
 for page in D.glob('*.html'):
  source=page.read_text()
  result=re.sub(r'(src="\./catalogue\.js)(?:\?v=[^"]*)?(")',lambda m:m[1]+'?v='+asset+m[2],source)
  if check:
   if result!=source:raise ValueError('Stale catalogue asset: '+page.name)
  elif source!=result:page.write_text(result)
 print('Catalogue data and asset versions match all nine source payloads:',fingerprint)
if __name__=='__main__':
 a=argparse.ArgumentParser(description=__doc__);a.add_argument('--check',action='store_true');main(a.parse_args().check)
