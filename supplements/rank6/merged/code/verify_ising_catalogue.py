"""Match every unmarked Ising subring in the supplied rank-six atlas crosswalk."""
from itertools import permutations
import json
from pathlib import Path
import sys

def simple_product(product):
    return product.index(1) if sum(product)==1 else None

def ising_parameters(tensor):
    result=set()
    for g,s,x in permutations(range(1,6),3):
        if tensor[g][g]!=[1,0,0,0,0,0]:
            continue
        if tensor[s][s]!=[int(i in (0,g)) for i in range(6)]:
            continue
        if simple_product(tensor[g][s])!=s:
            continue
        y=simple_product(tensor[g][x])
        t=simple_product(tensor[s][x])
        if y is None or t is None or len({0,g,s,x,y,t})!=6:
            continue
        square=tensor[x][x]
        assert square[0]+square[g]==1 and not square[s]
        k='1' if square[0] else 'g'
        a,b=sorted((square[x],square[y]))
        result.add((k,a,b,square[t]))
    return result

expected={
    'R6_1_3':('g',0,0,0), 'R6_1_20':('1',0,0,0),
    'R6_1_36':('1',0,1,0), 'R6_2_14':('g',0,0,1),
    'R6_2_75':('1',0,0,1), 'R6_2_94':('1',1,1,0),
    'R6_4_91':('g',1,1,2), 'R6_8_1660':('1',3,3,4),
}
def verify(path):
    data=json.loads(path.read_text())
    records=data['modeled']+data['unresolved']
    assert len(records)==59
    obtained={}
    for record in records:
        marks=ising_parameters(record['N'])
        if marks:
            assert len(marks)==1
            obtained[record['id']]=marks.pop()
    assert obtained==expected
    assert set(obtained)&{row['id'] for row in data['unresolved']}=={'R6_8_1660'}
    classified = json.loads(path.with_name("classified_rank6_tables.json").read_text())
    axes = {}
    for model in classified["rings"]:
        marks = ising_parameters(model["N"])
        if marks:
            assert len(marks) == 1
            axes[model["name"]] = marks.pop()
    expected_axes = {
        row["companion_match"]["name"]: expected[row["id"]]
        for row in records if row["id"] in expected
        and (sum(expected[row["id"]][1:3]) == 0 or expected[row["id"]][3] == 0)
    }
    assert len(axes) == 6 and axes == expected_axes
    for identifier,parameters in obtained.items():
        print(identifier,*parameters)
if __name__=='__main__':
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('rank6_atlas_crosswalk.json'))
