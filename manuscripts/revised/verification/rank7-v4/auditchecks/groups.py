"""Compare the actual GAP character products with the catalogue.
Run with path to the verification package as first argument. With no second
argument this uses the local GAP executable and SmallGrp. Alternatively
give a saved output of seven.g as second argument.
"""
import subprocess,sys,json
from pathlib import Path
from itertools import permutations,product
from inventory import catalogue,I,E
def match(N,M):
    u,=[j for j in I if N[j]==E]
    for rest in permutations([j for j in I if j!=u]):
        p=(u,)+rest
        if all(N[p[i]][p[j]][p[k]]==M[i][j][k] for i,j,k in product(I,repeat=3)):return p
def check():
    if len(sys.argv)>2:t=Path(sys.argv[2]).read_text()
    else:
        t=subprocess.check_output(['gap','-q','-r','-b','-T',str(Path(__file__).with_name('seven.g'))],text=True)
    verified=[]
    for l in t.splitlines():
        idg,label,mat=l.split('|')
        N=json.loads(mat)
        n,g=json.loads(idg)
        possibilities=[(a['number'],match(N,a['N'])) for a in catalogue if a['global_FPdim_minpoly']==[1,-n]]
        ((m,p),)=[v for v in possibilities if v[1]]
        print(idg,label,'row',m,'catalogue to GAP',p)
        verified.append(m)
    assert sorted(verified)==[1,3,3,4,7,15,18,19,22,24,25,28]
    print('Twelve groups, eleven distinct catalogue tensors, 343 coefficients per group.')
if __name__=='__main__':check()
