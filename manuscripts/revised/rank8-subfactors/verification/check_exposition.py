"""Check both graphs in Figures 1–7, the summary data in Theorem 1.1 and the fusion tables."""
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from itertools import product
from math import comb, cos, pi, sqrt
from verify import CASES, NEW, comparison_tables, matrix, require, HERE
import json

RINGS = comparison_tables()

BASE=Path(__file__).resolve().parent.parent
V='{http://www.w3.org/2000/svg}'
names={'b27':['b27-principal','b27-dual'],'q4':['q16r-principal','q16r-dual'],
       'silverpair':['s1','s5'],'silverfourth':['s4','s4']}

data=json.loads((HERE/'actions.json').read_text())
tex=(BASE/'Seven_subfactors.tex').read_text()
incidences={**{k:o[1] for k,o in CASES.items()},**{k:o[0] for k,o in NEW.items()}}
for k in NEW:
    names[k]=[k.lower()+'-'+side for side in ('principal','dual')]

def check_picture(name, words):
    svg=ET.parse(BASE/'figures'/(name+'.svg')).getroot()
    seen={}
    for g in svg.findall(V+'g'):
        for c in g.findall(V+'circle'):
            xy=(float(c.get('cx')),float(c.get('cy')))
            seen[xy]=g.get('fill')!='white'
    labels={}
    for t in svg.iter(V+'text'):
        xy=(float(t.get('x')),float(t.get('y')))
        p=min(seen,key=lambda z:sum((a-b)**2 for a,b in zip(xy,z)))
        require(p not in labels and p[0]==xy[0] and abs(p[1]-xy[1])<10, 'label location')
        labels[p]=int(t.text) if t.text.isdigit() else ord(t.text)-ord('a')
    goal=matrix(words)
    require(len(labels)==len(seen)==len(goal)+len(goal[0]), 'vertex count')
    B=[[0]*len(goal[0]) for row in goal]
    group=next(g for g in svg.findall(V+'g') if g.get('stroke')=='#294b60')
    for path in group.findall(V+'path'):
        if path.get('stroke')=='white':continue  # gap at a crossing
        xy=list(map(float,re.findall(r'-?\d+(?:\.\d+)?',path.get('d'))))
        a,b=tuple(xy[:2]),tuple(xy[-2:])
        require(not seen[a] and seen[b],'edge endpoints')
        B[labels[a]][labels[b]]+=1
    require(B==goal,name+' matrix mismatch')
    print(name,len(B),len(B[0]),sum(map(sum,B)),'edges PASS')

def check_supertransitivity():
    # At index > 4 the n-box Temperley--Lieb dimension is Catalan(n).
    # The full n-box dimension counts closed walks of length 2n at the root.
    table=tex.split(r'\label{thm:main}')[1].split(r'\bottomrule')[0]
    rows=[line for line in table.splitlines() if line.startswith(r'\ref{fig:')]
    labels={'b27':'b','q4':'q','silverpair':'s','silverfourth':'d','Q10R':'q10','Q17N':'q17','S3':'s3'}
    require(len(rows)==len(labels),'missing theorem row')
    indices={'b27':8*cos(pi/7)**2, 'q4':4+sqrt(13),
             'silverpair':4+sqrt(2), 'silverfourth':11+6*sqrt(2),
             'Q10R':12+3*sqrt(13), 'Q17N':19+5*sqrt(13),'S3':8+5*sqrt(2)}
    for case,label in labels.items():
        row,=[line for line in rows if line.startswith(r'\ref{fig:'+label+'}')]
        s=int(row.rsplit('&',1)[1].strip().rstrip('\\'))
        parts=[x.strip() for x in row.split('&')]
        require(len(parts)==7 and parts[2]==format(indices[case],'.6f'),
                f'{case} rounded index')
        require(all(len(matrix(w)[0])==int(parts[5]) for w in incidences[case]),
                f'{case} odd rank')
        require(s>=1,'expected an irreducible inclusion')
        if case in NEW:
            for words,file,letter in zip(incidences[case],names[case],('B','D')):
                require(matrix(words)==data[case][letter],case+' recorded graph')
                after=tex.split('{figures/'+file+'}}')[1].split(r'\end{figure}')[0]
                require(after.split(r'\ttfamily ',1)[1].split('}',1)[0]==words,
                        case+' printed graph row')
                require((BASE/'figures'/(file+'.pdf')).is_file(),case+' figure PDF')
        for words in incidences[case]:
            B=matrix(words)
            v=[1]+[0]*(len(B)-1)
            for n in range(1,s+2):
                edges=B if n%2 else list(zip(*B))
                v=[sum(a*b for a,b in zip(v,col)) for col in zip(*edges)]
                dim=sum(x*x for x in v)
                catalan=comb(2*n,n)//(n+1)
                require(dim==catalan if n<=s else dim>catalan,
                        f'{case} mismatch at box {n}')
        print(case, 'supertransitivity',s,'both shadings PASS')

def check_table(new=False):
    label='sec:newtables' if new else 'sec:tables'
    part=tex.split(r'\label{'+label+'}')[1]
    tab=part.split(r'\begin{array}{c|',1+int(new))[1+int(new)].split(r'\end{array}')[0]
    keys=['Q10R','Q17N','S3'] if new else ['B27','Q16R','S1','S5','S4']
    expected=[r'\Qa',r'\Qn',r'\Sx3'] if new else [r'\Bxx',r'\Qx',r'\Sx1',r'\Sx5',r'\Sx4']
    reverse={}
    if new:
        extra=part.split(r'\end{array}')[0]
        a,b=[line for line in extra.splitlines() if '&' in line]
        triples=[tuple(map(int,t)) for t in re.findall(r'\d{3}',a)]
        values=list(map(int,re.findall(r'\d+',b)))
        reverse=dict(zip(triples,values))
        require(len(reverse)==len(triples)==len(values)==8,'ordered exceptions')
    headers=[r for r in tab.splitlines() if '&' in r][:3]
    actual=[''.join(x.split()) for x in headers[0].rstrip('\\').split('&')]
    require(actual==['ij']+expected,
            'fusion table column headings')

    require(list(map(int,re.findall(r'\d+',headers[2])))==[RINGS[k]['mu'] for k in keys],
            'maximum coefficients')
    for k,col in zip(keys,headers[1].split('&')[1:]):
        dual=list(range(8))
        for a,b in re.findall(r'\((\d)\\,(\d)\)',col):
            dual[int(a)],dual[int(b)]=int(b),int(a)
        require(dual==RINGS[k]['dual'],k+' duality column')
    rules=[{} for _ in keys]
    for i,j,line in re.findall(r'^([1-7])([1-7])\s*&\s*([^\\]+)',tab,re.M):
        i,j=int(i),int(j)
        parts=line.split('&')
        require(len(parts)==len(keys),'missing table column')
        for tensor,v in zip(rules,parts):
            data=list(map(int,v.split(',')))
            require(len(data)==8-j,'table length')
            for k,t in enumerate(data,j):tensor[i,j,k]=t
    require(all(len(t)==84 for t in rules),'incomplete triangular tables')
    for key,T in zip(keys,rules):
        R=RINGS[key]
        for i,j,k in product(range(8),repeat=3):
            a,b,c=sorted((i,j,R['dual'][k]))
            val=int(b==R['dual'][c]) if a==0 else T[a,b,c]
            if key=='Q17N' and (a,b,c) in reverse:
                require(reverse[a,b,c]!=val,'redundant reversed triple')
                if (i,j,R['dual'][k]) in ((a,c,b),(b,a,c),(c,b,a)):
                    val=reverse[a,b,c]
            require(R['N'][i][j][k]==val,(key,'table mismatch',i,j,k))
        vanishing = sum(R['N'][i][i][i]==0 for i in range(8))
        if R['mu']==10:
            fixed=sum(i==j for i,j in enumerate(R['dual']))
            require((fixed,vanishing)=={'Q10R':(8,0),'S3':(6,2),'S4':(4,1),'S5':(4,2)}[key],
                    key+' invariants')
        print(key,'512 fusion coefficients PASS')

def check_inputs():
    # Arithmetic in Z[sqrt(r)] for the two positive dimension vectors.
    for key,r,d,goal in [('U',13,[(1,0)]*2+[(3,1)]*4+[(18,5)]*2+[(11,3)]*4,(2340,648)),
                         ('S5',2,[(1,0),(3,1)]+[(5,3)]*2+[(5,4)]*2+[(7,5),(11,8)],(560,392))]:
        N=data['U'] if key=='U' else RINGS[key]['N']
        def mul(x,y):
            a,b=x
            u,v=y
            return a*u+r*b*v,a*v+b*u
        require(len(N)==len(d),'dimension length')
        for i,j in product(range(len(N)),repeat=2):
            v=tuple(sum(n*w[t] for n,w in zip(N[i][j],d)) for t in (0,1))
            require(mul(d[i],d[j])==v,key+' dimension')
        D=tuple(map(sum,zip(*(mul(v,v) for v in d))))
        require(D==goal,key+' squared norm')
        print(key,'dimension equations and global dimension PASS')
    sq=tex.split(r'\label{eq:squares}',1)[1].split(r'\end{array}',1)[0]
    counts=tex.split(r'\label{eq:actioncounts}',1)[1].split(r'\end{array}',1)[0]
    for l,key in zip('abc',NEW):
        o=data[key]
        z=o['z']
        N=data['U'] if l!='c' else RINGS['S5']['N']
        row,=[t for t in sq.splitlines() if t.strip().startswith(('U_' if l!='c' else 'X_')+str(z)+' ')]
        require(list(map(int,re.findall(r'\d+',row)))[1:]==N[z][z],key+' square')
        row,=[t for t in counts.splitlines() if t.strip().startswith(r'(\mathrm '+l+')')]
        fields='left right pivotal trace free consistent associative'.split()
        require(list(map(int,re.findall(r'\d+',row)))==[o['counts'][f] for f in fields],key+' counts')
        print(key,'printed squares and intermediate counts PASS')

if __name__=='__main__':
    for case,files in names.items():
        for name,words in zip(files,incidences[case]):check_picture(name,words)
    check_supertransitivity()
    check_table()
    check_table(True)
    check_inputs()
