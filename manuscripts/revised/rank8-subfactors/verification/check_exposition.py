"""Check Figures 1–4, the summary data in Theorem 1.1 and the fusion tables."""
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from itertools import product
from math import comb, cos, pi, sqrt
from verify import CASES, comparison_tables, matrix, require

RINGS = comparison_tables()

BASE=Path(__file__).resolve().parent.parent
V='{http://www.w3.org/2000/svg}'
names={'b27':['b27-principal','b27-dual'],'q4':['q16r-principal','q16r-dual'],
       'silverpair':['s1','s5'],'silverfourth':['s4','s4']}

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
    tex=(BASE/'Four_subfactors.tex').read_text()
    table=tex.split(r'\label{thm:main}')[1].split(r'\bottomrule')[0]
    rows=[line for line in table.splitlines() if line.startswith(r'\ref{fig:')]
    labels={'b27':'b','q4':'q','silverpair':'s','silverfourth':'d'}
    require(len(rows)==len(labels),'missing theorem row')
    indices={'b27':8*cos(pi/7)**2, 'q4':4+sqrt(13),
             'silverpair':4+sqrt(2), 'silverfourth':11+6*sqrt(2)}
    for case,label in labels.items():
        row,=[line for line in rows if line.startswith(r'\ref{fig:'+label+'}')]
        s=int(row.rsplit('&',1)[1].strip().rstrip('\\'))
        parts=[x.strip() for x in row.split('&')]
        require(len(parts)==7 and parts[2]==format(indices[case],'.6f'),
                f'{case} rounded index')
        require(all(len(matrix(w)[0])==int(parts[5]) for w in CASES[case][1]),
                f'{case} odd rank')
        require(s>=1,'expected an irreducible inclusion')
        for words in CASES[case][1]:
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

def check_table():
    tex=(BASE/'Four_subfactors.tex').read_text()
    tab=tex.split(r'\label{sec:tables}')[1].split(r'\end{array}')[0]
    keys=['B27','Q16R','S1','S5','S4']
    headers=[r for r in tab.splitlines() if '&' in r][:3]
    actual=[''.join(x.split()) for x in headers[0].rstrip('\\').split('&')]
    require(actual==['ij',r'\Bxx',r'\Qx',r'\Sx1',r'\Sx5',r'\Sx4'],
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
        require(len(parts)==5,'missing table column')
        for tensor,v in zip(rules,parts):
            data=list(map(int,v.split(',')))
            require(len(data)==8-j,'table length')
            for k,t in enumerate(data,j):tensor[i,j,k]=t
    require(all(len(t)==84 for t in rules),'incomplete symmetric tables')
    for key,T in zip(keys,rules):
        R=RINGS[key]
        for i,j,k in product(range(8),repeat=3):
            a,b,c=sorted((i,j,R['dual'][k]))
            val=int(b==R['dual'][c]) if a==0 else T[a,b,c]
            require(R['N'][i][j][k]==val,'table mismatch')
        vanishing = sum(R['N'][i][i][i]==0 for i in range(8))
        if key in ('S4','S5'):
            require(vanishing=={'S4':1,'S5':2}[key],key+' diagonal invariant')
        print(key,'512 fusion coefficients PASS')

if __name__=='__main__':
    for case,files in names.items():
        for name,words in zip(files,CASES[case][1]):check_picture(name,words)
    check_supertransitivity()
    check_table()
