"""Recount duality by dimension degree and sharp bounds from all 61 tensors."""
from collections import Counter, defaultdict
from pathlib import Path
from sympy import Matrix, Poly, Rational, factorint, symbols, zeros
import json

T=symbols("T")
ROOT=Path(__file__).resolve().parents[2]


def require(test, message):
    if not test:
        raise ValueError(message)


def perron_factor(factors):
    roots=sorted((i[0],i[1],tuple(f.all_coeffs())) for f,_ in factors
                 for i,_ in f.intervals(eps=Rational(1,10**12)))
    require(all(r[1]<roots[-1][0] for r in roots[:-1]),"Perron interval overlaps")
    return roots[-1]


def main():
    models=json.loads((ROOT/"census/rank6_models.json").read_text())["rings"]
    counts=defaultdict(Counter); fields=Counter(); golden_one=[]; no_four=[]; two=[]
    data={}
    for model in models:
        a=[Matrix(t) for t in model["N"]]
        name=model["atlas_id"] or "half-E6 extension"
        require(name not in data,"duplicate registry key")
        p=sum((m*m.T for m in a),zeros(6)).charpoly(T).as_poly()
        fac=p.factor_list()[1]
        lo,hi,coeff=perron_factor(fac); deg=len(coeff)-1
        dual=sum(int(m[i,0]) for i,m in enumerate(a))
        require(dual in (2,4,6),"wrong number of fixed points")
        counts[deg][dual]+=1
        if dual==2:two.append(name)
        mu=max(max(m) for m in a)
        require(mu==model["maximum_multiplicity"],"incorrect maximal coefficient")
        data[name]=(lo,hi,coeff,mu)
        if deg!=2:continue
        disc=coeff[1]**2-4*coeff[2]; rad=1
        for p,e in factorint(disc).items():
            if e%2:rad*=p
        fundamental=rad if rad%4==1 else 4*rad;fields[int(fundamental)]+=1
        if fundamental==5 and sum(m for f,m in fac if f.degree()==2)==1:golden_one.append(name)
        comm=all(model["N"][i][j]==model["N"][j][i] for i in range(6) for j in range(i))
        if comm:has_four=any(f.eval(4)==0 for f,_ in fac)
        else:
            # In a noncommutative quadratic rank-six ring the two Perron characters
            # exhaust the scalar blocks, and the remaining rational root has multiplicity 4.
            require(sorted((f.degree(),m) for f,m in fac)==[(1,4),(2,1)],"matrix block")
            has_four=any(f.eval(8)==0 for f,m in fac if m==4)
        if not has_four:no_four.append(name)
    require(sum(sum(row.values()) for row in counts.values())==61,"registry size")
    require(fields=={5:10,8:2,12:9,13:1,17:1,21:1,24:2,29:1},"quadratic fields")
    require(len(no_four)==11 and set(golden_one)=={"R6_2_34","R6_2_98","R6_5_17","C5+40"},"quadratic conditions")
    require(set(two)=={"R6_1_1","R6_1_6","R6_1_7","R6_1_11","R6_5_17","C5+40"},"two self-duals")
    require(sum(row[6] for row in counts.values())==37,"self-dual rings")
    threshold=data["R6_4_155"]
    require(threshold[2]==(1,-144,576),"Klein threshold")
    strict={n for n,(lo,hi,c,m) in data.items() if hi<threshold[0]}
    require(all(n in strict or v[2]==threshold[2] or v[0]>threshold[1]
                for n,v in data.items()),"unresolved equality at strict threshold")
    bounds={}
    for label,ids,expected,winner,maximum in [
        ("strict Klein window",strict,52,"R6_2_143",7),
        ("dimension through 303",{n for n,v in data.items() if v[1]<=303},56,"R6_6_1764",7),
        ("multiplicity through 9",{n for n,v in data.items() if v[3]<=9},59,"R6_7_2274",8)]:
        require(len(ids)==expected and winner in ids and max(data[n][3] for n in ids)==maximum,label)
        require(all(n==winner or data[n][1]<data[winner][0] for n in ids),label)
        bounds[label]={"rings":len(ids),"dimension_winner":winner,"max_multiplicity":int(maximum),
                       "multiplicity_winners":sorted(n for n in ids if data[n][3]==maximum)}
    print(json.dumps({"duality_by_degree":{k:dict(sorted(v.items())) for k,v in sorted(counts.items())},
                      "quadratic_field_counts":dict(sorted(fields.items())),
                      "golden_single_pair":sorted(golden_one),"quadratic_without_four":sorted(no_four),
                      "two_self_dual":sorted(two),"thresholds":bounds},indent=2))


if __name__=="__main__":
    main()
