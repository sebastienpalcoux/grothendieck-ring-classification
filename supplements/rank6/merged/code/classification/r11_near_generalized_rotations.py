"""Exact generalized rotation checks for B18-02829 and R(C5,40).

Default: every simple input, every simple central insertion, 1 <= n <= 30.
Uses only NumPy, SymPy and the supplied verify_near40.py. No floats are used.
A passed finite check is a necessary test, not a categorification certificate.
"""
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO
from math import gcd
from functools import cache
import argparse
import json
import numpy as np
from sympy import mobius, totient

HERE = Path(__file__).resolve().parent
BASE = next((p / 'verify_near40.py' for p in (HERE, HERE.parent,
    HERE.parent / 'round10') if (p / 'verify_near40.py').is_file()), None)
if BASE is None:
    raise FileNotFoundError('Place verify_near40.py beside this verifier, in its parent, or in ../round10.')
g = {'__file__': str(BASE)}
# The first part constructs and checks S,T and the fusion tensor independently.
with redirect_stdout(StringIO()):
    exec(BASE.read_text().split('# Forgetful map')[0], g)
S = np.array(g['S'], dtype=np.int64) # 90 S, coefficients in (1,sqrt(5))
N = np.array(g['fusion'], dtype=np.int64)
tw = np.array(g['twist'])
phi30 = [1, 1, 0, -1, -1, -1, 0, 1, 1]
roots = []
for e in range(30):
    v = [int(j == e) for j in range(30)]
    for j in range(29, 7, -1):
        a = v[j]
        for k, c in enumerate(phi30): v[j-8+k] -= a*c
    roots.append(v[:8])
roots = np.array(roots, dtype=np.int64)


def generalized_modular():
    """G[n,i,(a,b)] = sum_jk S_aj S_bk (theta_j/theta_k)^n N_jk^i."""
    W = np.zeros((18,18,18,30,2), dtype=np.int64)
    for j in range(18):
        for k in range(18):
            a = np.outer(S[:,j,0], S[:,k,0])+5*np.outer(S[:,j,1], S[:,k,1])
            b = np.outer(S[:,j,0], S[:,k,1])+np.outer(S[:,j,1], S[:,k,0])
            e = int(tw[j]-tw[k]) % 30
            W[:,:,:,e,0] += N[:,j,k,None,None]*a
            W[:,:,:,e,1] += N[:,j,k,None,None]*b
    G = []
    for n in range(1,31):
        P = np.zeros((18,18,18,30), dtype=np.int64)
        for e in range(30):
            P[:,:,:,(n*e)%30] += W[:,:,:,e,0]
            for l,s in ((6,1),(24,1),(12,-1),(18,-1)):
                P[:,:,:,(n*e+l)%30] += s*W[:,:,:,e,1]
        C = np.einsum('iabe,ek->iabk', P, roots)
        assert not np.any(C % 8100)
        G.append(C.reshape(18,324,8)//8100)
    B = N.reshape(324,18)
    theta = (tw[:,None]-tw[None,:]).reshape(324) % 30
    return N, np.array(G), B, theta


def generalized_near():
    """G[n,i,Z] = (S_center T_center^n B)_{Z,i}."""
    F = np.array([[1,0,0,0,0,0],[1,0,0,0,0,8],[0,1,0,0,1,8],
        [0,0,1,1,0,8],[0,0,0,0,0,1],[0,0,0,0,0,9]]+
        [[0,0,0,0,0,2]]*12)
    B = np.zeros((90,6), dtype=np.int64)
    theta = []
    for h in range(5):
        for j in range(18):
            B[18*h+j,:5] = np.roll(F[j,:5], h)
            B[18*h+j,5] = F[j,5]
            theta.append((6*h*h+int(tw[j])) % 30)
    G = np.zeros((30,6,90,8), dtype=np.int64)
    for n in range(1,31):
        for h in range(5):
            for i in range(18):
                P = np.zeros((6,30), dtype=np.int64)
                for k in range(5):
                    for j in range(18):
                        a,b = S[i,j]
                        e = (-12*h*k+6*n*k*k+n*int(tw[j])) % 30
                        P[:,e] += 5*b*B[18*k+j]
                        for l,s in ((6,1),(24,1),(12,-1),(18,-1)):
                            P[:,(e+l)%30] += s*a*B[18*k+j]
                C = P @ roots
                assert not np.any(C % 450)
                G[n-1,:,18*h+i] = C//450
    near = np.zeros((6,6,6), dtype=np.int64)
    for h in range(5):
        for k in range(5): near[h,k,(h+k)%5] = 1
        near[h,5,5] = near[5,h,5] = 1
    near[5,5,:5] = 1
    near[5,5,5] = 40
    return near, G, B, np.array(theta)


@cache
def ramanujan(n):
    ph = int(totient(n))
    return tuple(int(mobius(n//gcd(n,j)))*ph//int(totient(n//gcd(n,j)))
                 for j in range(n))


@cache
def action(a, shift):
    return np.array([roots[(a*k+shift)%30] for k in range(8)], dtype=object)


GRAM = np.array([[ramanujan(30)[(j-k)%30] for k in range(8)]
                 for j in range(8)], dtype=object)


def spectrum(traces, t):
    """Recover Fourier multiplicities and certify them by an exact variance identity.

    Eigenvalues are exp(2 pi i (-t+30j)/(30n)).  Averaging the
    formal Fourier coefficients over the cyclotomic Galois group gives
    rational numbers using Ramanujan sums.  Parseval then proves these
    coefficients equal their averages: the mean squared error is zero.
    """
    n = len(traces)
    L = 30*n
    ram = ramanujan(L)
    ph = int(totient(L))
    mult = []
    for j in range(n):
        num = sum(int(c)*ram[((t-30*j)*ell+k*n)%L]
                  for ell,v in enumerate(traces) for k,c in enumerate(v) if c)
        den = n*ph
        assert num % den == 0, ('noninteger average', n,t,j,num,den)
        mult.append(num//den)
    norm = sum(int(v @ GRAM @ v) for v in traces)
    assert norm == 8*n*sum(a*a for a in mult), ('nonrational Fourier coefficient',n,t)
    assert min(mult) >= 0, ('negative Fourier coefficient',n,t,mult)
    assert sum(mult) == traces[0][0]
    return mult


def run(name, data, limit, selected_powers=None):
    selected_powers = list(range(1,limit+1)) if selected_powers is None else sorted(set(selected_powers))
    assert selected_powers and all(1 <= n <= limit for n in selected_powers)
    fusion, G, B, theta = data
    rank, center = len(fusion), len(B)
    F = fusion.astype(object)
    powers = np.zeros((rank,limit+1,rank), dtype=object)
    powers[:,0,0] = 1
    for n in range(1,limit+1):
        for i in range(rank): powers[i,n] = powers[i,n-1] @ F[i]
    for i in range(rank):
        for z in range(center):
            assert np.array_equal(G[0,i,z], B[z,i]*roots[-int(theta[z])%30])
    covariance = 0
    for m in range(1,31):
        for k in range(30):
            a = 1+m*k
            if gcd(a,30) != 1: continue
            left = G[m-1] @ action(a,0)
            for z,t in enumerate(theta):
                assert np.array_equal(left[:,z],G[m-1,:,z] @ action(1,-k*int(t)))
                covariance += rank
    checked = unique = parity_checked = 0
    fs = np.array([1,1,1,1,-1,-1]+[1]*12)
    if rank == 18:
        nu_i = fs
        nu_z = (fs[:,None]*fs[None,:]).reshape(324)
    else:
        nu_i = np.array([1,0,0,0,0,-1])
        nu_z = np.array(list(fs)+[0]*72)
    for n in selected_powers:
        traces = np.zeros((rank,center,n,8), dtype=object)
        traces[:,:,0,0] = powers[:,n] @ B.T
        for ell in range(1,n):
            h = gcd(n,ell)
            m, r = n//h, ell//h
            a = r
            while gcd(a,30*m) != 1: a += m
            k = (a-r)//m
            raw = np.tensordot(powers[:,h], G[(m-1)%30], axes=([1],[0]))
            for z,t in enumerate(theta):
                traces[:,z,ell] = raw[:,z] @ action(a,k*int(t))
        # Equality of complete trace tuples justifies every duplicate reduction.
        seen = {}
        for i in range(rank):
            for z,t in enumerate(theta):
                key = (int(t), tuple(traces[i,z].ravel()))
                if key not in seen:
                    seen[key] = spectrum(traces[i,z],int(t))
                    unique += n
                if nu_z[z]*nu_i[i]**n == -1:
                    assert all(m % 2 == 0 for m in seen[key]), ('odd skew multiplicity',n,i,z,seen[key])
                    parity_checked += n
                checked += n
    result = dict(simple_inputs=rank, central_insertions=center, max_power=limit, selected_powers=selected_powers,
                  indicators_checked=30*rank*center,
                  all_power_covariance_identities_checked=covariance,
                  eigenvalue_multiplicities_checked=checked,
                  distinct_multiplicities_computed=unique,
                  skew_parity_multiplicities_checked=parity_checked,
                  result='all nonnegative integers')
    print(name+': '+json.dumps(result,sort_keys=True),flush=True)
    return result


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--max-power',type=int,default=30)
    ap.add_argument('--certificate',type=Path)
    ap.add_argument('--powers',type=int,nargs='+',help='Check only these positive powers.')
    args = ap.parse_args()
    if args.powers is not None: args.max_power = max(args.powers)
    assert args.max_power >= 1
    result = {
        'rank18_modular': run('B18-02829',generalized_modular(),args.max_power,args.powers),
        'near_group': run('C5+40',generalized_near(),args.max_power,args.powers),
        'method': 'Exact cyclotomic arithmetic, grouping, Galois Fourier averages and Parseval variance.',
        'scope': 'Necessary finite consistency checks; no existence or nonexistence conclusion.'}
    if args.certificate:
        args.certificate.write_text(json.dumps(result,indent=2)+'\n')
