"""Typeset the modular matrix on representatives of the charge-conjugation orbits."""
import json
from pathlib import Path

datum = json.loads((Path(__file__).parent / 'modular_datum.json').read_text())
dual = datum['dual']
twists = datum['twist_exponents']
representatives = [i for i, j in enumerate(dual) if i <= j]


def entry(i, j):
    index = datum['lower_triangle'][i][j]
    a, b, imaginary = datum['entry_key'][index]
    coefficient, remainder = divmod(b, 2)
    assert remainder == 0
    constant = a + coefficient  # a + b*phi = (a + b/2) + (b/2)*sqrt(5).
    result = str(constant) if constant else ''
    if coefficient:
        result += '-' if coefficient < 0 else ('+' if result else '')
        if abs(coefficient) != 1:
            result += str(abs(coefficient))
        result += 's'
    if imaginary:
        result += '-' if imaginary < 0 else ('+' if result else '')
        result += ('', '30i', 'u', 'v')[abs(imaginary)]
    return result or r'\cdot'


def band(columns, with_labels):
    first = columns[0]
    left = 'rrrr' if with_labels else 'r'
    heads = ['j', 'j^*', 'k_j', 'h_j'] if with_labels else ['j']
    print(r'\[')
    print(r'\begin{array}{@{}' + left + '|*{' + str(len(columns)) + r'}{r}@{}}')
    print('&'.join(heads + [str(j) for j in columns]) + r'\\ \hline')
    for i in representatives:
        if i >= first:
            row = [i, dual[i], twists[i], datum['restriction'][i][1]] if with_labels else [i]
            print('&'.join([str(v) for v in row] + [entry(i, j) for j in columns if j <= i]) + r'\\')
    print(r'\end{array}')
    print(r'\]')


print(r"""\section{The modular matrices}\label{app:rank29-matrix}
Let $D=540+240\sqrt5$, $s=\sqrt5$, $\xi=e^{2\pi i/60}$ and $\zeta=\xi^{12}$. Write
\[
 u=6s(\zeta-\zeta^{-1}),\qquad v=6s(\zeta^2-\zeta^{-2}).
\]
The central simples are numbered $0,\ldots,28$. The first five are $0,Q,B,C,Y$.
For each subsequent label $j$, its twist and the multiplicity $h_j=[Fj:X_6]$ determine its restriction tuple in Theorem~\ref{thm:perfectexceptionalcenter}.

The two tables give the entries of $60S$ on one representative of each of the $23$ duality orbits. Read the row and column labels in the original numbering. The first table also gives $j^*$, $h_j$ and the twist exponent $k_j$, where $T_{jj}=T_{j^*j^*}=\xi^{k_j}$. A dot denotes zero. Symmetry supplies the upper triangle. For an omitted label use
\[
 S_{j^*l}=S_{jl^*}=\overline{S_{jl}},\qquad S_{j^*l^*}=S_{jl}.
\]
For example, $60S_{00}=9-4s=60/D$. Row $5$ gives $T_{66}=T_{55}=i$ and $60S_{65}=\overline{60S_{55}}=-15-30i$.
\begingroup\scriptsize
\setlength{\arraycolsep}{2pt}\renewcommand{\arraystretch}{1.04}""")
band([j for j in representatives if j <= 12], True)
band([j for j in representatives if j > 12], False)
print(r'\endgroup')
