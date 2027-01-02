# Independent exact tests of the two rank-six constructions

These optional tests expand the equations from the printed tables. Neither imports the main verification programs. The two implementations use Python to construct the coefficient arithmetic and C++ to perform the larger integer contractions. The manuscript and its standard-library checks are sufficient on their own.

## Running the tests

Keep this directory one level below `izumi40.tex` and `fourcoeff.tex`. From the directory containing those two files, run

~~~sh
python3 -EBS independent/c5.py
python3 -EBS independent/klein.py
~~~

An absolute or relative path to either Python file also works from another directory. Each script reads its input from the parent directory of the script.

* Use Python 3.10 or later, with its standard library. Leave assertions enabled. The wrappers reject `-O` and `-OO`.
* Use a Linux environment with `g++` supporting C++17, 64-bit signed integers and the signed-integer-overflow sanitizer. The compiler and its sanitizer runtime must be installed. No other packages are used.
* The Python wrappers create one temporary directory per run. They put the integer input files, compiler intermediates and executable there, and remove the directory on exit. The temporary filesystem must allow execution. Set `TMPDIR` to a suitable directory if necessary.
* The C++ files are invoked by the Python wrappers. The wrappers check dimensional and integer bounds before the C++ run. Compilation uses optimization with assertions enabled and stops on any signed overflow. The C++ files also reject `NDEBUG`.
* On the test machine with Python 3.14 and GNU C++ 15, these took about 15 seconds and one to two minutes, respectively. Allow 300 MiB of memory. Exit status zero with the final counts below indicates success.

## What the near-group test verifies

The input comprises the 136 seeds in `izumi40.tex`. The script reconstructs the arrays of Izumi's equations (8.15)–(8.24) in the [Cuntz algebra classification](https://arxiv.org/pdf/1512.04288). It uses all eight multiplicity indices and the five group elements.

Write $z=e^{2\pi i/60}$, $q=z^{12}$, $\xi=z^{10}$, $\zeta=z^5$ and $X=60x$, where $x$ is the radical in the construction. Arithmetic takes place in the rational polynomial quotient by
```math
\Phi_{60}(z),\qquad \rho^2-\phi,\qquad
X^2-\frac{15}{2}\big(-120+60L+V(3L-5)W\big).
```
Here $L=1+2(q+q^{-1})$, $\phi=(1+L)/2$, $V=\zeta+\zeta^{-1}$ and $W=(4q-L+1)/i$. The coefficient vector at index $j+16b+32c$ records the monomial $z^j\rho^b X^c$ for $0\le j<16$ and $`b,c\in\{0,1\}`$. Conjugation inverts $z$ and fixes $\rho,X$. Vanishing in this quotient implies vanishing at the specified complex values. There is no need to prove that all 64 monomials are independent after evaluation.

After checking the seed orbits, Fourier, trace, Gram and conjugation equations, the script multiplies every cubic residual by $900^3$. For the left side it puts all signs and sixth-root phases into the middle coefficient. The right uses the phase $900 q^{-hk}$ and the constant $900^3 c_u/(d\sqrt5)$ with its two signs. The C++ loop groups the actual nonzero entries of the three arrays by their contraction indices. It visits every output, including outputs required to vanish by charge. The computation uses neither a modular evaluation nor a charge restriction.

There are 2,216 nonzero entries in $b$. The final check covers **6,553,600 cubic identities**, using 21,256,352 nonzero products on the left, 613,832 on the right and 12,800 constants. Counts of nonzero terms can be smaller than the counts obtained from charge compatibility alone.

## What the Klein test verifies

The input consists of the six matrices in `fourcoeff.tex`. The script labels a carrier $(i,b)$ by $2i+b$ and adds six in the second copy. Each path records the carrier output before attaching its coefficient, and the chosen coefficient copy. The code expands the actual rank-twelve associators, including the inverse oppositely ordered crossing. It compares the two pentagon paths on every quadruple of simples.

Use $z=e^{\pi i/24}$ and $W=3r$, with $r$ as in the construction. The defining reductions are
```math
z^{16}=z^8-1,\qquad
W^2=6(-2+2\sqrt2-\sqrt3+\sqrt6).
```
There are 32 coordinates, with $z^jW^k$ at index $j+16k$ for $0\le j<16$ and $k=0,1$. The six printed blocks are scaled by 18 and each assembled associator by $D=144$. The short path uses an extra factor $D$ to match the three factors on the long path. For speed, each matrix entry is stored using the two exponent parities and eight integer coefficients. Python checks the support of all 32 coordinates for every entry and each multiplication column. Every final residual still has all 32 coordinates.

This test checks the twelve duality corners, unit constraints, grading and even tensor, then the unitarity of 5,064 associators. There are **43,812,864 pentagon entries** across 80,768 output sectors of $12^4$ ordered quadruples. The computation adds 1,519,170,560 long-path products and subtracts 91,363,072 short-path products.

## Why the integer loops are exact

The Python computations use arbitrary-precision integers. Before invoking C++, Python computes a bound on every intermediate integer in a contraction. Let $C$ be the largest absolute input coefficient and $B$ the largest row sum after taking entrywise absolute values of the integer multiplication matrices. Acting on a vector bounded by $C$ gives entries bounded by $CB$, including all partial sums. Two successive actions give the bound $CB^2$. The formulas below also cover multiplication by the input signs.

* For the near-group test there are at most $5\cdot8^3$ terms on the left at each output, eight on the right and one constant. With $C_0$ the largest absolute coefficient of the constants, the bound $(5\cdot8^3+8)CB^2+C_0$ is 12,262,455,501,120,000.
* For the Klein test the largest associator has size $n=34$. Fixing the initial and final paths leaves at most $n^2$ products in the long path and $n$ in the short path. The Gram test uses at most $n$ products. The bound $n^2CB^2+nDCB+nCB+D^2$ is 18,279,793,200,384.

Both bounds are below $2^{63}$. The C++ loops use signed 64-bit integers for entries, products and contraction counts.
