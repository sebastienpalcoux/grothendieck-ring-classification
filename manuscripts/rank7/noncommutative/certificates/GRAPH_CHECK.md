# Recognition of the two even rings from the graph

The manuscript constructs the subfactor, then uses the necessary classification of perfect rings and one row of the incidence product to settle the equal-dimension labels. The following calculation gives the same identifications directly from the incidence matrices and the three-character reconstruction theorem, independently of the classification of perfect rings. Flat transport along every shortest even path also gives a separate coefficient-by-coefficient check.

## Multiplication by the canonical object

Use the displayed vertex indices of the manuscript. Put $a=b\bar b=1+x_2$ and $a'=\bar b b=1+y_1$. With inputs indexing rows, the right and left actions of $a$ are $R=PP^{\mathsf t}$ and $L=P_*P_*^{\mathsf t}$. The horizontal neighbors describe $x_i b$. Taking ranks across the single vertical edge from $x_0$ shows that the vertical neighbors describe $\bar b x_i$. Both products are multiplicity-free. Frobenius reciprocity identifies the coefficients of right and left multiplication by $a$ with the dimensions of $\operatorname{Hom}(x_i b,x_j b)$ and $\operatorname{Hom}(\bar b x_i,\bar b x_j)$, respectively. Thus each coefficient counts common neighbors in the corresponding graph. At $(5,5)$ the two counts are $|P_5|=1$ and $|P_6|=2$. On the dual graph use $Q,Q_*$ in displayed vertex order. At $(4,4)$ the counts are $|Q_4|=1$, $|Q_5|=2$. Both even rings are noncommutative.

Every power of a canonical object is self-dual. Duality thus preserves depth as well as dimension. In each even graph, the equal-weight vertices for $1+3\phi$ have different depths, while the two vertices of weight $2+3\phi$ both have depth six. The latter pair must be exchanged, since a ring in which all simples are self-dual is commutative. This gives the permutations $(5\ 6)$ and $(4\ 5)$, respectively.

## The rational character from a perfect matching

The incidence matrix gives
$$
R=\begin{pmatrix}
1&0&1&0&0&0&0\\
0&5&1&1&2&1&1\\
1&1&2&0&0&0&0\\
0&1&0&1&0&0&1\\
0&2&0&0&2&1&0\\
0&1&0&0&1&1&0\\
0&1&0&1&0&0&2
\end{pmatrix}.
$$
The matrix $P$ has a unique perfect matching. Its singleton rows $0,3,5$ force the columns $0,2,4$. Rows $2,4,6$ then force the columns $1,5,3$, leaving column $6$ for row $1$. Thus $\det P=\pm1$. In particular $R=PP^{\mathsf t}$ is positive definite with determinant one.

There are three linear characters. Two are the Perron row and its quadratic conjugate, so the third is rational and has integral values on the simple basis. Its value on $a$ is a rational eigenvalue of $R$. Because the characteristic polynomial is monic integral with constant term $-1$, this value divides one. Positive definiteness makes it $1$. With its unit coordinate normalized to one, the value vector $v$ therefore solves $Rv=v$. The equations in rows $0,2,3,5,4,6$ successively give $v_2=0$, $v_1=-1$, $v_6=1$, $v_4=1$, $v_5=1$ and $v_3=0$. Thus in principal graph order this character is $(1,-1,0,0,1,1,1)$.

## Vertex ordering and orientation

The ordered list $(x_0,x_2,x_3,x_6,x_5,x_4,x_1)$ gives exactly the Perron row $d$, its conjugate $d'$ and the rational row $(1,0,0,1,1,1,-1)$ of the exceptional ring. The three-character reconstruction theorem therefore determines this identified multiplication up to reversal. The matrix $R$ agrees with right multiplication by $1+X_1$ in Appendix A, and $L$ agrees with left multiplication. The entry at $(5,5)$ distinguishes the two orientations. The comparison of all entries in these two matrices is part of `ring_tables.py`.

The rooted isomorphism $x_i\mapsto y_{\alpha(i)}$ sends $a$ to $a'$, preserves the even involutions and transports the right incidence products $PP^{\mathsf t}$ and $QQ^{\mathsf t}$ to one another. It therefore also transports their Perron rows, their conjugates and their normalized eigenvectors at $1$. It is a based isomorphism or a based anti-isomorphism by three-character reconstruction. An anti-isomorphism would send right multiplication by $a$ to left multiplication by $a'$. The latter differs from right multiplication by $a'$, as shown above. Hence the indicated vertex map preserves multiplication.
