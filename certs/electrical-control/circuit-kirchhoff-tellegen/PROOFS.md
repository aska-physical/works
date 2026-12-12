# Certificate equations

## Potentials, currents and cycles

Take a finite connected loopless graph with $n$ vertices, $m$ labelled edges and arbitrary edge orientations. A column $b_e$ of $B$ has $+1$ at the tail and $-1$ at the head. Write $G=\operatorname{diag}(g_e)$ with $g_e>0$, $R=G^{-1}$ and $L=BGB^\top$. Each edge dissipates $r_e i_e^2$.

For a balanced injection $I$, the resistor and current-source case of modified nodal analysis reduces to $Lu=I$. Ground the last vertex. Since

$$
u^\top Lu=\sum_e g_e(b_e^\top u)^2,
$$

a null vector must be constant along every edge and hence constant on the graph. The grounded matrix $A$ is positive definite. Thus $B$ has rank $n-1$. Its unique solution satisfies the omitted equation because every incidence column sums to zero. Rational inputs give a rational solution. Setting $v=B^\top u$ and $i^*=Gv$ gives KVL, Ohm's law and $Bi^*=I$.

For any vertex vector $w$ and edge vector $j$, regrouping terms by vertex yields Tellegen's identity

$$
(B^\top w)^\top j=\sum_{a\to b}(w_a-w_b)j_{ab}=w^\top Bj.
$$

For $w=u$ and $j=i^*$ this is the power balance $v^\top i^*=u^\top I$. For $Bj=0$ it vanishes for every $w$, even when the two states come from different circuits or times. The only common data needed are the incidence matrix and sign convention.

Each network certificate stores a matrix $C$ of $m-n+1$ cycle rows. The verifier checks $BC^\top=0$ and factors $CRC^\top$ with strictly positive pivots. Thus the rows are independent. Since $\operatorname{rank}B=n-1$, they span the entire circulation space. For a concrete second circuit, controlled sources drive cycle $j$ with amplitude $x_j^3+(-1)^j t/(j+2)$ at $x_j=j+1$, $t=2$, starting at $j=0$. Their superposition is paired with the unrelated potential $w_k=(-1)^k(k+1)^2/(k+2)$.

Every other feasible current is $i^*+\delta$ with $B\delta=0$. The cross term is $2\delta^\top Ri^*=2u^\top B\delta=0$. Therefore

$$
\mathcal P(i^*+\delta)-\mathcal P(i^*)=\delta^\top R\delta
=\sum_e r_e\delta_e^2>0\qquad(\delta\ne0).
$$

This proves Thomson's strict minimum for every perturbation. With a tree the circulation space is zero and there is only one feasible current.

## Effective resistance and trees

Below, $b_e$ and $p=e_s-e_t$ have the ground coordinate removed. Set $H=A^{-1}$ and write $R_e=b_e^\top H b_e$ for the effective resistance across edge $e$. Driving one unit from $s$ to $t$ gives voltage drop $p^\top Hp=R_{st}$. Power balance equates this drop with the dissipated energy. The checker computes that energy and verifies every vertex balance for every pair.

Foster's first theorem follows by the trace identity

$$
\sum_e g_e R_e
=\operatorname{tr}\left(H\sum_e g_e b_e b_e^\top\right)
=\operatorname{tr}(HA)=n-1.
$$

Let $D$ be the incidence matrix without the ground row. Cauchy–Binet applied to $DGD^\top$ gives

$$
\det A=\sum_{|S|=n-1}\det(D_S)^2\prod_{e\in S}g_e.
$$

A cycle makes the selected columns dependent. For a tree, expansion at a non-ground leaf repeatedly removes a row and column with factor $\pm1$. Thus the determinant is the weighted spanning-tree sum, and is the tree count for unit weights. Differentiating this sum with respect to $g_e$ and multiplying by $g_e$ gives the weight of trees containing $e$. Differentiating the determinant gives the same weight as $(\det A)g_e b_e^\top H b_e$. The checker enumerates edge subsets independently, including parallel edges by index, and compares both totals and individual edge weights. This enumeration is exponential and intended for small graphs.

## Eliminating the centre of a star

For three arms of conductance $h_i=1/r_i$ and no injection at the centre, its voltage is $\sum_i h_i u_i/\sum_i h_i$. Substitution in the terminal currents gives triangle conductances $h_i h_j/\sum_k h_k$. The equivalent resistance of the **branch** between $i$ and $j$ is

$$
r_{ij}=r_i+r_j+\frac{r_i r_j}{r_k},
$$

where $k$ labels the remaining arm. This Schur complement preserves the whole exterior current–voltage relation in any surrounding network. Consequently all exterior pair resistances agree. Triangle entries are ordered $(0,1),(0,2),(1,2)$.

## Increasing an edge resistance

For $r_e\mapsto r_e+\Delta r$ with $\Delta r>0$, let $h=1/r_e-1/(r_e+\Delta r)$. The new grounded matrix is $A'=A-h b_e b_e^\top$. The unit flow using only edge $e$ is feasible between its endpoints, so Thomson gives $R_e\le r_e$ and $1-hR_e>0$. Sherman–Morrison gives

$$
H'=H+\frac{h H b_e b_e^\top H}{1-hR_e},
\qquad
R'_{st}-R_{st}=\frac{h(b_e^\top Hp)^2}{1-hR_e}.
$$

Equality holds exactly when the original unit drive induces zero current in $e$. The checker also applies $A'$ to $H'p$ and checks the updated nodal equations. Conversely, adding a conducting edge cannot increase the minimum power for unit drive because the old flow extended by zero remains feasible. An ideal short imposes equal potentials and can be treated by contraction.

## Wardrop obstruction

Consider unit demand from $s$ to $t$. The directed edges $sa,at,sb,bt,ab$ have delays $f(x),1,1,f(x),0$ at their respective loads. Use either $f(x)=x$ or

$$
f(x)=x+x(x-\tfrac12)(x-1).
$$

The cubic has derivative $3(x-1/2)^2+3/4>0$. Both laws have $f(0)=0$, $f(1/2)=1/2$, $f(1)=1$ and $f(1-x)=1-f(x)$. At $1/4$ they differ, giving $1/4$ and $19/64$.

Without $ab$, either unused route would cost 1 against 2 for the sole used route. Both must be used, so equal costs force equal loads and latency $3/2$. With the shortcut write $p,q,z$ for nonnegative flows on $sat,sbt,sabt$, summing to one. Then

$$
C_{sat}-C_{sabt}=1-f(1-p)=f(p),\qquad
C_{sbt}-C_{sabt}=1-f(1-q)=f(q).
$$

Any positive direct flow would pay strictly more than the shortcut route, violating Wardrop's minimum-cost condition. Thus $p=q=0$, $z=1$. All three costs are 2 and the relative increase is $1/3$.

For comparison, use resistances $1,2,2,1$ on the original four edges. Two paths of resistance 3 in parallel give $3/2$. Shorting $a$ to $b$ puts two parallel combinations of 1 and 2 in series, giving $4/3$. The traffic equilibrium constrains the costs of used routes. The resistor network minimises a quadratic over all signed flows with prescribed divergence.
