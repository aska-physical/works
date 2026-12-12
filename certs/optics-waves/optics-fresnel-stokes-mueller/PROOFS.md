# Optical identities and obstructions

## Light cone and Jones action

Use $\sigma=(I,Z,X,Y)$ with $Z=\operatorname{diag}(1,-1)$, $X$ the exchange matrix and $Y_{01}=-i$, $Y_{10}=i$, $Y_{00}=Y_{11}=0$. For field $(u,v)$ this sets $S_3=2\operatorname{Im}(\bar u v)$. Define

$$
C(S)=\tfrac12\sum_b S_b\sigma_b
=\tfrac12\begin{pmatrix}
S_0+S_1 & S_2-iS_3\\
S_2+iS_3 & S_0-S_1
\end{pmatrix}.
$$

The two eigenvalues are real. Their sum is $S_0$ and four times their product is
$L(S)=S_0^2-S_1^2-S_2^2-S_3^2$. Thus $C(S)\succeq0$ exactly when $S_0\ge0$ and $L(S)\ge0$. At positive intensity, equality $L=0$ means rank one and full polarization. The origin is dark and has undefined degree of polarization. The data label `partial` covers the entire strict interior, including unpolarized light.

Since $\operatorname{tr}(\sigma_a\sigma_b)=2\delta_{ab}$, expanding $JC(S)J^\dagger$ gives

$$
C(M(J)S)=JC(S)J^\dagger,\qquad
M(J)_{ab}=\tfrac12\operatorname{tr}(\sigma_a J\sigma_b J^\dagger).
$$

Congruence preserves positivity. Taking determinants gives $L(M(J)S)=|\det J|^2 L(S)$, including singular $J$. Applying two congruences and using injectivity of $C$ proves $M(J_2J_1)=M(J_2)M(J_1)$. The verifier also checks $M^\top\eta M=|\det J|^2\eta$ with $\eta=\operatorname{diag}(1,-1,-1,-1)$.

For an independent reconstruction, let $h,v,d,q$ denote the output Stokes vectors from fields $(1,0),(0,1),(1,1),(1,i)$. Their input Stokes vectors are $(1,\pm1,0,0)$, $(2,0,2,0)$ and $(2,0,0,2)$. Hence the columns of $M$ are $(h+v)/2,(h-v)/2,(d-h-v)/2,(q-h-v)/2$.

## Coherency, purity and physical realizability

Use the [coherency criterion](https://arxiv.org/abs/2109.06877) in the following row-vectorization convention, with the overbar denoting entrywise conjugation.

$$
H(M)=\tfrac14\sum_{a,b}M_{ab}\,\sigma_a\otimes\overline{\sigma_b}.
$$

Let $\Phi$ be the complex-linear map with $\Phi(\sigma_b)=\sum_a M_{ab}\sigma_a$. Expanding a matrix unit gives $E_{jl}=\tfrac12\sum_b(\sigma_b)_{lj}\sigma_b$. Consequently $H_{ij,kl}=\Phi(E_{jl})_{ik}/2$. For one Jones element this equals $J_{ij}\overline{J_{kl}}/2$. Thus $H$ is a positive outer product of rank at most one. Any positive weighted sum is positive semidefinite. Conversely a spectral decomposition of positive $H$ gives a sum of Jones maps over the complex numbers by reshaping its scaled eigenvectors. This test concerns realizability as an ensemble. Passivity imposes additional constraints.

Orthogonality gives $\operatorname{tr}H=M_{00}$ and $4\operatorname{tr}(H^2)=\sum_{ab}M_{ab}^2$. For eigenvalues $\lambda_j$ of $H$, the [Gil–Bernabeu purity criterion](https://doi.org/10.1080/713821732) follows from

$$
D(M)=4M_{00}^2-\operatorname{tr}(M^\top M)
=8\sum_{j<k}\lambda_j\lambda_k.
$$

Every Jones map has $D=0$. For a positive mixture, $D>0$ exactly when at least two eigenvalues are positive. Mixing proportional Jones vectors alone leaves rank at most one. The four mixtures in the data have defects $3,2,4/9,290800267/321311250$.

For the following diagonal examples $M_{00}=1$ and $D\ge0$. Each indicated principal submatrix of $H$ has negative determinant, ruling out positive semidefiniteness.

| Diagonal of $M$ | $D$ | Indices | Minor | Input $S$ | Output $MS$ |
| --- | ---: | --- | ---: | --- | --- |
| $(1,3/2,0,0)$ | $3/4$ | 1 | $-1/8$ | $(1,1,0,0)$ | $(1,3/2,0,0)$ |
| $(1,0,3/2,0)$ | $3/4$ | 0, 3 | $-5/64$ | $(1,0,1,0)$ | $(1,0,3/2,0)$ |
| $(1,1,1,-1)$ | $0$ | 1, 2 | $-1/4$ | $(1,0,0,1)$ | $(1,0,0,-1)$ |

The first two outputs have $L=-5/4$. The last map transposes $C(S)$, flipping only $S_3$. It preserves $S_0$ and $L$ for every input. This illustrates why a cone test and even equality in the purity formula need a separate coherency check.

## Linear polarizers

For unit axis $a=(c,s)^\top$, write $P_a=aa^\top$. The catalog uses rotations $R=[a,(-s,c)^\top]$ and $P_a+t(I-P_a)$ with $t=0,-1,i,1/2$ for a polarizer, half-wave plate, quarter-wave plate and diattenuator. The three axes are $(3,4)/5,(5,12)/13,(4,-3)/5$.

On a horizontal field with intensity $I_0$, the transmitted amplitude along $a$ is $c$ times the incident amplitude. This gives Malus's law $I=I_0c^2$. For unpolarized input $C=I_0 I/2$, the first polarizer transmits $I_0/2$. The 45° projector has every entry $1/2$, so no irrational axis component is needed. Each of the next two projections halves the intensity, giving $I_0/8$. Without the intermediate projection $P_{90}P_0=0$.

## Lossless interfaces

Take positive real refractive indices of nonmagnetic media, $s_i=\sin\theta_i$, $c_i=\cos\theta_i>0$, and similarly $s_t,c_t$ on the transmitted side. Use $s_i\ge0$, Snell's law $n_1s_i=n_2s_t$ and $s_j^2+c_j^2=1$. Choose $c_t\ge0$ for propagation and $\operatorname{Im} c_t>0$ for decay. The [Fresnel boundary conditions](https://interactivetextbooks.tudelft.nl/tn2421/content/Chap1_Basics/Basics_2022_01Clean.html) in the chosen reflected p basis read

$$
t_s=1+r_s,\quad n_2c_t t_s=n_1c_i(1-r_s),\qquad
n_2t_p=n_1(1+r_p),\quad c_t t_p=c_i(1-r_p).
$$

Set $(a_s,b_s)=(n_1c_i,n_2c_t)$ and $(a_p,b_p)=(n_2c_i,n_1c_t)$. Solving gives $r=(a-b)/(a+b)$ and $t=2n_1c_i/(a+b)$ in each polarization. Reflected power is $R=|r|^2$ and transmitted normal flux is $T=n_2\operatorname{Re}(c_t)|t|^2/(n_1c_i)$. The denominator is nonzero since $a>0$ and $\operatorname{Re}b\ge0$. Both residuals vanish by

$$
|a+b|^2-|a-b|^2=4a\operatorname{Re}b=4n_1n_2c_i\operatorname{Re}c_t.
$$

At normal incidence from $1$ to $3/2$ both powers are $R=1/25$ and $T=24/25$. The sign difference of $r_s$ and $r_p$ reflects the basis choice.

### Brewster incidence

For distinct indices and propagating rays $r_p=0$ exactly when $n_1c_t=n_2c_i$. With $k=n_1/n_2$, this gives $c_i=kc_t$ while Snell gives $s_t=ks_i$. Subtracting the two unit-circle equations gives $(1-k^2)(s_i^2-c_t^2)=0$. Thus $s_i=c_t$ and $c_i=s_t$, which also imply the original equality by Snell. The angles are complementary and $\tan\theta_i=n_2/n_1$. We obtain

$$
R_p=0,\qquad T_p=1,\qquad
R_s=\left(\frac{n_1^2-n_2^2}{n_1^2+n_2^2}\right)^2>0.
$$

For $n_1=4/3,n_2=1$ the incident and transmitted sine-cosine pairs are $(3/5,4/5)$ and $(4/5,3/5)$, giving $R_s=49/625$. Equal indices give zero reflection at every angle, so the distinct-index assumption matters.

### Critical incidence and total internal reflection

The sign of $c_t^2=(n_2^2-n_1^2s_i^2)/n_2^2$ decides whether a real refracted ray exists. Equality gives a grazing transmitted direction and zero normal flux. Strict negativity requires $n_1>n_2$ and gives $c_t=i\gamma$ with $\gamma>0$. In either polarization $b=i\beta$ for $\beta>0$. The quotient $(a-i\beta)/(a+i\beta)$ is unimodular with imaginary part $-2a\beta/(a^2+\beta^2)<0$. The two ratios $\beta/a$ differ for distinct indices, giving a relative phase shift.

For rational inputs, Gaussian-rational amplitudes require a rational $\gamma$. The corpus sets $s_t=1/v$ and $\gamma=u/v$ for positive rationals $u,v$ satisfying $u^2+v^2=1$. For example $n_1=25/12,n_2=1,(s_i,c_i)=(3/5,4/5)$ gives $c_t=3i/4$ and

$$
r_s=(319-360i)/481,\qquad r_p=(-11529-16000i)/19721.
$$

For general rational inputs the unit-power proof still applies. For instance, $n_1=3/2,n_2=1,s_i=4/5$ gives $\gamma=\sqrt{11}/5$, outside the rational subset.

## Rounding witnesses

A Jones rotation through $(c,s)$ rotates $(S_1,S_2)$ using $(c^2-s^2,2cs)$ and fixes $S_0,S_3$. The two squared coefficients sum to one. Each witness starts at $(1,q,0,0)$, where $q=1$ or $1-2^{-p}$ for precision $p=24$ or $53$. Its exact margin stays $1-q^2$ through every prefix.

Each real coefficient is rounded once. Every multiplication and addition is then separately rounded to nearest with ties to even. The generator uses native binary64 and binary32 packing. The verifier instead computes the quotient and remainder in units of $2^{\lfloor\log_2 |x|\rfloor+1-p}$ for each nonzero intermediate. It separately composes integer-scaled Mueller matrices with unbounded integers. The C replay disables floating-point contraction.

For $p=24$ and $q=1-2^{-24}$ the axes are $(20,21)/29,(7,24)/25,(5,12)/13$. The exact margin is $33554431/281474976710656$. The rounded final pair is $(8101475/8388608,8703885/33554432)$. Even its exact squared norm exceeds one. The computed squared degree of polarization is $1+2^{-23}$, giving a negative radicand. Both binary64 examples give $1+2^{-52}$. The native square roots return NaN in all four cases.

## Integer kernels

Clear each matrix or state denominator separately using a positive least common multiple. Composition scales by the product of the matrix scales, and the output also includes the state scale. Margins and defects scale by the squares of their respective scales. All signs and zeros survive.

Let $a,b,s$ be the maximum absolute entries of $A,B,S$, each raised to at least one. The native input guard enforces $a\cdot b\cdot s\le 2^{26}$ by successive integer division. Each entry of $AS$ or $BA$ has magnitude at most $2^{28}$ and each entry of $B(AS)$ at most $2^{30}$. All factors therefore fit signed 32 bits. The AVX2 and AVX-512F kernels use signed widening multiplication into 64-bit lanes. They require no AVX-512DQ instructions.

Four final squares sum to at most $2^{62}$ and sixteen matrix squares sum to at most $2^{60}$. The term $4(BA)_{00}^2$ is at most $2^{58}$. Every sum, difference and product fits signed 64 bits. The full rational corpus is checked before restricting the native fixtures to this domain.
