---
title: "Generic non-realizability for inverse standard maps: partial result"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-13022"
---

# Partial result and remaining question

We consider [PC-13022](https://openrsi.foundation/openrsi-physics/commons/p/PC-013022/) in its analytic canonical formulation, motivated by Koval [1, Question 2]. Write $u=x-\pi$ and use $q(u)$ for the kick in shifted coordinates. The standard map is
$$
          y'=y+q(u),\qquad u'=u+y'.
$$
The given germs are $E(u)=q_{\rm even}(u)$ with $E(0)=0$, and $b(r^2)$ with $\beta=b(0)\in(0,\pi)$ an irrational multiple of $\pi$. Use $c=\cos\beta$, $s=\sin\beta$ and the convention $dy\wedge du=r\,dr\wedge d\phi$.

This is a **partial result**. We retain the theorem numbers for comparison with the original version. Our main conclusion is an obstruction for each fixed nonconstant angle function.

**Theorem 2 (main result: generic non-realizability).** Fix any **nonconstant** $b$ as above.

* For every $R>0$ the realizable even parts form a meagre set in the real Banach space of $E(u)=\sum_{k\ge1}e_{2k}u^{2k}$ with $\sum |e_{2k}|R^{2k}<\infty$.
* For all but at most countably many $\gamma\in\mathbb R$, the set of $t\in\mathbb R$ for which the input
$$
                          E(u)=t\,u^2/(1-\gamma u^2)                       \tag{2}
$$
is realizable has Lebesgue measure zero and is meagre.

For a class of nonlinear McMillan angle functions we also prove the scale conclusion for every nonzero even direction with same-sign coefficients, including a pure quadratic. Theorem 2 concerns analytic realization, allowing both the unknown kick and the conjugacy to vary. It makes no claim about a particular Gevrey exponent or about divergence of the kick alone. The proof combines polynomial dependence, familiar from generic normal-form divergence arguments [2], with an odd-period obstruction on resonant circles of the prescribed normal form.

**Theorem 1 (reduction to convergence of the normalized formal solution).** The finite recursions below define nonnegative real numbers $D_n(E,b)$ using only the Taylor coefficients of the two inputs through order $n$. The pair is realizable if and only if
$$
                           \limsup_{n\to\infty} D_n(E,b)^{1/(2n)}<\infty.      \tag{1}
$$
Equivalently the pair belongs to the explicitly specified union over positive integers $K$ of the sets cut out by $D_n\le K^{2n}$ for all $n\ge2$. In a realization the odd kick is unique. The growth condition omits **all** the odd kick coefficients and the entire first angular harmonic. Both are recovered analytically if (1) holds.

Condition (1) just asks for geometric bounds on the remaining coefficients of the unique normalized formal solution. It works also for constant $b$, without a Diophantine assumption, but does not identify the input pairs for which this convergence holds. An explicit description of the realizable pairs $(E,b)$, including the general case of constant $b$, remains open. The examples below do not give such a classification.

# Construction of the formal solution

Put $\rho=r/\sqrt{s}$ and $\alpha=b(s\rho^2)$. Write $T(\rho,\phi)=(\rho,\phi+\alpha)$ and use the operator
$$
                \mathcal H U= U\circ T + U\circ T^{-1}-2U .
$$
Use cosine coefficients in the convention $P=\sum_{j\ge0} P_j\cos(j\phi)$ with the constant coefficient unhalved. All the operations below are on finite truncations. Write $q_j$ for the coefficients of powers $u^j$ with no factorials. Set
$$
 U=\sum_{n\ge1}\rho^n U_n(\phi),\qquad
 U_n=\sum_{\substack{0\le j\le n\\j\equiv n\pmod 2}} a_{nj}\cos(j\phi),
 \qquad A_j(\rho)=\sum_n a_{nj}\rho^n .
$$
Start with $U_1=\cos\phi$, $q_1=2c-2$. At step $n\ge2$ let $V=\sum_{m<n}\rho^m U_m$ and compute
$$
 R=[\rho^n]\left\{E(V)+\sum_{\substack{3\le m<n\\m\ {\rm odd}}}q_m V^m
                       +q_1 V-\mathcal H V\right\}.                     \tag{3}
$$
On each cosine the operator $\mathcal H$ uses the multiplier $2(\cos(j\alpha)-1)$.

1. For odd $n$, let
$$
 q_n=-R_1\bigg/\left(2^{1-n}\binom{n}{(n-1)/2}\right),\qquad
 P=R+q_n\cos^n\phi .
$$
For even $n$ use $P=R$.
2. For each allowed $j\ne1$, set
$$
                          a_{nj}=\frac{P_j}{2(\cos(j\beta)-c)} .         \tag{4}
$$
3. For odd $n$, let $V_j(\rho)$ denote the cosine coefficients of $V$ and set
$$
             a_{n1}=-\frac{1}{2s}[\rho^{n+1}]
                          \sum_{j\ge1} j\sin(j\alpha)V_j(\rho)^2 .       \tag{5}
$$
4. The scalar for (1) is
$$
                          D_n=\sum_{j\ne1} a_{nj}^2 .                    \tag{6}
$$

There are no choices of trial germs or free coefficients in these instructions. The divisions in (4) are legitimate by irrationality even for $j=0$.

# Proof of the convergence reduction

## Two scalar identities

Given a conjugacy from $T$ to the map, call its coordinate functions $U,Y$ in the order $u,y$. They necessarily satisfy
$$
           Y=U-U\circ T^{-1},\qquad
           \mathcal H U=q(U).                                         \tag{7}
$$
Conversely these identities give the conjugacy equations by substitution. For a cosine expansion, the area equation implies
$$
                   \sum_{j\ge1}j\sin(j\alpha)A_j^2=s\rho^2.             \tag{8}
$$
Indeed the angular mean of $Y U_\phi$ is half the left side. Differentiating this mean in $\rho$ gives the mean of $Y_\rho U_\phi-Y_\phi U_\rho$, by integration by parts. The required Jacobian is $s\rho$ and the constant at zero vanishes.

Conversely once (7) holds, the pulled-back two-form is invariant by $T$ since the standard map preserves $dy\wedge du$. Its density relative to $dQ\wedge dP$, where $(Q,P)=(r\cos\phi,r\sin\phi)$, depends only on $r^2$. In fact a nonconstant angular mode $k$ would have its coefficient annihilated by $e^{ik\alpha}-1$, a unit in the ring of power series since $e^{ik\beta}\ne1$. Thus the angular mean determines the entire density, even formally. This proves sufficiency of (8).

## Normalization and necessity

Begin with any analytic canonical conjugacy. The first harmonic of $U$ has cosine and sine coefficients $\rho$ times analytic functions of $\rho^2$, with a nonzero leading vector by invertibility. A rotation $\phi\mapsto\phi+\psi(\rho^2)$ depending analytically on the radius squared makes the sine coefficient vanish and the leading cosine coefficient positive. This uses an analytic argument of the nonvanishing vector locally. It commutes with $T$ and is canonical. The linear part of $U$ is now $a\rho\cos\phi$, $a>0$. Equation (7) gives $q_1=2c-2$ and the determinant of the linear part in the prescribed orientation gives $s a^2=s$. Thus $a=1$.

Every degree-$n$ Cartesian homogeneous polynomial restricts on the circle to harmonics of orders at most $n$ and of the same parity. Inductively the right side in (3) is even in angle. At degree $n$ the equation for $U_n$ has multiplier $2(\cos(j\beta)-c)$ on each cosine and sine. The only kernel is the first harmonic, whose sine coefficient has already been normalized to zero. Thus there are no sine terms, the cosine solvability condition gives precisely step 1, and the rest is (4). At odd $n\ge3$ the new first harmonic enters the degree $n+1$ coefficient of (8) only through $2s a_{n1}$. All higher harmonics start at degree at least two. This proves (5). The same reasoning constructs the unique normalized formal solution, since there are no odd powers in (8) and (7) is enforced at every degree. In particular every analytic realization gives the same odd kick, and analyticity after normalization implies (1) by ordinary power series estimates.

## Recovery using only (1)

Under (1) the series of harmonics other than the first converges to an analytic function of $(Q,P)$. Indeed $\rho^n e^{ij\phi}$ equals
$$
      ((Q+iP)/\sqrt{s})^{(n+j)/2}((Q-iP)/\sqrt{s})^{(n-j)/2},
$$
and there are at most $n+1$ coefficients per degree, each exponentially bounded. The sum $\sum_{j\ge2}j\sin(j\alpha) A_j^2$ is analytic in $\rho$ near zero. To see normal convergence, choose $K$ with $|a_{nj}|\le K^n$ for $j\ne1$. On a sufficiently small complex disk $|A_j|\le (K|\rho|)^j/(1-K|\rho|)$ and $|\sin(j\alpha)|\le e^{j|\operatorname{Im}\alpha|}$. This sum is even and starts at order four. Consequently
$$
       A_1=\rho\sqrt{\frac{s-\rho^{-2}\sum_{j\ge2}j\sin(j\alpha) A_j^2}
                                    {\sin\alpha}}
$$
is analytic with the square root equal to one at zero. This is the formal first harmonic by (5). Now $U$ and $Y$ are analytic. The odd kick requires no further convergence test. The one-variable function $p(\rho)=U(\rho,0)$ has derivative one at zero. Thus
$$
                 q(u)=(\mathcal H U)(p^{-1}(u),0)
$$
is analytic, and its Taylor series equals the full formal kick by (7). The even coefficients are the prescribed ones. Analyticity promotes both formal identities to actual identities. The area equation gives a local diffeomorphism in canonical coordinates. This proves Theorem 1.

# Obstruction for a fixed nonconstant angle function

## Polynomial dependence and interpolation

On any real affine line of even kicks every $a_{nj}$ and every odd coefficient $q_n$ is a polynomial in the line parameter of degree at most $n-1$. Indeed the coefficients at order one are fixed. A product of $m$ lower terms of total degree $n$ has parameter degree at most $n-m$. Its multiplier has degree at most $m-1$, including the input even coefficient for $m\ge2$. The linear terms in (3) use only fixed scalar multipliers. The two factors in (5) have total degree at most $n+1$, giving the same $n-1$ bound.

We use an elementary interpolation fact. If polynomials of degree at most $n$ are bounded by $K^n$ on the same bounded measurable real set of positive length, then on each fixed complex disk they are bounded by $C^n$ with $C$ independent of $n$. Indeed for length $a>0$ choose $n+1$ points separated by $a/(3(n+1))$ by successively deleting intervals of twice this length. In increasing order the $j$th Lagrange denominator has modulus at least $(a/(3(n+1)))^n j!(n-j)!$, $0\le j\le n$. Each numerator is bounded by a fixed number to the power $n$. Summation using $\sum 1/(j!(n-j)!)=2^n/n!$ proves the fact.

Hence if a positive-measure set of scales $t$ on a line $tE$ is realizable, some bounded positive-measure subset satisfies (1) with a single bound $D_n\le K^{2n}$ for every $n$. Indeed the sets for integer $K$ are closed by finite-jet dependence, and their union is the realizable set. Interpolation gives uniform exponential bounds on all nonfirst coefficients for complex $|t|\le1$. The reconstruction of Theorem 1, including the inverse function with parameter, gives a jointly analytic family near $t=0$. This conclusion requires no regularity of any initially chosen realizations in $t$.

## Odd-period circles

First suppose the zero even part is realizable. Write the normalized solution at zero as $U^0,q^0$. The kick is odd and
$$
                     U^0(\rho,\phi+\pi)=-U^0(\rho,\phi).
$$
Indeed in the family for $tE$ the transformation $U\mapsto-U(\rho,\phi+\pi)$ and $q(u)\mapsto-q(-u)$ gives the normalized solution for $-tE$, by formal uniqueness. It follows also that every unknown odd kick coefficient is even in $t$.

Since $b$ is analytic and nonconstant, there are radii $\rho_l>0$ tending to zero with $\alpha(\rho_l)=2\pi p_l/n_l$ in lowest terms and $n_l$ odd. This follows from strict monotonicity on a sufficiently small positive interval and density of such rationals. On each sufficiently small circle we can choose $\phi_l$ so that for $0\le j<n_l$ the values
$$
    u_j=U^0(\rho_l,\phi_l+j\alpha),\qquad
    v_j=U^0_\phi(\rho_l,\phi_l+j\alpha)
$$
are nonzero and the $u_j^2$ are pairwise distinct. Each individual zero condition is avoidable by analyticity and the nonzero first harmonic. If two shifted squares were identical as functions of the angle, the two shifts of $U^0$ would be identical or negatives. Comparing their first harmonics would make the shift zero or $\pi$ modulo $2\pi$, impossible at distinct points of an odd cycle.

If a jointly analytic family as above exists, differentiate (7) at $t=0$. The derivative of the unknown odd kick is zero by symmetry. With $W=\partial_t U|_0$ we obtain
$$
               (\mathcal H-(q^0)'(U^0))W=E(U^0).
$$
On each sufficiently small periodic cycle the left-hand operator is a real symmetric matrix. Its kernel contains the vector $(v_j)$ by angular differentiation of (7). Therefore a necessary condition is
$$
                           \sum_j v_j E(u_j)=0                          \tag{9}
$$
on every sufficiently small selected circle.

Take $E(u)=u^2/(1-\gamma u^2)$. On each selected circle the left side in (9) is a **nonzero rational function of $\gamma$**, since each nonzero term has a distinct simple pole. Exclude its finitely many roots and poles for each $l$. Outside this countable exceptional set the analytic family is impossible, so the realizable scales have measure zero. If instead the zero even part was unrealizable, interpolation already rules out positive measure for every $\gamma$. The sets of scales are countable unions of closed sets by (1), so in either case each null set obtained is meagre.

## The space of even parts

For fixed $R$ each growth-bound set $D_n\le K^{2n}$ for all $n$ is closed in the stated Banach space, by finite-jet dependence. If it contained an open ball about $E_0$, choose $\gamma$ outside the exceptional set and with $|\gamma|R^2<1$. Write $E_\gamma=u^2/(1-\gamma u^2)$. All inputs $E_0+tE_\gamma$ for $t$ in some nonempty bounded open interval about zero would lie in the ball. For each such $t$, the affine line $a E_0+t E_\gamma$ remains inside the ball for $a$ near one. Interpolating its coefficients to $a=0$ gives exponential bounds for $tE_\gamma$. This would make an entire interval of scales realizable, a contradiction. This proves Theorem 2.

# Examples

For $b\equiv\beta$ and $E=0$ the linear kick suffices. Nonlinear positive examples come from symmetric McMillan maps [3, equations (1)–(2)]. For real $\mu,\kappa$ put
$$
               q(u)=\frac{2cu-\mu u^2}{1+\mu u+\kappa u^2}-2u .
$$
In consecutive positions $(v,u)=(u-y,u)$ the map sends $(v,u)$ to $(u,2u+q(u)-v)$ and preserves
$$
                v^2+u^2-2cuv+\mu uv(u+v)+\kappa u^2v^2 .
$$
This follows by summing the two roots in $v$ at fixed $u$. The quadratic part is positive definite and the map preserves the canonical area form. Thus it has an analytic canonical radial normal form by [4, Theorem 3.4], applied with the coordinates ordered for $dy\wedge du$. To choose between linear angles $\beta$ and $-\beta$, normalize the first harmonic of $U$ as above. For rotation by $\theta$ the Jacobian of the linear pair $(Y,U)$ forced by (7) has sign $\operatorname{sgn}\sin\theta$, selecting $\theta=\beta$. Taking this map's own $b$ and its even kick gives admissible data. When $\mu=0$, degree three in (7) gives $b'(0)=3c\kappa/(4s^2)$, so even $E=0$ is compatible with some nonconstant $b$.

## A fixed direction with no exceptional choice of shape

There is a stronger conclusion for the angle function $b$ of the last example with $\mu=0$ and $\kappa>0$. This function is nonconstant by the displayed derivative, since irrationality excludes $c=0$. For **any** nonzero even analytic $E$ with $E(0)=0$ and all nonzero coefficients of the same sign, the realizable scales on $tE$ have measure zero and are meagre, even though zero is realizable. This includes $E(u)=u^2$.

To prove this, we identify $U^0$ on each sufficiently small circle. Put $a=U^0(\rho,0)>0$, and choose
$$
  C=\frac{c}{1+\kappa a^2},\quad
  k^2=\frac{\kappa a^2}{(1+\kappa a^2)(1-C^2)},\quad
  \Delta=\int_0^{\arccos C}\frac{d\theta}{\sqrt{1-k^2\sin^2\theta}} .
$$
Here $0<k<1$ for small $\rho>0$. Let $K$ be the same integral up to $\pi/2$. With Jacobi functions of modulus $k$ [5] set
$$
       X(\phi)=a\,\operatorname{cn}(2K\phi/\pi,k),\qquad
       \widetilde\alpha=\pi\Delta/(2K)\in(0,\pi).
$$
Then $\operatorname{cn}(\Delta,k)=C$ and $k^2\operatorname{sn}^2(\Delta,k)=\kappa a^2/(1+\kappa a^2)$. Adding the two Jacobi addition formulas gives
$$
 X(\phi+\widetilde\alpha)+X(\phi-\widetilde\alpha)
                    =\frac{2c X(\phi)}{1+\kappa X(\phi)^2}.
$$
The curve $(X(\phi),X(\phi)-X(\phi-\widetilde\alpha))$ is embedded. Indeed $X$ is even and strictly decreasing from $0$ to $\pi$, and the second entry distinguishes opposite angles other than $0,\pi$. At $\phi=0$ this gives the same initial point as the normalized solution, since by evenness and (7) both have previous position $ca/(1+\kappa a^2)$.

When $\alpha/(2\pi)$ is irrational the common orbit is infinite, so $\widetilde\alpha/(2\pi)$ must be irrational too. The orbit is dense on both curves, making the curves identical. Their angular parametrizations differ by a circle homeomorphism fixing zero and conjugating these rotations. Its degree is $\pm1$, so by lifting and dividing the displacement of the $n$th iterate by $n$ the angles agree up to this sign modulo $2\pi$. Both lie in $(0,\pi)$, forcing equality and then the identity parametrization by density of the common orbit. Continuity extends $U^0=X$ to the rational circles since $\alpha$ is analytic and nonconstant.

By the cosine expansion [5, (22.11.2)], the coefficients of $X$ at all positive odd frequencies are strictly positive, proportional to $p^{j/2}/(1+p^j)$ at frequency $j$ for the elliptic nome $0<p<1$. The other coefficients vanish. Take the sign of $E$ so that its coefficients are nonnegative. Its primitive vanishing at zero has only odd powers with nonnegative coefficients. Composed with $X$, it has a strictly positive Fourier coefficient at every odd $n>0$. Indeed in each odd power use one index $n$ and pairs of indices $1,-1$ in the complex Fourier convolution. The sums converge absolutely for small radii since the absolute Fourier sum of $X$ equals $a$.

Thus summing the composed primitive on any small odd-period circle gives a nonconstant function of the initial angle, as frequency $n$ survives the sum over $n$ points. Its angular derivative is the left side of (9). The linearized equation would require it to vanish for **every** phase on each sufficiently small such circle. This contradiction proves the asserted zero-measure and category conclusions by the same interpolation argument.

# References

1. I. Koval, [Billiard tables with analytic Birkhoff normal form are generically Gevrey divergent](https://arxiv.org/abs/2403.14448v1), Section 1.1.4, Question 2.
2. R. Pérez-Marco, [Convergence or generic divergence of Birkhoff normal form](https://arxiv.org/abs/math/0009028), polynomial parameter dependence and interpolation for Hamiltonian flows.
3. T. Zolkin, S. Nagaitsev, I. Morozov and S. Kladov, [Dynamics of McMillan mappings III. Symmetric map with mixed nonlinearity](https://arxiv.org/abs/2410.10380v3), equations (1)–(2).
4. S. Anastassiou, [On normal forms and first integrals of planar maps at elliptic fixed points](https://arxiv.org/abs/2609.21417v4), Theorem 3.4.
5. NIST Digital Library of Mathematical Functions, [Jacobi amplitude and functions](https://dlmf.nist.gov/22.16), [addition formula (22.8.2)](https://dlmf.nist.gov/22.8#E2) and [Fourier series (22.11.2)](https://dlmf.nist.gov/22.11#E2).
