# PC-13022 development and independent checks

## Scope and comparison

The [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013022/) was open on December 26, 2026. Both issue-number formats, subject searches and the accepted contribution index returned no earlier solution. In [Koval, Section 1.1.4](https://arxiv.org/abs/2403.14448v1) Question 2 follows the definition of the standard map in (1.6). We use the analytic canonical formulation on the problem card. The Gevrey behavior mentioned in the source discussion is a separate question. We have no claim to determine Gevrey rates.

We searched for related work on inverse Birkhoff problems, standard maps, McMillan invariants and divergent normalization. [Pérez-Marco](https://arxiv.org/abs/math/0009028) treats polynomial dependence and generic divergence in a different, direct Hamiltonian setting. The interpolation in this proof uses an elementary real-measure estimate. The base example uses the invariant of [Zolkin et al.](https://arxiv.org/abs/2410.10380v3), the analytic normal form of [Anastassiou, Theorem 3.4](https://arxiv.org/abs/2609.21417v4), and the Jacobi addition and Fourier identities identified in the proof. We make no exhaustive literature claim.

## Revision: partial result (December 27, 2026)

The main result is Theorem 2. Theorem 1 reduces analytic realization to convergence of the normalized formal solution. We do not know how to describe explicitly the pairs that pass that condition, including in general for constant $b$. The odd-period obstruction uses variation of the rotation angle, which a constant irrational angle cannot supply. The example at zero even kick does not settle that case. We revisited Question 2 and checked for subsequent work on inverse normalization and isochronous standard maps; the searches are not exhaustive.

## Checks on the reduction

The odd kick coefficient at each order cancels the resonant residual in the second difference. This alone leaves the first harmonic unspecified. The area constraint fixes its amplitude. Its phase can be fixed analytically by a centralizing rotation, even if the original conjugacy lacked reflection symmetry. The mean area condition suffices because the full Jacobian, once invariant, is radial by the nonresonance of the linear angle. Omitting the canonical normalization could allow an unintended radial change to the angle function.

In the recovery direction, the omitted harmonic is obtained by a single analytic square root. Evaluation on one ray and inversion then recovers a convergent kick. Thus no unknown Taylor series is assumed analytic as an additional hypothesis. For the family argument, interpolation bounds every nonfirst coefficient uniformly on one parameter disk. The square root and the ray inverse therefore give a jointly analytic solution there after shrinking the disk near the origin, sufficient to differentiate at zero. Merely having an unspecified realization at each parameter would not by itself allow this differentiation.

The scale obstruction uses an infinite sequence of nonzero odd-period resonances tending to radius zero. A single resonance could lie outside a local conjugacy domain. On a cycle of even length the antipodal symmetry of the base orbit cancels the forcing after contraction with the tangent mode. The numerical control tests this distinction.

## Independent Cartesian calculation

Use $z=\rho e^{i\phi}$ and an independent variable $w$, equal to $\bar z$ on real points. The physical linear frame is $u=\Re z$, $y=(1-c)\Re z-s\Im z$ and $\lambda=c+is$. The first complex component of the standard map in this frame is
$$
 z\longmapsto\lambda\left(z-\frac{i}{s}\left(q((z+w)/2)-q_1(z+w)/2\right)\right).
$$
For a prescribed **full** kick [forward.py](submission/forward.py) normalizes the map by seeking a complex component $H=z+\cdots$ and its reflected conjugate. The real position is half their sum. The target first component is $\lambda z\exp(iB(zw))$ with $B(0)=0$. At degree $n$, compute the residual of the standard map composed with $H$ minus $H$ composed with the target. For $z^i w^j$ with $i+j=n$ divide by $\lambda^{i-j}-\lambda$ if $i-j\ne1$. At $i=j+1$ divide the residual by $i_{\rm imag}\lambda$ to recover the new coefficient of $B$, where $i_{\rm imag}^2=-1$. Require it to be real.

For that resonant coordinate the imaginary part of the new coefficient of $H$ is set so the first position harmonic is real. The real part is fixed by requiring unit Jacobian in this linear frame. Its coefficient in the $(zw)^j$ determinant term is $2(j+1)$. The program checks **all** determinant coefficients in that degree. This calculation uses two complex Cartesian components and determinant equations in place of the scalar cosine equation and mean area. The comparison uses $B(\rho^2)=b(s\rho^2)-\beta$.

We used $c=3/5,-5/13$ with the positive rational sines. Neither angle can be a rational multiple of $\pi$, since $2c$ would then be a rational algebraic integer. Six McMillan kicks, including two linear ones, were normalized forward and the even coefficients and normal form passed back into the inverse solver. In four further cases the inverse solver started with independent even and angle data, including constant angles. All positions and kick coefficients agree through degree 13. Adding one to the cubic, seventh or thirteenth kick coefficient in the latter four cases changes the predicted corresponding angle coefficient. Sign reversal gives the required symmetry. Two parameter lines with 15 samples apiece verify finite-difference consequences of the degree bounds through order 11. These finite checks do not establish convergence.

## Analytic radial form of the example

As an independent check on the use of [4] in the proof, the quadratic part of the invariant is positive definite. Write the invariant as $X^t M(X)X$ with $M$ symmetric analytic positive definite near the origin, by integrating its Hessian with weight $1-t$ along the segment from zero. The positive square root gives an analytic coordinate in which the invariant equals $R^2$. Choose orientation so that the original area form becomes $J(R,\theta)R\,dR\wedge d\theta$ with $J>0$. With $\bar J$ its angular mean, set $r^2=2\int_0^R\bar J(t)t\,dt$ and $\phi=\theta+H$, where $H$ is the zero-mean angular primitive of $J/\bar J-1$. The mean is analytic in $R^2$. The primitive is analytic in Cartesian coordinates by dividing each nonzero angular Fourier mode by its frequency times the imaginary unit. This bounded multiplier on each homogeneous polynomial preserves convergence on a smaller disk. Thus the radial factor and angle correction give an analytic isochore chart. Invariance of radius and area forces the angle change to be independent of angle. The map is then rotation-equivariant, so its complex component has only terms $z(zw)^j$. Taking a local logarithm gives an analytic real angle function of $r^2$.

## Cycle calculation

At $c=3/5,\mu=0,\kappa=1$, [replay.py](submission/replay.py) uses elliptic integrals to find the amplitude at each chosen rotation number, then iterates the rational recurrence and its linearization. The invariant and periodic closing discrepancies are tested at every chosen sample. The contraction for $E(u)=u^2$ is compared with the derivative of the summed cubic primitive evaluated through Jacobi functions at all shifted angles. The odd periods 13, 19, 27 and 47 give nonzero values, down to magnitude about $4.7\times10^{-61}$. The even controls 20 and 58 cancel to within $10^{-118}$. The proof uses exact Fourier positivity on arbitrarily small resonant circles.

## Further independent check of the odd-period obstruction

For $x(z)=\operatorname{cn}(z,k)$ and $m=k^2$, differentiating $(x')^2=(1-x^2)(1-m+mx^2)$ gives $2m x^3=(2m-1)x-x''$. Thus in the angle coordinate the cubic Fourier coefficient is the coefficient of $x$ multiplied by $(2m-1+(j\pi/(2K))^2)/(2m)$. The periodic sum keeps multiples of the period; the cubic only has odd harmonics. In [fourier.py](submission/fourier.py) we independently compare the differentiated sum through frequency 500 with pointwise derivatives at 185 decimal digits, without iterating the map. The four odd derivatives agree with the previous values to their printed precision (including $-4.7227015605202\times 10^{-61}$ at period 47); the two even sums vanish spectrally. The six numerical discrepancies were below $10^{-185}$. This is a finite diagnostic with no certified truncation bound. The proof uses positivity, not a computed lower bound.
