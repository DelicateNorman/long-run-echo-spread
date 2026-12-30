# Timing variance of many acoustic flights

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)

Equal contributions, 50% each

### A question about cumulative arrival times

Let $K\subset\mathbb R^3$ be a compact convex room of nonempty interior with smooth boundary and strictly positive principal curvatures, using the positive sign on the sphere. Sound rays travel at unit speed. Start at a wall point drawn uniformly in surface area. For the first direction draw an inward unit vector $u$ with density $(n\cdot u)/\pi$ per solid angle, where $n$ is the inward unit normal.

At each subsequent collision, independently toss a coin. With probability $p$ use ordinary specular reflection. Otherwise redraw the direction independently from the cosine law at the new point. There is no absorption. Write $L_i$ for successive wall-to-wall lengths and
$$
 \mu=\mathbb E L_i=\frac{4\operatorname{vol}(K)}{\operatorname{area}(\partial K)},
 \qquad
 \Gamma_p(K)=\lim_{N\to\infty}
      \frac{\operatorname{Var}(L_1+\cdots+L_N)}{N\mu^2}.
$$
This is the long-run rate of timing variance per collision, measured in squared mean flight times. It is invariant under similarities.

**Question.** With one in eight reflections specular in probability, is
$$
                         \Gamma_{1/8}(K)\ \ge\ \frac9{56}
$$
for every such room? A proof or a rigorous counterexample would suffice.

### Partial results

We prove that the limit exists for $0\le p<1$ and equals $(1+p)/(8(1-p))$ on every ball. For each fixed room, the ratio to this ball value is nonincreasing with $p$. At $p=1/8$ we obtain a variance criterion excluding part of the shape space. The appendix proves the comparison for all ellipsoids, with equality only for balls.

We also locate the first loss of positivity of the second variation at a sphere. It occurs in spherical harmonic degree two at a probability strictly between $0.169360100743$ and $0.169360100744$. Thus every fixed smooth first-order deformation beyond scaling and translation increases the statistic to second order at $p=1/8$. At $p=1/4$ small nonspherical spheroids already beat the ball for this long-run statistic.

\newpage

## 1. Sampling and summability

Use states $(x,u)$ of outgoing rays. All Hilbert spaces below are real, with square norm integrated under the probability measure consisting of uniform wall area followed by a cosine draw. Three operators act on functions.

* $U$ reverses the chord, moving the state to its other endpoint and pointing back.
* $R$ reflects the tangential part of $u$ at the same endpoint, taking $cn+t$ to $cn-t$.
* $P$ averages over the direction at the current wall point.

The first two act by composition. The kernel for the next endpoint $y$ after a cosine draw at $x$, relative to ordinary area, is
$$
    \frac{[n_x\cdot(y-x)][n_y\cdot(x-y)]}{\pi|x-y|^4}.
$$
This is the cosine density times the solid-angle Jacobian. Symmetry gives invariance under $U$, and invariance under $R$ follows directly. They are self-adjoint involutions and $P$ is an orthogonal projection with $RP=PR=P$. The transition operator is
$$
                T=US,\qquad S=pR+(1-p)P .
$$
The specified law is stationary. Projecting the departure wall along each fixed direction absorbs the cosine factor. The integral of chord length over the projection is volume. Integration over directions gives the stated $\mu$.

### Two diffuse reflections

The kernel above has a uniform strictly positive lower bound. Off the diagonal use strict convexity and compactness. Near it, each normal projection is bounded below by a positive constant times squared distance, by the second fundamental form and compactness. Use a lower bound $\delta>0$ relative to **uniform probability** on the wall.

Two consecutive diffuse choices occur with probability $(1-p)^2$. From any first ray, the second new collision point then has density at least $\delta$ relative to uniform area and the new direction has the cosine law. Thus $T^2$ dominates $(1-p)^2\delta$ times the stationary averaging operator. Subtract this part and renormalize, choosing $\delta$ smaller if necessary. The remainder is stationary Markov and contracts $L^2$ by Jensen.

On the mean-zero space $\|T^2\|\le1-(1-p)^2\delta$. Set $\ell=L/\mu-1$. Its covariances are absolutely summable, so expansion of the variance and summation give
$$
       \Gamma_p=2\langle\ell,(I-T)^{-1}\ell\rangle-\|\ell\|^2 .       \tag{1}
$$
All inverses below are restricted to the indicated mean-zero spaces.

\newpage

## 2. A variational formula on unoriented chords

Set
$$
       \Pi=(I+U)/2,\qquad O=(I-R)/2,\qquad
       \alpha=\frac{1-p}{1+p},\qquad \lambda=\frac{4p}{(1-p)^2}.
$$
Both $\Pi$ and $O$ are orthogonal projections. Write $\mathcal H$ for the mean-zero range of $\Pi$, which includes $\ell$. Define on this space
$$
               M_\lambda=\Pi(I-P+\lambda O)\Pi .
$$
It has a bounded inverse. In fact on mean-zero functions of the wall point $PUP$ has norm at most $1-\delta$ by the one-step cosine kernel. Hence $\|P\Pi\|^2=\|P\Pi P\|\le1-\delta/2$ on mean-zero functions. Thus $M_\lambda\ge(\delta/2)I$ on $\mathcal H$.

Let $x=(I-T)^{-1}\ell$. Since $U\ell=\ell$, $(U-S)x=\ell$. Project onto the two eigenspaces of $U$ to find
$$
             y=(I+S)x\in\mathcal H,\qquad
             \Pi(I-S)x=\ell .
$$
On the wall, the remaining $R$-even space and the $R$-odd space, $S$ has eigenvalues $1,p,-p$. Consequently
$$
      (I-S)(I+S)^{-1}=\alpha(I-P+\lambda O),\qquad
      \alpha M_\lambda y=\ell .
$$
Using $2x=y+(I-S)x$ in (1) now gives
$$
 \boxed{\displaystyle
   \alpha\Gamma_p
    =\langle\ell,M_\lambda^{-1}\ell\rangle
    =\sup_{v\in\mathcal H}
         \{2\langle\ell,v\rangle-\|(I-P)v\|^2-\lambda\|Ov\|^2\}.} \tag{2}
$$
The last equality follows by completing the square. Since $\lambda$ increases with $p$, the normalized rate $\alpha\Gamma_p$ decreases weakly, and it is convex as a function of $\lambda$.

### The sphere

For radius $r$ the chord length is $2rc$ with $c$ distributed as $2c\,dc$ on $[0,1]$. Thus $\|\ell\|^2=1/8$ and $P\ell=O\ell=0$. Formula (2) gives $\alpha\Gamma_p=1/8$. Equivalently the covariances of normalized lengths are $p^j/8$ at lag $j$, since consecutive mirror choices preserve the length. This also checks the normalization against the sum of the covariance series.

\newpage

## 3. Consequences and a second representation

Define three geometric quantities as in the two-flight problem [1],
$$
      f=\|\ell\|^2-1/8,\qquad g=\|P\ell\|^2,\qquad
      d=\tfrac12\|\ell-R\ell\|^2=2\|O\ell\|^2 .
$$
In particular $d$ uses the squared difference for mirror pairing at the same wall point. Testing (2) with $v=\ell$ gives
$$
          \alpha\Gamma_p-1/8\ge f+g-\lambda d/2 .                 \tag{3}
$$
More sharply, optimizing over multiples of $\ell$ gives
$$
          \alpha\Gamma_p\ge
       \frac{(1/8+f)^2}{1/8+f-g+\lambda d/2} .
$$
Here $\|\ell\|>0$ since arbitrarily short grazing chords occur with positive probability. In particular $d\le 2(1/8+f)$, so $f\ge \lambda/8$ suffices to attain the ball bound. At $p=1/8$ this criterion is $f\ge4/49$.

The lag-one problem alone gives $(1+p)f+(1-p)g-pd$ for its difference from the ball [1]. It has no terms representing the persistence of geometry across a sequence of wall points.

### Separating specular runs

Write $W=UR$ for the deterministic specular transition, $A=(U-pR)^{-1}=(I-pW)^{-1}U$ and
$$
                K_p=(1-p)PAP
$$
on the wall space. The operator $A$ is self-adjoint. The wall kernel $K_p$ is the geometric mixture of $PW^j UP$ with weights $(1-p)p^j$. It preserves uniform probability and dominates $(1-p)\delta$ times uniform averaging by its first term. Thus $\|K_p\|\le1-(1-p)\delta$ on mean-zero wall functions.

From $(U-S)x=\ell$ in Section 2, we get $x=A\ell+(1-p)APx$ and $Px=(I-K_p)^{-1}PA\ell$. Substitution gives
$$
 \Gamma_p=2\langle\ell,A\ell\rangle-\|\ell\|^2
       +2(1-p)\langle PA\ell,(I-K_p)^{-1}PA\ell\rangle .           \tag{4}
$$
The second contribution is nonnegative and accounts for correlations carried by the point at which a diffuse reflection occurs.

\newpage

## 4. Length differences across specular runs

Put $D=(I-R)\ell$. Then $WD=W\ell-\ell$. Expanding the first two terms of (4) in powers of $W$ and using unitarity gives
$$
 \alpha(2\langle\ell,A\ell\rangle-\|\ell\|^2)
   =\|\ell\|^2-\alpha\sum_{n\ge1}p^n\left\|\sum_{j=1}^n W^j D\right\|^2 .
$$
The coefficient of $\|D\|^2$ in the subtracted sum including $\alpha$ is $p/(1-p^2)$. For $\langle D,W^j D\rangle$ at $j\ge1$ it is twice this times $p^j$, by summing $(n-j)p^n$ for $n>j$. Also
$$
                (1-p)PA\ell=P\ell+\sum_{j\ge1}p^j PW^jD=:b_p .
$$
Thus the exact normalized gap is
$$
\begin{aligned}
 \alpha\Gamma_p-1/8
   &= f-\frac{p}{1-p^2}
          \left(\|D\|^2+2\sum_{j\ge1}p^j\langle D,W^jD\rangle\right)\\
   &\quad+\frac{2}{1+p}\langle b_p,(I-K_p)^{-1}b_p\rangle . 
\end{aligned}\tag{5}
$$

### Why this helps at the sphere

Both $D$ and $P\ell$ vanish on a sphere. Under a smooth change in shape we can use just their first variations in both quadratic terms of (5). In particular there is no need for a uniform derivative bound in the number of reflections of a specular trajectory.

For comparison, at $p=0$ the exact formula is
$$
      \Gamma_0=\|\ell\|^2+2\langle P\ell,(I-PUP)^{-1}P\ell\rangle .
$$
Even a fully diffuse law can retain memory through the wall point. At positive $p$, the size of the specular subtraction depends on the geometry of a whole run. In (5) the parenthesis is nonnegative, as is clear from its original squared-norm representation.

The next sections give the second variation of (5), the threshold and the limits of the comparison.

\newpage

## 5. Moving the wall

Consider a smooth radial deformation of the unit sphere with radius
$$
               1+\epsilon F(x)+O(\epsilon^2),\qquad x\in S^2 .
$$
Use scale invariance to keep the volume fixed, hence $\langle F\rangle=0$. First take a real spherical harmonic $F$ of degree $l\ge1$ with mean square one. Use $c$ for the inward cosine, $e$ for the unit tangent direction of the ray and $r=\sqrt{1-c^2}$. The specular step advances by $\theta=2\arcsin c$ along the oriented great circle
$$
                       x_s=x\cos s+e\sin s .
$$
The two paired endpoints are $x_\theta,x_{-\theta}$. The angle $\theta$ has density $(\sin\theta)/2$ on $(0,\pi)$.

### Geometric variations

We use the following single-flight formulas from [1, Sections 4–7], with the same convention for mean square and Taylor coefficients. Put $H_l=\sum_{i=1}^l 1/i$ and $\Lambda=l(l+1)$. Then
$$
\begin{aligned}
 f&=\epsilon^2 f_l+o(\epsilon^2),
       & f_l&=\tfrac9{16}(\Lambda+2-4H_l),\\
 P\ell&=\epsilon q_l F+O(\epsilon^2),
       & q_l&=\tfrac34(2/(2l+1)-2/3),\\
 D&=\epsilon D_1+O(\epsilon^2),
       & D_1&=\tfrac34\left(\frac{F(x_\theta)-F(x_{-\theta})}{c}
                       -4r\,\partial_e F(x)\right).
\end{aligned}                                                     \tag{6}
$$
For the last formula transport each frame by the small rotation aligning the old and new normals. The length derivative in the positive tangent direction is $(F(x_\theta)-\cos\theta F(x))/c-2r\partial_e F(x)$. Subtracting its partner and dividing by $4/3$ gives (6). The derivative follows by projecting the moving endpoint onto its old radial normal. Averaging it uses the latitude average $P_l(\cos\theta)F(x)$ with $P_l(1)=1$ and $\int_0^1P_l(1-2c^2)\,dc=1/(2l+1)$.

The derivatives are bounded up to grazing. Subtract the starting value of a smooth defining function from its value along the ray and divide by the ray distance. Near the sphere this divided equation has distance derivative uniformly bounded away from zero by the Hessian integral along the segment. One can choose the defining function equal to $|x|^2-1$ near the origin by a radial cutoff.

\newpage

## 6. Justifying the variation of an infinite series

In the common frame coordinates of Section 5 the wall density varies smoothly and stays uniformly comparable to the spherical one. The cosine density is unchanged. For fixed $p<1$ all inverse bounds used in Section 3 remain uniform under small variations, because the lower bound on the cosine kernel in Section 1 is uniform for a smooth family close to the sphere.

For each fixed number of reflections, the trajectories converge at every nongrazing starting state of the sphere. Indeed such a spherical trajectory remains nongrazing, and each individual intersection is transverse. Thus the divided differences $W^jD/\epsilon$ converge in $L^2$ to the spherical $W^j D_1$ by bounded convergence. The series in (5), after dividing the first quadratic term by $\epsilon^2$ and $b_p$ by $\epsilon$, converge by uniform geometric tails.

For the last quadratic term, $U$ and $R$ in frame coordinates converge strongly to the spherical operators on $L^2$. First argue on continuous functions by bounded convergence, then use density and uniform operator bounds from equivalence of the measures. Hence each fixed power of the wall kernel $K_p$ also converges strongly, using the geometric series for its definition. The inverse on the centered data $b_p/\epsilon$ can be summed with a uniform geometric tail by Section 3. This proves the use of the spherical operators on the first variations in (5), with no differentiation of arbitrarily long trajectories.

### One more single-flight bound

We need an estimate uniform in $l$. From [1, Sections 4 and 7],
$$
 \|D_1\|^2=\frac9{16}(4\Lambda-16+T_l),\qquad
 T_l=2\int_{-1}^1\frac{1-P_l(2x^2-1)}{1-x}\,dx\le16H_l.     \tag{7}
$$
The inequality uses $1-P_l(2x^2-1)\le4(1-P_l(x))$: average the squared endpoint difference via the intervening point of the great circle. Then use $\int_{-1}^1(1-P_l(x))/(1-x)\,dx=2H_l$.

For a smooth sum of harmonics, the same expansion is a continuous quadratic form in the radial velocity $F$. For $f$ this is the second variation in [1]. For the remaining terms it follows directly from (6), the bounded inverses and the convergence argument above. Rotation invariance eliminates cross terms between distinct degrees. Smooth harmonic truncations converge with derivatives, so the degree contributions add with weights equal to their respective mean squares.

\newpage

## 7. Computing the spherical coefficient

On an oriented great circle,
$$
      D_1=\frac34\left(\frac{F(x_\theta)-F(x_{-\theta})}{c}
                              -4r\,\partial_eF(x)\right).
$$
At a fixed angle $\theta$, $W$ is shift forward by $\theta$ with the transported tangent. On frequency $m\in\mathbb Z$ along that circle, the difference operator taking $F$ into $D_1$ has multiplier $\mathrm i h_m$ with
$$
       h_m=\tfrac32\left(\frac{\sin(m\theta)}{c}-2m r\right).
$$

Averaging over uniform oriented frames gives $\mathbb E[F(x_s)F(x_t)]=P_l(\cos(s-t))$ by the spherical harmonic addition formula. Its Fourier weights are read from the Legendre generating function by factoring it into $(1-ze^{\mathrm i\theta})^{-1/2}(1-ze^{-\mathrm i\theta})^{-1/2}$. At $m=2i-l$, $0\le i\le l$, they are
$$
                 v_m=4^{-l}\binom{2i}{i}\binom{2l-2i}{l-i}.
$$
These sum to one. Below $\mathbb E_\theta$ denotes integration against $(\sin\theta)/2$.

### Three sequences

On the sphere define
$$
\begin{aligned}
 C_j&=\langle D_1,W^jD_1\rangle
    =\sum_m v_m\mathbb E_\theta[h_m^2\cos(jm\theta)],\\
 A_j&=\langle F,PW^jD_1\rangle
    =-\sum_m v_m\mathbb E_\theta[h_m\sin(jm\theta)],\\
 B_j&=\langle F,PW^jUF\rangle
    =\sum_m v_m\mathbb E_\theta[\cos((j+1)m\theta)] .
\end{aligned}                                                   \tag{8}
$$
For the last two lines the wall operators send $F$ to multiples of itself by rotation equivariance and irreducibility of the degree-$l$ harmonic space. In the second line the multiplier is $\mathrm i h_m e^{\mathrm i jm\theta}$, fixing the minus sign. In the last line the extra endpoint reversal samples $F$ after one additional step.

With
$$
 C=C_0+2\sum_{j\ge1}p^j C_j,\qquad
 A=q_l+\sum_{j\ge1}p^j A_j,\qquad B=\sum_{j\ge0}p^j B_j ,
$$
equation (5) gives $\alpha\Gamma_p=1/8+\epsilon^2 G_l(p)+o(\epsilon^2)$ with
$$
         G_l(p)=f_l-\frac{p C}{1-p^2}
                 +\frac{2 A^2}{(1+p)(1-(1-p)B)} .              \tag{9}
$$

\newpage

## 8. The first change of sign

The denominator $1-(1-p)B$ is positive by Section 3. Every $G_l$ is real analytic on $0<p<1$, by the series and the bounds
$$
             |C_j|\le C_0,\qquad |A_j|\le\sqrt{C_0},\qquad |B_j|\le1 .
$$
It is nonincreasing by (2), since the value on the unperturbed sphere is constant after normalization. Subtract that constant, divide by $\epsilon^2$ and take the limit. For degree one, $f_l=q_l=0$ and $h_{\pm1}=0$, giving $G_1=0$ throughout.

### Degree two

The exact rational checks of Section 9 prove
$$
                G_2(0.169360100743)>0,\qquad
                G_2(0.169360100744)<0 .
$$
Analyticity and monotonicity imply a unique zero $p_*$ in this interval. The same calculation gives $G_2(1/4)<-2/5$.

### All higher degrees

Work at $p=17/100$. It suffices by monotonicity to show that every $G_l$ for $l\ge3$ is positive here. The program verifies $G_3>1/4$. For $4\le l\le49$ it discards the positive correction in (9) and checks
$$
       f_l-\frac{p}{1-p^2}
           \left(C_0+2pC_1+\frac{2p^2 C_0}{1-p}\right)>1/10 .
$$
For the rest set $t=2p/(1-p)^2<1/2$. Equation (3) or the bound on $C_j$ gives $G_l\ge f_l-t C_0/2$. By (7),
$$
      \frac89 G_l\ \ge\
          (1/2-t)l(l+1)+1+4t-(2+4t)H_l .
$$
This is greater than one at $l=50$. Its forward difference is positive there and increasing afterwards.

### Conclusion for deformations

For every $p<p_*$ a fixed smooth deformation whose first-order term has a nonzero part in degrees at least two strictly increases the rate for sufficiently small nonzero amplitude. For $p>p_*$ an arbitrarily small spheroidal deformation decreases it, since after volume adjustment the first-order radial velocity of stretching one axis is a nonzero degree-two harmonic. At equality the degree-two coefficient vanishes. We do not infer a sign from higher orders at that endpoint.

\newpage

## 9. Exact arithmetic for the threshold

In (8) combine frequencies of opposite sign. For each integer $m\ge1$ use
$$
          h_m=3\sum_{i=0}^{m-1}\cos((i+1/2)\theta)
                     -3m\cos(\theta/2),\qquad h_0=0 .
$$
This is the finite cosine sum for $\sin(m\theta)/(2\sin(\theta/2))$. Products in (8) now reduce to the following two averages, obtained by product-to-sum identities and integration on $[0,\pi]$ against $(\sin\theta)/2$,
$$
 \mathbb E_\theta\cos(k\theta)=
   \begin{cases}0&k\text{ odd},\\ 1/(1-k^2)&k\text{ even},\end{cases}
 \qquad
 \mathbb E_\theta\sin((k+1/2)\theta)
     =\frac{2(-1)^k}{4-(2k+1)^2}\quad(k\in\mathbb Z).
$$
For example, in degree two $C_0=9$, $C_1=-27/5$ and $A_1=-16/35$. In degree three $C_0=24$ and $C_1=-40/7$.

### Series enclosures

For rational $p$ sum through index $N$ exactly. With $\tau=p^{N+1}/(1-p)$ bound the absolute omitted parts of $C,A,B$ by
$$
                 2C_0\tau,\qquad (C_0+1)\tau/2,\qquad \tau .
$$
These follow from the bounds in Section 8. Enclose the square of $A$ using its possible absolute values and verify strict positivity of the denominator lower bound before dividing.

The program **check.py** uses $N=24$ for the two bracket endpoints and $p=17/100$, and $N=32$ at $p=1/4$. Multiplying by $10^{18}$, the two enclosures of $G_2$ at the bracket endpoints lie respectively in $[4660663,4660665]$ and $[-1096699,-1096697]$. The higher-degree inequalities in Section 8 are also tested with rationals.

### Independent diagnostics

The separate program **audit.py** sums the geometric series inside the angular integrals by using $z/(1-pz)$ for $z=e^{\mathrm i m\theta}$. It integrates in $c$ at high precision for degrees two and three. It also compares (2) with direct covariance sums on a finite edge model. These are numerical diagnostics and have no role in the proof.

\includegraphics[width=\linewidth]{threshold.png}

**Degree two.** For visual comparison divide each quadratic term by the corresponding ball statistic and then by $8f_2$. The zero crossings differ even though both experiments start at a stationary wall collision.

\newpage

## 10. How to test a proposed room

Knowledge of the first threshold does not rule out an improvement far from the ball, or through a family of increasingly fine deformations. Here are two other ways to investigate the proposed constant.

### A finite residual bound

Use a trial function $v$ on unoriented chords and put
$$
 \begin{aligned}
   J(v)&=2\langle\ell,v\rangle-\|(I-P)v\|^2-\lambda\|Ov\|^2,\\
   r(v)&=\ell-\Pi(I-P+\lambda O)v.
 \end{aligned}
$$
Mean zero is unnecessary here because adding a constant has no effect. The residual is automatically centered. By (2), completing the square gives
$$
         J(v)\le\alpha\Gamma_p
               \le J(v)+\frac2\delta\|r(v)\|^2 .               \tag{10}
$$
If the room lies in an enclosing tangent ball of radius $R_0$ at every boundary point, one may take
$$
                 \delta=\operatorname{area}(\partial K)/(4\pi R_0^2).
$$
Indeed each inward normal projection in the kernel of Section 1 is then at least squared distance divided by $2R_0$. Such a finite uniform radius exists by the same local curvature and compactness argument as in Section 1.

Thus a rigorous upper bound on the right side of (10) below $1/8$ for a single admissible room at $p=1/8$ would disprove the assertion. All terms involve integrals at one chord and its endpoints, including the local directional averages. A solution can equally use direct covariance sums with rigorous tail bounds.

### One ellipsoid consequence

In our separate two-flight submission [2] we give a computer-assisted bound $d\le(13/3)f$ on all ellipsoids with $f>0$ off the ball. Using that result, the optimized trial in Section 3 suffices for the long-run ball comparison when
$$
               f+8 f^2+g\ge \lambda d/2 .
$$
This holds for every ellipsoid through $p=1/11$. At $p=1/8$ it holds on ellipsoids whenever $f\ge61/1176$, since $\lambda=32/49$. The appendix uses [2] to cover every ellipsoid at one eighth. The existence, monotonicity and second variation results above are independent of that submission.

\newpage

## 11. Related work and scope

1. X. Zhang and Z. Cui, [proposal for Physics Commons PC-90951](https://github.com/OpenRSI-Foundation/physics-commons/issues/8520), [technical note](https://github.com/DelicateNorman/cosine-echo/blob/07a2f7fef3f29df282defb508fbbb62724d43aa1/proof.md), Sections 1–7. We use the single-flight formulas and first variations in Sections 5–6 here. The older question concerns two flights. In that statistic the degree-two variation changes sign at $233/683$. For the long-run statistic treated here the corresponding probability is less than $0.17$.

2. X. Zhang and Z. Cui, [two-flight ellipsoid submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/14422), [pinned proof](https://github.com/DelicateNorman/triaxial-two-flight-bound/blob/21eb33b73c94b28bc621d519b9c7442c5a078139/proof.md). This submission, awaiting review, supplies the mirror estimate used in Section 10 and the appendix. We use its pinned proof directly.

3. T. Hanyu, [arXiv:2609.35145](https://arxiv.org/abs/2609.35145), equations (45)–(46), for the distinction between wall-interval variance and arrival-time variance under an independent renewal approximation. The present model uses the actual Markov sequence of reflections.

4. T. Hanyu, [arXiv:2610.21826](https://arxiv.org/abs/2610.21826), Figure 2 and the discussion on pages 26–27. The numerical study reports serial correlations and excess cumulative timing variance under diffuse reflections. It motivates asking which shape has the smallest rate when a fraction of the reflections are specular.

5. F. Comets, S. Popov, G. M. Schütz and M. Vachkovskaia, [arXiv:math/0612799v4](https://arxiv.org/abs/math/0612799v4), Theorems 2.1 and 2.6. These give background on mixing of the stochastic billiard chain and mean chord length under cosine reflection.

6. T. Chumley and R. Feres, [arXiv:1904.08924v3](https://arxiv.org/abs/1904.08924v3), Theorem 21. This concerns uniform ergodicity in a Maxwell–Smoluchowski reflection model including velocity refreshment. We work with fixed speed and give a direct two-step minorization.

The open comparison is a stationary, collision-count limit. It is separate from an initial propagation delay, a random-time sampling experiment or a reverberation decay law with absorption. The examples and estimates here do not settle it. We found no earlier resolution of this shape comparison in the sources checked.

\newpage

## Appendix A. All ellipsoids

**Theorem.** For every solid ellipsoid and every $0\le p\le1/8$,
$$
                   \Gamma_p\ \ge\ \frac{1+p}{8(1-p)},
$$
strictly unless the room is a ball. We use the mirror bound $d\le(13/3) f$ of [2], a separate submission. The new step is to include a quantity conserved in mirror reflection in the trial space of (2).

### The conserved quantity

By Section 2 it suffices to prove the claim for $p=1/8$. Write the ellipsoid as $x^TAx\le 1$ for positive diagonal $A$ with entries $a_i$. Set $q(u)=\sqrt{u^TAu}$. Use $E$ for uniform probability on the unit sphere, distinguishing it from the collision average $\mathbb E$. Scale the ellipsoid so $Eq=1$. Write $m_j=E q^j$.

Parametrize its wall as $x=A^{-1/2}s$, $|s|=1$. The surface Jacobian is $q(s)/\sqrt{\det A}$, so the density of $s$ relative to $E$ is $Q=q(s)$. The inward normal is $n=-A^{1/2}s/Q$. For a cosine direction $u$, let $c=n\cdot u$ and $X=L/\mu$. Solving the chord equation and using $\mu=4/3$ gives
$$
             w=Xq(u)^2=\tfrac32 c Q .
$$
This is unchanged by reversing the chord and by reversing the tangential direction, so $Uw=w$, $Ow=0$. As $\mathbb E[c\mid s]=2/3$, we have $Pw=Q$.

By the projected disk calculation of [2, Section 1], $u$ has density $q(u)$ relative to $E$, with conditional first and second moments of $X$ equal to $1/q(u)$ and $9/(8q(u)^2)$. Hence
$$
 f=\tfrac98(E q^{-1}-1),\quad
 \mathbb E w=m_2,\quad \mathbb E Xw=9/8,\quad
 \|(I-P)w\|^2=9m_3/8-m_3=m_3/8 .
$$

Put $b=\mathbb E[XQ]$, $V=m_2-1$, $U_0=m_3-m_2$. In (10) take $v=(2\ell+w)/3$. Since $\langle\ell,(I-P)w\rangle=9/8-b$ and $\langle\ell,w\rangle=9/8-m_2$, expansion gives
$$
 72(J(v)-1/8)=64 f-16\lambda d+32g+32(b-1)-49 V-U_0 .
$$

\newpage

## Appendix B. Positive angular moments

Use $E_i h=E[u_i^2 h]$. The cosine integral of $X$ at $s$ gives
$$
 PX=3Q E[(n\cdot u)^2/q(u)^2]
       =\frac3Q\sum_i a_i s_i^2 E_i(q^{-2}),
 \qquad b=3\sum_i a_i E_i(q^{-2})E_i q .
$$
Indeed the integrand $(n\cdot u)^2/q(u)^2$ is even, and the wall average has density $Q$.

Integrate the spherical divergence of $u_i\log q\,\nabla u_i$ to find
$$
 a_i E_i(q^{-2})-1/3=3E_i\log q-E\log q .
$$
Here $\operatorname{div}(u_i\nabla u_i)=1-3u_i^2$, and $u_i\nabla u_i\cdot\nabla\log q=u_i^2(a_i/q^2-1)$. For $i<j$ set $\Delta_{ij}=a_i-a_j$. Integrating a rotation derivative of $u_i u_j h(q)$ gives
$$
 (E_i-E_j)h(q)=\Delta_{ij}\ E[u_i^2u_j^2 h'(q)/q].
$$
Use $u_i\partial_j-u_j\partial_i$, whose integral vanishes by rotation invariance.

Write $I_{ij}=E[u_i^2u_j^2/q]$ and $H_{ij}=E[u_i^2u_j^2/q^2]$. Taking differences in the sums for $b$ and $U_0$ now yields
$$
 b-1=3\sum_{i<j}\Delta_{ij}^2 I_{ij} H_{ij},\quad
 U_0=\tfrac13\sum_{i<j}\Delta_{ij}^2 I_{ij},\quad
 D=\operatorname{Var}_E(q^2)=\tfrac2{45}\sum_{i<j}\Delta_{ij}^2 .
$$
For the first two use $3\sum r_i t_i-(\sum r_i)(\sum t_i)=\sum_{i<j}(r_i-r_j)(t_i-t_j)$. For the third use $E u_i^4=1/5$ and $E u_i^2u_j^2=1/15$.

Assume $D>0$. Cauchy gives $H_{ij}\ge15 I_{ij}^2$. Jensen with weights proportional to $\Delta_{ij}^2$ and the tangent to $x^3$ at $1/2$ give
$$
 b-1\ge45\,\frac{(3U_0)^3}{(45D/2)^2}
   =\frac{12 U_0^3}{5D^2}\ge\tfrac35(3U_0-D).
$$
Drop $32g$ and apply [2] with $\lambda=32/49$. It is sufficient to prove
$$
     \frac{2752}{147} f+\frac{283}5 U_0-\frac{96}5 D-49V>0 .       \tag{A}
$$

\newpage

## Appendix C. A rational certificate

Up to scale and permutation take
$$
 h=\sqrt{1-Y},\qquad Y=\tfrac78 z(u_1^2+r u_2^2),\qquad
 0\le r\le1,\quad 0<z<8/7 .
$$
Thus $q=h/S$ for $S=E h$. Write $J_0=E(1/h)$, $T=E h^3$, $m=E h^2$ and $D_0=\operatorname{Var}_E Y$. Multiplying (A) by $S^4$ gives the target
$$
 C S^5J_0+(49-C)S^4+\tfrac{283}5 T S-\tfrac{528}5 m S^2-\tfrac{96}5 D_0>0,\qquad C=\tfrac{1032}{49}.
$$

### Polynomial bounds for the unit square

For $0\le z,r\le1$ let $M_k=E Y^k$, $A_k=4^{-k}\binom{2k}k M_k$. By the binomial series,
$$
\begin{aligned}
 J_0&\ge J_-=\sum_{k=0}^{20} A_k,\\
 S_+&=1-\sum_{k=1}^{20}\frac{A_k}{2k-1},\quad
 S_+\ge S\ge S_-=S_+-8A_{21}/41,\\
 T&\ge T_-=1-\tfrac32 M_1+
             \sum_{k=2}^{20}\frac{3 A_k}{(2k-1)(2k-3)} .
\end{aligned}
$$
Successive subtracted terms for $S$ have ratio at most $7/8$ whenever nonzero. The program checks $S_->3/5$, and $T_->0$ already follows from $M_1\le7/12$. Use lower polynomials in all positive terms of the target and $S_+$ in its negative term containing $S$, keeping $m=1-M_1$ and $D_0=M_2-M_1^2$ exact. Call the resulting lower bound $R$.

### Remaining axis ratios

At $z=1$ we check $S_-J_->1384/1323$. For fixed $r$, $SJ_0$ is nondecreasing with $z$. Indeed the ratio of two values of $h$ moves away from one or stays equal to one, so its average with its reciprocal is nondecreasing. Average over independent directions. Thus for $1\le z<8/7$ we have $f=(9/8)(SJ_0-1)>61/1176$. Section 10 gives strict comparison by the optimized multiple of $\ell$.

\newpage

## Appendix D. Exact coefficient checks

The moment used in the certificate is
$$
 M_k=\frac{(7z/8)^k}{(2k+1)\binom{2k}k}
      \sum_{j=0}^k \binom{2j}j \binom{2k-2j}{k-j} r^j .
$$
To see this, take the third coordinate uniform on $[-1,1]$ and the azimuth uniform on the full circle. For powers $u_1^{2i} u_2^{2j}$ with $i+j=k$, the polar and angular factors are
$$
 \int_0^1(1-x^2)^k\,dx=\frac{4^k}{(2k+1)\binom{2k}k},\qquad
 \frac1{2\pi}\int_0^{2\pi}\cos^{2i}t\,\sin^{2j}t\,dt
       =\frac{\binom{2i}i\binom{2j}j}{4^k\binom k j}.
$$
These beta integrals give the formula on expanding $Y^k$.

For bidegrees $(d,e)$ let $P$ be the matrix of coefficients of $z^i r^j$ in a polynomial. Define
$$
             B_n(i,k)=\binom i k/\binom n k,\qquad 0\le i,k\le n .
$$
Take $\binom i k=0$ for $k>i$. The entries of $B_d P B_e^T$ bound the polynomial from below by their minimum. Indeed
$$
 t^k=\sum_{i=0}^n B_n(i,k)\binom n i t^i(1-t)^{n-i}
$$
by the binomial theorem. Apply this identity in each variable and use that the product Bernstein weights are nonnegative and sum to one.

The program **ellipsoid.py** uses exact rational arithmetic, checks divisibility of $R$ by $z^2$ and verifies these strict lower bounds for **every** entry.

| Polynomial | Bidegrees | Entries | Lower bound |
|:---|---:|---:|---:|
| $S_-$ | $(21,21)$ | 484 | $3/5$ |
| $S_-J_- -1384/1323$ at $z=1$ | $(0,41)$ | 42 | $1/100$ |
| $R/z^2$ | $(123,125)$ | 15624 | $3/50$ |

Thus (A) holds throughout the inner region off the sphere. Appendix C treats the exterior, and Section 2 gives equality on the sphere. This completes the ellipsoid proof.
