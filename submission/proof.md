# Adaptive biases give a 0.02225-bit erasure allowance

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

## Result

Consider [PC-90437](https://github.com/OpenRSI-Foundation/physics-commons/issues/3561), [Hirche and Reeb, Conjecture VII.2](https://arxiv.org/abs/1706.09752v2). For two independent uniform binary inputs with arbitrary finite-dimensional quantum side information, let $A,B$ denote the channels and $C$ the channel of their parity. Write $I_J$ for the Holevo information of $J$ in bits, $s_J=1-I_J$. We prove
$$
 I_C\ge I_A I_B-\frac{89}{1000}\min\{I_A I_B,s_A s_B\}.             \tag{1}
$$
Consequently
$$
 s_C\le s_A+s_B-s_A s_B+\frac{89}{4000}.
$$
Indeed the minimum of the two products is at most their geometric mean, at most $1/4$. At $s_A=s_B=1/2$ the upper bound is $0.77225$. This bounds the possible deficit. We do not know if any positive deficit occurs.

[Submission 4176](https://github.com/OpenRSI-Foundation/physics-commons/issues/4176) gave an allowance of $0.03$ bit using normalized Hessian responses. [Submission 4853](https://github.com/OpenRSI-Foundation/physics-commons/issues/4853) proved an unequal-bias response inequality and used its equal-bias special case for an allowance of $0.027$. We use the unequal version adaptively. A scalar bound for each input keeps its ratio of the zero-bias Hessian to the information. For each pair of ratios we can then choose one of four factorizations of the same output bias. The certificate below is for these ratios, after integrating the individual spectral laws.

## Response facts

We recall and justify the ingredients from [4176, Sections 2–4](https://github.com/DTitovAI/physics-commons-research/blob/3a55dd179dc27199b9f6cdbb6f55786035984211/pc-90437-parity/proof.md) and [4853, Sections 1–2](https://github.com/QingyunQian/OpenProblemHunter/blob/b5f4a1e6ad9c8f1fe0b8c032e7e33d4cde31469d/problems/PC-090437-bias/README.md). Use signals $S\pm D$ and $T\pm E$ so $C$ has signals $S\otimes T\pm D\otimes E$. Restrict to the supports of the averages. Positivity implies both signals vanish on the kernel of their average. For $P>0$, Hermitian $D$ and $0\le z\le1$ set
$$
 L_z(P)Y=\tfrac12((1+z)PY+(1-z)YP),\qquad
 g_z(P,D)=\langle D,L_z(P)^{-1}D\rangle_{\rm HS}.
$$
Define for $0\le t<1$
$$
 f_A(t,z)=\frac{1-t^2}{2}\sum_{\epsilon=\pm1}g_z(S+\epsilon tD,D),
 \qquad F_A(t)=\int_0^1 f_A(t,z)\,dz
$$
and similarly for $B,C$. The two facts we need are
$$
 \begin{aligned}
 F_A(t)&=\mathbb E\frac{a(1-t^2)}{1-at^2},\qquad
 I_A=\mathbb E[a h(a)],\\
 h(a)&=\sum_{j\ge0}\frac{a^j}{(2j+1)(2j+2)\ln 2},\\
 F_C(uv)&\ge F_A(u) F_B(v) \qquad (0\le u,v<1).
 \end{aligned}                                                        \tag{2}
$$
Each channel has its own probability law on $0\le a\le1$ in the first line.

For the first fact set $L=L_z(S)$, $X=L^{-1/2}L_z(D)L^{-1/2}$, $e=L^{1/2}I$. Then $X$ is a Hermitian contraction, $e$ is unit and $Xe=L^{-1/2}D$. Average the two resolvents $(I\pm tX)^{-1}$ and use the spectral law of $X^2$ in $e$, mixed uniformly over $z$. This proves the response formula. In an eigenbasis of $P$, writing $p=(p_i+p_j)/2$ and $r=(p_i-p_j)/(p_i+p_j)$, the paired coefficient of $|D_{ij}|^2$ in $g_z$ after averaging the two orientations is $1/[p(1-z^2 r^2)]$. In particular $f_A$ is nondecreasing in $z$. Integration gives the divided difference of $\log$ with the continuous value at equal eigenvalues, so the integral of $g_z$ is the Hessian of $\operatorname{Tr}P\log P$ in the indicated direction. Integrating twice symmetrically gives
$$
 I_A=\frac{1}{\ln 2}\int_0^1\frac{F_A(t)}{1+t}\,dt.
$$
For singular endpoints, integrate the Hessian with weight $(b-t)_+$ and pass to $b\uparrow1$ by entropy continuity and monotone convergence. Expanding the nonnegative series proves the formula for $h$, including $h(1)=1$.

For the second fact, the joint split identity is
$$
 \int_0^1 g_z(P\otimes Q,D\otimes E)\,dz=
 \int_0^1 g_z(P,D)g_z(Q,E)\,dz.
$$
In the two eigenbases use asymmetries $r,s$ as above. Averaging both orientations and removing the inverse means leaves on the left
$$
 \frac12\left(\frac{\operatorname{atanh}r+\operatorname{atanh}s}{r+s}
 +\frac{\operatorname{atanh}r-\operatorname{atanh}s}{r-s}\right)
 =\int_0^1 \frac{dz}{(1-z^2r^2)(1-z^2s^2)}
$$
by partial fractions, with removable limits.

Normalize $L_z$ of the four products $(S\pm uD)\otimes(T\pm vE)$ by congruence with $L_z(S\otimes T)^{-1/2}$. Write $X,Y,Z$ for the normalized coefficients of $D\otimes T,S\otimes E,D\otimes E$. For each sign product $q=\pm1$, put
$$
 P=(I+qZ)/2,\quad Q=I-P,\quad R=(X+qY)/2,\quad W=(X-qY)/2.
$$
Endpoint positivity gives $-P\preceq R\preceq P$ and $-Q\preceq W\preceq Q$. For the two sign choices of product $q$ the operators are $K\pm J$ where
$$
 K=(1+uv)P+(1-uv)Q,\qquad J=(u+v)R+(u-v)W.
$$
The positive block matrix with both diagonal blocks $P$ and both off-diagonals $R$ can be scaled by $(u+v)/\sqrt{1+uv},\sqrt{1+uv}$ on its two coordinates. Add the analogous $Q,W$ matrix scaled by $(u-v)/\sqrt{1-uv},\sqrt{1-uv}$. Taking the Schur complement of $K$ yields
$$
 K-JK^{-1}J\succeq K-\frac{(u+v)^2P}{1+uv}-\frac{(u-v)^2Q}{1-uv}
 =\frac{(1-u^2)(1-v^2)}{1-u^2 v^2}(I-quvZ).
$$
The inverse of the left side is the mean of the two inverses of $K\pm J$. Invert, average over $q$, undo the congruence and test on $D\otimes E$. Integrating in $z$ and using the joint split identity gives $F_C(uv)\ge\int_0^1 f_A(u,z)f_B(v,z)\,dz$. Positive association of nondecreasing functions gives (2).

## Adaptive scalar step

Write $k_q(a)=(1-q)/(1-qa)$ and fix
$$
 t=77/100,\qquad w=9/16,\qquad v=39/100.
$$
Use the four rows below. The second squared bias in each row is $q'=t^2/q$.
$$
\begin{array}{c|rr}
 100q&1000k&1000l\\\hline
 77&2273&2273\\
 74&1986&2652\\
 71&1752&3211\\
 68&1556&4125
\end{array}
$$
Our elementary one-variable comparisons, certified below, are
$$
 \begin{aligned}
 h(a)&\ge w+v k_{t^2}(a),\\
 k_q(a)&\ge h(a)-k(1-h(a)),\qquad
 k_{q'}(a)\ge h(a)-l(1-h(a)).
 \end{aligned}                                                        \tag{3}
$$
Assume $I_A I_B>0$, as the claimed product lower bound is automatic otherwise. Write
$$
 x=F_A(0)/I_A-1,\qquad y=F_B(0)/I_B-1.
$$
Since $1/(2\ln 2)\le h(a)\le1$, both ratios after subtraction lie in $[0,2/5]$. Interchange the inputs so $x\ge y$. Multiply (3) by $a$ and take expectations with the law for each channel in turn. This gives
$$
 I_C\ge w F_C(0)+v F_C(t),\quad
 F_A(\sqrt q)\ge I_A(1-kx),\quad F_B(\sqrt{q'})\ge I_B(1-ly).
$$
Here $1-kx>0$ in all four rows. Even if the second lower factor is negative, the product of the two lower bounds remains valid by nonnegativity of the responses. Applying (2) at zero and at the selected factorization gives
$$
 \frac{I_C}{I_A I_B}\ge
 w(1+x)(1+y)+v\max_{\rm rows}(1-kx)(1-ly)\ge \frac{911}{1000}.       \tag{4}
$$
The last inequality is a piecewise bilinear comparison certified below. It is important to take the maximum. For example at $x=0.22$, $y=0$, the first row alone gives less than $0.911$ on the right.

For the binary dual channels $A',B'$ and their parity channel $C'$, [Hirche and Reeb, Eqs. (43)–(46)](https://arxiv.org/abs/1706.09752v2) give
$$
 I_{A'}=s_A,\qquad I_{B'}=s_B,\qquad I_C-I_A I_B=I_{C'}-s_A s_B.
$$
This uses uniform inputs and allows nonsymmetric channels. The dual is finite dimensional by purifying each output, appending an orthogonal input label, taking the normalized sum and difference, and tracing out the original output. Apply (4) on both sides of this duality, including the trivial zero-product cases. This proves (1).

## Exact certificate for (3) and (4)

Use $L=0.693147<\ln 2<0.693148=U$, obtained from the first nine terms of $2\operatorname{atanh}(1/3)$ with a geometric tail. Put $c_j=1/[(2j+1)(2j+2)]$. For $0\le a<1$,
$$
 h(a)\ge H(a)=\sum_{j=0}^{39}\frac{c_j}{U}a^j,\qquad
 \frac{1-h(a)}{1-a}\ge G(a)=\sum_{j=0}^{39}
 \left(1-\sum_{i=0}^j\frac{c_i}{L}\right)a^j .
$$
Indeed $h(1)=1$ gives the tail coefficients in the second series before using $L$. Both polynomials have positive coefficients. The first comparison in (3) follows from
$$
 (1-t^2a)(H(a)-w)-v(1-t^2)>0.
$$
For the second, rewrite $1-k_q(a)=q(1-a)/(1-qa)$. It suffices to prove
$$
 (1-qa)G(a)-q/(1+k)>0
$$
and likewise for $q',l$. At $a=1$ the two input comparisons hold with equality.

For each of the 256 equal cells of $[0,1]$ replace the polynomial $H$ or $G$ in the last two displays by its left tangent. This is a lower bound by convexity and the other factor is positive. Each resulting quadratic is concave because the tangent slope is nonnegative. At both endpoints of every cell the first display exceeds $7/10^5$ and all eight input tests exceed $4/10^5$.

For (4) divide each coordinate interval $[0,2/5]$ into 128 intervals of length $1/320$. For each of the 8256 closed boxes on or below the diagonal choose the row with the largest minimum over the four corners. The minimum of these chosen bounds is
$$
 \frac{932883861591}{1024000000000}>\frac{911}{1000}.
$$
A bilinear function on a rectangle is a convex combination of its four corner values. This proves (4) throughout, including the entire diagonal boxes.

The accompanying **verify.py** performs the stated rational calculations and four altered tests. **test.py** independently certifies the univariate comparisons by Bernstein subdivision, covers the entire square with both row orientations by recursive bisection, and tests complex density matrices. The numerical matrix examples are illustrative only.
