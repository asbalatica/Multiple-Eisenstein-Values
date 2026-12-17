# The space of multiple Eisenstein values and its dimension

In [our paper](mev-level-one.pdf), we determine the dimension of the space of
multiple Eisenstein values at level one in every weight and length. For the
span $\mathcal M_{w,r}$ of values of weight at most $w$ and length at most $r$,
we compute the exact dimension of each step $C_j\mathcal M_{w,r}$ of the
coradical filtration over both $\mathbb Q$ and $\overline{\mathbb Q}$.

We obtain the upper bound from [four families of relations](#four-relations).
We combine the shuffle, cocycle and Rogers–Zudilin relations with the
[dual Brunault–Zudilin method](dualBZ.pdf) in arbitrary length. In
particular, we prove several identities of Brown. For the matching lower
bound we use the [period orbit theorem and the comparison theorem](#the-main-results)
from OpenAI’s work on arithmetic tensor geometry.

[Section 21](mev-level-one.pdf#page=117) explains the weight, length and
coradical filtrations and gives dimensions and bases in lengths two through five.

To run the [MultiEisenstein examples](#the-sagemath-package-multieisenstein)
below, start `sage` in [`sage/`](sage). At the Sage prompt, enter
[`load("examples.sage")`](sage/examples.sage) for more examples.

## Definition and conventions

For even $k\ge4$, let $\mathbb G_k(\tau)=-B_k/(2k)+\sum_{n\ge1}\sigma_{k-1}(n)e^{2\pi i n\tau}$.
For a word $I=((k_1,s_1),\ldots,(k_r,s_r))$ with integers $1\le s_j<k_j$,
define the multiple Eisenstein value of weight $w=\sum_j k_j$ and length $r$ by

$$
\Lambda(I)=\Lambda(k_1,\ldots,k_r;s_1,\ldots,s_r)
=\int_{0\lt t_1\lt\cdots\lt t_r\lt\infty}^{*}
\prod_{j=1}^r\mathbb G_{k_j}(it_j)t_j^{s_j-1}\thinspace dt_j.
$$

The star denotes tangential regularisation at both cusps.
Set $\Lambda(\varnothing)=1$ and $P(I)=i^{\sum_j s_j}\Lambda(I)$.

For $F=\mathbb Q$ or $\overline{\mathbb Q}$, let $M_{w,r}$ be the $F$-span
of values of exact weight $w$ and length $r$. Write

$$
\mathcal M_{w,r}=\sum_{a\le w,\thinspace b\le r}M_{a,b},
\qquad Q_{w,r}=\frac{\mathcal M_{w,r}}{\mathcal M_{w-1,r}+\mathcal M_{w,r-1}}.
$$

Quotienting $Q_{w,r}$ by products of two nonempty words gives $Q_{w,r}^{\mathrm{ind}}$.

The three filtrations are by total modular weight, length and coradical degree.
Write $C_j M$ for the subspace of coradical degree at most $j$,
with $C_{-1}M=0$.

## The main results

The proof of the lower bound uses the
[period orbit bound (Theorem 7.3)](https://github.com/openai/math/blob/main/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/paper.pdf)
and [comparison of monodromy and Mumford–Tate groups (Theorem 15.3)](https://github.com/openai/math/blob/main/preprints/Effective-Zilber-Pink-for-mixed-Shimura-varieties-December-11-2026/paper.pdf).
The explicit counts also use the path construction and $2$-adic density in
[§§3–4 of *Algebraic independence of odd zeta values*](https://github.com/openai/math/blob/main/preprints/Algebraic-independence-of-odd-zeta-values-December-11-2026/paper.pdf).
All three preprints are available at [openai/math](https://github.com/openai/math).

For $n,r\ge2$, [Theorem 1.1](mev-level-one.pdf#page=3) gives
$C_r\mathcal M_{2n,r}=\mathcal M_{2n,r}$ and

$$
\begin{aligned}
\dim_F\frac{C_r\mathcal M_{2n,r}}{C_{r-1}\mathcal M_{2n,r}}
&=\binom{n-r}{r},\\
\dim_F C_1\mathcal M_{2n,r}
&=\dim_F C_1\mathcal M_{2n,2}
=n+2\sum_{j=1}^n a_{2j},
\end{aligned}
$$

where $a_w=\sum_{12\le d\le w-2}\dim S_d(\mathrm{SL}_2(\mathbb Z))$.
The all-one values $\Lambda(k_1,\ldots,k_r;1^r)$ with $\sum_i k_i\le2n$
give a basis of the top quotient, which vanishes for $n<2r$.

[Corollary 13.8](mev-level-one.pdf#page=57) and [Corollary 13.9](mev-level-one.pdf#page=57)
give the dimensions in every coradical degree. For instance, at weight
bound $18$ and length bound $3$ the filtration is

$$
C_0\mathcal M_{18,3}\subset C_1\mathcal M_{18,3}\subset
C_2\mathcal M_{18,3}\subset C_3\mathcal M_{18,3}=\mathcal M_{18,3}.
$$

The dimensions of these four spaces are $1,17,44,64$. Taking successive
differences gives the dimensions $1,16,27,20$ of the graded pieces.
The [four families of relations](#four-relations) give the
[upper bound](mev-level-one.pdf#page=54). The
[reverse inequality](mev-level-one.pdf#page=54) follows from the period
orbit theorem and the comparison theorem.

In particular, for $n\ge2$, single EVs satisfy $\dim M_{2n,1}=2$, $\dim\mathcal M_{2n,1}=n$
and $\dim Q_{2n,1}=1$. For double EVs with $n\ge4$,

$$
\begin{aligned}
\dim M_{2n,2}&=2n-4+\left\lfloor\frac{n-3}{2}\right\rfloor+2a_{2n},\\
\dim\mathcal M_{2n,2}&=n+\binom{n-2}{2}+2\sum_{j=1}^n a_{2j},\\
\dim Q_{2n,2}&=n-3+2a_{2n},\\
\dim Q_{2n,2}^{\mathrm{ind}}&=\left\lfloor\frac{n-3}{2}\right\rfloor+2a_{2n}.
\end{aligned}
$$

### A basis in every length

[Proposition 18.6](mev-level-one.pdf#page=92) gives the same basis
over both fields. Order the columns $a_I$ of a common matrix by length,
then weight. Within each bidegree put all-one words first and order each
group lexicographically by $(k,s)$.

For $\mathcal M_{W,R}$ use all words in the rectangle, including the empty
word. For $M_{w,r}$ use only that bidegree. In both cases start with an
empty matrix $D$. For $Q_{w,r}$ initialise $D$ with all shorter or lighter columns
in the rectangle. For $Q_{w,r}^{\mathrm{ind}}$ also include shuffle sums
of two nonempty words of total bidegree $(w,r)$.

For candidates $I_1,\ldots,I_N$ set

$$
d_0=\mathrm{rank}\thinspace D,\qquad
d_j=\mathrm{rank}[D,a_{I_1},\ldots,a_{I_j}].
$$

Keep $\Lambda(I_j)$ when $d_j=d_{j-1}+1$. Every omitted column lies in the
preceding span. The dimension theorem gives $d_N-d_0$ as the dimension,
so the selected values form a basis.

By shuffle and reflection, it suffices to test words whose nonincreasing
Lyndon factors each satisfy $2\sum s_i\le\sum k_i$. Single-letter factors
must have $s=1$, with $s=2$ also allowed for $M_{w,r}$. Modulo products,
test only Lyndon words.

### The first four weights in length $r$

Write $k^m$ in an index for $m$ copies of $k$. The [all-one symbol](mev-level-one.pdf#page=21)
separates the ordered tuples

$$
\mathcal U_{r,t}=
\lbrace\Lambda(4+2a_1,\ldots,4+2a_r;1^r)\mid
a_i\in\mathbb Z_{\ge0},\ \sum_i a_i=t\rbrace.
$$

There are $\binom{r+t-1}{t}$ tuples. At $4r$ shuffle gives
$\Lambda(4;1)^r/r!$. At $4r+2$ the single $6$ can occupy any position.

[Theorem 18.7](mev-level-one.pdf#page=93) gives bases of
$Q_{w,r}/C_{r-2}Q_{w,r}$ and their dimensions by coradical degree for $r\ge1$.

| Weight | Representatives | Degree $r$ | Degree $r-1$ |
|---|---|---:|---:|
| $4r$ | $\mathcal U_{r,0}$ | $1$ | $0$ |
| $4r+2$ | $\mathcal U_{r,1}$ | $r$ | $0$ |
| $4r+4$ | $\mathcal U_{r,2}$ | $\binom{r+1}{2}$ | $0$ |
| $4r+6$ | $\mathcal U_{r,3}\cup\mathcal D_r$ | $\binom{r+2}{3}$ | $b_r$ |

The first cuspidal pair comes from $\Delta$ at weight $14$, giving
$14+4(r-2)=4r+6$. For $r\ge2$, start $\mathcal D_r$ with

$$
\Lambda(4^{r-2},6,8;1^{r-1},c),\qquad c=2,3.
$$

For every $3\le l\le r$ also take

$$
\Lambda(4^{r-l},6,8,4^{l-2};1^{r-l},1,c,2^{l-3},a)
$$

for $(a,c)=(1,2),(1,3),(2,2),(1,4)$, adding $(1,1)$ when $l\ge4$.
Grouping by the number of initial $(4,1)$ letters makes the matrix block
triangular. For $l\ge3$ the [normalised diagonal determinant](mev-level-one.pdf#page=96)
is $-\frac{2}{125}(-\frac{96}{625})^{l-3}$. Thus $b_1=0$, $b_2=2$
and $b_r=5r-9$ for $r\ge3$.

These bases span all of $Q_{w,r}$ for $r\le3$, and also for $r=4$ at
weights $16,18$. In length three the dimensions are $1,3,6,16$.
At weight $18$ the basis consists of ten all-one triples and six further values

$$
\begin{aligned}
&\Lambda(4,6,8;1,1,2),\quad\Lambda(4,6,8;1,1,3),\\
&\Lambda(6,8,4;1,2,1),\quad\Lambda(6,8,4;1,3,1),\\
&\Lambda(6,8,4;1,2,2),\quad\Lambda(6,8,4;1,4,1).
\end{aligned}
$$

In general, continue the rank test until the list has $\dim Q_{w,r}$ values.
This adds $\dim C_{r-2}Q_{w,r}$ values. At $4r$ and $4r+2$ the degree
$r-2$ piece vanishes for $r\ge2$.

For $Q_{w,r}^{\mathrm{ind}}$ modulo $C_{r-2}$ keep the Lyndon all-one
words. At $4r+6$ add $\Lambda(6,8;1,c)$ for $c=2,3$ if $r=2$, and
for $r\ge3$ add

$$
\Lambda(4^{r-2},6,8;a,2^{r-3},1,c)
$$

with the pairs $(a,c)$ for $l=r$. Multiplication by $\Lambda(4;1)$
accounts for $b_{r-1}$ classes. The [bracket tests](mev-level-one.pdf#page=96)
detect the remaining two for $r=2$, four for $r=3$ and five for $r\ge4$.

For $w=4r+2t$ with $0\le t\le3$, `edge_basis(w, r)` returns the
representatives modulo $C_{r-2}$. Set `indecomposable=True` to
divide out products as well.

```text
sage: from mev import Q, edge_basis
sage: bases = [edge_basis(w, 3) for w in (12, 14, 16, 18)]
sage: [len(B) for B in bases]
[1, 3, 6, 16]
sage: len(edge_basis(18, 3, indecomposable=True))
7
sage: Q(18, 3).word_basis() == bases[-1]
True
```

For a basis of the full space in individual words, use `V.word_basis()`
when the comparison data are available. For example, the last six
entries of `Q(18, 3).word_basis()` are the six triples displayed above.

### The subspaces $Z_{w,r}$ and $L_{w,r}$

The elements of $\mathcal M_{w,r}$ that can be written as polynomials
over $F$ in normalised multiple zeta values and single modular $L$-values
form $Z_{w,r}$. Restricting the zeta factors to depth one gives
$L_{w,r}$. Thus $F\subseteq L_{w,r}\subseteq Z_{w,r}\subseteq\mathcal M_{w,r}$.

For a convergent index $\mathbf m$ of weight $|\mathbf m|=\sum_i m_i$,
put $\xi(\mathbf m)=\zeta(\mathbf m)/(2\pi)^{|\mathbf m|}$ and
$\xi(\varnothing)=1$. Let $f$ run through a basis of level-one cusp
forms of weight $d$ with rational Fourier coefficients. For $j\ge0$ put

$$
\xi_f(j)=\frac{(d+j-1)!\thinspace L(f,d+j)}{(2\pi)^{d+2j+1}}.
$$

The normalised even values $\xi(2m)$ are rational for $m\ge1$. Thus
[Definition 19.1](mev-level-one.pdf#page=97) gives

$$
\begin{aligned}
Z_{w,r}&=\mathcal M_{w,r}\cap F[\xi(\mathbf m),\xi_f(j)],\\
L_{w,r}&=\mathcal M_{w,r}\cap F[\xi(q),\xi_f(j)\mid q\ge3\text{ odd}].
\end{aligned}
$$

The dimensions are the same over both fields. For $n\ge2$ we have
$L_{2n,1}=Z_{2n,1}=\mathcal M_{2n,1}$ of dimension $n$. In length two,
[Theorem 19.5](mev-level-one.pdf#page=100) gives

$$
\begin{aligned}
\dim_F L_{2n,2}&=n+\left\lfloor\frac{(n-2)^2}{4}\right\rfloor+\sum_{j=1}^n a_{2j},\\
\dim_F Z_{2n,2}&=n+\binom{n-2}{2}+\sum_{j=1}^n a_{2j}.
\end{aligned}
$$

In arbitrary length [Theorem 19.3](mev-level-one.pdf#page=98) gives

$$
\dim_F L_{2n,r}=[z^ny^r]\frac{1}{(1-z)(1-y)}
\prod_{i\ge2}(1-yz^i)^{-1}
\prod_{i\ge7}(1-y^2z^i)^{-a_{2i}}.
$$

For $X=L,Z$, the coefficient of $y^rt^h$ in the Hilbert polynomial
$H^X_w(y,t)$ is the dimension of the degree $h$ coradical quotient of
$X_{w,r}/(X_{w-1,r}+X_{w,r-1})$. At weight $18$,
[Example 19.7](mev-level-one.pdf#page=102) gives

$$
\begin{aligned}
H^L_{18}(y,t)&=yt+y^2(2t+3t^2)+y^3(t^2+3t^3)+y^4t^4,\\
H^Z_{18}(y,t)&=yt+y^2(2t+6t^2)+y^3(t^2+9t^3)+4y^4t^4.
\end{aligned}
$$

Each entry in the table includes all lower weights and lengths.

| Weight $w$ | $\dim L_{w,2}$ | $\dim Z_{w,2}$ | $\dim L_{w,3}$ | $\dim Z_{w,3}$ |
|---:|---:|---:|---:|---:|
| 8  | 5  | 5  | 5  | 5   |
| 10 | 7  | 8  | 7  | 8   |
| 12 | 10 | 12 | 11 | 13  |
| 14 | 14 | 18 | 16 | 22  |
| 16 | 19 | 25 | 23 | 35  |
| 18 | 25 | 34 | 33 | 54  |
| 20 | 33 | 45 | 47 | 82  |
| 22 | 42 | 58 | 65 | 119 |
| 24 | 53 | 73 | 90 | 168 |

The spaces first differ at weight $10$ and length two. Adjoining
$\xi(3,5)$ to the following basis of $L_{10,2}$ gives a basis of $Z_{10,2}$.

$$
\begin{aligned}
L_{10,2}&=\langle 1,\xi(3),\xi(5),\xi(7),\xi(9),\xi(3)^2,\xi(3)\xi(5)\rangle_F,\\
Z_{10,2}&=L_{10,2}\oplus F\thinspace\xi(3,5).
\end{aligned}
$$

The two orders of the letters $(4,1)$ and $(6,1)$ give

$$
\begin{aligned}
\Lambda(6,4;1,1)&=\frac{12}{5}\xi(3,5)-\frac{503}{145152000},\\
\Lambda(4,6;1,1)&=-12\xi(3)\xi(5)-\frac{12}{5}\xi(3,5)+\frac{503}{145152000}.
\end{aligned}
$$

Each lies in $Z_{10,2}\setminus L_{10,2}$. Their sum is
$\Lambda(4;1)\Lambda(6;1)=-12\xi(3)\xi(5)$ in $L_{10,2}$.

The first modular value is $\xi_\Delta(0)=11!\thinspace L(\Delta,12)/(2\pi)^{13}$,
where $\Delta$ is Ramanujan's cusp form. The
[odd Rogers–Zudilin exchange](mev-level-one.pdf#page=10) gives two
elements of $L_{14,2}$.

$$
\begin{aligned}
\Lambda(4,10;2,5)&=\frac{\xi_\Delta(0)}{540}-\frac{\xi(3)}{71280},\\
\Lambda(6,8;1,2)&=-\frac{\xi_\Delta(0)}{350}-\frac{\xi(5)}{504}+132\xi(11).
\end{aligned}
$$

The [even exchange](mev-level-one.pdf#page=8) and reflection give
two expressions for another period attached to $\Delta$.

$$
c(\Delta;12)=70\Lambda(4,10;3,5)=-70\Lambda(6,8;1,3).
$$

This period accounts for the
[one extra dimension](mev-level-one.pdf#page=119) in
$\mathcal M_{14,2}=Z_{14,2}\oplus F\thinspace c(\Delta;12)$.

With this choice of $c(\Delta;12)$ and the
representatives $\zeta_{a,b}$ in [(3.4)–(3.6)](https://arxiv.org/pdf/1904.00179v1#page=7),
Brown conjectured [three identities in (7.1)–(7.3)](https://arxiv.org/pdf/1904.00179v1#page=18).
We prove them in [Theorem 9.1](mev-level-one.pdf#page=35) using the dual Brunault–Zudilin relations.

$$
\begin{aligned}
\Lambda(4,10;1,1)
  &=\frac{36}{691}c(\Delta;12)-\frac{315}{64\pi^{12}}\zeta_{3,9},\\
\Lambda(4,10;3,1)
  &=\frac{4027}{1317254400}+\frac{c(\Delta;12)}{45}
    -\frac{175}{352\pi^{10}}\zeta_{3,7},\\
\Lambda(6,8;1,1)
  &=-\frac{162}{4837}c(\Delta;12)-\frac{135}{128\pi^{12}}\zeta_{5,7}.
\end{aligned}
$$

In [§7.4](https://arxiv.org/pdf/1904.00179v1#page=19) Brown combines
the first and third identities to eliminate $c(\Delta;12)$.
Expanding the zeta values gives the following element of $Z_{14,2}$.

$$
\begin{aligned}
&9\Lambda(4,10;1,1)+14\Lambda(6,8;1,1)\\
&\qquad=\frac{4309}{86486400}-6720\xi(3,9)
         -181440\xi(3)\xi(9)-100800\xi(5)\xi(7).
\end{aligned}
$$

At weight $18$ the term $y^3t^2$ in both Hilbert polynomials is
represented by $\xi(3)\xi_\Delta(0)$. Shuffling $\Lambda(4;1)$
with $\Lambda(6,8;1,2)$ gives the corresponding identity in $L_{18,3}$.

$$
\begin{aligned}
&\Lambda(4,6,8;1,1,2)+\Lambda(6,4,8;1,1,2)+\Lambda(6,8,4;1,2,1)\\
&\qquad=\frac{\xi(3)\xi_\Delta(0)}{350}
       +\frac{\xi(3)\xi(5)}{504}-132\xi(3)\xi(11).
\end{aligned}
$$

## Four relations

### Shuffle

The [shuffle product](https://arxiv.org/html/2303.15554v2#S2.SS5) sums over
order-preserving interleavings. For two letters the regions $t_1<t_2$ and $t_2<t_1$ give

$$
\Lambda(k_1;s_1)\Lambda(k_2;s_2)
=\Lambda(k_1,k_2;s_1,s_2)+\Lambda(k_2,k_1;s_2,s_1).
$$

Shuffling $(6,4)$ with itself gives $2\Lambda(6,6;4,4)=\Lambda(6;4)^2$.

### Cocycle relations

Let $S\tau=-1/\tau$, $T\tau=\tau+1$ and $U=TS$. For the series $C_g$
of iterated integrals from $g^{-1}\vec 1_\infty$ to the tangential
base point $\vec 1_\infty$, path composition gives
the [cocycle identity](mev-level-one.pdf#page=7)
$C_{gh}=(C_g\vert h)C_h$, where $\vert S$ and $\vert T$ substitute
$(-Y,X)$ and $(X+Y,Y)$ for $(X,Y)$ in each slot.

Since $S^2=U^3=1$ in $\mathrm{PSL}_2(\mathbb Z)$,

$$
(C_S\vert S)C_S=1,\qquad
(C_U\vert U^2)(C_U\vert U)C_U=1,\qquad
C_U=(C_T\vert S)C_S.
$$

The Eisenstein constant terms determine $C_T$ by
[equation (3.4)](mev-level-one.pdf#page=7), leaving equations for $C_S$.
In the first relation $C_S\vert S=C_S^{-1}$, inversion $t\mapsto1/t$
reverses the integration order, replaces $s_j$ by $k_j-s_j$ and contributes
$(-1)^{k_j/2}$ per letter. This gives
[Brown's reflection formula, Theorem 3.1](https://arxiv.org/pdf/1904.00190#page=5).

$$
\Lambda(k_1,\ldots,k_r;s_1,\ldots,s_r)
=(-1)^{w/2}\Lambda(k_r,\ldots,k_1;k_r-s_r,\ldots,k_1-s_1).
$$

At weight $10$, $\Lambda(4,6;2,4)=-\Lambda(6,4;2,2)$.

### Rogers–Zudilin exchange

Put $w=k_1+k_2$ and $m=s_1+s_2$. The
[Rogers–Zudilin method](https://arxiv.org/pdf/1012.3036#page=6) exchanges
the indices in two divisor sums. For even $m$ with $4\le m\le w-4$,
[Proposition 4.2](mev-level-one.pdf#page=8) gives

$$
P(k_1,k_2;s_1,s_2)+P(m,w-m;s_2,k_2-s_2)
=P(k_1;s_1)P(k_2;s_2).
$$

For $(4,8;2,4)$, $m=6$ and the phases are $i^6=-1$ and $i^8=1$, so

$$
\Lambda(4,8;2,4)=\Lambda(4;2)\Lambda(8;4)+\Lambda(6,6;4,4).
$$

By shuffle, $\Lambda(6,6;4,4)=\tfrac12\Lambda(6;4)^2$.

For odd $m$, [Lemma 4.4](mev-level-one.pdf#page=10) evaluates
each double. At fixed $w$, [Theorem 4.1](mev-level-one.pdf#page=8)
identifies their rational span with that of

$$
\begin{aligned}
&\frac{\zeta(a)}{\pi^a} &&(3\le a\le w-3,\ a\text{ odd}),\\
&\frac{\Gamma(d+j)L(f,d+j)}{(2\pi)^{w-1}}
&&(d+2j=w-2,\ j\ge0,\ f\in S_d(\mathbb Q)),
\end{aligned}
$$

where $S_d(\mathbb Q)$ consists of level-one cusp forms with rational Fourier coefficients.

### Dual Brunault–Zudilin

[Brunault and Zudilin, (22)](https://arxiv.org/html/2303.15554v2#S3.SS2)
differentiate a modular integral in an elliptic parameter.
[The dual method](dualBZ.pdf#page=3) differentiates an elliptic integral
in $\tau$.

We illustrate the method at length two. Write $E_k(x)=E^{(k)}_{(0,x)}(\tau)$
and $\beta_s(x)=B_s(x)/s!$, where $B_s(x)$ is the Bernoulli polynomial of
degree $s$. For integers $k_i\ge3$ and $s_i\ge0$, set

$$
\begin{aligned}
\mathrm V(k;s)&=\int_0^1\beta_s(x)E_k(x)\thinspace dx,\\
\mathrm V(k_1,k_2;s_1,s_2)
&=\int_{0\lt x\lt y\lt 1}\beta_{s_1}(x)E_{k_1}(x)\thinspace
  \beta_{s_2}(y)E_{k_2}(y)\thinspace dx\thinspace dy.
\end{aligned}
$$

Using $\partial_\tau E_k(x)=\partial_x E_{k+1}(x)$ and
$\beta_s'=\beta_{s-1}$ for $s\ge1$, we integrate by parts to obtain

$$
\begin{aligned}
\partial_\tau\mathrm V(k_1,k_2;s_1,s_2)
&=-\mathrm V(k_1+1,k_2;s_1-1,s_2)\\
&\quad-\mathrm V(k_1,k_2+1;s_1,s_2-1)\\
&\quad+\beta_{s_2}(1)E_{k_2+1}(1)\mathrm V(k_1;s_1)\\
&\quad-\beta_{s_1}(0)E_{k_1+1}(0)\mathrm V(k_2;s_2)\\
&\quad+\int_0^1\beta_{s_1}(x)\beta_{s_2}(x)
  \bigl(E_{k_1+1}E_{k_2}-E_{k_1}E_{k_2+1}\bigr)(x)\thinspace dx.
\end{aligned}
$$

We omit the term containing $s_i-1$ when $s_i=0$.

[My Lemma 3.2](dualBZ.pdf#page=5) uses the weight $x$ in the first
variable. Since $\beta_0=1$ and $\beta_1(x)=x-\tfrac12$,

$$
\int_{0\lt x\lt y\lt 1}xE_{k_1}(x)E_{k_2}(y)\thinspace dx\thinspace dy
=\mathrm V(k_1,k_2;1,0)+\tfrac12\mathrm V(k_1,k_2;0,0).
$$

In the proof I apply the Borisov–Gunnells relations to the term from $x=y$
and integrate back in $\tau$. Comparing the constant term at $\tau=it$
as $t\to0^+$ with the direct elliptic expansion relates Eisenstein values
to multiple zeta values.

For $(k_1,k_2)=(3,7)$, the correction term vanishes by
[Lemma 3.1](dualBZ.pdf#page=3). [Theorem 3.4](dualBZ.pdf#page=7) proves the formula in
[Brown's Example 8.5](https://arxiv.org/pdf/1904.00179v1#page=22).

$$
\Lambda(4,8;1,1)
=\frac{45}{128\pi^{10}}
\left(\zeta(3)\zeta(7)+\frac{\zeta(3,7)+3\zeta(5)^2}{14}\right)
-\frac{83}{24837120},
$$

where $\zeta(3,7)=\sum_{0<m<n}m^{-3}n^{-7}$.

The dual Brunault–Zudilin method extends to iterated elliptic integrals of
arbitrary length. In [§5 of *The space of multiple Eisenstein values and its dimension*](mev-level-one.pdf#page=12),
[Proposition 5.1](mev-level-one.pdf#page=12) gives the general differentiation
formula and [Theorem 5.2](mev-level-one.pdf#page=14) gives the cusp equation.

For recent work on elliptic multiple zeta values (eMZVs), see the papers by
Cao, Li and Zhou on [linearised Fay relations](https://arxiv.org/abs/2612.04760)
and [length three](https://arxiv.org/abs/2612.21704), as well as
[Katayama’s paper on length three in even weight](https://arxiv.org/abs/2612.21703).
Multiple Eisenstein values (MEVs) are regularised cusp values of eMZVs
(in a generalized sense). I thank François Brunault for drawing my attention to this connection.

## Dimensions through weight 24

| Weight $w$ | $a_w$ | $\dim M_{w,2}$ | $\dim\mathcal M_{w,2}$ | $\dim Q_{w,2}$ | $\dim Q_{w,2}^{\mathrm{ind}}$ | $\dim\mathcal M_{w,3}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 8  | 0 | 4  | 5  | 1  | 0 | 5   |
| 10 | 0 | 7  | 8  | 2  | 1 | 8   |
| 12 | 0 | 9  | 12 | 3  | 1 | 13  |
| 14 | 1 | 14 | 19 | 6  | 4 | 23  |
| 16 | 1 | 16 | 27 | 7  | 4 | 37  |
| 18 | 2 | 21 | 38 | 10 | 7 | 64  |
| 20 | 3 | 25 | 52 | 13 | 9 | 108 |
| 22 | 4 | 30 | 69 | 16 | 12 | 179 |
| 24 | 5 | 34 | 89 | 19 | 14 | 295 |

This loop adds the column $a_w$ to the [calculation in the paper](mev-level-one.pdf#page=120).
The last column uses the ranks of the period polynomial matrices in length three.

```text
sage: from mev import M, calM, Q, Qind, cusp_count
sage: for w in range(8, 26, 2):
....:     d = [V(w, 2).dimension() for V in (M, calM, Q, Qind)]
....:     print(w, cusp_count(w), *d, calM(w, 3).dimension())
```

Write $Z_m=\zeta(m)/(2\pi)^m$ and $Z_{3,5}=\zeta(3,5)/(2\pi)^8$.
Appending $(4,1)$ successively to $((4,2),(4,3))$ gives

$$
\begin{aligned}
\Lambda(4,4;2,3)
  &=\frac{Z_3}{180}-\frac{5Z_5}{24},\\
\Lambda(4,4,4;2,3,1)
  &=\frac{1003}{125411328000}-\frac{Z_3^2}{960},\\
\Lambda(4,4,4,4;2,3,1,1)
  &=\frac{Z_3^3}{2880}+\frac{37Z_3}{3870720000}
    -\frac{13Z_5}{9953280}+\frac{661Z_7}{20736000},\\
\Lambda(4,4,4,4,4;2,3,1,1,1)
  &=-\frac{Z_3^4}{11520}-\frac{Z_3^2}{1161216000}\\
  &\quad+\frac{315Z_3Z_5+313Z_{3,5}}{6220800000}
    +\frac{10277}{7043100180480000000}.
\end{aligned}
$$

After reduction through weight $12$ as in [§9](mev-level-one.pdf#page=35),
apply the shuffle and cocycle relations
to the $3^4$ and $3^5$ words in $\mathbb G_4$. The undetermined coefficients cancel.
The following calls give the four reductions, with `xi(3,5)` denoting $Z_{3,5}$.

```text
sage: from mev import MEV
sage: u = [(4, 2), (4, 3)]
sage: for j in range(4):
....:     print(MEV(u + [(4, 1)]*j).simplify())
```

For weights $22$ and $24$, put $A=(4,1)$ and $B_k=(k,2)$,
where $A^j$ denotes $j$ copies of $A$.
Shuffling $A^3$ with $AB_k$ gives

$$
\begin{aligned}
\sum_{j=1}^4 j\thinspace\Lambda(A^j B_k A^{4-j})
&=\frac{\Lambda(4;1)^3}{6}\thinspace\Lambda(4,k;1,2)\\
&=\frac{Z_3^3}{6}
\begin{cases}
\displaystyle\frac{Z_3}{2240}-\frac{7Z_7}{8}, & k=6,\\
\displaystyle\frac{50Z_9}{3}-\frac{13Z_3}{60480}, & k=8.
\end{cases}
\end{aligned}
$$

The $A$ from $AB_k$ can occupy any of the $j$ positions before $B_k$.
The last equality uses $\Lambda(4;1)=-Z_3$ and the odd Rogers–Zudilin
exchange for $\Lambda(4,k;1,2)$. In Sage, `MEV(4, 1)^3 * MEV(4, k, 1, 2) / 6`
expands the shuffle on the left. Applying `.simplify()` to this product
gives the corresponding expression on the right.

## Declaration

We apologise to our readers for using AI to generate the present draft of
[*The space of multiple Eisenstein values and its dimension*](mev-level-one.pdf).
We recognise that this may make the proofs harder to follow and verify.

In keeping with the recommendations of the
[Leiden Declaration on Artificial Intelligence and Mathematics](https://leidendeclaration.ai/),
we will revise the manuscript ourselves. We will explain our strategies and ideas, the techniques behind the proofs, expand arguments that are too brief and make clear where and how we use each cited result.

Here is my account of the current work.

In Chapter 4 of my PhD thesis, I used the Rogers–Zudilin method to express
certain double $L$-values of Eisenstein series in terms of single $L$-values
of modular forms. At level one, my formula applied only when the two
arguments had opposite parity. This excluded $\Lambda(4,8;1,1)$, since
both arguments are $1$.

I then developed the [dual Brunault–Zudilin method](dualBZ.pdf#page=1).
It enabled me to prove several identities conjectured by Francis Brown,
including his formula for this value in
[Example 8.5](https://arxiv.org/pdf/1904.00179v1#page=22).

With the help of AI, I extended the method to length three. Two triple
Eisenstein values arise in the calculation of the Mahler measure $m_7$.
I used this extension to reduce both to double Eisenstein integrals and
zeta values.

The idea for the [upper bound](mev-level-one.pdf#page=54) came from my conjecture
that every rational linear relation among multiple Eisenstein values at
level one follows from the [four families of relations](#four-relations).
After extending the dual method to arbitrary length, I used all four
families to express the values in terms of a common set of periods.
I then took account of the relations among the periods themselves.

The key to the matching [lower bound](mev-level-one.pdf#page=54) was OpenAI’s
recent breakthrough in
[arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/paper.pdf).
We apply the [period orbit theorem and the comparison theorem](#the-main-results)
to show that the upper bound is sharp.

## Disclosure of AI use

The mathematical idea behind the upper bound and the overall proof strategy
are mine.
AI worked out all the mathematical details, made all the corrections
and wrote the entire draft and all the code. AI also checked the
[dimension table](#dimensions-through-weight-24) through weight $24$
with the SageMath package MultiEisenstein.

In particular, I gave AI the following prompts, lightly edited here
for clarity.

1. Read my note on the dual Brunault–Zudilin method and its generalisation.
   Let MEV denote the space of multiple Eisenstein values. Use the
   [four families of relations](#four-relations) (shuffle, cocycle,
   Rogers–Zudilin and dual Brunault–Zudilin) to obtain an upper bound for
   the dimension of MEV.
2. Interpret the dual Brunault–Zudilin method as an explicit analytic
   form of Hain’s comparison.
3. Use the filtrations by weight, length and coradical degree to compute
   the precise upper bound for the dimension of each filtered piece.
4. Consider a motivic version of MEV analogous to Brown’s space of motivic
   multiple zeta values.
5. Use OpenAI’s recent work on arithmetic tensor geometry to prove lower
   bounds for these dimensions and show that they agree with the upper
   bounds. For each weight, compute the Hilbert polynomial in length and
   coradical degree.

## The SageMath package MultiEisenstein

The [`mev` package](sage/mev) represents
multiple Eisenstein values of level one as words in a shuffle algebra
over $\mathbb Q$. The constructors `MEV` and `MultiEisenstein` agree.
Each pair $(k,s)$ gives the modular weight and Mellin exponent of one letter. We can
recover [Brown’s formula](dualBZ.pdf#page=7) for $\Lambda(4,8;1,1)$ and
evaluate the same integral numerically.

```text
sage: from mev import MultiEisenstein, M, calM, Q, Qind, hilbert_polynomial
sage: x = MultiEisenstein((4, 1), (8, 1))
sage: x.simplify()
-83/24837120 + 360*xi(3)*xi(7) + 180/7*xi(3,7) + 540/7*xi(5)*xi(5)
sage: x.n(digits=20)
2.0757394028658615990e-6
```

Here `xi(3,7)` denotes $\zeta(3,7)/(2\pi)^{10}$, with the same normalisation
for single zeta values. `x.simplify()` uses exact relations. `x.n()`
evaluates the regularised integral directly from the Fourier expansion.

We have also added [code](sage/mev/boisan.py) for numerical evaluation
using the method described in [Chapter 5 of Boisan’s thesis](https://hal.science/tel-05677029v1).
To use it, call `x.n(digits=20, algorithm="boisan")`.

For $a=\Lambda(4;1)$, the two shuffles give $a^2=2\Lambda(4,4;1,1)$.
In $Q_{8,2}$ the sum $a^2+a$ has the same class as $a^2$, since
$a\in\mathcal M_{8,1}$. The reduction records $a$ separately in `d.lower`.

```text
sage: a = MultiEisenstein(4, 1)
sage: d = Q(8, 2).reduction(a*a + a)
sage: d.result, d.lower, d.verify()
(2*Lambda(4,4;1,1), Lambda(4;1), True)
sage: [V(8, 2).dimension() for V in (M, calM, Q, Qind)]
[4, 5, 1, 0]
```

`d.verify()` checks that `d.result + d.lower` represents the original
sum in the chosen period coordinates. The four entries in the last line
give the dimensions of $M_{8,2}$, $\mathcal M_{8,2}$,
$Q_{8,2}$ and $Q_{8,2}^{\mathrm{ind}}$ in the [table](#dimensions-through-weight-24).
At weight $14$ we can also separate the contributions by coradical degree.

```text
sage: Q(14, 2).graded_dimensions()
{1: 2, 2: 4}
sage: hilbert_polynomial('calM', 14)
3*y^3*t^3 + 4*y^2*t^2 + 2*y^2*t + y*t
```

The coefficient of $y^rt^j$ is $\dim\mathrm{gr}^C_j\thinspace Q_{14,r}$.
In length two, the graded pieces of degrees one and two have dimensions
$2$ and $4$, giving $\dim Q_{14,2}=6$. Interpreting the computed ranks
as dimensions of spaces of periods uses the [arithmetic results](#the-main-results)
stated above.

The package raises `ComparisonRequired` when a calculation needs further
comparison data. The [reference manual (PDF)](sage/manual/MultiEisenstein-reference.pdf)
describes the available reductions and shows how to supply a comparison
matrix. To use the [offline HTML manual](sage/manual/html) with separate
Sage and Python tabs, open `sage/manual/html/index.html` in a browser.

## Lean verification

Lean verification will be soon available.

## Suggestions for reading

Start with this README for an overview of the [main results](#the-main-results)
and the ideas behind the proofs. If you are unfamiliar with the
Brunault–Zudilin method, we recommend [this short note](dualBZ.pdf),
which introduces the original method and its dual.

We plan to rewrite [the paper](mev-level-one.pdf) in full. We suggest
waiting for the new version before reading the proofs in detail.
