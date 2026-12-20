# Random matrix models for free group characters

**ChatGPT and Banica** (December 2026)

[Read the paper](096.pdf) (40 pages) | [LaTeX source](096.tex) | [Companion programs](code096/README.md)

## What does the size of a matrix have to do with the power we take?

Choose 3 independent uniform $m$-planes in $\mathbb C^{2m}$. Let $S_i$ act by $1$ on the $i$-th plane and by $-1$ on its orthogonal complement. Put

$$
U=S_2S_1,\qquad V=S_3S_1.
$$

The common factor disappears in $VU^{-1}=S_3S_2$. In fact, the joint law of $(U,V)$ is invariant under every change of free basis of $F_2=\langle u,v\rangle$. We can therefore replace $u$ by any primitive word when computing the mean normalized trace of a power.

Write $a_{mn}=E(\mathrm{tr}(U^{2n}))$, with $\mathrm{tr}(1)=1$. Here are the first few values, computed by [check.py](code096/check.py).

| Matrix size | Power 2 | Power 4 | Power 6 |
| --- | ---: | ---: | ---: |
| 2 | -1/3 | -1/15 | -1/35 |
| 4 | -1/15 | -23/105 | -1/15 |
| 6 | -1/35 | -1/15 | -193/1155 |

For example, the sixth power of a $2$ by $2$ matrix gives the same mean trace as the square of a $6$ by $6$ matrix. [Theorem 7.2](096.pdf#page=22) explains the symmetry $a_{mn}=a_{nm}$ by writing $(-a_{mn})$ as a Gram matrix.

The largest absolute mean in each row occurs when the power equals the matrix size. [Theorem 8.2](096.pdf#page=25) gives its value asymptotically,

$$
-2\pi m a_{mm}=\log m+\gamma+5\log 2-2+o(1).
$$

## Can Haar models approximate every extreme invariant character?

Collins, Magee and Puder asked whether one can approximate every extreme invariant character of a free group by averaging traces over independent Haar elements of compact groups.

For $F_2$, choose the images of the generators uniformly from the 3 pairs of signs $(1,-1),(-1,1),(-1,-1)$. The mean of either sign is $-1/3$. In a Haar model the mean trace of a generator is the proportion of fixed vectors, hence at least zero. [Theorem 3.2](096.pdf#page=14) gives the sharp lower bound $-1/(2^k-1)$ in rank $k$ and identifies the unique character attaining it.

What if the character vanishes on the commutator? Choose a generating pair of the quaternion group of order 16 uniformly at random in its usual representation in $SU_2$. [Theorem 4.2](096.pdf#page=16) gives an extreme invariant character with

$$
\varphi([u,v])=0,\qquad \varphi(u^2)=-\frac23.
$$

Every Haar model satisfies $|\varphi(u^2)|^2\leq\varphi([u,v])$. The same inequality holds under pointwise limits and convex combinations. [Theorem 5.1](096.pdf#page=17) uses clock and shift matrices to answer the commutator question in every rank $k\geq 2$.

## Guide to the paper

| Sections | Results |
| --- | --- |
| [1-2](096.pdf#page=5) | Word measures, the model with 3 symmetries and the failure of the same construction in higher rank. |
| [3-5](096.pdf#page=12) | Finite orbits, the optimal value on a generator and counterexamples to Haar approximation. |
| [6-8](096.pdf#page=18) | Random projections, the Jacobi ensemble and the symmetric doubly stochastic matrix $(-2a_{mn})$. |
| [9-10](096.pdf#page=27) | Bounds for alternating products of powers that are uniform in the exponents. |
| [11-12](096.pdf#page=34) | Separation from the unit circle at fixed matrix size, almost-laws and a question of Popa. |

## Reproducing the calculations

Use Python 3.8 or later. All 3 programs use only the standard library. From the repository root, run

~~~sh
cd code096
python3 -B check.py
python3 -B clock_orbit.py
python3 -B moments.py
~~~

| Program | Calculation | Expected output |
| --- | --- | --- |
| [check.py](code096/check.py) | Generating pairs in groups of order 16, clock and shift counts in ranks 2 to 5, and 144 exact moment comparisons. | [output.txt](code096/output.txt) |
| [clock_orbit.py](code096/clock_orbit.py) | Direct enumeration by Nielsen moves of 1536 representations in rank 2 and 172032 in rank 3. | [clock_orbit-output.txt](code096/clock_orbit-output.txt) |
| [moments.py](code096/moments.py) | A positive sum for the moments, numerical limits along 3 diagonals and exact tensor calculations. | [moments.txt](code096/moments.txt) |

The [program notes](code096/README.md) give the formulas and explain the independent checks.

