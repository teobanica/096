# Random matrix models for free group characters

Run `python3 check.py` with Python 3.8 or later and assertions enabled
(the default). Only the standard library is needed. The three tables
should agree with `output.txt`. The two additional scripts below use the
same Python installation. Only the table of limits uses floating point.

## Groups of order 16

The free generators are u and v. Write the group elements as R^a W^b,
where R has order 8 and conjugation by W inverts R. In Q16 we use W = J
with J^2 = R^4. In D16 we use W = T with T^2 = 1.

The first table gives the mean normalized traces over all ordered pairs
and over each orbit starting at (R^j,W). The program generates each orbit
by swapping, inverting and multiplying the two entries. It independently
enumerates all generating pairs and checks that these are precisely the
union of the orbits. The normalized trace of R^a is cos(a*pi/4), and the
trace of R^a W is zero. Values are stored as two rational coefficients in
the basis (1,sqrt(2)/2).

## Clock and shift matrices

For ranks k from 2 to 5, `check.py` enumerates every choice of the first
two columns p,q of an invertible matrix modulo 4. Equivalently, p and q
reduce to distinct nonzero vectors modulo 2. Each pair has the same number
of completions to an invertible matrix.

The commutator of the first two generators is a scalar matrix with phase
i^omega, where omega is the sum of p_a q_b - p_b q_a over adjacent pairs
(a,b) = (1,2), (3,4), ... up to rank k. The second table counts the
occurrences of 1, i, -1, -i and gives the means of this phase and its
square. The latter corresponds to the commutator of u_1^2 and u_2.

As a separate check, run `python3 clock_orbit.py` and compare the
result with `clock_orbit-output.txt`. This script is adapted from Claude's
independent computation for the referee report. It starts with (D,T) or
(D,T,1) and applies Nielsen moves directly to the images of the free
generators. It visits all 1536 representations in rank 2 and all 172032 in
rank 3, keeping the scalar phase of each matrix. Integer arithmetic gives
the trace sums and rational arithmetic gives the orbit means.

## Primitive powers

At height m, the matrices S_1, S_2, S_3 are independent uniform trace
zero symmetries of size 2m. Put U = S_2 S_1 and V = S_3 S_1. The entry
a_mn is E(tr(U^(2n))) with normalized trace.

The third table integrates the Chebyshev polynomial T_(2n) against
the density sum_{j=0}^{m-1} (2j+1) P_j(t)^2 / (2m) on [-1,1], where P_j
is the Legendre polynomial with P_j(1) = 1. Independently, the script
checks that each moment is minus the integral on [0,1] of G_m(z) G_n(z),
where

    G_m(z) = [P_(m-1)(1-2z^2) - P_m(1-2z^2)] / (2z).

It also checks normalization, the vanishing of the odd moments, symmetry
in m and n, and strict increase and decrease of the absolute moments on
the two sides of the diagonal. It tests 1 <= m,n <= 12 and prints the
first four rows and six columns.

## The positive sum and its diagonals

Run `python3 moments.py` in this directory and compare the result with
`moments.txt`. For 1 <= m,n <= 12, the script imports the Gram integral
from `check.py` and compares it exactly with the following positive sum.
Write b_j = binom(2j,j)/4^j and h_j = j b_j. Then

    -a_mn = sum (i - 1/4) b_(m-i) b_(n-i) h_i^2 / (m n h_(m+i) h_(n+i))

with 1 <= i <= min(m,n). For larger m the script instead builds the
coefficients by the recurrence b_j = b_(j-1) (2j-1)/(2j) and adds the
terms using `math.fsum`. The columns d = 0,1,2 show

    -2 pi sqrt(m(m+d)) a_(m,m+d) - log m.

The last row gives the predicted limits

    gamma + 5 log 2 - 2 - 2 sum_{j=1}^d 1/(2j-1),

where gamma is Euler's constant.

## The tensor flip

The final table in `moments.txt` uses the flip F on two tensor factors
of dimension N. Put x = 1/(N^2-1). For N = 2,4,6 the script multiplies
the identity matrix successively by E(S tensor S) = x (N F - I).
It computes Tr(F E(S tensor S)^ell) / N using the ordinary matrix trace
and checks the values -x, x + 2x^2 and -3x^2 - 4x^3 for ell = 2,3,4
in rational arithmetic.
