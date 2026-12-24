# Programs
Paper: `../paper/main.pdf`. n = D-2. The proof depends on `certL.cpp` or `coverB.cpp` for D = 8 to 17 and on `allD.cpp` or `second_all/boxes.cpp` for D >= 18; the other files are checks.

| file | what it does | arithmetic |
|---|---|---|
| `certL.cpp`, `run_share.sh` | the inequalities for one n (part A below) | intervals, every result widened |
| `coverB.cpp`, `run_second.sh` | the same statement, written separately (part A) | intervals, hardware rounding |
| `allD.cpp`, `run_all.sh`, `count.sh` | the inequalities for all n >= 15 at once (part B) | intervals, hardware rounding |
| `second_all/` (`boxes.cpp`, `tests.inc`, `coverage.py`, `points.py`, `rules.py`) | the same statement as `allD.cpp`, with an own arithmetic, own subdivision and own test of the tiling, but with the same rearranged W and the same estimate of s/nu; own README | intervals, rounding to nearest with the sign of the exact error |
| `check_identities.py` | the change of variables and the polynomial W | exact rational numbers |
| `check_paper.py` | the other identities of the paper, with a control that must fail | exact rational numbers |
| `check_l3.cpp` | static equation for l = 2, 3, 4: where l = 2 is critical, l = 3 and 4 do not grow | floating point, a control |
| `direct_thresholds.c` | critical charges of l = 2 to 6 for D = 8, 11, 17, table in the paper | floating point, no proof |

`results/` contains the lines printed by the public runs 51627961758 (D = 8 to 17, two programs) and 51625312448 (all D >= 17), of the run 51639300346 (all D >= 17, `second_all`) and the output of `direct_thresholds.c`.
The runs are in the repository arhancanli/quantavane-two-source-de-sitter, branches interval-tests-73 (commit 7ffc872), interval-tests-72 (commit b25e82c) and interval-tests-85 (commit ba72e40). `certL.cpp`, `coverB.cpp`, `allD.cpp`, `check_l3.cpp`, `check_identities.py` and the scripts are the files of these commits, unchanged. Earlier runs on these two branches were made with earlier versions of the programs; some of them left boxes open or failed a test, and they are not used.

Everything at once: the workflow *Certificates*. By hand:
```
python3 check_identities.py; python3 check_paper.py
sh run_share.sh 0 1 6 15        # certL, n = 6 to 15
sh run_second.sh 0 1 6 15       # coverB, n = 6 to 15
export NMIN=15; sh run_all.sh 1 0 8    # allD, chart 1, share 0 of 8; the 13 shares are listed in count.sh
c++ -std=c++11 -O2 -o check_l3 check_l3.cpp && ./check_l3
cc -O2 -o direct_thresholds direct_thresholds.c -lm && ./direct_thresholds
```
The last line of a complete run must contain `CLOSED`, and the exit code must be 0.
In the paper the numbers 1/k, z, bh and l = lambda/e of the text below are called 1/gamma, zeta, gamma and ell. The first line of `allD.cpp` names the default range 1/98; the runs set NMIN = 15.

---
## Part A. Interval certificates for D = n+2, one integer n >= 6 at a time
Two programs, written separately, check the same statement: `certL.cpp` and `coverB.cpp`.

### Notation
r_h = 1, N = n-1, s = r^-N, L = lambda r^2, f = 1-L-xs+qs^2, x = 1+q-lambda, B = the l = 2 constant of the master potential U, beta = B/n,
delta = q-beta^2, th = 2/((n+1)beta), sigma = 1+Bs, h = 1-beta s. Then x = 2beta-delta th, lambda = (1-beta)^2+delta(1+th).
For the static l = 2 solution p = -r f u'/(2u) put t = n(h-p)/sigma, E = p^2/f. With 1/k = max(1, sqrt(q)/beta):
- n sigma S_2/k = t[(n^2+4n-1)sigma-(n^2-1)] + N sigma t^2 + (E-1)[2n(n+1)-n(n+3)sigma] - n(n+3)sigma(1/k-1)E, S_A = k^2(1+t)^2 - E.
- z = 1-bL-cs-c's^2, b = N/(n+1), c and c' free numbers. W = sigma z^2 C_2[2f/z] is a polynomial of degree 5 in s.
- Lower bounds of t at the critical hole: t_h = (n-B)/(1+B) everywhere; t[f/z] = n(h-f/z)/sigma wherever z > 0 and W <= 0 from the outer horizon inwards.

### Statement checked for each n
Every hole with n/(n-2) < B < n, q > 0, below the extremal charge, has one of these properties:
1. U has no zero between the horizons;
2. for one pair (c, c') z > 0 and W has one sign between the horizons and does not vanish identically (such a hole is not the critical one);
3. at every point between the horizons S_2 >= 0 and S_A >= 0 for all p from 0 up to the bound given by t_h or by t[f/z]; for the second bound 1+t > 0 is tested.
The limits lambda -> 0, q -> extremal and r_c -> r_h lie inside the boxes.

### certL.cpp
Boxes in e = 1-beta and K = f'(1)/(N e beta) in [0,6]. Cells in r_h/r and L far from the hole, v = 1-s near it, k1/(k1+v) and its quotient by e at the hole. The formulas are divided by e with a slope arithmetic.
Every tested cell is recorded and compared with the full range by a separate routine. The closed parts of each box of holes must add up to all of it.
Controls: S_2 >= 3 lambda must fail; six artificial gaps and one dropped box of holes must be refused; no hole may have both signs of W.

### Second program (coverB.cpp)
Boxes in e and l = lambda/e in [0,2] (K >= 0 gives l <= e+2beta). Works from the hole outwards: first t_h as far as it is enough, from there to the outer horizon the bound f/z. Interval arithmetic with hardware rounding upwards.
All formulas are multiplied by powers of beta and z and divided by e by hand:
nu = 1/B, a = 1/(1+2nu/(1+mu)) (delta = e(l-e)a), mu = 1/n, G = (l-e)/beta, q = beta q^, c = beta c^, c^ = 1+e c1, c' = e beta c_p, phi = (1-L)/beta, y = (1-bL)/beta, m0 = nu/(nu+s), m1 = 1-m0, A = L/(e+L), H = 1-A:
W mu nu/(beta^2 (nu+s)^2 s (e+L)) = -(2beta/mu)m0^2 A(1-r^-2)B0 + m1 m0(H E2+A F2) + m1^2(H E3+A F3+s H W4+s^2 H W5), the terms are written out in the program.
Controls: rounding mode, S_2 >= 3 lambda, seven artificial gaps, one dropped box, and the signs of W against a direct solution of the static l = 2 equation.

### Run
`python3 check_identities.py`; `sh run_share.sh i m n1 n2` runs certL for all n from n1 to n2 with n mod m = i; `sh run_second.sh i m n1 n2` runs coverB. Every share must print `RESULT share ... CLOSED`.

---
## Part B. Interval certificate for all dimensions D = n+2 >= 17 in one computation
Which harmonic of a charged black hole with a positive cosmological constant becomes unstable first. The variable mu = 1/n runs over the whole interval [0, 1/NMIN] with NMIN = 15; n is treated as a real number.
The case n = 15 (D = 17) belongs also to the computation for single dimensions. The end point mu = 0 is a point where all tested functions are defined; it stands for no dimension.

### Notation
r_h = 1, N = n-1, s = r^-N, L = lambda r^2, f = 1-L-xs+qs^2, x = 1+q-lambda, B = the l = 2 constant of the master potential, beta = B/n, e = 1-beta, nu = 1/B = mu/beta, k1 = f'(1)/N,
delta = q-beta^2, l = lambda/e, G = (l-e)/beta, K = k1/(e beta), g = G/beta, a0 = 1/(1+2nu/(1+mu)). Then delta = e beta a0 G and K = 2(1-nu)/(1-mu)-G(a0+(1+mu)/(1-mu)).
For the static l = 2 solution p = -r f u'/(2u): t = n(1-beta s-p)/(1+Bs), E = p^2/f, 1/k = max(1, sqrt(q)/beta),
S_2 and S_A as in the README of the programs for single dimensions, z = 1-bL-cs-c's^2, b = N/(n+1), W = (1+Bs) z^2 C_2[2f/z].

### Statement
For every real mu in (0, 1/NMIN] and every hole with lambda > 0, q > 0, k1 > 0, n/(n-2) < B < n one of these holds:
1. for one pair (c, c') z > 0 and W <= 0 between the horizons (W is a polynomial that never vanishes identically): the hole is not the critical one;
2. for one pair (c, c'), at every point between the horizons S_2 >= 0 and S_A >= 0 for all p from 0 up to the bound of p that belongs to t_h = (n-B)/(1+B), or up to f/z < (n+1)/n where z > 0 and W <= 0 from the outer horizon inwards.

### Charts (beta_1 = 0.35, g_M = 16)
1: e in [0, 0.65], l in [0, 2], mu in [0, 1/NMIN]. 2: beta in [0, 0.35], g in [-5, 16], nu in [0, 1]. 3: G in [0, 2.04], beta/G in [0, 1/16], nu in [0, 1], only property 1 is tested there.
q > 0 gives g >= -(1+2nu/(1+mu))/e > -5; K > 0 gives l <= 2 and G <= 2. Boxes with mu = beta nu > 1/NMIN or nu > 1-2mu contain no hole.

### Position
From the hole outwards: v = 1-s <= 1/2 with the free variables k1/(k1+beta v) and its quotient by e at the hole; s from 1/2 to 0.1; m0 = nu/(nu+s) up to MA = 0.98; then L or (1-L)/beta up to the outer horizon.
With Y = ln(1/s): (L-lambda)/beta = lambda (2/(1-mu)) nu Y phi1(2 beta nu Y/(1-mu)), phi1(x) = (e^x-1)/x. Only nu Y enters, so nothing is divided by mu. In the last part s/nu <= max e^{-k/nu}/nu with k = (1-mu) max((L-lambda)/(2beta), ln(L/lambda)/(2beta)).
All inequalities are multiplied by positive factors (powers of beta and z/beta, 1/(e+L), 1/(nu+s)^2, 1/(eK+v)^2, and 1/e, 1/beta or 1/G) so that they stay regular at mu = 0, beta = 0, nu = 0 and e = 0.
The term of W with L-lambda is replaced by a lower bound only where its factor has been shown to be >= 0 in the same cell.

### Programs
`allD.cpp`: `allD test` (comparison with the definitions at n = NMIN, 200, 1000), `allD control`, `allD cover c i m` (chart c, share i of m), `allD random k`: k random holes with real n between NMIN and 1000 NMIN; the box that closes around each hole is found, and the rule used there is checked from the definitions in floating point at 260 positions.
NMIN is an environment variable. The final job counts the 13 shares and the 14320 root boxes.
Interval arithmetic with hardware rounding upwards. The accepted cells must follow each other without a gap and the closed parts of each box must add up to all of it.
Controls: exact integers against the interval operations, a false lower bound for S_2, nine kinds of gaps, one dropped box.
`check_l3.cpp`: direct solution of the static equation for l = 2, 3, 4 (floating point): where l = 2 is critical, l = 3 and 4 do not grow; near the extremal hole with q = 14/(3D-4) l = 3 grows.
Every share prints one line `RESULT ... CLOSED`; the last job counts them.
