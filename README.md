# The dimer constant of Z^3: l_3 <= 0.4520096

Arhan Canli (Quantavane), 12 December 2026. Code: MIT licence. Certificate, logs and text: CC BY 4.0.

## Result

The dimer constant of the cubic lattice, l_3 = lim (1/|V|) log(number of perfect matchings), taken over boxes of
Z^3 (natural log, per vertex), satisfies

    l_3 <= ln(86802398578601 / 2^30) / 25 = 0.45200959815234875...  <= 0.4520096

The previous best upper bound is l_3 <= 0.452130, by Qidong He, "A new upper bound on the dimer constant of Z^3",
arXiv:2607.28810v2 (August 2026). Before that, 0.457547 (Lundow, 2001). The best lower bound is 0.441075 (Csikvari,
2016, as quoted by He). The new bound is 1.2 x 10^-4 below He's.

## Method: He's theorem, a longer computation

All the mathematics is He's. Theorem 2.1 of arXiv:2607.28810 states: for all integers m, n >= 2,

    l_3 <= (1/(mn)) log rho(T_{m,n}),

where T_{m,n} is the 2^{mn} x 2^{mn} transfer matrix between consecutive diagonal layers x1 + x2 + x3 = h of Z^3,
each layer seen as the torus Z/m x Z/n, with <U|T|V> = per A[U, complement of V] and A(u,v) = 1 exactly when
v - u is (0,0), (1,0) or (0,1). His proof uses Csikvari's 2-lift inequality for perfect matchings. His Table 2
gives the (m,n) = (5,5) entry 0.452130 from p = 2 steps of an iterated Collatz-Wielandt bound.

We bound rho(T_{5,5}) much closer to its true value. Power iteration gives a near-Perron vector; it is rounded up
to a positive integer vector x with 2^25 entries. The Collatz-Wielandt inequality (for any entrywise nonnegative T
and positive x, Tx <= lambda x entrywise implies rho(T) <= lambda; no irreducibility is needed) with
lambda = P / 2^30, P = 86802398578601, gives rho(T_{5,5}) <= 80841.0333270216... and so l_3 <= ln(lambda)/25.

As a check on the model, our converged values reproduce every entry of He's Table 2 from below or equal (he rounds
up at 6 decimals with finite p): (2,2) 0.486477537, (3,2) 0.471407841, (3,3) 0.458557216, (4,2) 0.465968728,
(4,3) 0.457379214, (4,4) 0.454672446, (5,2) 0.463391471, (5,3) 0.454662216, (6,2) 0.461979998,
(6,3) 0.454614046, (5,4) 0.453363526. For (5,5) He's entry is 0.452130; the certified value here is 0.4520096.

## How it was checked

- Program B (`code/dimer3_b.c`), exact and decisive: enumerates every partial matching of the layer graph by a
  source-side depth-first search, forms y = Tx in unsigned 128-bit integers (y < 2^84, no overflow, no rounding),
  and tests 2^30 y_S <= P x_S for every one of the 2^25 states S.
- Program A (`code/dimer3_a.c`), written separately: a target-side sweep in floating point with an outward
  relative margin of 10^-12. It also produced the vector. Its maximal ratio agrees with B's to about 2 x 10^-16.
- Program C (`code/dimer3_c.py`): the dense matrix built from the definition, eigenvalues by numpy (small sizes
  only). A equals C on (2,2), (3,2), (3,3), (4,2), (4,3).
- Red controls: the same certificate with P lowered to 86802398483117 (10^-10 relative below the maximal ratio)
  must be refused. On (4,4) and (5,4) both programs refuse a lambda 10^-10 below the maximal ratio and accept one
  10^-9 above it.
- A separate referee, who took no part in the computation, read He's Theorem 2.1 and its proof first-hand, rebuilt
  T from He's permanent definition, compared B's y = Tx with a dense T x on (3,3) (all 512 values equal), re-ran
  the controls on (4,4) and (5,4), and accepted the result with three fixes (archive the certificate with its
  SHA-256, note that the iteration is not bit-reproducible, run the explicit (5,5) red control). All three are done.
- This is not a formal (Lean) proof. The certificate has 33,554,432 entries and the check enumerates every partial
  matching for each of them; formalising that is not feasible today. The check is exact integer arithmetic, done
  by two separately written programs.

Results on the archived certificate (`logs/xi55_archive.log`, `logs/xi55_acheck_green.log`):

    SHA256 554cd68624a71a514b69c161bb8a7fb1172fdfdf8847432cb87c79da50bfd6a6  xi55.bin
    RESULT tointeger 33554432 entries, min 56735893199 max 17592186044416
    RESULT B m=5 n=5 maxratio=80841.033246180129936 at S=24431492 P=86802398578601 lambda=P/2^30=80841.033327021636069 fails=0 HOLDS
    RESULT A-check m=5 n=5 maxratio=80841.033246180144488 at S=6065061 lambda=P/2^30=80841.033327021636069 fails=0 HOLDS
    RESULT A-check m=5 n=5 maxratio=80841.033246180144488 at S=6070770 lambda=P/2^30=80841.033238095231354 fails=150 REFUSED
    RESULT B m=5 n=5 maxratio=80841.033246180129936 at S=32066433 P=86802398483117 lambda=P/2^30=80841.033238095231354 fails=150 REFUSED

All four lines are as expected: both programs accept the certificate at P = 86802398578601 and both refuse it at
P = 86802398483117. The full run ended at 15:47:56 +04:00 on 12 December 2026 (`logs/xi55_archive.log`).

## The certificate

`xi55.bin`: 268,435,456 bytes, 2^25 little-endian uint64 values x_S; bit a*5 + b of the index S is the layer
vertex (a,b). It is larger than GitHub's 100 MB file limit, so it is a release asset:
https://github.com/arhancanli/quantavane-physics-constants/releases/tag/v1.0 (file `xi55.bin`).

    SHA-256  554cd68624a71a514b69c161bb8a7fb1172fdfdf8847432cb87c79da50bfd6a6

## Re-run (one command)

    ./rerun.sh            # downloads xi55.bin if absent, checks the SHA-256, builds A and B, runs both checks at
                          # P = 86802398578601 (must print HOLDS) and at P = 86802398483117 (must print REFUSED)

B takes about an hour on 12 threads (`THREADS=24 ./rerun.sh` to change); A's check about a minute; under 6 GB of
memory. Needs a C compiler with `unsigned __int128` (gcc or clang), `curl` and `python3`.

To make a new vector: `cc -O3 -o dimer3_a code/dimer3_a.c -lm -lpthread && ./dimer3_a 5 5 42 5 x55.bin &&
python3 code/tointeger.py x55.bin xi55_new.bin`. The power iteration is not bit-reproducible (threads add in a
nondeterministic order), so a new vector differs from the archived one in its last bits; the certificate is the
archived file with the SHA-256 above, and any new vector must be checked again by B.

## Files

- `code/dimer3_a.c`, `code/dimer3_b.c`, `code/dimer3_c.py`, `code/tointeger.py`: programs A, B, C and the rounding step.
- `logs/`: every run (small-size validation, the first (5,5) runs, the archive run and the separate A check).
- `rerun.sh`: the one-command check.

## Credit and citation

The theorem, the transfer matrix and the Collatz-Wielandt method are Qidong He's (arXiv:2607.28810, Theorem 2.1).
This repository adds a longer computation for (m,n) = (5,5) and its certificate. Cite as: Arhan Canli (Quantavane),
"The dimer constant of Z^3: l_3 <= 0.4520096", https://github.com/arhancanli/quantavane-physics-constants, 2026.
