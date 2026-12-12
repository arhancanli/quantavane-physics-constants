# Program C (small sizes only): T_{m,n} built explicitly as a dense matrix from the definition, rho by numpy.
import sys, itertools, numpy as np
m, n = int(sys.argv[1]), int(sys.argv[2]); N = m*n
tg = [[a*n+b, ((a+1)%m)*n+b, a*n+(b+1)%n] for a in range(m) for b in range(n)]
T = np.zeros((1<<N, 1<<N))
def rec(i, S, W):
    if i == N: T[S, ((1<<N)-1) & ~W] += 1; return
    rec(i+1, S, W)
    for t in tg[i]:
        if not (W >> t) & 1: rec(i+1, S | (1<<i), W | (1<<t))
rec(0, 0, 0)
rho = max(abs(np.linalg.eigvals(T)))
print(f"RESULT C m={m} n={n} rho={rho:.12f} bound={np.log(rho)/N:.9f}")
