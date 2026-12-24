"""§189. Two triangles sharing an edge, correlated errors and inverse rates."""
from itertools import product
import numpy as np

# tree 01,12,23; chords 20,31
edges = [(0,1),(1,2),(2,3),(2,0),(3,1)]
cycles = np.array([[1,1,0,1,0],[0,1,1,0,1]])
C = np.array(list(product(range(5), repeat=5)))
Q = np.array(list(product(range(5), repeat=2)))
D = {tuple((np.array(v)[[j for _,j in edges]]-np.array(v)[[i for i,_ in edges]])%5)
     for v in product(range(5), repeat=4)}
proj = C@cycles.T%5
assert D == {tuple(r) for r in C[np.all(proj==0,axis=1)]}
assert len(D)==125
rng = np.random.default_rng(674)
mu = np.zeros((5,)*4)
hidden = 0
for _ in range(110):
    w,u = proj[rng.integers(len(C),size=2)]
    mass = rng.random()*.02
    if not (w.any() or u.any()):
        hidden += 1
        continue
    for j,s in product(range(5),(-1,1)):
        mu[tuple(np.r_[s*(w+j*u),s*u]%5)] += mass/10
# Evaluate calibrated matrix ratios by an explicit character sum.
pairs = np.array(list(product(range(5),repeat=4)))
angles = 2*np.pi*((pairs@pairs.T)%5)/5
T = .73
ratios = np.exp(-T*(1-np.cos(angles))@mu.ravel())
inv = -np.fft.ifftn(-np.log(ratios.reshape(mu.shape))/T)
inv[(0,)*4] = 0
assert np.max(abs(inv-mu))<1e-12
# One experimental pair per projected atom instead of free lifts everywhere.
def lift(a):
    return np.r_[np.zeros(3,dtype=int),a]
actual = np.zeros_like(mu)
for z in pairs:
    q = 2*lift(z[:2])%5
    p = (2*lift(z[2:])-q)%5
    for j in range(5):
        u = cycles@(3*(p+q))
        w = cycles@(3*q)+j*u
        actual[tuple(np.r_[w,u]%5)] += mu[tuple(z)]/5
assert np.allclose(actual,mu)
# Test every single unresolved u, and all five basis shifts of w.
for c in range(5):
    for k in range(2):
        U = pairs[:,k+2]
        W = pairs[:,k]
        assert np.allclose(np.bincount((W-c*U)%5,mu.ravel()),np.bincount(W,mu.ravel()))
detected = np.any(1-np.cos(2*np.pi*proj/5)>1e-8,axis=1)
assert np.array_equal(~detected,np.all(proj==0,axis=1))
print('3125 shifts, 125 invisible, 625 ratios, max rate error',np.max(abs(inv-mu)))
