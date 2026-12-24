"""Coarse Ward tests with noncommuting complex matrices and dyadic frequencies."""
import numpy as np

rand = np.random.default_rng(620)
norm = np.linalg.norm
eye = np.eye
kron = np.kron
z = np.diag([1., -1.])
x = eye(2)[::-1]
y = 1j*x@z


def gam(i):
    r = np.ones((1,1))
    for k in range(4):
        r = kron(r,z if k<i//2 else [x,y][i%2] if k==i//2 else eye(2))
    return r


def herm(n):
    a = rand.normal(size=(n,n))+1j*rand.normal(size=(n,n))
    return (a+a.conj().T)/2


def comm(a,b):
    return a@b-b@a


for n,m in [(2,1),(2,3),(3,2)]:
    for t in [.5,5,200]:
        v = [(kron(herm(n),eye(m))-kron(eye(n),herm(m).T))/t for i in range(9)]
        d = sum(kron(gam(i),a) for i,a in enumerate(v))
        g,h = [np.linalg.inv(a+1j*eye(n*m)) for a in v[:2]]
        np.testing.assert_allclose(comm(g,h),g@h@comm(*v[:2])@h@g,atol=1.e-11)
        b = sum(a@a for a in v)
        p0 = np.linalg.inv(eye(n*m)+b)
        p = kron(eye(16),p0)
        q = np.linalg.inv(eye(len(d))+d@d)
        err = np.trace(q-p).real
        np.testing.assert_allclose(norm(q-p)**2+norm(d@(q-p))**2,err,atol=1.e-10)
        np.testing.assert_allclose(np.trace(-p@(d@d-kron(eye(16),b))@q),err,atol=1.e-10)
        lhs = sum(norm(comm(a,p0))**2 for a in v)
        assert 16*lhs<=4*err+1.e-10

x = 2.**np.linspace(-10,50,1201)
w = np.zeros_like(x)
for j in range(67):
    y = x/(2.**j)
    w += (y*(1/(1+y*y/4)-1/(1+y*y)))**2
assert min(w[x>=1]) >= .08 and max(w)<3
print("Resolvents, spin curvature, recentered Cayley tests and dyadic square function OK")
