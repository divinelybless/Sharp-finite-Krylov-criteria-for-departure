"""Deterministic numerical checks (mpmath 1.3.0)."""
import mpmath as mp

mp.mp.dps = 90
d = 6
A = mp.matrix(d)
for k in range(d-1):
    A[k,k+1] = A[k+1,k] = 1
b = mp.matrix([1]+[0]*(d-1))

def observables(r, t):
    D = mp.matrix(d)
    if r == 1:
        D[0,1] = D[1,0] = 1
    else:
        D[r-1,r-1] = 1
    x = mp.expm(-1j*t*A)*b
    y = mp.expm(-1j*t*(A+D))*b
    S = (1-abs((x.H*y)[0])**2)/2
    eps = (1-mp.sqrt(1-2*S))/2
    best = mp.asin(mp.sqrt(eps))
    B = A+D/2
    v = mp.expm(-1j*t*B)*b
    E, U = mp.eigsy(B)
    z = U.T*b
    F = U.T*D*U
    phase = mp.mpf(0)
    for i in range(d):
        for j in range(d):
            gap = E[i]-E[j]
            integ = t*mp.sinc(gap*t)
            phase += z[i]*z[j]*F[i,j]*integ
    ov = ((v.H*x)[0]+mp.exp(1j*phase)*(v.H*y)[0])/2
    projected = mp.acos(min(mp.mpf(1), abs(ov)))
    residual = mp.norm(D*v-v*(v.H*D*v)[0])/2
    return S, projected/best, residual

t = mp.mpf("0.05")
print("Table 1: r, coefficient, ratios, log-ratio")
rows = []
for r in range(1,d+1):
    c = 1/(2*mp.factorial(r)**2)
    s1, p1, n1 = observables(r,t)
    s2, p2, n2 = observables(r,t/2)
    ratio1, ratio2 = s1/(c*t**(2*r)), s2/(c*(t/2)**(2*r))
    slope = mp.log(s1/s2,2)
    print(r, *(mp.nstr(x,12) for x in (c,ratio1,ratio2,slope)))
    lead = 1/(2*mp.factorial(r-1))
    rows.append((r,p1,p2,n1/(lead*t**(r-1)),
                 n2/(lead*(t/2)**(r-1))))
print("Table 2: r, projected/best (two times), residual ratios")
for r,*vals in rows: print(r, *(mp.nstr(x,12) for x in vals))

print("r=1 distance excess:", *(mp.nstr(x-1,12) for x in rows[0][1:3]))

# Three-dimensional check: entropy and small Gram eigenvalue.
A3 = mp.matrix([[0,1,0],[1,0,1],[0,1,0]])
D3, b3 = mp.diag([0,1,0]), mp.matrix([1,0,0])
print("d=3, r=2: entropy and small Gram eigenvalue ratios")
for h in (t,t/2):
    x = mp.expm(-1j*h*A3)*b3
    y = mp.expm(-1j*h*(A3+D3))*b3
    f = abs((x.H*y)[0])
    print(mp.nstr(h),mp.nstr(4*(1-f*f)/h**4,12),
          mp.nstr(8*(1-f)/h**4,12))

# Complex three-branch test, q=3, d=4, r=2.
A4 = mp.matrix(4)
for k in range(3):
    A4[k,k+1] = A4[k+1,k] = 1
D4 = [mp.matrix(4) for j in range(3)]
D4[1][2,1], D4[1][1,2] = 1j, -1j
D4[2][3,1] = D4[2][1,3] = 1
p4 = [mp.mpf(1)/2, mp.mpf(1)/3, mp.mpf(1)/6]
b4 = mp.matrix([1,0,0,0])
print("q=3, d=4, r=2: lambda2/t^4, lambda3/t^4, S_L/t^4")
for h in (t,t/2,t/4):
    T = mp.matrix(4,3)
    for j in range(3):
        u = mp.expm(-1j*h*(A4+D4[j]))*b4
        for k in range(4): T[k,j] = mp.sqrt(p4[j])*u[k]
    eig = mp.eighe(T.H*T,eigvals_only=True)
    print(mp.nstr(h),mp.nstr(eig[1]/h**4,12),
          mp.nstr(eig[0]/h**4,12),
          mp.nstr((1-sum(x*x for x in eig))/h**4,12))

# Central spin: exact exchange/longitudinal purity formula.
J, g = mp.mpf("0.8"), mp.mpf("0.3")
X, Z = mp.matrix([[0,1],[1,0]]), mp.diag([1,-1])
b2, omega = mp.matrix([1,0]), mp.sqrt(J*J+g*g)
print("central spin: S_L/(2*g^2*J^2*t^4), exact-form error")
for h in (t,t/2,t/4):
    x = mp.expm(-1j*h*(J*X+g*Z))*b2
    y = mp.expm(-1j*h*(J*X-g*Z))*b2
    S = (1-abs((x.H*y)[0])**2)/2
    exact = 2*g*g*J*J*(mp.sin(omega*h)/omega)**4
    assert abs(S-exact) < mp.mpf("1e-80")
    print(mp.nstr(h), mp.nstr(S/(2*g*g*J*J*h**4),12),
          mp.nstr(abs(S-exact),4))
