# Exact rational arithmetic at random points: every displayed identity of the paper, with a control (one coefficient changed).
# L = lambda r^2, s = r^-N, p and r p' are independent numbers here; r d/dr acts by r L' = 2L, r s' = -N s. usage: python3 check_paper.py
from fractions import Fraction as F
import random, sys
random.seed(7)
def r(a=1, b=40): return F(random.randint(a, b), random.randint(7, 45))
def point(bad=0):
    n = F(random.randint(6, 60)); N = n-1; mu = 1/n; b = N/(n+1); be = r(); e = 1-be; de = r()-r(); s = r(); L = r()
    ok = []; add = lambda name, u, v: ok.append((name, u == v))
    # hole in the coordinates (beta, delta)
    th = 2/((n+1)*be); q = be**2+de; x = 2*be-de*th; la = e**2+de*(1+th); B = n*be; A = 2*(n+2)*be; k1 = 1-q-la*(n+1)/N
    add('hole', (A*A-(n+1)*x*A-4*(n+2)*q, x), (0, 1+q-la))
    # scaled coordinates
    nu = 1/B; a0 = 1/(1+th); G = (la/e-e)/be; rho = (n+1)/N; K = 2*(1-nu)/(1-mu)-G*(a0+rho)
    add('scaled hole', (th, de, la, k1), (2*nu/(1+mu), e*be*a0*G, e*(e+be*G), e*be*K))
    f = 1-L-x*s+q*s*s; rf = -2*L+N*x*s-2*N*q*s*s; sg = 1+B*s; j = 1/sg; w = B*s*j
    U2 = 2*(n+1)/n*(n-2*N*w)
    # comparison of l' = 2+d with l = 2 (proof of Lemma 3): p free, r p' from C_2[2p] = 0
    d = F(random.randint(1, 9)); lp = 2+d; p = r(); E = p*p/f; Y = n+1-n*p; bh = r(); g = bh*j; T = g*Y-1
    rp = N*p-2*N*w*p+2*E-U2/2
    add('C_2[2p] = 0', U2+2*rp-2*N*p+4*N*w*p-4*E, 0)
    add('r p prime', rp, N*p+2*E-(n+1)+2*N*w/n*Y)
    rT = N*w*g*Y-n*g*rp; add('r T prime', rT, N*j*g*Y+(n+1)*g-2*n*g*E)
    M = lp+N; Dn = 1+d*T/M; t0 = r(); Bp = B/(1+d*t0); wp = Bp*s/(1+Bp*s); T0 = t0*j*Y-1
    P = lp*p/Dn; rP = lp*(rp/Dn-p*d*rT/(M*Dn**2)); C = lp*M/n*(n-2*N*wp)+rP-N*P+2*N*wp*P-P*P/f
    S2 = g*((n+1)**2*(1-p)-N*j*p*Y+2*(n+1)*E)-(n+3+bad)*E; SA = (1+T)**2-E
    add('Lemma 3', C/lp, d*(S2+d*SA)/(M*Dn**2)+2*N*wp/n*d/Dn*(T0-T))
    # y(l) = m_l/A_l
    l = F(random.randint(2, 9)); ml = (l-1)*(l+n); add('R(l)', (n+1)**2*x*x+16*q*ml, 16*q*(l+N/2)**2+(n+1)**2*(x*x-4*q))
    # the forms with mu = 1/n and m0 = nu/(nu+s)
    m0 = nu/(nu+s); m1 = 1-m0; h = 1-be*s; t = (h-p)/(mu+be*s); A1 = (1+4*mu-mu**2)*m1+4*mu*m0; co = 2*(1+mu)*m0-(1+3*mu)
    add('n+1-np', Y, sg*(1+t))
    add('S_2 with mu', S2*sg*mu/bh, sg*(A1*t+mu*(1-mu)*t*t+(E-1)*co-(1+3*mu)*(1/bh-1)*E))
    add('S_A with mu', SA/bh**2, (1+t)**2-E/bh**2)
    # constant bound: p_h = theta_1 (1-s)
    t1 = (n+1)*B/(n*(1+B)); ph = t1*(1-s); rph = t1*N*s
    add('C_2[2 p_h]', U2+2*rph-2*N*ph+4*N*w*ph-4*ph*ph/f, 2*(n+1)-2*N*t1-4*t1**2*(1-s)**2/f)
    add('t_h', (h-ph)/(mu+be*s), (n-B)/(1+B)); add('t_h scaled', (n-B)/(1+B), e/(mu+be))
    # barrier f/ze and the polynomial W
    c = r()-r(); c2 = r()-r(); y = 1-b*L; ze = y-c*s-c2*s*s; rz = -2*b*L+N*c*s+2*N*c2*s*s
    W = (n+1)*ze**2*(1-(n-2)*be*s)+sg*(rf*ze-f*rz-N*f*ze-2*f)+2*N*B*s*f*ze
    pb = f/ze; add('W', W, sg*ze**2/2*(U2+2*(rf*ze-f*rz)/ze**2-2*N*pb+4*N*w*pb-4*pb*pb/f))
    def Wk(c, c2, L):
        y = 1-b*L
        return (2*(-c*(n+1-n*L)+y*(n*x-N*be*(1+L))),
          (n+1)*c*c-N*c*x+2*be*c*((3*n-2)*L-2)+y*(2*n*be*x-(3*n-1)*q)-c2*((3*n+1)-(3*n-1)*L),
          2*(n+1)*c*c2-(n+1)*(n-2)*be*c*c+2*N*q*c+n*N*be*c*x-n*(n+1)*be*q*y+be*c2*((n*n+5*n-4)*L-(n*n-n+4)),
          (n+1)*c2**2-2*(n+1)*(n-2)*be*c*c2+N*q*c2+2*n*N*be*x*c2, -(n+1)*(n-2)*be*c2**2-n*N*be*q*c2)
    add('W_1 to W_5', W, sum(v*s**(i+1) for i, v in enumerate(Wk(c, c2, L))))
    # coefficient of s L^2 (B free): second difference in L of W_1
    w1 = [Wk(c, c2, F(i))[0] for i in (0, 1, 2)]; add('coefficient of s L^2', (w1[0]-2*w1[1]+w1[2])/2, 2*N*N*B/(n*(n+1)))
    # scaled form of W with c = c_0
    y0 = 1-b*la; c0 = y0*(n*x-N*be*(1+la))/(n+1-n*la); cp = r()-r(); c2 = e*be*cp; ze = y-c0*s-c2*s*s
    W = (n+1)*ze**2*(1-(n-2)*be*s)+sg*(rf*ze-f*(-2*b*L+N*c0*s+2*N*c2*s*s)-N*f*ze-2*f)+2*N*B*s*f*ze
    xh = x/be; qh = q/be; ch = c0/be; ph_ = (1-L)/be; Lr = (L-la)/be; yh = y/be; Dd = (1+mu-la)/be
    add('hats', (xh, qh, f/be, ze/be, yh), (2-2*e*nu*a0*G/(1+mu), be+e*a0*G, ph_-xh*s+qh*s*s, yh-ch*s-e*cp*s*s, ph_+2*nu*L/(1+mu)))
    Bb = b*(1-mu)*ph_+nu*(2*b-1-nu*la/Dd+2*e*a0*(G/be)*nu/((1+mu)*Dd))
    w2 = ch*((1+mu)*ch-(1-mu)*xh+2*((3-2*mu)*L-2*mu))+yh*(2*be*xh-(3-mu)*qh)-e*cp*(2*nu+(3-mu)*ph_)
    w3 = ch*(2*nu*(1-mu)*qh+(1-mu)*xh-(1+mu)*(1-2*mu)*ch)-(1+mu)*qh*yh+e*cp*(2*nu*(1+mu)*ch+6*nu-8*mu*nu-(1+5*mu-4*mu**2)*ph_)
    w4 = e*cp*(nu*((1+mu)*e*cp+(1-mu)*qh)+2*(1-mu)*xh-2*(1+mu)*(1-2*mu)*ch); w5 = -e*cp*((1+mu)*(1-2*mu)*e*cp+(1-mu)*qh)
    add('scaled W', W*mu*nu/(be**2*(nu+s)**2*s), -2*be*m0**2*(Lr/nu)*Bb+m1*m0*w2+m1**2*(w3+s*w4+s*s*w5))
    # near the hole: r^2 = 1+zv+R2 v^2 with R2 free, z = 2/N; al = eK/(eK+v)
    v = r(); R2 = r(); z = 2/N; fn = 1-la*(1+z*v+R2*v*v)-x*(1-v)+q*(1-v)**2; al = e*K/(e*K+v)
    add('near the hole', (fn, fn), (k1*v+(q-la*R2)*v*v, be*v*(e*K+v)*(al+(1-al)*(qh-la*R2/be))))
    # the point Lambda = 0, Q = M: p = 1-s, bh = 1, B = n, f = (1-s)^2
    j1 = 1/(1+n*s); p1 = 1-s
    add('Lambda = 0, Q = M', (j1*((n+1)**2*(1-p1)-N*j1*p1*(n+1-n*p1)+2*(n+1))-(n+3), (j1*(n+1-n*p1))**2-1), (0, 0))
    # limit r_c -> r_h: (n+1)x = 2+2nq, U_l(1) = 0
    A0 = 2*ml/(n-2); ql = (ml-(n-2))/(2*N*(n-2)); add('limit of the thresholds', A0**2-(2+2*n*ql)*A0, 4*ml*ql)
    add('l = 2, 3 there', ((n+2-(n-2))/(2*N*(n-2)), (2*(n+3)-(n-2))/(2*N*(n-2))), (2/(N*(n-2)), (n+8)/(2*N*(n-2))))
    # 1+t_h, R'(p) at p = (n+1)/n
    pm = (n+1)/n; add('slope at the end', -(n+1)**2-N*j*(n+1)+2*n*N*j*pm, -(n+1)*(n+1-N*j))
    return ok
def good_point(bad=0): # draws again if one of the denominators is zero (for example beta = 1)
    while True:
        try: return point(bad)
        except ZeroDivisionError: pass
tot = {}; k = 200
for _ in range(k):
    for name, good in good_point(): tot[name] = tot.get(name, 0)+good
con = sum(dict(good_point(1))['Lemma 3'] for _ in range(k))
for name, g in tot.items(): print('%-26s %d of %d' % (name, g, k))
ok = all(g == k for g in tot.values()) and con == 0
print('control, one coefficient of S_2 changed: identity holds at %d of %d points' % (con, k))
print('RESULT', len(tot), 'identities', 'OK' if ok else 'FAILED'); sys.exit(0 if ok else 1)
