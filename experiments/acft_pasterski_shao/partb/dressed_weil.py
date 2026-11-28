# Step test for TARGET_EXCHANGE MI(lambda): Weil explicit-formula functional, computed from the
# prime + archimedean + pole side only (NO zeta zeros used), for zeta and for the fake
# F_theta(s)=xi(s-1/4)xi(s+1/4) (own poles/arch automatically: W_theta(g)=W_zeta(g*2cosh(u/4))).
# Test functions: g(u)=exp(-u^2/(4b))cos(a u) (positive definite: h>=0), dressed by 2cos^2(lam u).
import mpmath as mp, itertools, json, math
# Caps. N=200000 is enough for the scan (b=0.1, U=8; stable under raising to 3e6, Turbo)
# and for gaussian_sanity() (pure b=1 Gaussian; prime tail ~1e-16). It is NOT enough for
# the two-bump family at the wider width b=1 (truncation-limited: ~5.81 at 2e5, ~0.007 at 3e6).
mp.mp.dps = 30
def vonmangoldt_table(N):
    L=[0.0]*(N+1); 
    sieve=[True]*(N+1)
    for p in range(2,N+1):
        if sieve[p]:
            for m in range(p*p,N+1,p): sieve[m]=False
            q=p
            while q<=N: L[q]=math.log(p); q*=p
    return L
N=200000; LAM=vonmangoldt_table(N)
U=8.0
def make(b,a,lam,theta):
    # G(u) = sum_k c_k exp(-u^2/(4b) + z_k u), z_k complex
    # base: autocorrelation-type two-bump profile 2phi(u)+phi(u-U)+phi(u+U) (p.d.), times cos(a u) (p.d.)
    base=[(2.0,0.0),(math.exp(-U*U/(4*b)),U/(2*b)),(math.exp(-U*U/(4*b)),-U/(2*b))]
    terms=[(c*0.5,z+s*1j*a) for (c,z) in base for s in (1,-1)]
    if lam: terms=[(c*w, z+dz) for (c,z) in terms for (w,dz) in [(1.0,0),(0.5,2j*lam),(0.5,-2j*lam)]]
    if theta: terms=[(c, z+dz) for (c,z) in terms for dz in (0.25,-0.25)]
    make.last=terms
    G=lambda u: sum(c*mp.e**(-u*u/(4*b)+z*u) for c,z in terms).real
    H=lambda r: sum(c*mp.sqrt(4*mp.pi*b)*mp.e**(b*(z+1j*r)**2) for c,z in terms)  # int G e^{iru} du
    return G,H
def W(b,a,lam,theta):
    G,H=make(b,a,lam,theta)
    pole=(H(0.5j)+H(-0.5j)).real
    arch=-G(0)*mp.log(mp.pi)+mp.quad(lambda r:(H(r)*mp.digamma(0.25+0.5j*r)).real,[-mp.inf,-50,0,50,mp.inf])/(2*mp.pi)
    umax=U+math.sqrt(4*b*45)  # G negligible beyond
    nmax=min(N,int(math.exp(umax))+1)
    import numpy as np
    ns=np.array([n for n in range(2,nmax+1) if LAM[n]],dtype=float); us=np.log(ns)
    terms=make.last
    Gv=sum(complex(c)*np.exp(-us*us/(4*b)+complex(z)*us) for c,z in terms).real
    prime=float(np.sum(np.array([LAM[int(n)] for n in ns])/np.sqrt(ns)*Gv))
    return float(pole+arch-2*prime)

def gaussian_sanity(Ncap=None):
    """Pure Gaussian g(u)=exp(-u^2/4), hat g(r)=sqrt(4 pi) exp(-r^2).
    Isolated from the two-bump make(). At N=200000 the prime tail is ~1e-16."""
    import numpy as np
    b=1.0
    nmax = N if Ncap is None else min(N, int(Ncap))
    G=lambda u: mp.e**(-u*u/(4*b))
    H=lambda r: mp.sqrt(4*mp.pi*b)*mp.e**(-b*r*r)
    pole=(H(0.5j)+H(-0.5j)).real
    arch=-G(0)*mp.log(mp.pi)+mp.quad(lambda r:(H(r)*mp.digamma(0.25+0.5j*r)).real,[-mp.inf,-50,0,50,mp.inf])/(2*mp.pi)
    ns=np.array([n for n in range(2,nmax+1) if LAM[n]],dtype=float); us=np.log(ns)
    Gv=np.exp(-us*us/(4*b))
    prime=float(np.sum(np.array([LAM[int(n)] for n in ns])/np.sqrt(ns)*Gv))
    return float(pole+arch-2*prime)

if __name__=="__main__":
    # Pure-Gaussian formula check (not the two-bump family).
    print("gaussian_sanity N=%d:"%N, gaussian_sanity())
    res=[]
    for b,lam in itertools.product([0.1],[0]):
        for a in [10+x*0.1 for x in range(0,81)]:
            wz=W(b,a,lam,False); wt=W(b,a,lam,True)
            res.append(dict(b=b,lam=lam,a=a,Wzeta=wz,Wtheta=wt))
            print(b,lam,a,round(wz,8),round(wt,8),flush=True)
    json.dump(res,open("/workspace/acft/partb/dressed_weil_results.json","w"),indent=1)
