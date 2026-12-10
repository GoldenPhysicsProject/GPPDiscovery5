# Check the Beurling Mellin identity  int_0^1 rho_theta(x) x^{s-1} dx = (zeta(s)/s)(theta - theta^s)  (sign/normalization), s=2,3
import mpmath as mp
mp.mp.dps=20
def I(theta,s):
    # substitute y=1/x: int_1^inf ({theta y} - theta{y}) y^{-s-1} dy, integrate piecewise on breakpoints
    tot=mp.mpf(0); N=4000
    pts=sorted(set([k/theta for k in range(1,int(N*theta)+1)]+list(range(1,N+1))))
    for a,b in zip(pts[:-1],pts[1:]):
        m=(a+b)/2; fa=mp.floor(theta*m); fb=mp.floor(m)
        # integrand (theta y - fa) - theta(y - fb) = theta*fb - fa  (constant on piece)
        c=theta*fb-fa
        tot+=c*(a**(-s)-b**(-s))/s
    return tot
for th in (0.5,0.3):
  for s in (2,3):
    print(th,s,mp.nstr(I(th,s),8), mp.nstr(mp.zeta(s)/s*(th-th**s),8))
