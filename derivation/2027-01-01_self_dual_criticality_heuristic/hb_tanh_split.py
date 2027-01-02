import mpmath as mp, sys
mp.mp.dps=25
def Phi(t):
    s=0
    for n in range(1,12):
        s+= (2*mp.pi**2*n**4*mp.e**(4.5*t)-3*mp.pi*n**2*mp.e**(2.5*t))*mp.e**(-mp.pi*n**2*mp.e**(2*t))
    return 2*s
pts=[-2.5,-1.5,-1,-0.5,0,0.5,1,1.5,2.5]
for k in [0.5,1,2]:
  w=lambda t:(1+mp.tanh(k*t))/2
  def E(h): return mp.quad(lambda t: Phi(t)*w(t)*mp.e**(h*t),pts)
  bad=[]; worst=10
  for a in [0.05,0.2,0.45]:
    for y in [0,5,10,14.13,16,20,25,30,40]:
      h=a+1j*y; r=abs(E(-h))/abs(E(h)); worst=min(worst,1-r)
      if r>=1: bad.append((a,y,float(r)))
  print('kappa',k,'min 1-r',worst,'violations',bad[:6]); sys.stdout.flush()
