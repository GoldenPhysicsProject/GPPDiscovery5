import mpmath as mp
mp.mp.dps=30
def Phi(t):
    s=0
    for n in range(1,12):
        s+= (2*mp.pi**2*n**4*mp.e**(4.5*t)-3*mp.pi*n**2*mp.e**(2.5*t))*mp.e**(-mp.pi*n**2*mp.e**(2*t))
    return 2*s
def E(h): return mp.quad(lambda t: Phi(t)*mp.e**(h*t),[0,0.5,1,1.5,2.5])
# sanity: xi(1/2+h)
h=mp.mpf('0.3')+5j
print(E(h)+E(-h), mp.zeta(0.5+h)*mp.gamma((0.5+h)/2)*mp.pi**(-(0.5+h)/2)*(0.5+h)*(h-0.5)/2)
worst=10
for a in [0.02,0.05,0.1,0.2,0.3,0.45]:
  for y in [0,2,5,8,12,14.13,16,20,21.02,25,30,35,40,45,50]:
    h=a+1j*y; r=abs(E(-h))/abs(E(h))
    worst=min(worst,1-r)
    if r>0.999: print('near',a,y,r)
  print(a,'min 1-r so far',worst)
