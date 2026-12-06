# CHECKED: rhoBar(t) = Re psi(1/4+it/2) - log pi  equals  -(d/dt) arg S_inf(1/2+it),
# S_inf(s) = Gamma_R(1-s)/Gamma_R(s) (GPPVerify shadowCoeff), i.e. rhoBar = 2 theta'(t).
from mpmath import mp,digamma,loggamma,pi,log,diff,findroot,mpf,im,siegeltheta
mp.dps=30
rb=lambda t: (digamma(mpf(1)/4+1j*t/2)).real-log(pi)
argS=lambda t: -(im(loggamma(mpf(1)/4+1j*t/2)-loggamma(mpf(1)/4-1j*t/2)) - t*log(pi))  # arg S_inf(1/2+it)
for t in [0.5,3,6.29,14.13,100]:
    print(t, rb(t), -diff(argS,t), 2*diff(siegeltheta,t))
print("zero of rhoBar t* =", findroot(rb,6.3), " rhoBar(0) =", rb(0))
