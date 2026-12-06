"""D5 bench smoke test: python-flint Arb balls (BOOTSTRAP.md bench row)."""
import flint
from flint import arb, ctx
ctx.prec = 200
r = arb(2).sqrt()
assert (r * r).contains(2) and r.rad() < arb("1e-55") and abs(r - arb("1.4142135623730950488")) < arb("1e-19")
print("python-flint", flint.__version__)
print("sqrt(2) =", r)
print("pi      =", arb.pi())
print("OK")
