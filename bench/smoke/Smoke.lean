-- D5 bench smoke test, run inside the GPPVerify toolchain (see run_smoke.sh).
theorem d5_smoke (p q : Prop) (hp : p) (hq : q) : p ∧ q := ⟨hp, hq⟩
#print axioms d5_smoke
#eval 42
