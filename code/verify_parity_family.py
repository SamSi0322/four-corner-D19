"""
Machine verification of:
  - Lemma 4.1 (homogeneous factorization identity):
      N_C - 4*N_B = 2*(a^2 - 2*b^2)*(c^2 - 2*d^2)*(a*c + 2*b*d)
                      *((a - 2*b)*c + 2*(a - b)*d)
  - Proposition 5.1 (B_core values at the four algebraic-family t-values):
      B_core(lam, lam - 2)               = 2*(lam - 1)^2 * (lam^2 - 2*lam + 2)^2
      B_core(lam, -lam)                  = 2*(lam - 1)^2 * (lam^2 - 2)^2
      B_core(lam, -(lam-2)/(lam-1))      = 2*(lam^2 - 2)^2 / (lam - 1)^2
      B_core(lam, -lam/(lam-1))          = 2*(lam^2 - 2*lam + 2)^2 / (lam - 1)^2
"""
import sys
sys.stdout.reconfigure(encoding='utf-8')
from sympy import symbols, simplify, factor, expand, cancel

print("=" * 72)
print("Verification of Lemma 4.1 and Proposition 5.1")
print("=" * 72)

a, b, c, d, lam, t = symbols('a b c d lam t')

# ----------------------------------------------------------------------
# Lemma 4.1: N_C - 4*N_B factorization
# ----------------------------------------------------------------------
print("\nLemma 4.1: N_C - 4*N_B factorization")
print("-" * 72)

NB = b**2*(a - b)**2*(c**2 - 2*d**2)**2 + d**2*(c + d)**2*(a**2 - 2*b**2)**2
NC = a**2*(a - 2*b)**2*(c**2 - 2*d**2)**2 + c**2*(c + 2*d)**2*(a**2 - 2*b**2)**2

LHS = expand(NC - 4*NB)
RHS_factored = (
    2*(a**2 - 2*b**2)*(c**2 - 2*d**2)
      *(a*c + 2*b*d)*((a - 2*b)*c + 2*(a - b)*d)
)
RHS = expand(RHS_factored)

diff = expand(LHS - RHS)
print(f"  N_C - 4*N_B  -  2*(a^2-2b^2)*(c^2-2d^2)*(ac+2bd)*((a-2b)c+2(a-b)d)")
print(f"  difference   = {diff}")
assert diff == 0, "Lemma 4.1 FAILED"
print(f"  Lemma 4.1: VERIFIED")

# ----------------------------------------------------------------------
# Proposition 5.1: four B_core values
# ----------------------------------------------------------------------
print("\nProposition 5.1: B_core at the four algebraic-family t-values")
print("-" * 72)

Bcore = (lam - 1)**2*(t**2 - 2)**2 + (t + 1)**2*(lam**2 - 2)**2

cases = [
    ("t = lam - 2",
     lam - 2,
     2*(lam - 1)**2*(lam**2 - 2*lam + 2)**2),
    ("t = -lam",
     -lam,
     2*(lam - 1)**2*(lam**2 - 2)**2),
    ("t = -(lam - 2)/(lam - 1)",
     -(lam - 2)/(lam - 1),
     2*(lam**2 - 2)**2/(lam - 1)**2),
    ("t = -lam/(lam - 1)",
     -lam/(lam - 1),
     2*(lam**2 - 2*lam + 2)**2/(lam - 1)**2),
]

for name, t_value, expected in cases:
    Bcore_at_t = Bcore.subs(t, t_value)
    Bcore_simplified = simplify(Bcore_at_t)
    expected_simplified = simplify(expected)
    diff_case = simplify(Bcore_simplified - expected_simplified)
    print(f"  {name}:")
    print(f"    B_core   = {factor(Bcore_simplified)}")
    print(f"    expected = {factor(expected_simplified)}")
    print(f"    diff     = {diff_case}")
    assert diff_case == 0, f"Proposition 5.1 FAILED for {name}"
    print(f"    VERIFIED")

# ----------------------------------------------------------------------
# Bonus: each value equals 2 * (rational square in Q(lam))
# ----------------------------------------------------------------------
print("\nBonus: each value is 2 * (rational square)")
print("-" * 72)

square_part = [
    (lam - 1)**2*(lam**2 - 2*lam + 2)**2,
    (lam - 1)**2*(lam**2 - 2)**2,
    (lam**2 - 2)**2/(lam - 1)**2,
    (lam**2 - 2*lam + 2)**2/(lam - 1)**2,
]

for i, (name, _, expected) in enumerate(cases):
    sq = square_part[i]
    diff_bonus = simplify(expected - 2*sq)
    print(f"  {name}: B_core = 2 * (square)   diff = {diff_bonus}")
    assert diff_bonus == 0
    # Sanity: 'sq' itself is a rational square in Q(lam)
    # (it is the square of (lam - 1)*(lam^2 - 2*lam + 2) etc.)

print()
print("=" * 72)
print("ALL VERIFICATIONS PASSED")
print("=" * 72)
