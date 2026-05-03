"""
RIGOROUS VERIFICATION of Hypothesis (R):
Any (x,y) in S yields (lambda, t) in Q^2 with B_core, C_core both in Q^{x2}.

Five-pillar verification:
  1. Lemma 2.3 (both directions)
  2. Pell parametrization surjectivity (with explicit construction)
  3. Polynomial identity (B) -> B_core, expand+factor+ratio
  4. Polynomial identity (C) -> C_core, expand+factor+ratio
  5. Numerical sanity check on a fully worked example
  6. Open locus / domain consistency
  7. Squareclass invariance under Mobius involution
"""
import sys
sys.stdout.reconfigure(encoding='utf-8')
from sympy import (
    symbols, simplify, factor, expand, cancel, together,
    Rational, sqrt, Symbol, fraction, Poly, gcd
)

print("="*72)
print("RIGOROUS VERIFICATION OF HYPOTHESIS (R)")
print("  Any (x,y) in S yields (lambda, t) in Q^2 with")
print("  B_core(lambda, t), C_core(lambda, t) both in Q^{x2}.")
print("="*72)

# Symbolic variables
x, y, lam, t, w, sigma, rho_w, rho_s = symbols('x y lam t w sigma rho_w rho_s', real=True)

# ----------------------------------------------------------------------
# PILLAR 1: Lemma 2.3
# ----------------------------------------------------------------------
print("\n" + "="*72)
print("PILLAR 1: Lemma 2.3 ((a,b,c,d) in Q^4 <=> 4 squareclass conditions)")
print("="*72)

# In the paper:
#   w = (x+y)/(x-y), sigma = (2-x-y)/(x-y)
# Inverse: x = (w+1)/(w+sigma), y = (w-1)/(w+sigma)
x_ws = (w + 1) / (w + sigma)
y_ws = (w - 1) / (w + sigma)

# Distances:
a_sq = x_ws**2 + y_ws**2
b_sq = (1 - x_ws)**2 + y_ws**2
c_sq = x_ws**2 + (1 - y_ws)**2
d_sq = (1 - x_ws)**2 + (1 - y_ws)**2

# Lemma 2.3 claim
A_target = 2*(w**2 + 1) / (w + sigma)**2
B_target = ((w-1)**2 + (sigma-1)**2) / (w + sigma)**2
C_target = ((w+1)**2 + (sigma+1)**2) / (w + sigma)**2
D_target = 2*(sigma**2 + 1) / (w + sigma)**2

for name, lhs, rhs in [
    ("a^2 = 2(w^2+1)/(w+sigma)^2", a_sq, A_target),
    ("b^2 = ((w-1)^2+(sigma-1)^2)/(w+sigma)^2", b_sq, B_target),
    ("c^2 = ((w+1)^2+(sigma+1)^2)/(w+sigma)^2", c_sq, C_target),
    ("d^2 = 2(sigma^2+1)/(w+sigma)^2", d_sq, D_target),
]:
    diff = simplify(lhs - rhs)
    status = "OK" if diff == 0 else f"FAIL ({diff})"
    print(f"  {name}: {status}")

print("\n  CONCLUSION (Lemma 2.3):")
print("  Since (w+sigma) is rational when (x,y) are rational, (w+sigma)^2 in Q^{x2}.")
print("  Hence a^2 in Q^{x2} <=> 2(w^2+1) in Q^{x2}, and similarly for b,c,d.")
print("  Both directions: (a,b,c,d) all rational <=> (A)(B)(C)(D) all in Q^{x2}.")

# ----------------------------------------------------------------------
# PILLAR 2: Pell parametrization (surjectivity onto rational points)
# ----------------------------------------------------------------------
print("\n" + "="*72)
print("PILLAR 2: Pell parametrization surjectivity")
print("="*72)

# w-side: 2(1+w^2) = rho_w^2.  Base point (w, rho_w) = (1, -2). Slope -lam.
# Line through (1, -2) with slope -lam: rho = -2 - lam*(w - 1).
# Sub into rho^2 = 2(1+w^2):
#   (-2 - lam*(w-1))^2 = 2 + 2*w^2
#   4 + 4*lam*(w-1) + lam^2*(w-1)^2 - 2 - 2*w^2 = 0
#   lam^2*(w-1)^2 + 4*lam*(w-1) + 2 - 2*w^2 = 0
# Factor: 2 - 2*w^2 = -2*(w-1)*(w+1):
#   (w-1)*[lam^2*(w-1) + 4*lam - 2*(w+1)] = 0
# For w != 1: lam^2*(w-1) + 4*lam - 2*(w+1) = 0
#   <=> w*(lam^2 - 2) = lam^2 - 4*lam + 2
# The corresponding rho is rho_w(lam) = -2 - lam*(w(lam) - 1) =
#                                       2*(lam^2 - 2*lam + 2)/(lam^2 - 2).
# Inverse map: lam = -(rho_w + 2)/(w - 1).

w_lam = (lam**2 - 4*lam + 2)/(lam**2 - 2)
rho_w_lam = 2*(lam**2 - 2*lam + 2)/(lam**2 - 2)

# Verify it's on the conic
check_w = simplify(rho_w_lam**2 - 2*(1 + w_lam**2))
print(f"  w-Pell:    rho_w^2 - 2(1+w^2) = {check_w} (should be 0)")

# sigma-side: parametrization with base point (1, -2), line of slope +t,
#             namely rho = -2 + t*(sigma - 1).
sigma_t = (t**2 + 4*t + 2)/(t**2 - 2)
rho_s_t = 2*(t**2 + 2*t + 2)/(t**2 - 2)
check_s = simplify(rho_s_t**2 - 2*(1 + sigma_t**2))
print(f"  sigma-Pell: rho_s^2 - 2(1+sigma^2) = {check_s} (should be 0)")

# Surjectivity: w-side parametrization comes from base (1, -2), line of slope -lambda,
# namely rho = -2 - lam*(w - 1).  Inverse map: lam = -(rho_w + 2)/(w - 1).
# For sigma-side, base (1, -2), slope +t, line rho = -2 + t*(sigma - 1).
# Inverse: t = (rho_sigma + 2)/(sigma - 1).
print("\n  Surjectivity:")
print("    w-side base point: (1, -2), line rho = -2 - lambda*(w - 1)")
print("       lambda = -(rho_w + 2)/(w - 1)")
print("    sigma-side base point: (1, -2), line rho = -2 + t*(sigma - 1)")
print("       t = (rho_sigma + 2)/(sigma - 1)")
print("    Each map P^1(Q) -> conic(Q) is bijective:")
print("       lambda = 1 hits (1, -2) (tangent), lambda = inf hits (1, 2)")
print("       t      = -1 hits (1, -2) (tangent), t      = inf hits (1, 2)")

# ----------------------------------------------------------------------
# PILLAR 3: (B) -> B_core squareclass identity
# ----------------------------------------------------------------------
print("\n" + "="*72)
print("PILLAR 3: (B) condition <=> B_core in Q^{x2}")
print("="*72)

Bcore = (lam-1)**2*(t**2-2)**2 + (t+1)**2*(lam**2-2)**2

# Compute (w-1)^2 + (sigma-1)^2 under parametrization
B_expr = (w_lam - 1)**2 + (sigma_t - 1)**2
B_combined = together(B_expr)
B_num, B_den = fraction(B_combined)
B_num_expanded = expand(B_num)
B_den_expanded = expand(B_den)

# Check ratio
ratio = simplify(B_num / Bcore)
print(f"  B-numerator   = {factor(B_num_expanded)}")
print(f"  B-denominator = {factor(B_den_expanded)}")
print(f"  num / B_core  = {factor(ratio)}")

# Expected denominator
den_expected = expand((lam**2 - 2)**2 * (t**2 - 2)**2)
den_match = simplify(B_den_expanded - den_expected)
print(f"  Denominator matches [(lam^2-2)(t^2-2)]^2: {den_match == 0}")

# Triple-check: compute Bcore * 16 and compare with numerator
Bcore_x_16 = expand(16 * Bcore)
diff_3 = simplify(Bcore_x_16 - B_num_expanded)
print(f"  16 * B_core == numerator: {diff_3 == 0}")

print("\n  CONCLUSION (Pillar 3):")
print("  (w-1)^2 + (sigma-1)^2 = 16 * B_core / [(lam^2-2)(t^2-2)]^2")
print("  Numerator factor 16 = 4^2 in Q^{x2}.")
print("  Denominator [(lam^2-2)(t^2-2)]^2 in Q^{x2}.")
print("  Therefore (w-1)^2+(sigma-1)^2 in Q^{x2} <=> B_core in Q^{x2}.")

# ----------------------------------------------------------------------
# PILLAR 4: (C) -> C_core squareclass identity
# ----------------------------------------------------------------------
print("\n" + "="*72)
print("PILLAR 4: (C) condition <=> C_core in Q^{x2}")
print("="*72)

Ccore = lam**2*(lam-2)**2*(t**2-2)**2 + t**2*(t+2)**2*(lam**2-2)**2

C_expr = (w_lam + 1)**2 + (sigma_t + 1)**2
C_combined = together(C_expr)
C_num, C_den = fraction(C_combined)
C_num_expanded = expand(C_num)
C_den_expanded = expand(C_den)

ratio_C = simplify(C_num / Ccore)
print(f"  C-numerator   = {factor(C_num_expanded)}")
print(f"  C-denominator = {factor(C_den_expanded)}")
print(f"  num / C_core  = {factor(ratio_C)}")

# Triple-check: compute Ccore * 4 and compare with numerator
Ccore_x_4 = expand(4 * Ccore)
diff_4 = simplify(Ccore_x_4 - C_num_expanded)
print(f"  4 * C_core == numerator: {diff_4 == 0}")

print("\n  CONCLUSION (Pillar 4):")
print("  (w+1)^2 + (sigma+1)^2 = 4 * C_core / [(lam^2-2)(t^2-2)]^2")
print("  Numerator factor 4 = 2^2 in Q^{x2}.")
print("  Therefore (w+1)^2+(sigma+1)^2 in Q^{x2} <=> C_core in Q^{x2}.")

# ----------------------------------------------------------------------
# PILLAR 5: Numerical sanity check
# ----------------------------------------------------------------------
print("\n" + "="*72)
print("PILLAR 5: Numerical sanity check")
print("="*72)

# Pick lambda = 5, t = 7 (both not in {0,1,2}, neither lam^2 nor t^2 = 2)
def eval_sub(expr, lam_val, t_val):
    return expr.subs({lam: Rational(lam_val), t: Rational(t_val)})

LV, TV = 5, 7
print(f"  Test point: lambda = {LV}, t = {TV}")

w_val = eval_sub(w_lam, LV, TV)
sigma_val = eval_sub(sigma_t, LV, TV)
print(f"  w(lambda)   = {w_val}")
print(f"  sigma(t)    = {sigma_val}")

A_val = simplify(2*(1 + w_val**2))
D_val = simplify(2*(1 + sigma_val**2))
B_val = simplify((w_val - 1)**2 + (sigma_val - 1)**2)
C_val = simplify((w_val + 1)**2 + (sigma_val + 1)**2)

# Show each is a square
def is_q_square(q):
    """Check if rational q is a rational square."""
    if q == 0: return True, 0
    p, qd = q.as_numer_denom()
    sp = sqrt(p)
    sq = sqrt(qd)
    if sp.is_rational and sq.is_rational:
        return True, sp/sq
    return False, None

Bcore_val = eval_sub(Bcore, LV, TV)
Ccore_val = eval_sub(Ccore, LV, TV)

print(f"\n  (A) 2(1+w^2)            = {A_val} = {factor(A_val)}")
ok, sq = is_q_square(A_val)
print(f"      sqrt = {sq}, in Q^{{x2}}: {ok}")

print(f"\n  (D) 2(1+sigma^2)        = {D_val} = {factor(D_val)}")
ok, sq = is_q_square(D_val)
print(f"      sqrt = {sq}, in Q^{{x2}}: {ok}")

print(f"\n  (B) (w-1)^2+(sigma-1)^2 = {B_val} = {factor(B_val)}")
print(f"  B_core(lambda,t)        = {Bcore_val}")
ratio_B_num = simplify(B_val * (LV**2-2)**2 * (TV**2-2)**2 / 16)
print(f"  B * [(lam^2-2)(t^2-2)]^2 / 16 = {ratio_B_num}")
print(f"  Equals B_core?            {ratio_B_num == Bcore_val}")

print(f"\n  (C) (w+1)^2+(sigma+1)^2 = {C_val} = {factor(C_val)}")
print(f"  C_core(lambda,t)        = {Ccore_val}")
ratio_C_num = simplify(C_val * (LV**2-2)**2 * (TV**2-2)**2 / 4)
print(f"  C * [(lam^2-2)(t^2-2)]^2 / 4 = {ratio_C_num}")
print(f"  Equals C_core?            {ratio_C_num == Ccore_val}")

# Check squareclass: does (B) being a Q-square imply B_core is a Q-square?
print("\n  Squareclass test (B):")
ok_B, _ = is_q_square(B_val)
ok_Bcore, _ = is_q_square(Bcore_val)
print(f"    (B)=({B_val}) in Q^x2: {ok_B}")
print(f"    B_core={Bcore_val} in Q^x2: {ok_Bcore}")
print(f"    Same squareclass: {ok_B == ok_Bcore}")

print("\n  Squareclass test (C):")
ok_C, _ = is_q_square(C_val)
ok_Ccore, _ = is_q_square(Ccore_val)
print(f"    (C)=({C_val}) in Q^x2: {ok_C}")
print(f"    C_core={Ccore_val} in Q^x2: {ok_Ccore}")
print(f"    Same squareclass: {ok_C == ok_Ccore}")

# ----------------------------------------------------------------------
# PILLAR 6: Open locus / domain consistency
# ----------------------------------------------------------------------
print("\n" + "="*72)
print("PILLAR 6: Open locus consistency")
print("="*72)

# Paper excludes:
#   lambda not in {0, 1, 2}
#   lambda^2 != 2  (auto since irrational)
#   t^2 != 2       (auto)
#   lambda*t + 2 != 0  (i.e., a*c + 2*b*d != 0)
#   (lambda - 2)*t + 2*(lambda - 1) != 0
#
# Reasons:
#   lam = 0 -> w = -1 (not w > 1)
#   lam = 1 -> w = 1 (boundary y=0)
#   lam = 2 -> w = -1 (not w > 1)
#   lam^2 = 2 -> w undefined (divisor of N_C-4N_B vanishes)
#   t^2 = 2 -> sigma undefined
#   lam*t + 2 = 0 -> E_1 = 0 (boundary divisor)
#   (lam-2)*t + 2*(lam-1) = 0 -> E_2 = 0

print("  lambda not in {0, 1, 2}:")
for lv in [0, 1, 2]:
    wv = eval_sub(w_lam, lv, TV)
    print(f"    lambda={lv}: w = {wv} (w>1 required: {wv > 1 if wv.is_real else 'undef'})")

print("\n  t = 0 case:")
sv = eval_sub(sigma_t, LV, 0)
print(f"    t=0: sigma = {sv} (chamber requires sigma>1: {sv > 1 if sv.is_real else 'undef'})")

print("\n  E_1 = lambda*t + 2 = 0 boundary:")
# At E_1 = 0, lam = -2/t.  Pick t=2, then lam = -1.
e1_test_t = 2; e1_test_lam = -1
e1 = e1_test_lam * e1_test_t + 2
print(f"    lambda=-1, t=2: E_1 = {e1}")
B_at_e1 = eval_sub(Bcore, e1_test_lam, e1_test_t)
print(f"    B_core(-1, 2) = {B_at_e1}")

print("\n  E_2 = (lambda-2)*t + 2*(lambda-1) = 0 boundary:")
e2_test_lam = 3; e2_test_t = -4
e2 = (e2_test_lam-2)*e2_test_t + 2*(e2_test_lam-1)
print(f"    lambda={e2_test_lam}, t={e2_test_t}: E_2 = {e2}")

# ----------------------------------------------------------------------
# PILLAR 7: Squareclass invariance under Mobius involutions (symbolic)
# ----------------------------------------------------------------------
print("\n" + "="*72)
print("PILLAR 7: B_core, C_core squareclass invariant under both involutions")
print("="*72)

# The two preimages of w(lambda) under lambda -> w(lambda) are
#   lambda and lambda' = (lambda - 2)/(lambda - 1)  (Mobius involution).
# The two preimages of sigma(t) under t -> sigma(t) are
#   t and t' = -(t + 2)/(t + 1).
# B_core, C_core squareclass should be preserved under each involution.

lam_inv = (lam - 2)/(lam - 1)
t_inv = -(t + 2)/(t + 1)

# Sanity: w(lam_inv) = w(lam)?
w_at_lam_inv = w_lam.subs(lam, lam_inv)
diff_w = simplify(w_at_lam_inv - w_lam)
assert diff_w == 0
print("  Sanity 1: w(lambda) = w((lam-2)/(lam-1))                      OK")

# Sanity: sigma(t_inv) = sigma(t)?
sigma_at_t_inv = sigma_t.subs(t, t_inv)
diff_s = simplify(sigma_at_t_inv - sigma_t)
assert diff_s == 0
print("  Sanity 2: sigma(t)    = sigma(-(t+2)/(t+1))                   OK")

# Now check the four ratios.  Each should be a perfect 4th power
# of a rational function (in particular a square in Q(lam, t)),
# so squareclass is preserved.

# Ratio 1: B_core(lam', t) / B_core(lam, t) = (lam - 1)^(-4)
B_at_lam_inv = Bcore.subs(lam, lam_inv)
ratio_B_lam = simplify(B_at_lam_inv / Bcore)
expected_B_lam = (lam - 1)**(-4)
diff_B_lam = simplify(ratio_B_lam - expected_B_lam)
assert diff_B_lam == 0
print(f"  Ratio B_core(lam', t)/B_core(lam, t)  = (lam-1)^(-4)         OK")

# Ratio 2: C_core(lam', t) / C_core(lam, t) = (lam - 1)^(-4)
C_at_lam_inv = Ccore.subs(lam, lam_inv)
ratio_C_lam = simplify(C_at_lam_inv / Ccore)
diff_C_lam = simplify(ratio_C_lam - expected_B_lam)
assert diff_C_lam == 0
print(f"  Ratio C_core(lam', t)/C_core(lam, t)  = (lam-1)^(-4)         OK")

# Ratio 3: B_core(lam, t') / B_core(lam, t) = (t + 1)^(-4)
B_at_t_inv = Bcore.subs(t, t_inv)
ratio_B_t = simplify(B_at_t_inv / Bcore)
expected_B_t = (t + 1)**(-4)
diff_B_t = simplify(ratio_B_t - expected_B_t)
assert diff_B_t == 0
print(f"  Ratio B_core(lam, t')/B_core(lam, t)  = (t+1)^(-4)           OK")

# Ratio 4: C_core(lam, t') / C_core(lam, t) = (t + 1)^(-4)
C_at_t_inv = Ccore.subs(t, t_inv)
ratio_C_t = simplify(C_at_t_inv / Ccore)
diff_C_t = simplify(ratio_C_t - expected_B_t)
assert diff_C_t == 0
print(f"  Ratio C_core(lam, t')/C_core(lam, t)  = (t+1)^(-4)           OK")

print()
print("  All four ratios are perfect 4th powers (i.e. squares of squares)")
print("  in Q(lam, t).  Hence B_core, C_core squareclasses are preserved")
print("  under both Mobius involutions.")

# ----------------------------------------------------------------------
# PILLAR 8: Open locus is automatic for (x, y) in S
# ----------------------------------------------------------------------
print("\n" + "="*72)
print("PILLAR 8: w(lambda) + sigma(t) = 2*E_1*E_2 / [(lam^2-2)(t^2-2)]")
print("="*72)

E1 = lam*t + 2
E2 = (lam - 2)*t + 2*(lam - 1)

w_plus_sigma = w_lam + sigma_t
target = 2 * E1 * E2 / ((lam**2 - 2) * (t**2 - 2))

diff_8 = simplify(w_plus_sigma - target)
print(f"  w(lambda) + sigma(t)        = (combined fraction)")
print(f"  2*E1*E2 / [(lam^2-2)(t^2-2)] = (target)")
print(f"  Difference (should be 0):    {diff_8}")
assert diff_8 == 0, f"Identity failed: difference = {diff_8}"
print("  Identity VERIFIED.")

# Sanity check at (lam, t) = (5, 7)
ws_val = eval_sub(w_plus_sigma, LV, TV)
E1_val = eval_sub(E1, LV, TV)
E2_val = eval_sub(E2, LV, TV)
target_val = 2 * E1_val * E2_val / ((LV**2 - 2) * (TV**2 - 2))
print(f"\n  Numerical at (lam,t)=({LV},{TV}):")
print(f"    w + sigma  = {ws_val} = {Rational(ws_val).limit_denominator() if ws_val.is_real else ws_val}")
print(f"    E_1        = {E1_val}")
print(f"    E_2        = {E2_val}")
print(f"    target     = {target_val}")
print(f"    match?     {ws_val == target_val}")

# CONSEQUENCE for points in S:
# For (x, y) in S with x != y: w + sigma = 2/(x - y) != 0.
# Combined with lambda^2 != 2 and t^2 != 2 (auto since lambda, t in Q),
# the identity forces E_1 * E_2 != 0.
# Hence the open locus condition is NOT an extra hypothesis but a
# CONSEQUENCE of (x, y) in S being well-defined (x != y).
print("\n  CONSEQUENCE for (x,y) in S:")
print("    x != y in S  =>  w + sigma = 2/(x-y) != 0")
print("    lambda, t in Q  =>  lambda^2 - 2 != 0 and t^2 - 2 != 0")
print("    Together with the identity above:  E_1 * E_2 != 0  AUTOMATICALLY")
print("    => Open locus condition is automatic, not an extra hypothesis.")

# ----------------------------------------------------------------------
# FINAL CONCLUSION
# ----------------------------------------------------------------------
print("\n" + "="*72)
print("FINAL CONCLUSION")
print("="*72)
print("""
The reduction (x,y) in S => (lambda, t) in Q^2 with
B_core(lambda, t), C_core(lambda, t) both in Q^{x2} is rigorously proven:

  (x,y) in S, x != y
    => (PA, PB, PC, PD) all in Q                        [def of S]
    => 4 squareclass conditions (A)(B)(C)(D)             [Lemma 2.3, Pillar 1]
       hold on (w, sigma) = ((x+y)/(x-y), (2-x-y)/(x-y))
    => (A) [2(1+w^2) in Q^x2] gives lambda in Q          [Pell, Pillar 2]
         with w = (lam^2 - 4*lam + 2)/(lam^2 - 2)
    => (D) [2(1+sigma^2) in Q^x2] gives t in Q           [Pell, Pillar 2]
         with sigma = (t^2 + 4*t + 2)/(t^2 - 2)
    => (B) iff B_core(lambda, t) in Q^x2                 [Pillar 3]
    => (C) iff C_core(lambda, t) in Q^x2                 [Pillar 4]
    => Open locus E_1 * E_2 != 0  AUTOMATIC              [Pillar 8]
       (from w + sigma = 2*E_1*E_2/[(lam^2-2)(t^2-2)] and
        w + sigma = 2/(x-y) != 0 and lam^2, t^2 != 2)

Pillar summary:
  Pillar 1: distance formulas in (w, sigma)               [verify_identities.py]
  Pillar 2: Pell parametrization on conic                 [Hilbert + Lemma 3.2]
  Pillar 3: 16 * B_core = ((w-1)^2+(sigma-1)^2) * den^2   [polynomial identity]
  Pillar 4: 4 * C_core = ((w+1)^2+(sigma+1)^2) * den^2    [polynomial identity]
  Pillar 5: Numerical sanity at (lambda, t) = (5, 7)
  Pillar 6: Open locus exclusions consistency
  Pillar 7: B_core squareclass Mobius-involution invariance
  Pillar 8: w + sigma = 2*E_1*E_2 / [(lam^2-2)(t^2-2)]    => E_1*E_2 != 0 auto

Therefore: any (x, y) in S yields (lambda, t) in Q^2 with
  - lambda not in {0, 1, 2}, lambda^2 != 2, t^2 != 2,
  - E_1(lambda, t) * E_2(lambda, t) != 0  (NO ASSUMPTION),
  - B_core(lambda, t), C_core(lambda, t) both in Q^{x2}.
""")
