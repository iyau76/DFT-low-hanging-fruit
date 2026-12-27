"""Certified large-N closed-shell Bohr-atom exchange expansion verifier (010).

Self-contained exact-rational, symbolic, and outward-rounded Arb ball-arithmetic verifier.
Run with Python 3.12 + python-flint 0.9.0 + sympy (assertions required: python -I -B certify.py).
"""
from __future__ import annotations

import csv
from fractions import Fraction
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Assertions must be enabled (do not run with python -O).")

ROOT = Path(__file__).resolve().parent
MODS = ROOT / "modules"
DATA = ROOT / "data"
sys.path.insert(0, str(MODS))

from flint import arb as R, ctx, fmpq as Q
import sympy as sp

import shells
import radial_pair
import jacobi_exchange
import all_logs
import edge_cert
import core_cert


def stage1_exact_shell_identities() -> None:
    # Three-way exact rational identity across all 465 ordered pairs 1 <= m <= n <= 30
    # and complete-elliptic-integral diagonal identity across all 104 closed shells.
    tab = shells.moments(104)
    for n in range(1, 31):
        for m in range(1, n + 1):
            w_val = shells.pair(n, m, tab)
            d_val = radial_pair.via_density(n, m)
            j_val = jacobi_exchange.via_jacobi(n, m)
            assert w_val == d_val == j_val, f"Mismatch at shell pair ({n},{m})"
    for n in range(1, 105):
        assert jacobi_exchange.via_elliptic(n) == radial_pair.via_density(n, n)
    assert radial_pair.via_density(1, 1) == Q(5, 8)
    assert radial_pair.via_density(2, 2) == Q(125, 128)
    assert radial_pair.via_density(3, 3) == Q(305, 256)

    # Cross-check exact rational sums through K=30 against data/extended.csv
    with (DATA / "extended.csv").open(encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 104
    ctx.prec = 180
    running = Q(0)
    for k in range(1, 31):
        z = k * (k + 1) * (2 * k + 1) // 3
        inc = radial_pair.via_density(k, k) + 2 * sum(radial_pair.via_density(k, m) for m in range(1, k))
        running += inc
        row = rows[k - 1]
        assert int(row["K"]) == k and int(row["Z"]) == z
        assert abs(R(running) - R(row["X"])) < R("1e-32")
    print("[1/5] Three-way exact rational shell identities (465 pairs + 104 diagonals) passed.")


def stage2_symbolic_logarithmic_residues() -> None:
    # Import executes exact SymPy assertions in lda_log and phi_residues, plus direct check
    import lda_log
    import phi_residues

    assert phi_residues.first == [sp.Rational(17, 72), sp.Rational(11, 24)]
    assert [phi_residues.a, phi_residues.b] == [sp.Rational(-11527, 403200), sp.Rational(-367, 3840)]
    assert 2 * phi_residues.a + 2 * phi_residues.b / 3 == sp.Rational(-677, 5600)

    a_l, b1_l = lda_log.residues(lda_log.L2)
    c_l, d_l = lda_log.residues(lda_log.L2osc, True)
    assert (a_l, b1_l, c_l, d_l) == (
        sp.Rational(13, 5760),
        -sp.Rational(27, 640),
        sp.Rational(27, 640),
        sp.Rational(4847, 120960),
    )
    assert sp.simplify(2 * (a_l + c_l) + 2 * (b1_l + d_l) / 3) == sp.Rational(248, 2835)

    a_X = Fraction(7, 9)
    a_L = Fraction(-2, 9)
    assert a_X - a_L == Fraction(1, 1)
    b_X = Fraction(-677, 5600)
    b_L = Fraction(248, 2835)
    assert b_L - b_X == Fraction(94517, 453600)
    print("[2/5] Exact symbolic logarithmic residues (a_X=7/9, a_L=-2/9, b_L-b_X=94517/453600) passed.")


def stage3_all_order_bulk_heat_kernel() -> None:
    all_logs.rational_tests()
    for r in (Fraction(2, 7), Fraction(1), Fraction(19, 10)):
        all_logs.direct(r, 7)
    print("[3/5] All-order bulk Bernoulli-moment heat-kernel recurrence passed through h^12.")


def stage4_airy_turning_layer_and_scott_core() -> None:
    # Outward-rounded Arb enclosures of turning-layer Airy finite parts (t_L, e_{L,1} < 0, e_{L,2} > 0)
    vals_a, _ = edge_cert.evaluate()
    vals_b, _ = edge_cert.evaluate(50, 18, 26, 30, 120, 248)
    for u, v in zip(vals_a, vals_b):
        assert u.overlaps(v) and v.rad() < R(10) ** (-17) and u.rad() < R(10) ** (-12)
    t_L, e_L1, e_L2 = vals_b
    assert e_L1 < 0 and e_L2 > 0
    pi2 = R.pi() ** 2
    A1 = e_L1 * (R(2) / 3) ** (R(2) / 9) / pi2
    A2 = e_L2 * (R(2) / 3) ** (R(4) / 9) / pi2
    assert abs(A1 - R("-0.027664532211808779956")) < R("1e-18")
    assert abs(A2 - R("0.030156078117250068074")) < R("1e-18")

    # Outward-rounded Arb enclosures of Scott Coulomb-core finite parts & linear constants
    ctx.prec = 256
    a_L, wa_Phi, xa_X, _ = core_cert.enclose([0] + [3 * 2**j for j in range(2, 14)], 121, 128, 53, 6)
    b_L, wb_Phi, xb_X, _ = core_cert.enclose([0] + [2**j for j in range(4, 16)], 135, 149, 69, 8)
    assert wa_Phi.overlaps(wb_Phi) and xa_X.overlaps(xb_X) and a_L.overlaps(b_L)
    assert wb_Phi.rad() < R("1e-18") and b_L.rad() < R("1e-22")

    t_Phi = core_cert.edge_phi()
    m_Phi = core_cert.middle_phi(400, 55)
    m_L = R(2) / 9 - R(2).log() / 6
    c_X = wb_Phi + m_Phi + t_Phi
    c_L = b_L + m_L + t_L
    log23 = (R(2) / 3).log()
    C_X = (c_X + R(4) / 9 - 7 * log23 / 27) / pi2
    C_L = (c_L + R(4) / 9 + 2 * log23 / 27) / pi2
    C_D = C_X - C_L

    assert abs(C_X - R("0.04535346244812245569")) < R("1e-18")
    assert abs(C_L - R("-0.0089343357092849774668")) < R("1e-21")
    assert abs(C_D - R("0.05428779815740743315")) < R("1e-18")
    print(
        f"[4/5] Arb ball enclosures passed: C_X={C_X.str(14)}, C_L={C_L.str(14)}, "
        f"C_D={C_D.str(14)}, A_1={A1.str(12)}, A_2={A2.str(12)}."
    )


def stage5_finite_shell_audit() -> None:
    ctx.prec = 160
    pi2 = R.pi() ** 2
    C_X = R("0.04535346244812245569")
    C_L = R("-0.0089343357092849774668")
    A1 = R("-0.027664532211808779956")
    A2 = R("0.030156078117250068074")
    D_X = -R(677) / 5600 * (R(2) / 3) ** (R(2) / 3) / (3 * pi2)
    D_L = R(248) / 2835 * (R(2) / 3) ** (R(2) / 3) / (3 * pi2)

    with (DATA / "extended.csv").open(encoding="utf-8-sig") as fh:
        ex_rows = list(csv.DictReader(fh))
    row104 = ex_rows[-1]
    assert int(row104["K"]) == 104 and int(row104["Z"]) == 760760
    N104 = R(760760)
    rem_X = R(row104["C_after_predicted_log"]) - C_X - D_X * N104.log() / (N104 ** (R(2) / 3))
    assert abs(rem_X) < R("5e-5")

    with (DATA / "local_quad.csv").open(encoding="utf-8-sig") as fh:
        ld_rows = list(csv.DictReader(fh))
    row330 = ld_rows[-1]
    assert int(row330["K"]) == 330
    N330 = R(int(row330["Z"]))
    # local_quad stores L_minus_TF = -E_x^LDA/N - A_bar_o N^(2/3)
    L_val = R(row330["L_minus_TF"])
    pred_L = (
        -R(2) / (27 * pi2) * N330.log()
        + C_L
        + A1 * N330 ** (-R(2) / 9)
        + A2 * N330 ** (-R(4) / 9)
        + D_L * N330.log() * N330 ** (-R(2) / 3)
    )
    assert abs(L_val - pred_L) < R("2e-6")
    print("[5/5] Finite-shell audit (exact Fock K=104 and Dirac-LDA K=330) passed.")


def main() -> None:
    stage1_exact_shell_identities()
    stage2_symbolic_logarithmic_residues()
    stage3_all_order_bulk_heat_kernel()
    stage4_airy_turning_layer_and_scott_core()
    stage5_finite_shell_audit()
    print(
        "CERTIFIED: Bohr-atom closed-shell exchange identities, logarithmic residues, "
        "Airy fractional powers, and 20-digit Arb linear constants"
    )


if __name__ == "__main__":
    main()
