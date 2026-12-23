"""Floating-point check of static FCI response at zero field, without finite differences.

Python 3.12, PySCF 2.15.0, NumPy 2.2.6 and SciPy 1.15.3.
No input files. Run python -I -B zero_field.py. This computes no certified error bound.
"""
import os
for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "2"

import numpy as np
import pyscf
from pyscf import ao2mo, fci, gto, lib, scf
from scipy.sparse.linalg import LinearOperator, cg

lib.num_threads(2)


def response():
    mol = gto.M(atom=[("He", (0, 0, -2.8)), ("He", (0, 0, 2.8))],
                basis="aug-cc-pvdz", unit="Bohr", verbose=0)
    mf = scf.RHF(mol).run(conv_tol=1e-13)
    if not mf.converged or mol.nao != 18:
        raise ArithmeticError("Unexpected reference basis or unconverged RHF")
    C = mf.mo_coeff
    n, ne = C.shape[1], mol.nelec
    h = C.T @ mf.get_hcore() @ C
    eri = ao2mo.kernel(mol, C)
    ops = list(mol.intor_symmetric("int1e_r", comp=3))
    wells = []
    with mol.with_rinv_zeta(1.0):
        for center in mol.atom_coords():
            with mol.with_rinv_origin(center):
                wells.append(mol.intor_symmetric("int1e_rinv"))
    ops.append(wells[0] - wells[1])

    solver = fci.direct_spin1.FCI(mol)
    solver.conv_tol = 1e-14
    solver.conv_tol_residual = 1e-10
    solver.lindep = 1e-24
    solver.max_cycle = 150
    solver.max_space = 30
    # Drop the common nuclear constant both in E and in every Hamiltonian action.
    energy, psi = solver.kernel(h, eri, n, ne, ecore=0.)
    g = np.asarray(psi).ravel()
    g /= np.linalg.norm(g)
    h2 = solver.absorb_h1e(h, eri, n, ne, .5)

    def shifted(v):
        return np.asarray(solver.contract_2e(h2, v.reshape(psi.shape), n, ne)).ravel() - energy*v

    def project(v):
        return v - g*(g@v)

    def apply(v):
        # Give the excluded ground-state direction a unit eigenvalue.
        return project(shifted(project(v))) + g*(g@v)

    residual = np.linalg.norm(shifted(g))
    print("PySCF", pyscf.__version__, "FCI dimension", g.size, "residual", residual, flush=True)
    if not solver.converged or not residual < 2e-10:
        raise ArithmeticError("Ground-state residual too large")

    def drive(op):
        return project(np.asarray(solver.contract_1e(C.T@op@C, psi, n, ne)).ravel())

    rhs = np.column_stack([drive(op) for op in ops])
    L = LinearOperator((g.size, g.size), matvec=apply, dtype=float)

    def solve(v):
        x, info = cg(L, v, rtol=1e-11, atol=0., maxiter=180)
        error = np.linalg.norm(L@x - v)/np.linalg.norm(v)
        print("relative response residual", error, flush=True)
        if info or not error < 2e-11:
            raise ArithmeticError((info, error))
        return project(x)

    # x is minus the first-order wavefunction for the convention H+tO.
    X = np.column_stack([solve(v) for v in rhs.T])
    K = 2*rhs.T@X
    print("K [x, y, z, b]", np.array2string(K, precision=13))
    skew = np.max(np.abs(K-K.T))
    print("reciprocity defect", skew)
    if not (skew < 1e-10 and np.linalg.eigvalsh((K+K.T)/2).min() > 0):
        raise ArithmeticError("Response symmetry or positivity")
    A, v, d = K[:3, :3], K[:3, 3], K[3, 3]
    c = np.linalg.solve(A, v)
    w = np.r_[-c, 1.]
    drive_w = drive(sum(wi*op for wi, op in zip(w, ops)))
    xw = solve(drive_w)
    dip = np.linalg.norm(2*rhs[:, :3].T@xw)
    value = 2*drive_w@xw
    print("c", c, "d", d, "projection", v@c, "w response", value,
          "remaining fraction", value/d, "dipole norm", dip)
    if not (dip < 1e-9 and abs(value - (d-v@c)) < 1e-10 and .9857 < value/d < .9859):
        raise ArithmeticError("Response comparison failed")
    return mol, C, psi, X, xw, c


if __name__ == "__main__":
    response()
