"""Optional floating-point replication. No archived data read. No files overwritten."""
import os
for name in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[name] = "2"
import numpy as np
import pyscf
from pyscf import scf, gto, fci, ao2mo, lib
lib.num_threads(2)
mol = gto.M(atom=[("He",(0,0,-2.8)), ("He",(0,0,2.8))],
            basis="aug-cc-pvdz", unit="Bohr", verbose=0)
mf = scf.RHF(mol).run(conv_tol=1e-13)
if not mf.converged or mol.nao != 18:
    raise RuntimeError("Check SCF or basis")
C = mf.mo_coeff
h = C.T @ mf.get_hcore() @ C
eri = ao2mo.kernel(mol,C)
with mol.with_rinv_zeta(1.0):
    wells = []
    for center in mol.atom_coords():
        with mol.with_rinv_origin(center):
            wells.append(mol.intor_symmetric("int1e_rinv"))
ops = np.array([C.T @ o @ C for o in [*mol.intor_symmetric("int1e_r",comp=3),
                                        wells[0]-wells[1]]])
print("PySCF",pyscf.__version__,"orbitals",mol.nao,flush=True)


def solve(field):
    solver = fci.direct_spin1.FCI(mol)
    solver.conv_tol = 1e-14
    solver.conv_tol_residual = 1e-10
    solver.lindep = 1e-24
    solver.max_cycle = 150
    solver.max_space = 30
    he = h+field
    en, v = solver.kernel(he,eri,len(C),mol.nelec,ecore=mol.energy_nuc())
    hv = solver.contract_2e(solver.absorb_h1e(he,eri,len(C),mol.nelec,.5),
                            v,len(C),mol.nelec)
    residual = np.linalg.norm(hv-(en-mol.energy_nuc())*v)
    if not solver.converged or not residual < 2e-10:
        raise ArithmeticError(residual)
    dm = solver.make_rdm1(v,len(C),mol.nelec)
    return en, -np.einsum("aij,ji->a",ops,dm)


def column(op,t):
    return (solve(t*op)[1]-solve(-t*op)[1])/(2*t)


def richardson(op):
    return (4*column(op,.0005)-column(op,.001))/3


# Include both transverse axes. The archive used cylindrical symmetry.
K = np.column_stack([richardson(op) for op in ops])
A = (K[:3,:3]+K[:3,:3].T)/2
v, d = K[3,:3], K[3,3]
c = np.linalg.solve(A,v)
predicted = d-v@c
vec = np.r_[-c,1.]
w = np.einsum("a,aij->ij",vec,ops)
print("d",d,"projection",v@c,"fraction",predicted/d,"coefficients",vec,flush=True)
base = solve(0.)[0]
for t in (.002,.001,.0005):
    ep,qp = solve(t*w)
    em,qm = solve(-t*w)
    column_w = (qp-qm)/(2*t)
    curvature = ((base-ep)+(base-em))/t**2
    q = vec@column_w
    dip = np.linalg.norm(column_w[:3])
    print("step",t,"dipole norm",dip,"slope",q,"curvature",curvature,"fraction",q/d,flush=True)
    if not (.9857 < q/d < .9859 and dip < 1e-6 and abs(q-predicted)<1e-6
            and abs(curvature-q)<1e-6):
        raise ArithmeticError("Replication outside comparison tolerances")
print("Numerical replication passed. Finite fields and a finite orbital basis.")
