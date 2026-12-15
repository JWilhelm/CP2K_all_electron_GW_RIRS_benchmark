"""Contracted atomic orbitals of any element as the core part of an all-electron GW basis.
The occupied orbitals of the free atom (PBE, spherically averaged ground-state occupation of pyscf.data.elements;
non-relativistic, or spin-free X2C with --sfx2c) are contracted over the uncontracted primitives of dyall-v3z with
exponents above `smallest_exponent` (0.1 bohr^-2), one contracted function per occupied orbital.
For every orbital the script prints its energy and the weight outside the primitives with exponent > alpha for
alpha = 20 and 30 bohr^-2 (1 - <phi|P_steep|phi>): an orbital frozen in GW (GW%FROZEN_CORE_BELOW_VBM) must have a
weight below 1e-3 there, otherwise the frozen-core check of CP2K stops.
Usage: atomic_orbital_basis.py [--sfx2c] <element> [<element> ...]; writes BASIS_atomic_orbitals[_sfx2c] with basis name
atomic-orbitals[-sfx2c] for every element."""
import sys
import numpy as np
from pyscf import gto, dft
from pyscf.data import elements

smallest_exponent = 0.1
scalar_relativistic = "--sfx2c" in sys.argv
element_list = [x for x in sys.argv[1:] if not x.startswith("--")]


def prim_overlap(l, a, b):
    return (2 * np.sqrt(np.outer(a, b)) / np.add.outer(a, b)) ** (l + 1.5)


def occupied_atomic_orbitals(element):
    """{l: (exponents, coefficients[n_prim, n_orbital], orbital energies)}, coefficients of normalised primitives"""
    electrons_per_l = elements.CONFIGURATION[elements.charge(element)]
    lmax = max(l for l, n in enumerate(electrons_per_l) if n > 0)
    exps = {}
    for shell in gto.uncontract(gto.load("dyall-v3z", element)):
        if shell[0] <= lmax and shell[1][0] > smallest_exponent:
            exps.setdefault(shell[0], []).append(shell[1][0])
    exps = {l: np.array(sorted(set(e), reverse=True)) for l, e in exps.items()}
    mol = gto.M(atom=[[element, (0, 0, 0)]], basis={element: [[l, [e, 1.0]] for l in exps for e in exps[l]]},
                spin=elements.charge(element) % 2, verbose=0)
    mol.spin = 0  # spherical fractional occupation from spherical_occupation, also for an odd number of electrons
    labels = mol.ao_labels(fmt=False)
    ao_l = np.array(["spdfg".index(x[2][-1]) for x in labels])
    mf = dft.RKS(mol).sfx2c1e() if scalar_relativistic else dft.RKS(mol)
    mf.xc = "pbe"; mf.grids.level = 6; mf.conv_tol = 1e-11

    def spherical_occupation(mo_energy=None, mo_coeff=None):
        """electrons of each l filled into the lowest orbitals of that l, the same fraction for all m of a shell"""
        mo_l = np.argmax([np.sum(mo_coeff[ao_l == l] ** 2, axis=0) for l in range(lmax + 1)], axis=0)
        occ = np.zeros(len(mo_energy))
        for l in range(lmax + 1):
            shell_capacity = 2 * (2 * l + 1)
            for k, i in enumerate(np.argsort(np.where(mo_l == l, mo_energy, np.inf))[:np.count_nonzero(mo_l == l)]):
                electrons_in_shell = np.clip(electrons_per_l[l] - (k // (2 * l + 1)) * shell_capacity, 0, shell_capacity)
                occ[i] = electrons_in_shell / (2 * l + 1)
        return occ

    mf.get_occ = spherical_occupation
    energy = mf.kernel()
    occ = mf.get_occ(mf.mo_energy, mf.mo_coeff)
    orbitals = {}
    for i in np.flatnonzero(occ > 0):
        c = mf.mo_coeff[:, i]
        l = int(np.argmax([np.sum(c[ao_l == l] ** 2) for l in range(lmax + 1)]))
        u, _, _ = np.linalg.svd(c[ao_l == l].reshape(len(exps[l]), 2 * l + 1))
        radial = u[:, 0] * np.sign(u[np.argmax(abs(u[:, 0])), 0])
        known = orbitals.setdefault(l, [])
        if not any(abs(mf.mo_energy[i] - e) < 1e-6 for e, _ in known):
            known.append((mf.mo_energy[i], radial))
    print("%s atom: PBE energy %.6f Ha, %s" % (element, energy, "spin-free X2C" if scalar_relativistic else "non-relativistic"))
    print("  orbital  energy (eV)  weight outside exponents > 20   > 30")
    result = {}
    for l, v in sorted(orbitals.items()):
        v.sort(key=lambda x: x[0])
        e, d = exps[l], np.array([r for _, r in v]).T
        s = prim_overlap(l, e, e)
        for k, (energy_k, r) in enumerate(v):
            r = r / np.sqrt(r @ s @ r)
            weights = []
            for alpha in (20.0, 30.0):
                steep = e > alpha
                proj = np.linalg.solve(s[np.ix_(steep, steep)], s[steep] @ r)
                weights.append(1.0 - (s[steep] @ r) @ proj)
            print("  %d%s %14.2f %22.1e %12.1e" % (k + l + 1, "spdf"[l], energy_k * 27.211386, *weights))
        result[l] = (e, d)
    return result


suffix = ("-sfx2c", "_sfx2c") if scalar_relativistic else ("", "")
name = "atomic-orbitals" + suffix[0]
lines = ["# Occupied orbitals of the free atom (PBE%s, spherical occupation), contracted over the dyall-v3z primitives with"
         " exponents > %g (atomic_orbital_basis.py)" % (", spin-free X2C" if scalar_relativistic else "", smallest_exponent)]
for element in element_list:
    orbitals = occupied_atomic_orbitals(element)
    lines.append("%s %s\n %d" % (element, name, len(orbitals)))
    for l, (e, d) in sorted(orbitals.items()):
        lines.append(" 1 %d %d %d %d" % (l, l, len(e), d.shape[1]))
        lines += ["  %22.12f" % x + "".join(" %20.14f" % y for y in row) for x, row in zip(e, d)]
open("BASIS_atomic_orbitals" + suffix[1], "w").write("\n".join(lines) + "\n")
print("written BASIS_atomic_orbitals" + suffix[1])
