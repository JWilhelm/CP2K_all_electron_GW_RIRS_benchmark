"""Core/valence split of an all-electron basis for any elements: every contracted function
phi = sum_p d_p g_p of the core basis is split into its steep part (primitives with exponent > alpha_split) and its
smooth part (exponents <= alpha_split):
  CORE basis    = the steep parts (the first ones are the steep parts of the core orbitals),
  VALENCE basis = the smooth parts of the core basis (with --valence-from-both) and of the valence basis
                  (e.g. aug-TZVP-MOLOPT-GTH-tier-2-q20).
Per atom and angular momentum both lists are Gram-Schmidt orthogonalised in this order; a function whose remainder has
a squared norm below the dependence threshold is dropped. Core and valence functions are written as separate sets, so a
set is a core set when all of its exponents exceed alpha_split (GW%SEPARATE_CORE_VALENCE_BASIS in the CP2K input).
alpha_split is one value or a comma-separated list per angular momentum l = 0, 1, 2, ... (the last value holds for all
higher l).
Usage: core_valence_split_basis.py <core basis file> <core basis name> <alpha_split> <out file> <out name>
                                   <valence basis file> <element>=<valence basis name> [<element>=<name> ...]
                                   [--valence-from-both] [--dependence-threshold <remainder norm^2 of valence functions,
                                   default 1e-6>]"""
import sys
import numpy as np

positional = [x for x in sys.argv[1:] if not x.startswith("--")]
if "--dependence-threshold" in sys.argv:
    positional.remove(sys.argv[sys.argv.index("--dependence-threshold") + 1])
basis_file, core_name = positional[0], positional[1]
alpha_per_l = [float(x) for x in positional[2].split(",")]
out_file, out_name, valence_file = positional[3], positional[4], positional[5]
valence_names = dict(x.split("=") for x in positional[6:])
names = {el: core_name for el in valence_names}
valence_from_both = "--valence-from-both" in sys.argv
# threshold for the valence functions only; core functions are dropped below 1e-6
dependence_threshold = float(sys.argv[sys.argv.index("--dependence-threshold") + 1]) if "--dependence-threshold" in sys.argv else 1e-6


def alpha_split(l):
    return alpha_per_l[min(l, len(alpha_per_l) - 1)]


def read_cp2k_basis(element, name, file_name):
    """list of (l, exponents, coefficients[n_prim, n_contr])"""
    lines = [x.split("#")[0].split() for x in open(file_name)]
    lines = [x for x in lines if x]
    i = next(k for k, x in enumerate(lines) if len(x) >= 2 and x[0].lower() == element.lower() and name in x[1:])
    n_set, i, shells = int(lines[i + 1][0]), i + 2, []
    for _ in range(n_set):
        _, lmin, lmax, n_prim = [int(x) for x in lines[i][:4]]
        n_c = [int(x) for x in lines[i][4:]]
        block = np.array([[float(y.replace("D", "E")) for y in x] for x in lines[i + 1:i + 1 + n_prim]])
        col = 1
        for l, n in zip(range(lmin, lmax + 1), n_c):
            shells.append((l, block[:, 0], block[:, col:col + n]))
            col += n
        i += 1 + n_prim
    return shells


def prim_overlap(l, a, b):
    return (2 * np.sqrt(np.outer(a, b)) / np.add.outer(a, b)) ** (l + 1.5)


def merged(shells, l):
    """all functions of angular momentum l on one common primitive set: exponents, coefficients[n_prim, n_func]"""
    sel = [s for s in shells if s[0] == l]
    exps = np.unique(np.concatenate([s[1] for s in sel]))[::-1]
    cols = []
    for _, e, c in sel:
        for j in range(c.shape[1]):
            v = np.zeros(len(exps))
            for x, y in zip(e, c[:, j]):
                v[np.argmin(abs(exps - x))] += y
            cols.append(v)
    return exps, np.array(cols).T


def gram_schmidt(d, s, threshold):
    """orthonormal functions from the columns of d in order; drops columns with remainder norm^2 < threshold"""
    kept, dropped = [], []
    for j in range(d.shape[1]):
        v = d[:, j].copy()
        norm0 = v @ s @ v
        if norm0 < 1e-30:
            continue
        v /= np.sqrt(norm0)
        for u in kept:
            v -= u * (u @ s @ v)
        norm = v @ s @ v
        if norm < threshold:
            dropped.append((j, norm))
            continue
        kept.append(v / np.sqrt(norm))
    return np.array(kept).T, dropped


out = ["# Core/valence split (alpha_split = %s bohr^-2 for l = 0, 1, ...) of %s, valence functions from %s %s%s; "
       "core_valence_split_basis.py" % (positional[2], core_name, valence_file,
                                        " ".join("%s=%s" % x for x in valence_names.items()),
                                        " and from the first basis" if valence_from_both else ""),
       "# core sets (all exponents > alpha_split) first, then the valence sets (all exponents <= alpha_split)"]
for el, name in names.items():
    core_shells = read_cp2k_basis(el, name, basis_file)
    valence_shells = read_cp2k_basis(el, valence_names[el], valence_file)
    if valence_from_both:
        valence_shells = core_shells + valence_shells
    shells = core_shells + valence_shells
    sets = []
    for part, part_shells in (("core", core_shells), ("valence", valence_shells)):
        for l in sorted({s[0] for s in part_shells}):
            exps, d = merged(part_shells, l)
            rows = exps > alpha_split(l) if part == "core" else exps <= alpha_split(l)
            if not rows.any():
                continue
            e = exps[rows]
            s = prim_overlap(l, e, e)
            funcs, dropped = gram_schmidt(d[rows], s, dependence_threshold if part == "valence" else 1e-6)
            if funcs.size == 0:
                continue
            sets.append((l, e, funcs))
            print("%-2s l=%d %-7s %2d primitives (%.4g..%.4g), %d of %d functions kept, dropped (column, remainder norm^2): %s"
                  % (el, l, part, len(e), e.min(), e.max(), funcs.shape[1], d.shape[1],
                     ", ".join("%d %.1e" % x for x in dropped) or "none"))
    # check: every original contracted function in the span of the union (same atom, same l)
    for l in sorted({s[0] for s in shells}):
        exps, d = merged(shells, l)
        s = prim_overlap(l, exps, exps)
        u = np.zeros((len(exps), 0))
        for ll, e, f in sets:
            if ll == l:
                full = np.zeros((len(exps), f.shape[1]))
                full[np.isin(exps, e)] = f
                u = np.hstack([u, full])
        if u.shape[1] == 0:
            print("%-2s l=%d: no function of the core or valence basis (the valence basis has no function of this l)"
                  % (el, l))
            continue
        g = u.T @ s @ u
        proj = u @ np.linalg.solve(g, u.T @ s @ d)
        res = np.einsum("pi,pq,qi->i", d - proj, s, d - proj) / np.einsum("pi,pq,qi->i", d, s, d)
        print("%-2s l=%d: largest relative remainder of an original function outside the union %.1e; smallest overlap "
              "eigenvalue of the union (normalised) %.1e" % (el, l, res.max(), np.linalg.eigvalsh(g).min()))
    out.append("%s %s\n %d" % (el, out_name, len(sets)))
    for l, e, f in sets:
        out.append(" 1 %d %d %d %d" % (l, l, len(e), f.shape[1]))
        out += ["  %22.12f" % x + "".join(" %20.14f" % y for y in row) for x, row in zip(e, f)]
open(out_file, "w").write("\n".join(out) + "\n")
print("written", out_file)
