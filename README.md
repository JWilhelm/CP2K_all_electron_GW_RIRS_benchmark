# Benchmark: all-electron G₀W₀ band structures with k-points in the RI-RS GW code of CP2K

This repository contains the inputs, outputs, basis sets and scripts of the benchmark for the CP2K pull request
"All-electron G₀W₀ band structures with k-points in the RI-RS GW code". The pull request adds the keywords
`PROPERTIES%BANDSTRUCTURE%GW%SEPARATE_CORE_VALENCE_BASIS` and `PROPERTIES%BANDSTRUCTURE%GW%FROZEN_CORE_BELOW_VBM`.
Tested is whether all-electron G₀W₀@PBE band gaps agree with the gaps from GTH pseudopotentials and from VASP.

## Test set

The set was fixed before the runs: all crystals of the CP2K GW benchmark with GTH pseudopotentials
(https://github.com/JWilhelm/CP2K_GW_RIRS_Bandstructures_3D_2D) whose aug-TZVP-MOLOPT-GTH-tier-2 G₀W₀ gap is 0.2 eV or
more below the VASP value. These are eight crystals: AlAs, AlSb, CdSe, CdTe, ZnSe, ZnTe (zinc blende), AlN (wurtzite)
and NaCl (rock salt). All eight calculations ran to the end; none is left out.

## Settings

- G₀W₀@PBE, Γ-centred 12x12x12 k mesh.
- All-electron runs: GAPW, spin-free X2C. Valence functions: aug-DZVP-MOLOPT-GTH-tier-2 plus the smooth parts of the
  atomic orbitals. Core functions: the occupied atomic X2C-PBE orbitals, contracted over the dyall-v3z primitives with
  exponents above 30 bohr⁻² (`SEPARATE_CORE_VALENCE_BASIS 30`). Bands more than 300 eV below the valence band maximum
  are frozen (`FROZEN_CORE_BELOW_VBM [eV] 300`). The basis set was made with `basis/atomic_orbital_basis.py` and
  `basis/core_valence_split_basis.py`.
- GTH reference: same k mesh, aug-DZVP-MOLOPT-GTH-tier-2, GTH pseudopotentials, run with the code of the pull request
  (the pull request does not change calculations with pseudopotentials).
- VASP (plane waves, PAW): Varrassi et al., "Automated workflow for accurate high-throughput GW calculations using
  plane waves", npj Comput. Mater. 11, 351 (2025), https://doi.org/10.1038/s41524-025-01833-w, Supporting Information,
  table S5.

## Results

Band gaps are given as "indirect / direct" where the two differ.

| material | PBE gap all-electron (eV) | G₀W₀ gap all-electron (eV) | G₀W₀ gap GTH pseudopotential (eV) | G₀W₀ gap VASP (eV) |
|---|---|---|---|---|
| AlAs | 1.457 / 2.060 | 2.017 / 2.989 | 2.017 / 2.778 | 2.36 / 3.06 |
| AlSb | 1.233 / 1.643 | 1.587 / 2.472 | 1.576 / 2.262 | 1.88 / 2.56 |
| AlN | 4.203 | 5.869 | 5.807 | 6.07 |
| CdSe | 0.674 | 1.450 | 1.238 | 1.71 |
| CdTe | 0.816 | 1.565 | 1.367 | 1.68 |
| NaCl | 5.197 | 7.839 | 7.957 | 9.27 |
| ZnSe | 1.362 | 2.431 | 2.218 | 2.65 |
| ZnTe | 1.297 | 2.268 | 2.058 | 2.33 |

With semicore d electrons (Zn, Cd) the all-electron gap is 0.2 eV above the GTH gap and closer to VASP. For AlAs, AlSb
and AlN the all-electron and the GTH gap agree within 0.06 eV; the direct gaps of AlAs and AlSb at Γ open by 0.2 eV.
NaCl stays 1.3-1.4 eV below VASP with and without pseudopotential: this comes from the valence basis set, not from the
treatment of the core.

Parts of the exchange self-energy Σˣ of the steep functions in the all-electron runs, VBM / CBM at Γ (eV):

| material | one-centre | (ĝ\|ĝ) | 2Re(ρᵛ\|ĝ) | q → 0 head |
|---|---|---|---|---|
| AlAs | -0.443 / -0.514 | -0.102 / -0.047 | 0.135 / 0.107 | -0.972 / 0.000 |
| AlSb | 0.071 / 2.066 | -0.029 / -0.668 | 0.204 / 2.547 | -0.897 / 0.000 |
| AlN | -0.070 / -0.812 | -0.000 / -0.071 | -0.064 / -0.081 | -0.879 / 0.000 |
| CdSe | -0.861 / -0.342 | -0.136 / -0.015 | 0.068 / 0.064 | -0.909 / 0.000 |
| CdTe | -0.668 / 1.425 | -0.022 / -0.492 | -0.094 / 1.946 | -0.849 / 0.000 |
| NaCl | -0.596 / -0.175 | -0.019 / -0.058 | -0.281 / 0.204 | -0.983 / 0.000 |
| ZnSe | -0.813 / -0.527 | -0.126 / -0.012 | -0.031 / 0.018 | -0.971 / 0.000 |
| ZnTe | -0.661 / 0.958 | -0.017 / -0.383 | -0.169 / 1.585 | -0.901 / 0.000 |

LiH with the input of regression test 22 (`regtest-gw-realspace-kp/22_RIRS_G0W0_PBE_LiH_all_electron_frozen_core.inp`)
on Γ-centred k meshes:

| k mesh | G₀W₀ gap (eV) |
|---|---|
| 2x2x2 | 13.849 / 13.864 |
| 3x3x3 | 13.871 / 13.883 |
| 4x4x4 | 13.844 / 13.859 |
| 5x5x5 | 13.860 / 13.874 |

The LiH gaps agree within 0.03 eV from 2x2x2 to 5x5x5.

## Folders

| folder | content |
|---|---|
| `all_electron_12x12x12/<material>/` | `gw.inp`, `gw.out` of the all-electron runs |
| `gth_pseudopotential_12x12x12/<material>/` | `gw.inp`, `gw.out` of the GTH runs |
| `lih_k_meshes/k2` ... `k5/` | `lih.inp`, `lih.out` of LiH on 2x2x2 to 5x5x5 |
| `basis/` | basis-set files, the two scripts that made them and their outputs |
| `potentials/` | all-electron potential file `ALL_POTENTIALS_with_Cd_Sb_Te` |
| `scripts/make_table.py` | prints the three tables above from the outputs |

## How to rerun

Build CP2K with the pull request. Copy the basis-set file from `basis/` and the potential file from `potentials/` that
the input names next to the input (all other files are in the CP2K `data/` folder), then

```
cp2k.psmp -i gw.inp -o gw.out
```

and, in the top folder of this repository, `python3 scripts/make_table.py`. The strings `<run_folder>` and
`<cp2k_build>` in the outputs stand for paths on the cluster that were removed.
