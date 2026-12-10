# fcc vs simple-cubic silver from first principles (DFT, PBE) with DFTK.jl.
#
# Same question as ../phases.py, but solving for the electrons directly
# instead of using a fitted potential. Compare the result to MACE (+0.33 eV/atom).
#
# Run from the repo root:  julia --project=julia -t auto experiments/01_bulk_phases/phases.jl   (QUICK=1 for a smoke test)

using DFTK
using PseudoPotentialData
using LinearAlgebra
using Printf

const BOHR = 0.529177210544          # Angstrom per Bohr; DFTK works in atomic units
const HARTREE = 27.211386245988      # eV per Hartree
const QUICK = get(ENV, "QUICK", "0") == "1"

# PseudoDojo norm-conserving pseudopotentials: the standard companion to PBE in DFTK.
const FAMILY = PseudoFamily("dojo.nc.sr.pbe.v0_4_1.standard.upf")
const AG = ElementPsp(:Ag, FAMILY)

# Lattice vectors are matrix *columns* in DFTK. One atom per cell in both cases.
fcc_lattice(a) = a / 2 * [0 1 1; 1 0 1; 1 1 0]
sc_lattice(a) = a * Matrix(1.0I, 3, 3)

"""Total energy (eV/atom) of one Ag atom in the given lattice (Angstrom)."""
function energy(lattice_fn, a_angstrom; Ecut, k)
    lattice = lattice_fn(a_angstrom / BOHR)
    # Metals need smearing: partial occupations near the Fermi level make SCF converge.
    model = model_DFT(lattice, [AG], [zeros(3)]; functionals=PBE(),
                      temperature=0.01, smearing=Smearing.MarzariVanderbilt())
    basis = PlaneWaveBasis(model; Ecut, kgrid=(k, k, k))
    scfres = self_consistent_field(basis; tol=1e-7, callback=identity)
    return scfres.energies.total * HARTREE
end

"""Fit E(a) = c1 a^2 + c2 a + c3 by least squares; return (a_min, E_min)."""
function parabola_min(as, Es)
    c = [as .^ 2 as ones(length(as))] \ Es
    a0 = -c[2] / (2c[1])
    return a0, c[1] * a0^2 + c[2] * a0 + c[3]
end

function scan(name, lattice_fn, a_guess; Ecut, k, n)
    as = a_guess .* range(0.97, 1.03; length=n)
    Es = [energy(lattice_fn, a; Ecut, k) for a in as]
    for (a, E) in zip(as, Es)
        @printf("  %-4s a = %.3f A  E = %.4f eV\n", name, a, E)
    end
    return parabola_min(as, Es)
end

function main()
    Ecut = QUICK ? 20.0 : recommended_cutoff(AG).Ecut   # Hartree
    k = QUICK ? 4 : 12
    n = QUICK ? 1 : 5
    @printf("Ecut = %.1f Ha, kgrid = %d^3, threads = %d\n", Ecut, k, Threads.nthreads())
    if QUICK
        @printf("fcc a=4.16: E = %.4f eV\n", energy(fcc_lattice, 4.16; Ecut, k))
        return
    end
    a_fcc, E_fcc = scan("fcc", fcc_lattice, 4.16; Ecut, k, n)
    a_sc, E_sc = scan("sc", sc_lattice, 2.77; Ecut, k, n)
    println()
    @printf("fcc: a = %.3f A (expt 4.086, MACE 4.162)\n", a_fcc)
    @printf("sc:  a = %.3f A (MACE 2.766)\n", a_sc)
    @printf("sc - fcc = %+.3f eV/atom (MACE +0.329, EMT +0.358)\n", E_sc - E_fcc)
end

main()
