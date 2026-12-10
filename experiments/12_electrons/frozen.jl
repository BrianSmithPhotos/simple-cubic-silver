# Can changing silver's electrons make the sc M-point shuffle stable? DFT (PBE), DFTK.jl.
#
# Same frozen shuffle as frozen_mace.py: two columns of atoms in a 2-atom cell, moved
# +u and -u along z. Negative curvature = unstable (MACE: -8.07 meV). Then scan:
#   charge: extra electrons per atom (beam charging; + = extra electrons)
#   hot:    electron temperature (beam-heated electrons, lattice still cold)
#
# Run from the repo root:
#   julia --project=julia -t auto experiments/12_electrons/frozen.jl baseline|charge|hot
#   QUICK=1 for a cheap smoke test. Run one mode at a time: ~13 min per 4 energies on
#   20 threads. Two modes at once (-t 10 each) ran ~4x slower than that, probably because
#   each also starts 16 BLAS threads, oversubscribing the 20 cores (not proven).

using DFTK
using PseudoPotentialData
using Printf

const BOHR = 0.529177210544       # Angstrom per Bohr; DFTK works in atomic units
const HARTREE = 27.211386245988   # eV per Hartree
const KELVIN = 3.166811563e-6     # Hartree per Kelvin
const HBAR_W = 64.6541            # meV for w^2 = 1 eV/(A^2 amu): hbar * sqrt(eV/(A^2 amu))
const MASS = 107.8682             # amu, Ag
const QUICK = get(ENV, "QUICK", "0") == "1"

const A_SC = 2.756                # Angstrom, DFT-relaxed sc Ag (experiment 01)
const US = (0.0, 0.02, 0.04, 0.06)  # Angstrom, displacement of each column
const FAMILY = PseudoFamily("dojo.nc.sr.pbe.v0_4_1.standard.upf")
const AG = ElementPsp(:Ag, FAMILY)

"""sc cell rotated 45 deg in xy (columns are lattice vectors, Bohr): two columns,
at fractional (0,0,z) and (1/2,1/2,-z)."""
function m_cell(u)
    a = A_SC / BOHR
    lattice = [a a 0; a -a 0; 0 0 a]
    dz = u / A_SC  # fractional along the third vector
    return lattice, [[0, 0, dz], [0.5, 0.5, -dz]]
end

"""Free energy (eV per cell) at displacement u. extra: electrons per cell beyond
neutral. Te: electron temperature in K (Fermi-Dirac); nothing = cold smearing,
the usual stand-in for ground-state (0 K) electrons, as in experiment 01."""
function energy(u; extra=0, Te=nothing, Ecut, k)
    lattice, positions = m_cell(u)
    smearing = isnothing(Te) ? (; temperature=0.01, smearing=Smearing.MarzariVanderbilt()) :
                               (; temperature=Te * KELVIN, smearing=Smearing.FermiDirac())
    neutral = model_DFT(lattice, [AG, AG], positions; functionals=PBE(), smearing...)
    # A charged cell is neutralised by a uniform background, hence the check is off.
    model = extra == 0 ? neutral :
            model_DFT(lattice, [AG, AG], positions; functionals=PBE(), smearing...,
                      n_electrons=neutral.n_electrons + extra, disable_electrostatics_check=true)
    basis = PlaneWaveBasis(model; Ecut, kgrid=(k, k, round(Int, k * sqrt(2))))
    scfres = self_consistent_field(basis; tol=1e-9, callback=identity)
    return scfres.energies.total * HARTREE  # includes -TS: the free energy
end

"""Fit E = E0 + c2 u^2 + c4 u^4 by least squares; hbar*w in meV, signed like c2.
For the two atoms moving +-u, E - E0 = m w^2 u^2."""
function phonon_energy(Es)
    u2 = collect(US) .^ 2
    c = [ones(length(US)) u2 u2 .^ 2] \ collect(Es)
    w2 = c[2] / MASS
    return sign(w2) * HBAR_W * sqrt(abs(w2))
end

function shuffle(label; Ecut, k, kw...)
    Es = [energy(u; Ecut, k, kw...) for u in (QUICK ? US[1:2] : US)]
    QUICK && return @printf("%-22s E(0.02) - E(0) = %.3f meV\n", label, 1000 * (Es[2] - Es[1]))
    @printf("%-22s M phonon %7.2f meV   (E - E0: %s meV)\n", label, phonon_energy(Es),
            join([@sprintf("%.2f", 1000 * (E - Es[1])) for E in Es[2:end]], ", "))
    flush(stdout)  # Julia buffers stdout to a file; flush so progress shows in a log
end

function main()
    mode = isempty(ARGS) ? "baseline" : ARGS[1]
    Ecut = QUICK ? 20.0 : recommended_cutoff(AG).Ecut   # Hartree
    k = QUICK ? 4 : 9
    @printf("Ecut = %.1f Ha, kgrid = %d x %d x %d, threads = %d\n", Ecut, k, k,
            round(Int, k * sqrt(2)), Threads.nthreads())
    if mode == "baseline"
        shuffle("cold smearing"; Ecut, k)
    elseif mode == "charge"
        for extra in (-2, -1, 1, 2)  # per 2-atom cell
            shuffle(@sprintf("%+.1f e/atom", extra / 2); Ecut, k, extra)
        end
    elseif mode == "hot"
        for Te in (1000, 3000, 6000, 10000)
            shuffle(@sprintf("Te = %5d K", Te); Ecut, k, Te)
        end
    end
end

main()
