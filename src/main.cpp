// main.cpp  –  driver for the Kokkos TDSE propagator
#include <Kokkos_Core.hpp>
#include <iomanip>
#include <iostream>
#include "propagate.hpp"

int main(int argc, char* argv[])
{
    Kokkos::initialize(argc, argv);
    {
        std::cout << "1. initialization...\n";
        Kokkos::Timer timer_total;
        Kokkos::Timer timer;

        // ── data files ────────────────────────────────────────
        const std::string eigen_file  = "../helium/eigenvalues_2000_2_5.dat";
        const std::string dipole_file = "../helium/Integraldipole_2000_2_5.dat";

        int         l_max = 0;
        std::size_t len_E = 0;
        ViewDouble1D E = read_energies(eigen_file, l_max, len_E);
        ViewDouble2D D = read_dipoles(dipole_file, E.extent(0));

        // ── laser / propagation parameters ────────────────────
        const double I_Wpcm2 = 1.0e12;              // intensity  (W/cm²)
        const double omega   = 1.5;                  // photon energy (a.u.)
        const double T_au    = 2.0 / au_time_fs;     // pulse duration (a.u.)
        const double dt      = 0.1;                  // time step (a.u.)
        const double t0      = -3.0 * T_au;          // start time
        const double tf      =  3.0 * T_au;          // stop  time

        std::cout << "              took "
                  << timer.seconds() / 60.0 << " mins.\n";

        // ── propagation ───────────────────────────────────────
        std::cout << "2. execution...\n";
        timer.reset();

        ViewCxd1D C_final = run_propagation(E, D, I_Wpcm2, omega,
                                            T_au, dt, t0, tf);

        std::cout << "Execution took "
                  << timer.seconds() / 60.0 << " mins.\n";

        // ── spectrum output ───────────────────────────────────
        std::cout << "3. post-processing...\n";
        timer.reset();

        HostDouble1D h_E = Kokkos::create_mirror_view(E);
        Kokkos::deep_copy(h_E, E);
        double e_up = h_E(E.extent(0) - 1);

        spectrum::write_spectrum(E, len_E, l_max, C_final, e_up, 0.0025);

        std::cout << "              took "
                  << timer.seconds() / 60.0 << " mins.\n";

        std::cout << "4. done! total running took "
                  << timer_total.seconds() / 60.0 << " mins.\n";
    }
    Kokkos::finalize();
    return 0;
}