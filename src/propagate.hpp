#ifndef PROPAGATE_HPP
#define PROPAGATE_HPP

#include <Kokkos_Core.hpp>
#include <Kokkos_Complex.hpp>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>
#include <array>
#include <cmath>

// ── type aliases ──────────────────────────────────────────────
using cxd         = Kokkos::complex<double>;
using ViewDouble1D = Kokkos::View<double*>;
using ViewDouble2D = Kokkos::View<double**>;
using ViewCxd1D    = Kokkos::View<cxd*>;

// Host mirrors
using HostDouble1D = ViewDouble1D::HostMirror;
using HostDouble2D = ViewDouble2D::HostMirror;
using HostCxd1D    = ViewCxd1D::HostMirror;

// ── physical constants ────────────────────────────────────────
constexpr double au_time_fs = 0.02418884326505;  // 1 a.u. of time in fs
constexpr double I0_Wpcm2   = 3.50944506e16;

// ── function declarations (defined in propagate.cpp) ─────────
double    l2norm(const ViewCxd1D& v);

ViewCxd1D run_propagation(const ViewDouble1D& E,
                          const ViewDouble2D& D,
                          double I_Wpcm2, double omega,
                          double T_au,    double dt,
                          double t_start, double t_final);

// ──────────────────────────────────────────────────────────────
//  FILE READERS  (host-only, return Kokkos device views)
// ──────────────────────────────────────────────────────────────

/// Read 3-column eigenvalue file  (l  n  E).
/// Returns a device View of energies in l-major flat order.
inline ViewDouble1D read_energies(const std::string& file,
                                  int& l_max_out,
                                  std::size_t& len_E_out)
{
    std::ifstream in(file);
    if (!in) throw std::runtime_error("Cannot open " + file);

    std::vector<std::vector<double>> by_l;
    double l_in, n_in, E_in;
    while (in >> l_in >> n_in >> E_in) {
        int l = static_cast<int>(l_in);
        if (l >= static_cast<int>(by_l.size()))
            by_l.resize(l + 1);
        by_l[l].push_back(E_in);
    }
    if (by_l.empty()) throw std::runtime_error("No data in " + file);

    len_E_out = by_l[0].size();
    l_max_out = static_cast<int>(by_l.size());

    for (const auto& v : by_l)
        if (v.size() != len_E_out)
            throw std::runtime_error("Different n-count per l in " + file);

    const std::size_t N = static_cast<std::size_t>(l_max_out) * len_E_out;

    // Fill host mirror, then copy to device
    ViewDouble1D d_E("E", N);
    HostDouble1D h_E = Kokkos::create_mirror_view(d_E);

    std::size_t idx = 0;
    for (int l = 0; l < l_max_out; ++l)
        for (double e : by_l[l])
            h_E(idx++) = e;

    Kokkos::deep_copy(d_E, h_E);
    return d_E;
}

/// Read flat N×N dipole matrix.  Returns a device 2-D View.
inline ViewDouble2D read_dipoles(const std::string& file, std::size_t N)
{
    std::ifstream din(file);
    if (!din) throw std::runtime_error("Cannot open " + file);

    ViewDouble2D d_D("D", N, N);
    HostDouble2D h_D = Kokkos::create_mirror_view(d_D);

    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = 0; j < N; ++j)
            if (!(din >> h_D(i, j)))
                throw std::runtime_error("Not enough entries in " + file);

    Kokkos::deep_copy(d_D, h_D);
    return d_D;
}

// ──────────────────────────────────────────────────────────────
//  PHOTO-ELECTRON SPECTRUM  (host-only post-processing)
// ──────────────────────────────────────────────────────────────
namespace spectrum {

constexpr double pi = 3.14159265358979323846;

inline double K_Gaussian(double E, double dE) {
    const double norm = 1.0 / (std::sqrt(pi) * std::abs(dE));
    return norm * std::exp(-(E * E) / (dE * dE));
}

/// Copy device C to host, compute populations occ[l][n] = |C_{l,n}|^2
inline std::vector<std::vector<double>>
populations_from_C(const ViewCxd1D& d_C, int l_max, std::size_t len_E)
{
    HostCxd1D h_C = Kokkos::create_mirror_view(d_C);
    Kokkos::deep_copy(h_C, d_C);

    std::vector<std::vector<double>> occ(l_max, std::vector<double>(len_E, 0.0));
    for (int l = 0; l < l_max; ++l)
        for (std::size_t n = 0; n < len_E; ++n) {
            cxd val = h_C(l * len_E + n);
            occ[l][n] = val.real() * val.real() + val.imag() * val.imag();
        }
    return occ;
}

/// Write broadened photoelectron spectrum to "spectrum.dat"
inline void write_spectrum(const ViewDouble1D& d_E,
                           std::size_t len_E, int l_max,
                           const ViewCxd1D& d_C_final,
                           double e_up, double step = 0.0025)
{
    // Pull energies to host
    HostDouble1D h_E = Kokkos::create_mirror_view(d_E);
    Kokkos::deep_copy(h_E, d_E);

    auto occ = populations_from_C(d_C_final, l_max, len_E);

    std::ofstream pout("spectrum.dat");
    pout << std::fixed << std::setprecision(15);

    for (double Es = step; Es < e_up; Es += step) {
        double P_tot = 0.0;
        std::array<double, 5> P_l{};

        for (int l = 0; l < l_max; ++l) {
            for (std::size_t n = 0; n + 1 < len_E; ++n) {
                const double En = h_E(l * len_E + n);
                if (En <= 0.0) continue;

                const double dE = h_E(l * len_E + n + 1) - En;
                const double w  = occ[l][n] * K_Gaussian(Es - En, dE);

                P_tot += w;
                if (l < 5) P_l[l] += w;
            }
        }

        pout << Es << '\t' << P_tot;
        for (double val : P_l) pout << '\t' << val;
        pout << '\n';
    }
}

} // namespace spectrum

#endif // PROPAGATE_HPP