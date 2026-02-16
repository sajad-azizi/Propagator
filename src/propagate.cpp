// propagate.cpp  –  Kokkos translation
#include <Kokkos_Core.hpp>
#include <Kokkos_Complex.hpp>
#include <cmath>
#include <iomanip>
#include <iostream>
#include "propagate.hpp"

using cxd = Kokkos::complex<double>;



// ── l2 norm  (parallel reduce) ────────────────────────────────
double l2norm(const ViewCxd1D& v)
{
    double sum = 0.0;
    const int N = static_cast<int>(v.extent(0));
    Kokkos::parallel_reduce("l2norm", N,
        KOKKOS_LAMBDA(const int i, double& lsum) {
            // |v_i|^2  =  re^2 + im^2
            lsum += v(i).real() * v(i).real() + v(i).imag() * v(i).imag();
        }, sum);
    return std::sqrt(sum);
}

// ── pulse shape (device-callable) ─────────────────────────────
KOKKOS_INLINE_FUNCTION
double laser_pulse(double t_au, double I_Wpcm2, double T_au, double omega)
{
    double F0 = Kokkos::sqrt(I_Wpcm2 / I0_Wpcm2);
    double A0 = F0 / omega;
    double x  = t_au / T_au;
    return A0 * Kokkos::exp(-x * x) * Kokkos::cos(omega * t_au);
}

// ── H·C  (parallel over rows j) ──────────────────────────────
//
//   result_j = E_j * C_j  +  sum_k  i*(E_j-E_k)*D_jk*A(t) * C_k
//
void H_times_C(const ViewDouble1D& E,
               const ViewDouble2D& D,
               const ViewCxd1D&    C,
               const ViewCxd1D&    result,
               double t, double I_Wpcm2, double T, double omega)
{
    const int N = static_cast<int>(E.extent(0));

    Kokkos::parallel_for("H_times_C", N,
        KOKKOS_LAMBDA(const int j) {
            const double A = laser_pulse(t, I_Wpcm2, T, omega);
            cxd acc = C(j) * E(j);              // diagonal part

            for (int k = 0; k < N; ++k) {
                if (D(j, k) == 0.0) continue;
                cxd Vjk(0.0, (E(j) - E(k)) * D(j, k) * A);
                acc += Vjk * C(k);
            }
            result(j) = acc;
        });
    // implicit fence at end of parallel_for with default exec space
}

// ── single Taylor step ────────────────────────────────────────
//
//  C(t+dt) ≈ Σ_{n=0}^{max}  (-i H dt)^n / n!  · C(t)
//
void propagate_step(const ViewDouble1D& E,
                    const ViewDouble2D& D,
                    const ViewCxd1D&    C,       // in
                    const ViewCxd1D&    Cnext,   // out
                    double t, double dt,
                    double I_Wpcm2, double T, double omega,
                    double tol = 1e-12, int max_order = 100)
{
    const int N = static_cast<int>(E.extent(0));
    const cxd minus_i_dt(0.0, -dt);

    // Cnext = C  (copy)
    Kokkos::deep_copy(Cnext, C);

    // scratch views
    ViewCxd1D term("term", N);
    ViewCxd1D HtC("HtC",  N);

    // term_1 = (-i dt) * H * C
    H_times_C(E, D, C, HtC, t, I_Wpcm2, T, omega);

    Kokkos::parallel_for("init_term", N,
        KOKKOS_LAMBDA(const int k) {
            term(k) = minus_i_dt * HtC(k);
        });

    int n = 1;
    while (l2norm(term) > tol * l2norm(Cnext) && n < max_order)
    {
        // Cnext += term
        Kokkos::parallel_for("accum", N,
            KOKKOS_LAMBDA(const int i) { Cnext(i) += term(i); });

        // HtC = H * term
        H_times_C(E, D, term, HtC, t, I_Wpcm2, T, omega);

        const double inv = 1.0 / static_cast<double>(n + 1);
        Kokkos::parallel_for("next_term", N,
            KOKKOS_LAMBDA(const int k) {
                term(k) = (minus_i_dt * inv) * HtC(k);
            });

        ++n;
    }
    // final accumulation
    Kokkos::parallel_for("final_accum", N,
        KOKKOS_LAMBDA(const int i) { Cnext(i) += term(i); });
}

// ── full propagation loop ─────────────────────────────────────
ViewCxd1D run_propagation(const ViewDouble1D& E,
                          const ViewDouble2D& D,
                          double I_Wpcm2, double omega,
                          double T_au,    double dt,
                          double t_start, double t_final)
{
    const int N = static_cast<int>(E.extent(0));

    ViewCxd1D C("C", N);
    ViewCxd1D Cnext("Cnext", N);

    // Initialise: ground state  C[0] = 1
    Kokkos::deep_copy(C, cxd(0.0, 0.0));
    auto h_C = Kokkos::create_mirror_view(C);
    h_C(0) = cxd(1.0, 0.0);
    Kokkos::deep_copy(C, h_C);

    std::cout << std::fixed << std::setprecision(10);
    int    step = 0;
    double t    = t_start;

    while (t < t_final) {
        if (step % 100 == 0) {
            double nrm = l2norm(C);
            std::cout << "t = " << t * au_time_fs
                      << " fs   |C|² = " << nrm * nrm << std::endl;
        }

        propagate_step(E, D, C, Cnext, t, dt, I_Wpcm2, T_au, omega);

        double norm = l2norm(Cnext);
        if (std::abs(norm - 1.0) > 1e-6)
            std::cerr << "Warning: |C| drift = " << norm
                      << " at t = " << t << std::endl;

        // swap C <-> Cnext
        ViewCxd1D tmp = C;
        C     = Cnext;
        Cnext = tmp;

        t += dt;
        ++step;
    }
    return C;
}