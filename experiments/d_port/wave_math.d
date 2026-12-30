// wave_math.d -- D2 port of a small wave-optics / special-function subset of
// experiments/pwm_rolling_shutter/pwm.cpp (integer-order Bessel J_n power
// series and the Airy encircled-energy closed form 1-J0^2-J1^2 at the first
// J1 zero). Companion to coc_bridge.d / optics_math.d; NOT a full pwm.cpp port.
//
// Phobos-only (std.math/std.stdio), no C++ stdlib interop. Mirrors the C++
// bessel_Jn_int series and the aee_ok analytic cross-check (commit fbb7d67).
// Verified with DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\wave_math.d -of=wave_math.exe ^
//     && wave_math.exe
import std.math : abs;
import std.stdio : writeln;

// J_n(x) for integer n via the convergent power series used in pwm.cpp:
// t_0 = (x/2)^n / n!, then t_m = t_{m-1} * (-(x/2)^2) / (m (m+n)).
// Only n=0,1 are needed for Airy EE; general n>=2 initial term kept for parity.
double besselJn(int n, double x) {
    double ax2 = x * 0.5;
    double term;
    if (n == 0) {
        term = 1.0;
    } else if (n == 1) {
        term = ax2;
    } else {
        double fact = 1.0;
        for (int i = 2; i <= n; ++i) fact *= i;
        double p = 1.0;
        for (int i = 0; i < n; ++i) p *= ax2;
        term = p / fact;
    }
    double sum = term;
    for (int m = 1; m < 200; ++m) {
        term *= -(ax2 * ax2) / (cast(double)m * cast(double)(m + n));
        sum += term;
        if (abs(term) < 1e-15 * abs(sum)) break;
    }
    return sum;
}

// Airy encircled-energy fraction inside the first dark ring, evaluated at the
// first positive zero of J1 (x = 3.8317059702): EE = 1 - J0(x)^2 - J1(x)^2.
double airyEncircledEnergy(double x0) {
    double J0 = besselJn(0, x0);
    double J1 = besselJn(1, x0);
    return 1.0 - J0 * J0 - J1 * J1;
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    const double x0 = 3.8317059702; // first positive zero of J1
    double J0 = besselJn(0, x0);
    double J1 = besselJn(1, x0);
    double EE = 1.0 - J0 * J0 - J1 * J1;

    // Same anchors/gates as the C++ aee_ok / analytic Airy EE check.
    assert(abs(J1) < 1e-5);                 // J1 at its own zero ~ 3e-12
    assert(nearAbs(J0, -0.4028, 1e-3));     // J0(x0) ~ -0.402759
    assert(EE > 0.83 && EE < 0.85);
    assert(nearAbs(EE, 0.8378, 1e-3));      // FFT empirical EE_ring was 0.8388
}

// Independent special-value + three-term recurrence cross-checks for the
// general-order besselJn series (exercises the n>=2 factorial/power path that
// the Airy-EE-only test above does not).
unittest {
    // Known series/tabulated values at x=1.
    assert(nearAbs(besselJn(0, 1.0), 0.7651976866, 1e-9));
    assert(nearAbs(besselJn(1, 1.0), 0.4400505857, 1e-9));
    assert(nearAbs(besselJn(2, 1.0), 0.1149034849, 1e-9));

    // J0 first positive zero at 2.4048255577 -> J0 ~ 0.
    assert(abs(besselJn(0, 2.4048255577)) < 1e-4);

    // Bessel recurrence J_{n+1}(x) = (2n/x) J_n(x) - J_{n-1}(x), checked with
    // independently computed orders at two x values.
    double[2] xs = [2.0, 3.5];
    foreach (x; xs) {
        double j0 = besselJn(0, x);
        double j1 = besselJn(1, x);
        double j2 = besselJn(2, x);
        double j3 = besselJn(3, x);
        assert(nearAbs(j2, (2.0 / x) * j1 - j0, 1e-8));        // n=1
        assert(nearAbs(j3, (4.0 / x) * j2 - j1, 1e-8));        // n=2
    }
}

void main() {
    double x0 = 3.8317059702;
    writeln("J0=", besselJn(0, x0), " J1=", besselJn(1, x0),
            " AiryEE=", airyEncircledEnergy(x0), " (expect J0~-0.4028, J1~0, EE~0.8378)");
    writeln("wave_math D unittests OK");
}
