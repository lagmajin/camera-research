// wavefront_psf.d -- D2 port of the wavefront-aberration FFT PSF / Strehl core
// from pwm.cpp (WfPsf + wavefront_psf ~665-706, run_wavefront_demo anchors
// ~714-739; Issue #2 Zernike wave-optics). The radix-2 fft1d/fft2d kernels are
// inlined from fft.d so this file compiles standalone with a single `dmd
// -unittest` (the d_port modules do not import each other; std::complex ABI is
// not extern(C++) interop). Phobos-only (std.complex/std.math/std.stdio).
//
// Phase-only circular pupil (amplitude 1): defocus Z20=sqrt3(2rho^2-1) and
// primary spherical Z40=sqrt5(6rho^4-6rho^2+1), RMS-normalised OSA modes, phase
// 2*pi*(d Z20 + s Z40) in waves. Total transmitted energy is Parseval-conserved
// for any phase while the on-axis coherent peak falls, giving the Strehl ratio.
// Scalar single-wavelength research proxy, NOT a calibrated lens; the Marechal
// exp(-(2pi d)^2) check is a high-Strehl approximation. The airy_diffraction
// radial dark-ring/AiryResult report path is not ported (analytic Airy/OTF/EE
// live in diffraction.d / wave_math.d). DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\wavefront_psf.d -of=wf.exe && wf.exe
import std.complex : Complex, complex;
import std.math : acos, cos, sin, sqrt, exp, abs;
import std.stdio : writeln;

// ---- inlined radix-2 FFT (verified fft.d; forward sign -, unnormalised) ----
Complex!double[] fft1d(Complex!double[] a) {
    int n = cast(int)a.length;
    int j = 0;
    for (int i = 1; i < n; ++i) {
        int bit = n >> 1;
        for (; (j & bit) != 0; bit >>= 1) { j ^= bit; }
        j ^= bit;
        if (i < j) { Complex!double t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    double pi = acos(-1.0);
    for (int len = 2; len <= n; len <<= 1) {
        double ang = -2.0 * pi / cast(double)len;
        Complex!double wlen = complex(cos(ang), sin(ang));
        for (int i = 0; i < n; i += len) {
            Complex!double w = complex(1.0, 0.0);
            for (int jj = 0; jj < len / 2; ++jj) {
                Complex!double u = a[i + jj];
                Complex!double v = a[i + jj + len / 2] * w;
                a[i + jj] = u + v;
                a[i + jj + len / 2] = u - v;
                w = w * wlen;
            }
        }
    }
    return a;
}

Complex!double[] fft2d(Complex!double[] a, int n) {
    Complex!double[] buf = new Complex!double[n];
    for (int y = 0; y < n; ++y) {
        foreach (x; 0 .. n) buf[x] = a[y * n + x];
        fft1d(buf);
        foreach (x; 0 .. n) a[y * n + x] = buf[x];
    }
    for (int x = 0; x < n; ++x) {
        foreach (y; 0 .. n) buf[y] = a[y * n + x];
        fft1d(buf);
        foreach (y; 0 .. n) a[y * n + x] = buf[y];
    }
    return a;
}

// ---- wavefront PSF core (pwm.cpp WfPsf / wavefront_psf) ----
struct WfPsf {
    long open = 0;
    double flux = 0.0, parseval = 0.0, fluxRel = 1.0;
    double peak = 0.0; // max |FFT pupil|^2; for a centred on-axis pupil this is DC
}

WfPsf wavefrontPsf(int n, int aPx, double defocusWaves, double sphWaves) {
    WfPsf r;
    double PI = acos(-1.0);
    double cc = (n - 1) * 0.5;
    Complex!double[] pupil = new Complex!double[n * n];
    foreach (ref p; pupil) p = complex(0.0, 0.0); // D NaN-init -> C++ {0,0}
    for (int y = 0; y < n; ++y) {
        for (int x = 0; x < n; ++x) {
            double dx = x - cc, dy = y - cc;
            double r2 = dx * dx + dy * dy;
            if (r2 <= cast(double)aPx * aPx) {
                double rho2 = r2 / (cast(double)aPx * aPx); // (r/a)^2 in (0,1]
                double z20 = sqrt(3.0) * (2.0 * rho2 - 1.0);
                double z40 = sqrt(5.0) * (6.0 * rho2 * rho2 - 6.0 * rho2 + 1.0);
                double phase = 2.0 * PI * (defocusWaves * z20 + sphWaves * z40);
                pupil[y * n + x] = complex(cos(phase), sin(phase));
                ++r.open;
            }
        }
    }
    Complex!double[] F = fft2d(pupil, n);
    r.parseval = cast(double)n * n * cast(double)r.open; // unnormalised 2D FFT
    foreach (i; 0 .. F.length) {
        double I = F[i].re * F[i].re + F[i].im * F[i].im;
        r.flux += I;
        if (I > r.peak) r.peak = I;
    }
    r.fluxRel = r.parseval > 0.0 ? abs(r.flux - r.parseval) / r.parseval : 1.0;
    return r;
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

// Mirrors the C++ run_wavefront_demo / wavefront_ok gates (n=256,a=16 fill 1/16).
unittest {
    enum int N = 256, A = 16;
    double PI = acos(-1.0);

    WfPsf z0 = wavefrontPsf(N, A, 0.0, 0.0);
    double peak0 = z0.peak;

    // Phase/amplitude pupil Parseval conservation and exact coherent DC peak.
    assert(z0.fluxRel < 1e-9);
    assert(nearAbs(peak0 / (cast(double)z0.open * z0.open), 1.0, 1e-6));
    double s0 = z0.peak / peak0;
    assert(nearAbs(s0, 1.0, 1e-9));

    // Small defocus lowers the on-axis Strehl peak; energy still conserved.
    WfPsf w04 = wavefrontPsf(N, A, 0.04, 0.0);
    double s04 = w04.peak / peak0;
    assert(w04.fluxRel < 1e-9);
    assert(s04 < 1.0 - 1e-6);

    // More defocus lowers it further.
    WfPsf w07 = wavefrontPsf(N, A, 0.07, 0.0);
    double s07 = w07.peak / peak0;
    assert(w07.fluxRel < 1e-9);
    assert(s07 < s04);

    // Marechal high-Strehl approximation exp(-sigma_phase^2), sigma=2*pi*d.
    double marechal04 = exp(-(2.0 * PI * 0.04) * (2.0 * PI * 0.04));
    assert(nearAbs(s04, marechal04, 0.05));
}

void main() {
    writeln("wavefront_psf D unittests OK (Zernike defocus FFT PSF: Parseval, DC=open^2, Strehl/Marechal)");
}
