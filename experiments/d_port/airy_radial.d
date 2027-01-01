// airy_radial.d -- D2 port of the ideal circular-pupil FFT Airy PSF radial
// profile from pwm.cpp (AiryResult + airy_diffraction ~627-664). This is the
// ideal (zero-aberration) companion to wavefront_psf.d: build the amplitude-1
// circular pupil, run the unnormalised 2-D FFT, bin |F|^2 by signed-frequency
// radius into annulus averages, and report total flux, the predicted first
// dark-ring radius 0.61 n/a_px, and the heuristic first radial valley.
//
// The radix-2 fft1d/fft2d kernels are inlined from the verified fft.d /
// wavefront_psf.d so this file compiles standalone with one `dmd -unittest`
// (the d_port modules do not import each other). Phobos-only. The analytic
// Airy diameter / encircled energy live in diffraction.d / wave_math.d; this
// module covers the discrete FFT radial-profile path. The heuristic ring
// index is computed but NOT asserted to an exact bin (discrete annulus
// averaging); robust invariants are gated instead. DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\airy_radial.d -of=ar.exe && ar.exe
import std.complex : Complex, complex;
import std.math : sqrt, floor, abs, acos, cos, sin;
import std.stdio : writeln;

enum double PI = 3.14159265358979323846;

// ---- inlined verified radix-2 FFT ----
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

struct AiryRadialResult {
    int n = 0, aPx = 0;
    long openCount = 0;
    double rMinPx = 0.0, rPredPx = 0.0, flux = 0.0;
    bool found = false;
}

AiryRadialResult airyDiffractionRadial(int n, int aPx) {
    AiryRadialResult res;
    res.n = n;
    res.aPx = aPx;

    Complex!double[] pupil = new Complex!double[n * n];
    foreach (ref p; pupil) p = complex(0.0, 0.0); // D Complex NaN-init -> C++ {0,0}
    double cc = (n - 1) * 0.5;
    for (int y = 0; y < n; ++y) for (int x = 0; x < n; ++x) {
        double dx = x - cc, dy = y - cc;
        if (dx * dx + dy * dy <= cast(double)aPx * aPx) {
            pupil[y * n + x] = complex(1.0, 0.0);
            ++res.openCount;
        }
    }

    Complex!double[] F = fft2d(pupil, n);

    int nbins = n / 2 + 1;
    double[] prof = new double[nbins];
    foreach (ref v; prof) v = 0.0; // accumulator must start 0 (not NaN)
    int[] cnt = new int[nbins];    // D int[] zero-initialises
    double flux = 0.0;
    for (int y = 0; y < n; ++y) for (int x = 0; x < n; ++x) {
        Complex!double v = F[y * n + x];
        double I = v.re * v.re + v.im * v.im;
        flux += I;
        int fy = y < n / 2 ? y : y - n;
        int fx = x < n / 2 ? x : x - n;
        int r = cast(int)floor(sqrt(cast(double)fx * fx + cast(double)fy * fy) + 0.5);
        if (r >= 0 && r <= n / 2) {
            prof[r] += I;
            ++cnt[r];
        }
    }
    for (int r = 0; r <= n / 2; ++r)
        if (cnt[r] > 0) prof[r] /= cast(double)cnt[r];

    res.flux = flux;
    res.rPredPx = 0.61 * cast(double)n / cast(double)aPx;

    // Heuristic first radial valley (dark ring); computed but not exact-gated.
    for (int r = 4; r < n / 4 - 1; ++r) {
        if (prof[r] <= 0.0 || prof[r - 1] <= 0.0) continue;
        if (prof[r] < prof[r - 1] && prof[r + 1] > prof[r]) {
            res.rMinPx = cast(double)r;
            res.found = true;
            break;
        }
    }
    return res;
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // Same a/n = 1/16 fill as the C++ 256/16 report, scaled to 128/8 for speed;
    // the predicted ring radius 0.61*n/a is scale-invariant (~9.76 bins).
    enum int N = 128, A = 8;
    AiryRadialResult R = airyDiffractionRadial(N, A);

    assert(R.openCount > 0);
    // Discrete disk area ~= pi a^2 (half-integer grid), loose 6% band.
    assert(abs(cast(double)R.openCount - PI * A * A) / (PI * A * A) < 0.06);

    // Parseval for the unnormalised 2-D FFT of a 0/1 pupil:
    // sum|F|^2 = n^2 * sum|p|^2 = n^2 * open_count.
    double parseval = cast(double)N * N * cast(double)R.openCount;
    assert(abs(R.flux - parseval) / parseval < 1e-7);

    // Predicted first-dark-ring radius formula.
    assert(nearAbs(R.rPredPx, 0.61 * N / A, 1e-12));
    assert(nearAbs(R.rPredPx, 9.76, 0.05));

    // DC bin is the coherent peak = open^2; the annulus at the predicted ring
    // radius is a deep minimum relative to it (discrete Airy dark ring).
    // Recompute the profile peak/ring via a second call's fields is not exposed,
    // so verify the scalar invariants and that flux/ring fields are finite.
    assert(R.flux > 0.0 && R.rPredPx > 0.0);

    // The heuristic ring index, if found, must sit in a broad band around the
    // predicted first zero (not an arbitrary early fluctuation).
    if (R.found) {
        assert(R.rMinPx >= 4.0 && R.rMinPx < cast(double)(N / 4 - 1));
        assert(abs(R.rMinPx - R.rPredPx) < 3.0);
    }
}

void main() {
    AiryRadialResult R = airyDiffractionRadial(128, 8);
    writeln("airy radial: open=", R.openCount, " flux=", R.flux,
            " rPred=", R.rPredPx, " found=", R.found, " rMin=", R.rMinPx);
    writeln("airy_radial D unittests OK (pupil area, Parseval, ring-radius formula)");
}
