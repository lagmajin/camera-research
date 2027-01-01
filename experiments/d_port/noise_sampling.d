// noise_sampling.d -- NEW deterministic sensor-noise SAMPLING experiment in the
// D research style (not a line-by-line pwm.cpp port). camera_exposure.d verifies
// the closed-form shot+read variance/SNR; this module actually draws samples
// and checks their empirical moments match that theory. It uses a small
// self-contained xorshift64* generator with a fixed seed (NOT the C++ mt19937
// sequence), Box-Muller Gaussians, Knuth Poisson draws, and a combined
// Poisson(signal) + Gaussian(0, read) electron-domain sensor noise model.
// Statistical gates use large N and loose bounds so the fixed-seed result is
// reproducible and not flaky. Phobos-only (std.math/std.stdio).
//
// DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\noise_sampling.d -of=ns.exe && ns.exe
import std.math : sqrt, log, cos, exp, abs;
import std.stdio : writeln;

enum double NS_PI = 3.14159265358979323846;

// Deterministic xorshift64* (independent of the C++ mt19937 stream).
struct XorShift64 {
    ulong state = 88172645463325252UL;

    ulong next() {
        ulong x = state;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        state = x;
        return x * 2685821657736338717UL;
    }

    // Uniform double in [0,1) from the top 53 bits.
    double uniform01() {
        return cast(double)(next() >> 11) * (1.0 / 9007199254740992.0);
    }
}

// Box-Muller standard normal scaled to mean/sd.
double gaussianSample(ref XorShift64 rng, double mean, double sd) {
    double u1 = rng.uniform01();
    if (u1 < 1e-15) u1 = 1e-15; // keep log finite
    double u2 = rng.uniform01();
    double z = sqrt(-2.0 * log(u1)) * cos(2.0 * NS_PI * u2);
    return mean + sd * z;
}

// Knuth Poisson sampler (expected ~lambda+1 iterations; fine for the small/
// moderate electron means used in the test).
int poissonSample(ref XorShift64 rng, double lambda) {
    if (lambda <= 0.0) return 0;
    double L = exp(-lambda);
    int k = 0;
    double p = 1.0;
    do {
        ++k;
        p *= rng.uniform01();
    } while (p > L);
    return k - 1;
}

// One electron-domain sensor noise realisation: Poisson shot noise on the
// signal electrons plus additive Gaussian read noise.
double sensorNoiseSample(ref XorShift64 rng, double signalE, double readE) {
    double shot = cast(double)poissonSample(rng, signalE);
    double read = gaussianSample(rng, 0.0, readE);
    return shot + read;
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    XorShift64 rng = XorShift64(20261231UL);

    // Standard normal: empirical mean ~0 and variance ~1 (large N, loose gates).
    {
        enum int N = 50000;
        double s1 = 0.0, s2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double x = gaussianSample(rng, 0.0, 1.0);
            s1 += x;
            s2 += x * x;
        }
        double mean = s1 / N;
        double var = s2 / N - mean * mean;
        assert(abs(mean) < 0.03);
        assert(abs(var - 1.0) < 0.06);
    }

    // Poisson(lambda=10): mean and variance both ~10.
    {
        enum int N = 20000;
        double s1 = 0.0, s2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double x = cast(double)poissonSample(rng, 10.0);
            s1 += x;
            s2 += x * x;
        }
        double mean = s1 / N;
        double var = s2 / N - mean * mean;
        assert(abs(mean - 10.0) < 0.35);
        assert(abs(var - 10.0) < 1.5);
    }

    // Combined shot+read at signal 50 e-, read sigma 5 e-:
    // mean ~50, variance ~50 + 25 = 75 (matches photonVariance closed form).
    {
        enum int N = 20000;
        double s1 = 0.0, s2 = 0.0;
        for (int i = 0; i < N; ++i) {
            double x = sensorNoiseSample(rng, 50.0, 5.0);
            s1 += x;
            s2 += x * x;
        }
        double mean = s1 / N;
        double var = s2 / N - mean * mean;
        assert(abs(mean - 50.0) < 0.5);
        assert(abs(var - 75.0) < 7.0);
    }

    // Degenerate inputs are safe.
    assert(poissonSample(rng, 0.0) == 0);
    assert(nearAbs(gaussianSample(rng, 7.0, 0.0), 7.0, 1e-12));
}

void main() {
    writeln("noise_sampling D unittests OK (xorshift64* + Box-Muller + Knuth Poisson; empirical shot/read moments)");
}
