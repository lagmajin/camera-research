// fft.d -- D2 port of the iterative radix-2 forward FFT from pwm.cpp
// (fft ~67-89): in-place bit-reversal permutation + Cooley-Tukey butterflies,
// unnormalized, negative exponent (ang=-2*pi/len), n must be a power of two.
// std::complex<double> maps to std.complex.Complex!double. This is a pure D
// port (NOT extern(C++) interop: std::complex / std::vector ABI does not match
// D); the 2D fft2 image/OTF/EE pipeline is not ported here -- the analytic
// circular OTF is in diffraction.d and the Bessel/Airy encircled energy in
// wave_math.d. Phobos-only (std.complex/std.math). DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\fft.d -of=fft.exe && fft.exe
import std.complex : Complex, complex;
import std.math : acos, cos, sin;
import std.stdio : writeln;

// In-place iterative radix-2 FFT (forward, sign -i). Returns the same slice.
Complex!double[] fft1d(Complex!double[] a) {
    int n = cast(int)a.length;

    // Bit-reversal permutation (literal port of the C++ j/bit loop).
    int j = 0;
    for (int i = 1; i < n; ++i) {
        int bit = n >> 1;
        for (; (j & bit) != 0; bit >>= 1) {
            j ^= bit;
        }
        j ^= bit;
        if (i < j) {
            Complex!double t = a[i];
            a[i] = a[j];
            a[j] = t;
        }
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

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    double pi = acos(-1.0);

    // 1) Impulse delta[0]=1 -> FFT is all ones (re=1, im=0), any power of two.
    {
        enum int N = 8;
        Complex!double[] d0 = new Complex!double[N];
        foreach (i; 0 .. N) d0[i] = complex(0.0, 0.0);
        d0[0] = complex(1.0, 0.0);
        fft1d(d0);
        foreach (k; 0 .. N) {
            assert(nearAbs(d0[k].re, 1.0, 1e-9));
            assert(nearAbs(d0[k].im, 0.0, 1e-9));
        }
    }

    // 2) Constant [1,1,1,1] -> DC bin n, all other bins ~0.
    {
        enum int N = 4;
        Complex!double[] c4 = new Complex!double[N];
        foreach (i; 0 .. N) c4[i] = complex(1.0, 0.0);
        fft1d(c4);
        assert(nearAbs(c4[0].re, 4.0, 1e-9) && nearAbs(c4[0].im, 0.0, 1e-9));
        for (int k = 1; k < N; ++k) {
            assert(nearAbs(c4[k].re, 0.0, 1e-9));
            assert(nearAbs(c4[k].im, 0.0, 1e-9));
        }
    }

    // 3) Naive O(N^2) DFT cross-check on a fixed mixed real sequence, N=8.
    //    Forward sign -i: X[k]=sum x[n](cos t - i sin t), t=2*pi*k*n/N.
    {
        enum int N = 8;
        double[N] x = [1.0, -2.0, 0.5, 3.0, -1.5, 2.0, 0.0, 0.75];
        Complex!double[] a = new Complex!double[N];
        foreach (i; 0 .. N) a[i] = complex(x[i], 0.0);
        fft1d(a);
        for (int k = 0; k < N; ++k) {
            double Xre = 0.0, Xim = 0.0;
            for (int n = 0; n < N; ++n) {
                double th = 2.0 * pi * cast(double)k * cast(double)n / cast(double)N;
                Xre += x[n] * cos(th);
                Xim -= x[n] * sin(th); // e^{-i th} = cos th - i sin th
            }
            assert(nearAbs(a[k].re, Xre, 1e-9));
            assert(nearAbs(a[k].im, Xim, 1e-9));
        }
    }
}

// Separable 2D radix-2 FFT built from fft1d (rows then columns), mirroring
// fft2() pwm.cpp ~612-626. n power of two; a is n*n row-major Complex slice,
// DC at bin 0, unnormalized. Reuses one n-length scratch buffer.
Complex!double[] fft2d(Complex!double[] a, int n) {
    Complex!double[] buf = new Complex!double[n];
    for (int y = 0; y < n; ++y) {
        foreach (x; 0 .. n) buf[x] = a[y * n + x];
        fft1d(buf);
        foreach (x; 0 .. n) a[y * n + x] = buf[x];
    }
    for (int x = 0; x < n; ++x) { // columns: gather -> 1D FFT -> scatter
        foreach (y; 0 .. n) buf[y] = a[y * n + x];
        fft1d(buf);
        foreach (y; 0 .. n) a[y * n + x] = buf[y];
    }
    return a;
}

unittest {
    double pi2 = acos(-1.0);
    enum int N = 4;

    // 2D impulse delta[0,0] -> every N*N bin = 1 (re=1, im=0).
    Complex!double[] d0 = new Complex!double[N * N];
    foreach (i; 0 .. N * N) d0[i] = complex(0.0, 0.0);
    d0[0] = complex(1.0, 0.0);
    fft2d(d0, N);
    foreach (k; 0 .. N * N) {
        assert(nearAbs(d0[k].re, 1.0, 1e-9));
        assert(nearAbs(d0[k].im, 0.0, 1e-9));
    }

    // 2D constant ones -> DC bin (0,0)=N^2, all other bins ~0.
    Complex!double[] c1 = new Complex!double[N * N];
    foreach (i; 0 .. N * N) c1[i] = complex(1.0, 0.0);
    fft2d(c1, N);
    assert(nearAbs(c1[0].re, cast(double)(N * N), 1e-9));
    assert(nearAbs(c1[0].im, 0.0, 1e-9));
    for (int k = 1; k < N * N; ++k) {
        assert(nearAbs(c1[k].re, 0.0, 1e-9));
        assert(nearAbs(c1[k].im, 0.0, 1e-9));
    }

    // Naive O(N^4) 2D DFT cross-check on a fixed mixed real 4x4 matrix.
    double[N * N] m = [ 1.0, -2.0,  0.5,  3.0,
                       -1.5,  2.0,  0.0,  0.75,
                        0.25,-3.0,  1.0,  2.0,
                        0.0, -0.5,  1.5, -1.0 ];
    Complex!double[] a = new Complex!double[N * N];
    foreach (i; 0 .. N * N) a[i] = complex(m[i], 0.0);
    fft2d(a, N);
    for (int ky = 0; ky < N; ++ky) {
        for (int kx = 0; kx < N; ++kx) {
            double Xre = 0.0, Xim = 0.0;
            for (int y = 0; y < N; ++y) {
                for (int x = 0; x < N; ++x) {
                    double th = 2.0 * pi2 *
                        (cast(double)kx * x + cast(double)ky * y) / cast(double)N;
                    double v = m[y * N + x];
                    Xre += v * cos(th);
                    Xim -= v * sin(th); // e^{-i th} = cos th - i sin th
                }
            }
            assert(nearAbs(a[ky * N + kx].re, Xre, 1e-9));
            assert(nearAbs(a[ky * N + kx].im, Xim, 1e-9));
        }
    }
}

void main() {
    writeln("fft/fft2d D unittests OK (1D radix-2 + separable 2D FFT, impulse/constant/naive-DFT cross-checks)");
}
