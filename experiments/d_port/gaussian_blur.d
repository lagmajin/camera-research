// gaussian_blur.d -- D2 port of the 1D Gaussian kernel and the separable
// edge-replicate Gaussian blur from pwm.cpp (gaussian_kernel_1d ~245-252,
// blur_plane ~254-272). Companion to imgwarp.d (resampling warp); this is the
// convolution/filter layer used by CA pre-blur, defocus/bloom and PSF work.
//
// Phobos-only (std.math/std.stdio). The C++ in-place a.swap(out) is expressed
// functionally: gaussianBlurPlane returns a new slice (same numbers); the
// caller's src is not mutated. sigma<=0 / empty is an identity copy. Verified
// with DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\gaussian_blur.d -of=gb.exe ^
//     && gb.exe
import std.math : abs, ceil, exp;
import std.stdio : writeln;

// Normalised 1D Gaussian weights, radius rad=max(1,ceil(3 sigma)), length 2rad+1.
double[] gaussianKernel1D(double sigmaPx) {
    int rad = cast(int)ceil(3.0 * sigmaPx);
    if (rad < 1) rad = 1; // std::max(1, (int)ceil(...))
    int n = 2 * rad + 1;
    double[] k = new double[n];
    double s2 = 2.0 * sigmaPx * sigmaPx;
    double sum = 0.0;
    for (int i = -rad; i <= rad; ++i) {
        double v = exp(-(cast(double)(i * i)) / s2);
        k[i + rad] = v;
        sum += v;
    }
    for (int idx = 0; idx < n; ++idx) k[idx] /= sum; // uniform field unchanged
    return k;
}

// Edge-replicate (clamp x,y independently) plane read, mirroring blur_plane at().
double atClamped(const double[] src, int w, int h, int x, int y) {
    int xc = x < 0 ? 0 : (x > w - 1 ? w - 1 : x);
    int yc = y < 0 ? 0 : (y > h - 1 ? h - 1 : y);
    return src[yc * w + xc];
}

// Separable horizontal-then-vertical Gaussian convolution of one row-major
// plane with edge replication. Returns a new array; sigma<=0/empty -> dup.
double[] gaussianBlurPlane(const double[] src, int w, int h, double sigmaPx) {
    if (sigmaPx <= 0.0 || src.length == 0) return src.dup;
    double[] k = gaussianKernel1D(sigmaPx);
    int rad = (cast(int)k.length) / 2;
    double[] tmp = new double[src.length];
    double[] outp = new double[src.length]; // every element written below (D NaN-init irrelevant)
    for (int y = 0; y < h; ++y) {
        for (int x = 0; x < w; ++x) {
            double acc = 0.0;
            for (int j = -rad; j <= rad; ++j)
                acc += k[j + rad] * atClamped(src, w, h, x + j, y);
            tmp[y * w + x] = acc;
        }
    }
    for (int y = 0; y < h; ++y) {
        for (int x = 0; x < w; ++x) {
            double acc = 0.0;
            for (int j = -rad; j <= rad; ++j)
                acc += k[j + rad] * atClamped(tmp, w, h, x, y + j);
            outp[y * w + x] = acc;
        }
    }
    return outp;
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // --- kernel properties, sigma=1.0: rad=3, len 7 ---
    double[] k = gaussianKernel1D(1.0);
    assert(k.length == 7);
    double s = 0.0;
    foreach (v; k) s += v;
    assert(nearAbs(s, 1.0, 1e-12));
    enum int R = 3;
    for (int i = 0; i <= R; ++i) assert(nearAbs(k[R - i], k[R + i], 1e-15)); // symmetric
    for (int i = 0; i < R; ++i) assert(k[R + i] >= k[R + i + 1] - 1e-18);    // non-increasing outward
    assert(k[R] > k[0]);                                                       // centre is peak

    // sigma=0.2: 3sigma=0.6 -> rad=1, len 3, tiny side weights.
    double[] k2 = gaussianKernel1D(0.2);
    assert(k2.length == 3);
    double s2sum = 0.0;
    foreach (v; k2) s2sum += v;
    assert(nearAbs(s2sum, 1.0, 1e-12));
    assert(nearAbs(k2[0], k2[2], 1e-15));
    assert(k2[1] > 0.999 && k2[0] < 1e-4);

    // --- blur: constant image invariant (normalised kernel + edge replicate) ---
    enum int CW = 11, CH = 11;
    double[] con = new double[CW * CH];
    foreach (ref v; con) v = 0.6;
    double[] co = gaussianBlurPlane(con, CW, CH, 1.0);
    double cd = 0.0;
    foreach (v; co) { double e = v - 0.6; if (e < 0) e = -e; if (e > cd) cd = e; }
    assert(cd < 1e-9);

    // --- blur: centre delta -> sum preserved, centre = k[rad]^2, symmetric ---
    enum int W = 15, H = 15, CX = 7, CY = 7;
    double[] d = new double[W * H];
    foreach (ref v; d) v = 0.0; // D new[] float-init is NaN; mirror C++ vector zero-init
    d[CY * W + CX] = 1.0;
    double[] o = gaussianBlurPlane(d, W, H, 1.0);
    double sum = 0.0;
    foreach (v; o) sum += v;
    assert(nearAbs(sum, 1.0, 1e-9));
    assert(nearAbs(o[CY * W + CX], k[R] * k[R], 1e-12)); // separable two-pass delta peak
    double mx = o[CY * W + CX];
    foreach (v; o) if (v > mx) mx = v;
    assert(nearAbs(mx, o[CY * W + CX], 1e-15));
    assert(nearAbs(o[CY * W + (CX + 1)], o[CY * W + (CX - 1)], 1e-12)); // horizontal reflection

    // --- sigma<=0 identity copy ---
    double[] a = new double[9];
    foreach (i; 0 .. 9) a[i] = i * 0.1 + 0.05;
    double[] b = gaussianBlurPlane(a, 3, 3, 0.0);
    assert(b.length == 9);
    foreach (i; 0 .. 9) assert(nearAbs(b[i], a[i], 1e-15));
}

void main() {
    double[] k = gaussianKernel1D(1.0);
    writeln("gaussian sigma=1 rad=3 len=", k.length, " sum=1 k[centre]=", k[3]);
    writeln("gaussian_blur D unittests OK");
}
