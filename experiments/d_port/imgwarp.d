// imgwarp.d -- D2 port of the image-plane geometric warp + bilinear
// edge-replicate resampler from pwm.cpp (warp_distortion_plane ~327-357).
// Companion to the scalar distortion.d field; this adds the array/slice image
// operator (D slices, no C++ interop). Standalone: Phobos-only, no module line.
//
// The RGB channel loop and std::vector are image-path details; a D caller
// passes one plane as a double[] (row-major, length w*h) and a preallocated
// dst slice. Verified with DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\imgwarp.d -of=imgwarp.exe ^
//     && imgwarp.exe
import std.math : abs, floor, sqrt;
import std.stdio : writeln;

int clampI(int v, int m) {
    if (v < 0) return 0;
    if (v > m - 1) return m - 1;
    return v;
}

// Bilinear sample with edge-replicate (clamp) coordinates, matching the C++
// warp_distortion_plane lambda. fx,fy are continuous source coordinates.
double sampleBilinear(const double[] src, int w, int h, double fx, double fy) {
    int x0 = cast(int)floor(fx);
    int y0 = cast(int)floor(fy);
    double tx = fx - x0, ty = fy - y0;
    int xa = clampI(x0, w), xb = clampI(x0 + 1, w);
    int ya = clampI(y0, h), yb = clampI(y0 + 1, h);
    double v00 = src[ya * w + xa], v10 = src[ya * w + xb];
    double v01 = src[yb * w + xa], v11 = src[yb * w + xb];
    return (v00 * (1.0 - tx) + v10 * tx) * (1.0 - ty)
         + (v01 * (1.0 - tx) + v11 * tx) * ty;
}

// Backward Brown-Conrady radial + decentering/tangential warp of one plane.
// Mirrors warp_distortion_plane in pwm.cpp (k1 radial, p1/p2 tangential).
// dst must be length w*h; every output index is written. k1=p1=p2=0 is identity.
void warpDistortionPlane(const double[] src, double[] dst, int w, int h,
                         double k1, double p1 = 0.0, double p2 = 0.0) {
    double cx = (w - 1) * 0.5, cy = (h - 1) * 0.5;
    double rc = sqrt(cx * cx + cy * cy);
    for (int y = 0; y < h; ++y) {
        for (int x = 0; x < w; ++x) {
            double dx = x - cx, dy = y - cy;
            double rd = sqrt(dx * dx + dy * dy);
            double rn = rc > 0.0 ? rd / rc : 0.0;
            double scale = 1.0 + k1 * rn * rn;
            if (scale <= 1e-6) scale = 1e-6; // keep inverse map finite for large |k1|
            double inv = 1.0 / scale;
            double xu = dx * inv, yu = dy * inv;
            double xn = dx / rc, yn = dy / rc, r2 = rn * rn;
            double txn = 2.0 * p1 * xn * yn + p2 * (r2 + 2.0 * xn * xn);
            double tyn = p1 * (r2 + 2.0 * yn * yn) + 2.0 * p2 * xn * yn;
            double sx = cx + xu - txn * rc;
            double sy = cy + yu - tyn * rc;
            dst[y * w + x] = sampleBilinear(src, w, h, sx, sy);
        }
    }
}

unittest {
    enum int W = 33, H = 33, CX = 16, CY = 16;

    // 1) Zero coefficients: integer backward map -> exact copy (tx=ty=0).
    double[] src = new double[W * H];
    double[] dst = new double[W * H];
    foreach (i; 0 .. W * H) src[i] = (i % 7) * 0.13 + 0.2;
    warpDistortionPlane(src, dst, W, H, 0.0, 0.0, 0.0);
    double id = 0.0;
    foreach (i; 0 .. W * H) { double e = dst[i] - src[i]; if (e < 0) e = -e; if (e > id) id = e; }
    assert(id < 1e-12);

    // 2) Constant image invariant under nonzero radial + tangential warp.
    double[] con = new double[W * H];
    double[] cout = new double[W * H];
    foreach (ref v; con) v = 0.7;
    warpDistortionPlane(con, cout, W, H, 0.3, 0.02, -0.01);
    double cd = 0.0;
    foreach (v; cout) { double e = v - 0.7; if (e < 0) e = -e; if (e > cd) cd = e; }
    assert(cd < 1e-9);

    // 3) Centre delta stays at the exact centre (dx=dy=0 -> source = centre).
    double[] d = new double[W * H];
    foreach (ref v; d) v = 0.0; // D new[] float-init is NaN; mirror C++ vector zero-init so bilinear zero-weight taps don't propagate NaN
    double[] o = new double[W * H];
    d[CY * W + CX] = 1.0;
    warpDistortionPlane(d, o, W, H, 0.3, 0.02, 0.0);
    assert(abs(o[CY * W + CX] - 1.0) < 1e-9);
}

void main() {
    writeln("imgwarp D unittests OK (bilinear edge-replicate Brown-Conrady plane warp)");
}
