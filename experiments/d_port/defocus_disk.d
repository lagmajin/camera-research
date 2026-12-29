// defocus_disk.d -- D2 port of the uniform circular (pillbox) geometric
// defocus image operator from pwm.cpp (defocus_disk_blur ~869-885). This is the
// circular mean-blur that polygon_bokeh.d delegates to for sides<3 and that
// apply_bloom uses for its wide glow pass; optics_math.d covers the scalar
// CoC/DoF + disk-kernel normalization, while this is the plane image operator.
//
// For each output pixel it averages source samples whose squared offset is
// within radius^2 (+1e-9 epsilon), edge-replicating source indices; returns a
// new slice (C++ swaps in place). radius_px<=0 / size mismatch is identity.
// Phobos-only (std.math/std.stdio). Verified with DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\defocus_disk.d -of=dd.exe && dd.exe
import std.math : abs, ceil;
import std.stdio : writeln;

int clampI(int v, int m) {
    if (v < 0) return 0;
    if (v > m - 1) return m - 1;
    return v;
}

double[] defocusDiskPlane(const double[] src, int w, int h, double radiusPx) {
    if (radiusPx <= 0.0 || src.length != cast(size_t)(w * h)) return src.dup;
    int R = cast(int)ceil(radiusPx);
    double r2 = radiusPx * radiusPx;
    double[] outp = new double[src.length]; // every index written ((0,0) is always in-disk)
    for (int y = 0; y < h; ++y) {
        for (int x = 0; x < w; ++x) {
            double acc = 0.0;
            long cnt = 0;
            for (int dy = -R; dy <= R; ++dy) {
                for (int dx = -R; dx <= R; ++dx) {
                    double ddx = dx, ddy = dy;
                    if (ddx * ddx + ddy * ddy > r2 + 1e-9) continue; // circular pillbox mask
                    int sy = clampI(y + dy, h);
                    int sx = clampI(x + dx, w);
                    acc += src[sy * w + sx];
                    ++cnt;
                }
            }
            outp[y * w + x] = cnt > 0 ? acc / cast(double)cnt : src[y * w + x];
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
    enum int W = 15, H = 15, CX = 7, CY = 7, R = 2;

    // Exact in-disk tap count for radius 2 over the 5x5 offset grid: 13
    // (1 centre + 4 axial dist1 + 4 diagonal sqrt2 + 4 axial dist2; (2,1)=5>4 out).
    int taps = 0;
    for (int dy = -R; dy <= R; ++dy)
        for (int dx = -R; dx <= R; ++dx)
            if (dx * dx + dy * dy <= R * R + 1e-9) ++taps;
    assert(taps == 13);

    // 1) Constant image invariant under the normalized disk mean (edge replicate).
    double[] con = new double[W * H];
    foreach (ref v; con) v = 0.5;
    double[] co = defocusDiskPlane(con, W, H, 2.0);
    double bdev = 0.0;
    foreach (v; co) { double e = v - 0.5; if (e < 0) e = -e; if (e > bdev) bdev = e; }
    assert(bdev < 1e-12);

    // 2) Centre delta: each affected output = 1/13, flux sum ~1, peak = 1/13.
    //    Mirrors the C++ sysid/disk anchors (expect = in ? 1.0/13.0 : 0.0, sid_taps==13).
    double[] d = new double[W * H];
    foreach (ref v; d) v = 0.0; // D new[] float-init is NaN; mirror C++ vector zero-init
    d[CY * W + CX] = 1.0;
    double[] o = defocusDiskPlane(d, W, H, 2.0);
    double sum = 0.0, mx = 0.0;
    foreach (v; o) { sum += v; if (v > mx) mx = v; }
    assert(nearAbs(o[CY * W + CX], 1.0 / 13.0, 1e-12));
    assert(nearAbs(mx, 1.0 / 13.0, 1e-12));
    assert(nearAbs(sum, 1.0, 1e-9));

    // 3) radius<=0 identity copy (C++ defocus_disk_blur early return; id0 r=0 test).
    double[] z = defocusDiskPlane(d, W, H, 0.0);
    foreach (i; 0 .. W * H) assert(nearAbs(z[i], d[i], 1e-15));
    double[] zn = defocusDiskPlane(d, W, H, -1.0);
    foreach (i; 0 .. W * H) assert(nearAbs(zn[i], d[i], 1e-15));
}

void main() {
    writeln("defocus_disk D unittests OK (circular pillbox mean, 13 r=2 taps, 1/13 norm)");
}
