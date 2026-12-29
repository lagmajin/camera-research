// polygon_bokeh.d -- D2 port of the aperture-shaped polygonal bokeh geometric
// defocus kernel from pwm.cpp (defocus_polygon_blur ~886-922). Companion to
// gaussian_blur.d (smooth PSF) and optics_math.d (circular pillbox disk); this is
// the N-blade aperture mask image operator (edge replicate, unweighted mean
// over inside polygon offsets) on D slices, no C++ interop.
//
// Scope: the sides>=3 polygon path (the C++ bokeh_ok test uses hexagon 6). The
// sides<3 circular pillbox fallback (defocus_disk_blur) is the disk path already
// covered by optics_math.d, not duplicated here; polygonBokehPlane returns an
// identity copy for sides<3 / radius<=0 / size mismatch. Uniform blur only:
// without a per-pixel depth map this is NOT depth-dependent DoF/bokeh.
// Phobos-only (std.math/std.stdio). Verified with DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\polygon_bokeh.d -of=pb.exe ^
//     && pb.exe
import std.math : PI, acos, atan2, ceil, cos, round, sqrt;
import std.stdio : writeln;

int clampI(int v, int m) {
    if (v < 0) return 0;
    if (v > m - 1) return m - 1;
    return v;
}

// Polygonal-aperture mean blur of one row-major plane. Mirrors
// defocus_polygon_blur: for each output pixel, average source samples whose
// kernel offset lies inside the N-gon aperture (edge-normal containment),
// clamping source indices at the borders. Returns a new array (C++ swaps in place).
double[] polygonBokehPlane(const double[] src, int w, int h,
                           double radiusPx, int sides, double rotationRad) {
    if (w <= 0 || h <= 0 || radiusPx <= 0.0 ||
        src.length != cast(size_t)(w * h) || sides < 3) {
        return src.dup; // sides<3 -> circular pillbox is the optics_math.d disk path
    }
    double PI_LOC = acos(-1.0); // match C++ const double PI=acos(-1.0); (== std.math.PI)
    int R = cast(int)ceil(radiusPx);
    double apothem = radiusPx * cos(PI_LOC / cast(double)sides);
    double sector = 2.0 * PI_LOC / cast(double)sides;
    double[] outp = new double[src.length]; // every element written below
    for (int y = 0; y < h; ++y) {
        for (int x = 0; x < w; ++x) {
            double acc = 0.0;
            long cnt = 0;
            for (int dy = -R; dy <= R; ++dy) {
                for (int dx = -R; dx <= R; ++dx) {
                    double ddx = dx, ddy = dy;
                    double r = sqrt(ddx * ddx + ddy * ddy);
                    bool inside;
                    if (r < 1e-9) {
                        inside = true;
                    } else {
                        double th = atan2(ddy, ddx);
                        if (th < 0.0) th += 2.0 * PI_LOC;
                        double kd = round((th - rotationRad) / sector);
                        double alpha = rotationRad + kd * sector;
                        double delta = th - alpha;
                        while (delta > PI_LOC) delta -= 2.0 * PI_LOC;
                        while (delta < -PI_LOC) delta += 2.0 * PI_LOC;
                        double c = cos(delta);
                        inside = (c > 0.0 && r <= apothem / c);
                    }
                    if (!inside) continue;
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
    enum int W = 15, H = 15, CX = 7, CY = 7; // radius-2 support [5,9] stays interior (no edge clamp)

    // 1) Constant image is invariant under the hexagon mean blur (bdev < 1e-12).
    double[] con = new double[W * H];
    foreach (ref v; con) v = 0.5;
    double[] co = polygonBokehPlane(con, W, H, 2.0, 6, 0.0);
    double bdev = 0.0;
    foreach (v; co) { double e = v - 0.5; if (e < 0) e = -e; if (e > bdev) bdev = e; }
    assert(bdev < 1e-12);

    // 2) Centre delta: total flux sum ~1 and peak < 1 (bokeh_ok bsum/bmx anchors).
    double[] d = new double[W * H];
    foreach (ref v; d) v = 0.0; // D new[] float-init is NaN; mirror C++ vector zero-init
    d[CY * W + CX] = 1.0;
    double[] o = polygonBokehPlane(d, W, H, 2.0, 6, 0.0);
    double bsum = 0.0, bmx = 0.0;
    foreach (v; o) { bsum += v; if (v > bmx) bmx = v; }
    assert(nearAbs(bsum, 1.0, 1e-9));
    assert(bmx < 1.0);
    assert(o[CY * W + CX] > 0.0 && o[CY * W + CX] < 1.0); // delta spread over >1 aperture taps

    // 3) radius<=0 / size mismatch / sides<3 -> identity copy.
    double[] z = polygonBokehPlane(d, W, H, 0.0, 6, 0.0);
    foreach (i; 0 .. W * H) assert(nearAbs(z[i], d[i], 1e-15));
    double[] circ = polygonBokehPlane(d, W, H, 2.0, 2, 0.0); // disk fallback not in this module
    foreach (i; 0 .. W * H) assert(nearAbs(circ[i], d[i], 1e-15));
}

void main() {
    writeln("polygon_bokeh D unittests OK (N-gon aperture mean blur, bokeh_ok invariants)");
}
