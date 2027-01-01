// motion_blur.d -- NEW standalone camera-effect experiment in the D research
// style (not a line-by-line pwm.cpp port): directional motion / camera-shake
// blur PSF. The existing gaussian_blur / defocus_disk / polygon_bokeh kernels
// are isotropic or 2-D aperture masks; this is a thin line-segment PSF with a
// length and orientation (subject/camera motion during exposure), plus a
// centred convolution operator. Deterministic: dense samples along the
// segment are bilinear-splatted to the pixel grid and the result is normalised
// to unit sum. Phobos-only (std.math/std.stdio).
//
// Verified with DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\motion_blur.d -of=mb.exe && mb.exe
import std.math : floor, cos, sin, abs;
import std.stdio : writeln;

enum double MB_PI = 3.14159265358979323846;

struct MotionKernel {
    int size;      // odd kernel side
    double[] w;    // size*size, row-major, sum == 1
}

// Odd square side that comfortably contains a segment of lengthPx plus the
// bilinear splat margin.
int motionKernelSize(double lengthPx) {
    int s = cast(int)floor(lengthPx) + 4;
    if (s < 5) s = 5;
    if ((s & 1) == 0) s += 1; // force odd
    return s;
}

// Build a unit-mass line-segment PSF centred in an odd size*size grid.
MotionKernel motionBlurKernel(double lengthPx, double angleRad) {
    int ks = motionKernelSize(lengthPx);
    int c = ks / 2;
    double[] w = new double[ks * ks];
    foreach (ref v; w) v = 0.0; // D float init is NaN; accumulator must start 0

    enum int SAMPLES = 257; // odd -> includes the centre sample; dense for <=~60 px
    double ca = cos(angleRad), sa = sin(angleRad);
    for (int s = 0; s < SAMPLES; ++s) {
        double u = (cast(double)s / (SAMPLES - 1) - 0.5) * lengthPx; // -L/2 .. +L/2
        double gx = c + u * ca;
        double gy = c + u * sa;
        int x0 = cast(int)floor(gx);
        int y0 = cast(int)floor(gy);
        double fx = gx - x0, fy = gy - y0;
        double w00 = (1.0 - fx) * (1.0 - fy);
        double w10 = fx * (1.0 - fy);
        double w01 = (1.0 - fx) * fy;
        double w11 = fx * fy;
        if (x0 >= 0 && x0 < ks && y0 >= 0 && y0 < ks)
            w[y0 * ks + x0] += w00;
        if (x0 + 1 >= 0 && x0 + 1 < ks && y0 >= 0 && y0 < ks)
            w[y0 * ks + (x0 + 1)] += w10;
        if (x0 >= 0 && x0 < ks && y0 + 1 >= 0 && y0 + 1 < ks)
            w[(y0 + 1) * ks + x0] += w01;
        if (x0 + 1 >= 0 && x0 + 1 < ks && y0 + 1 >= 0 && y0 + 1 < ks)
            w[(y0 + 1) * ks + (x0 + 1)] += w11;
    }

    double tot = 0.0;
    foreach (v; w) tot += v;
    if (tot > 0.0)
        foreach (ref v; w) v /= tot;

    MotionKernel k;
    k.size = ks;
    k.w = w;
    return k;
}

int clampIndex(int v, int m) {
    if (v < 0) return 0;
    if (v > m - 1) return m - 1;
    return v;
}

// Centred convolution of a W*H plane with an odd ks*ks kernel, edge-replicate.
double[] convolveMotion(const double[] src, int W, int H,
                        const double[] kern, int ks) {
    int c = ks / 2;
    double[] outp = new double[W * H]; // every output index is assigned below
    for (int y = 0; y < H; ++y) {
        for (int x = 0; x < W; ++x) {
            double acc = 0.0;
            for (int ky = 0; ky < ks; ++ky) {
                for (int kx = 0; kx < ks; ++kx) {
                    int sy = clampIndex(y + ky - c, H);
                    int sx = clampIndex(x + kx - c, W);
                    acc += kern[ky * ks + kx] * src[sy * W + sx];
                }
            }
            outp[y * W + x] = acc;
        }
    }
    return outp;
}

// Weighted first/second moments about the mass centroid (test helper).
void kernelMoments(const double[] w, int ks,
                   out double mxx, out double myy, out double mxy,
                   out double outsideCentreRow) {
    int c = ks / 2;
    double cx = 0.0, cy = 0.0, mass = 0.0;
    for (int y = 0; y < ks; ++y) for (int x = 0; x < ks; ++x) {
        double v = w[y * ks + x];
        mass += v;
        cx += x * v;
        cy += y * v;
    }
    cx /= mass; cy /= mass;
    mxx = myy = mxy = 0.0;
    outsideCentreRow = 0.0;
    for (int y = 0; y < ks; ++y) for (int x = 0; x < ks; ++x) {
        double v = w[y * ks + x];
        double dx = x - cx, dy = y - cy;
        mxx += v * dx * dx;
        myy += v * dy * dy;
        mxy += v * dx * dy;
        if (y != c) outsideCentreRow += v;
    }
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // Unit mass + non-negativity across orientations.
    double[4] angs = [0.0, MB_PI / 2.0, MB_PI / 4.0, -MB_PI / 6.0];
    foreach (ang; angs) {
        MotionKernel k = motionBlurKernel(11.0, ang);
        double s = 0.0;
        foreach (v; k.w) { assert(v >= 0.0); s += v; }
        assert(nearAbs(s, 1.0, 1e-12));
    }

    // Horizontal segment: all mass on the centre row, x-variance dominates.
    MotionKernel kh = motionBlurKernel(21.0, 0.0);
    double hxx, hyy, hxy, hout;
    kernelMoments(kh.w, kh.size, hxx, hyy, hxy, hout);
    assert(hout < 1e-12);
    assert(hxx > 5.0 * hyy);

    // Vertical segment: mass on the centre column (tiny cos(pi/2) splat leak),
    // y-variance dominates.
    MotionKernel kv = motionBlurKernel(21.0, MB_PI / 2.0);
    double vxx, vyy, vxy, voutRow;
    kernelMoments(kv.w, kv.size, vxx, vyy, vxy, voutRow);
    // Recompute outside-centre-column mass (the row helper reports rows).
    int cv = kv.size / 2;
    double outsideCol = 0.0;
    for (int y = 0; y < kv.size; ++y) for (int x = 0; x < kv.size; ++x)
        if (x != cv) outsideCol += kv.w[y * kv.size + x];
    assert(outsideCol < 1e-10);
    assert(vyy > 5.0 * vxx);

    // 45-degree diagonal: positive covariance and ~equal x/y variance.
    MotionKernel kd = motionBlurKernel(21.0, MB_PI / 4.0);
    double dxx, dyy, dxy, dout;
    kernelMoments(kd.w, kd.size, dxx, dyy, dxy, dout);
    assert(dxy > 0.5 * dxx);
    assert(abs(dxx - dyy) < 0.5 * dxx);

    // Length scaling: second moment grows ~ L^2 (uniform segment variance L^2/12).
    MotionKernel k5 = motionBlurKernel(5.0, 0.0);
    MotionKernel k21 = motionBlurKernel(21.0, 0.0);
    double axx, ayy, axy, aout, bxx, byy, bxy, bout;
    kernelMoments(k5.w, k5.size, axx, ayy, axy, aout);
    kernelMoments(k21.w, k21.size, bxx, byy, bxy, bout);
    assert(bxx > 4.0 * axx);

    // Convolution: constant image unchanged by a unit-mass kernel.
    enum int W = 21, H = 21;
    double[] img = new double[W * H];
    foreach (ref v; img) v = 0.4;
    MotionKernel k9 = motionBlurKernel(9.0, 0.0);
    double[] oc = convolveMotion(img, W, H, k9.w, k9.size);
    double dev = 0.0;
    foreach (v; oc) {
        double d = v - 0.4;
        if (d < 0.0) d = -d;
        if (d > dev) dev = d;
    }
    assert(dev < 1e-9);

    // Delta response: total flux 1, peak at the delta, horizontal spread.
    double[] delta = new double[W * H];
    foreach (ref v; delta) v = 0.0;
    delta[10 * W + 10] = 1.0;
    double[] od = convolveMotion(delta, W, H, k9.w, k9.size);
    double flux = 0.0;
    foreach (v; od) flux += v;
    assert(nearAbs(flux, 1.0, 1e-9));
    assert(od[10 * W + 10] > 0.0);
    assert(od[10 * W + 13] > od[13 * W + 10]); // +3 x (on-line) vs +3 y (off-line)
}

void main() {
    MotionKernel k = motionBlurKernel(15.0, MB_PI / 6.0);
    writeln("motion blur kernel size=", k.size, " sum=1 (line segment PSF)");
    writeln("motion_blur D unittests OK (normalisation, axis/diagonal moments, length scaling, convolution)");
}
