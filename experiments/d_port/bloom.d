// bloom.d -- D2 port of the highlight bloom/glow composite from pwm.cpp
// (apply_bloom ~958-975) and its bloom_ok test (~2008-2033). For each channel:
// bright-pass e=v-threshold (positive highlights), normalized WIDE disk glow
// blur (mirrors defocus_disk_blur / defocus_disk.d; the blur preserves the
// bright-pass sum), then additive composite rgb += intensity*glow. Intentional
// visual scattering approximation, NOT energy conserving (the composite adds
// glow); threshold/intensity share the linear optical-buffer units.
//
// Interleaved std::array<double,3> RGB -> D double[] (index 3*(y*w+x)+c). The
// disk glow is inlined so this file stays standalone-compilable with a single
// `dmd -unittest` (the d_port verified-subset pattern; see defocus_disk.d for
// the shared circular mean). Phobos-only. DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\bloom.d -of=bloom.exe && bloom.exe
import std.math : abs, ceil;
import std.stdio : writeln;

int clampI(int v, int m) {
    if (v < 0) return 0;
    if (v > m - 1) return m - 1;
    return v;
}

size_t bidx(int y, int x, int c, int w) {
    return cast(size_t)(3 * (y * w + x) + c);
}

// Circular pillbox mean glow (edge replicate), same mask/normalization as
// defocus_disk_blur: dx^2+dy^2 <= radius^2+1e-9, average over in-disk taps.
double[] bloomDiskMean(const double[] src, int w, int h, double radiusPx) {
    if (radiusPx <= 0.0 || src.length != cast(size_t)(w * h)) return src.dup;
    int R = cast(int)ceil(radiusPx);
    double r2 = radiusPx * radiusPx;
    double[] outp = new double[src.length]; // every index written ((0,0) always in-disk)
    for (int y = 0; y < h; ++y) {
        for (int x = 0; x < w; ++x) {
            double acc = 0.0;
            long cnt = 0;
            for (int dy = -R; dy <= R; ++dy) {
                for (int dx = -R; dx <= R; ++dx) {
                    double ddx = dx, ddy = dy;
                    if (ddx * ddx + ddy * ddy > r2 + 1e-9) continue;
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

// In-place additive highlight bloom on interleaved RGB. intensity<=0 / empty
// is identity; a channel with no above-threshold highlight is a no-op.
void applyBloom(double[] rgb, int w, int h,
                double threshold, double intensity, double glowRadiusPx) {
    if (intensity <= 0.0 || rgb.length == 0) return;
    size_t npx = rgb.length / 3;
    for (int c = 0; c < 3; ++c) {
        double[] bp = new double[npx];
        foreach (ref v; bp) v = 0.0; // D new[] float-init is NaN; C++ vector(size,0.0) zero-inits
        double sum = 0.0;
        for (size_t i = 0; i < npx; ++i) {
            double e = rgb[3 * i + c] - threshold;
            if (e > 0.0) { bp[i] = e; sum += e; }
        }
        if (sum <= 0.0) continue; // no highlight above threshold in this channel
        double[] gl = bloomDiskMean(bp, w, h, glowRadiusPx); // normalized wide glow, edge replicate
        for (size_t i = 0; i < npx; ++i) rgb[3 * i + c] += intensity * gl[i];
    }
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    enum int W = 32, HH = 32;

    // 1) intensity=0 -> identity (early return), even with a bright highlight.
    double[] im = new double[3 * W * HH];
    foreach (ref v; im) v = 0.0; // mirror C++ std::array value-init to {0,0,0}
    im[bidx(16, 16, 0, W)] = 10.0;
    im[bidx(16, 16, 1, W)] = 10.0;
    im[bidx(16, 16, 2, W)] = 10.0;
    double[] im0 = im.dup;
    applyBloom(im, W, HH, 5.0, 0.0, 2.0);
    double bid = 0.0;
    foreach (i; 0 .. im.length) { double e = im[i] - im0[i]; if (e < 0) e = -e; if (e > bid) bid = e; }
    assert(bid < 1e-12);

    // 2) all-below-threshold image -> no-op (bright-pass sum stays 0).
    double[] lo = new double[3 * W * HH];
    foreach (ref v; lo) v = 1.0;
    double[] lo0 = lo.dup;
    applyBloom(lo, W, HH, 5.0, 1.0, 2.0);
    double bbelow = 0.0;
    foreach (i; 0 .. lo.length) { double e = lo[i] - lo0[i]; if (e < 0) e = -e; if (e > bbelow) bbelow = e; }
    assert(bbelow < 1e-12);

    // 3) single bright texel {10,10,10}, threshold 5, intensity 0.7, glow r=2.
    //    bright-pass 5/ch; 13-tap disk blur preserves sum 5; additive total
    //    3 ch * 5 * 0.7 = 10.5; the texel one above centre gets 0.7*5/13 > 0.
    double[] hi = new double[3 * W * HH];
    foreach (ref v; hi) v = 0.0;
    hi[bidx(16, 16, 0, W)] = 10.0;
    hi[bidx(16, 16, 1, W)] = 10.0;
    hi[bidx(16, 16, 2, W)] = 10.0;
    double before = 0.0;
    foreach (v; hi) before += v;
    applyBloom(hi, W, HH, 5.0, 0.7, 2.0);
    double after = 0.0;
    foreach (v; hi) after += v;
    double added = after - before;
    assert(nearAbs(added, 10.5, 1e-6));
    double neigh = hi[bidx(15, 16, 0, W)]; // (y=15,x=16), one above the highlight centre
    assert(neigh > 0.0);
    assert(nearAbs(neigh, 0.7 * 5.0 / 13.0, 1e-9));
}

void main() {
    writeln("bloom D unittests OK (bright-pass + 13-tap disk glow + additive composite, added=10.5)");
}
