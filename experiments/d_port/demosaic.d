// demosaic.d -- D2 port of the RGGB Bayer CFA bilinear demosaic from pwm.cpp
// (bayer_channel ~90-94, demosaic_bilinear ~95-117) and the demosaic_ok test
// (~1593-1604). Interleaved std::array<double,3> RGB maps to a D double[]
// (index 3*(y*w+x)+c); the C++ template on the mosaic sample type T is
// instantiated for double here (the uint16_t DN test values 2000/1000/500 are
// exactly representable).
//
// Edge-replicate clamped neighbour reads. Borders reuse the edge sample's
// colour phase, so exact reconstruction is asserted on the 1px interior only
// (matching the C++ "Interior pixels must be exact; border pixels use clamped
// neighbours"). The gray-world gains / apply_wb clamp tail of the C++ dem_ok
// is WB gain logic already covered by wb_stats.d and is not duplicated.
// Phobos-only (std.math/std.stdio). DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\demosaic.d -of=dem.exe && dem.exe
import std.math : abs;
import std.stdio : writeln;

// RGGB Bayer phase: 0=R, 1=G, 2=B. R at even/even, B at odd/odd, G elsewhere.
int bayerChannel(int x, int y) {
    if ((y & 1) == 0) return (x & 1) == 0 ? 0 : 1;
    return (x & 1) == 0 ? 1 : 2;
}

size_t didx(int y, int x, int c, int w) {
    return cast(size_t)(3 * (y * w + x) + c);
}

// Bilinear demosaic of a single-channel RGGB mosaic (row-major m, length w*h)
// into interleaved RGB (length 3*w*h). Edge replicate.
double[] demosaicBilinear(const double[] m, int w, int h) {
    auto at = (int x, int y) {
        int xc = x < 0 ? 0 : (x > w - 1 ? w - 1 : x);
        int yc = y < 0 ? 0 : (y > h - 1 ? h - 1 : y);
        return m[yc * w + xc];
    };
    double[] rgb = new double[3 * w * h]; // every index written in the loop
    for (int y = 0; y < h; ++y) {
        for (int x = 0; x < w; ++x) {
            int ch = bayerChannel(x, y);
            double horiz = 0.5 * (at(x - 1, y) + at(x + 1, y));
            double vert  = 0.5 * (at(x, y - 1) + at(x, y + 1));
            double diag  = 0.25 * (at(x - 1, y - 1) + at(x + 1, y - 1)
                                  + at(x - 1, y + 1) + at(x + 1, y + 1));
            double v = at(x, y);
            double g;
            if (ch == 0 || ch == 2) g = 0.5 * (horiz + vert); // R/B site: cross neighbours are G
            else                    g = v;                    // G site: sampled
            double r, b;
            if (ch == 0) { r = v;    b = diag; }              // R: R sampled, B diagonal
            else if (ch == 2) { r = diag; b = v; }           // B: B sampled, R diagonal
            else {                                            // G: R/B along phase-dependent axes
                r = ((y & 1) == 0) ? horiz : vert;
                b = ((y & 1) == 0) ? vert  : horiz;
            }
            rgb[didx(y, x, 0, w)] = r;
            rgb[didx(y, x, 1, w)] = g;
            rgb[didx(y, x, 2, w)] = b;
        }
    }
    return rgb;
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // RGGB phase pattern (mirrors C++ color_ok).
    assert(bayerChannel(0, 0) == 0 && bayerChannel(1, 0) == 1 &&
           bayerChannel(0, 1) == 1 && bayerChannel(1, 1) == 2 &&
           bayerChannel(2, 0) == 0 && bayerChannel(3, 3) == 2);

    enum int W = 16, H = 16;
    const double[3] sceneDn = [2000.0, 1000.0, 500.0];

    // Constant per-colour-plane mosaic (R=2000 at R sites, G=1000, B=500).
    double[] mos = new double[W * H]; // every site assigned below (no NaN holes)
    for (int y = 0; y < H; ++y)
        for (int x = 0; x < W; ++x)
            mos[y * W + x] = sceneDn[bayerChannel(x, y)];
    double[] rgb = demosaicBilinear(mos, W, H);

    // 1px interior exact (C++ dem_ok: y=1..h-2, x=1..w-2, tol 1e-9).
    for (int y = 1; y < H - 1; ++y) {
        for (int x = 1; x < W - 1; ++x) {
            assert(nearAbs(rgb[didx(y, x, 0, W)], 2000.0, 1e-9));
            assert(nearAbs(rgb[didx(y, x, 1, W)], 1000.0, 1e-9));
            assert(nearAbs(rgb[didx(y, x, 2, W)], 500.0, 1e-9));
        }
    }

    // Fully uniform mosaic (all CFA phases equal) -> exact over the WHOLE image
    // including clamped borders: edge replicate repeats the same value, so no
    // colour-phase contamination (unlike unequal per-plane levels at borders).
    double[] uni = new double[W * H];
    foreach (ref v; uni) v = 0.5;
    double[] urgb = demosaicBilinear(uni, W, H);
    foreach (i; 0 .. W * H) {
        assert(nearAbs(urgb[3 * i + 0], 0.5, 1e-12));
        assert(nearAbs(urgb[3 * i + 1], 0.5, 1e-12));
        assert(nearAbs(urgb[3 * i + 2], 0.5, 1e-12));
    }
}

void main() {
    writeln("demosaic D unittests OK (RGGB bilinear CFA, interior 2000/1000/500 exact)");
}
