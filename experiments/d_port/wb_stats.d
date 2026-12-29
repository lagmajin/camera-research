// wb_stats.d -- D2 port of the illuminant-estimation / white-balance statistics
// from pwm.cpp: gains_from_estimate (~195-201), shades_estimate (~202-207,
// Shades-of-Gray Minkowski p-norm), grayedge_estimate (~208-226, first-order
// Gray-Edge p=1), and the gains normalization. The C++ interleaved
// std::array<double,3> RGB maps directly to a D double[] slice (RGBRGB...,
// index 3*(y*w+x)+c) -- also the natural D-side view of that ABI boundary.
//
// These back the report/CLI path (evaluate_wb_methods, --wb shades|grayedge),
// not a --test *_ok gate; the unittests are exact formula/characterization
// checks on synthetic images. A single-axis (non-achromatic) gradient is the
// known Gray-Edge failure mode (biased estimate), asserted here for port
// fidelity, NOT as a white-balance quality claim (see evaluate_wb_methods /
// WbFailure spread research in pwm.cpp). Phobos-only. DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\wb_stats.d -of=wb.exe && wb.exe
import std.math : abs, pow;
import std.stdio : writeln;

size_t rgbIdx(int y, int x, int c, int w) {
    return cast(size_t)(3 * (y * w + x) + c);
}

// Normalise channel estimates to their common mean target: g[c]=target/est[c].
// Degenerate (all-zero / NaN target, !(target>0)) or non-positive channels keep
// unit gains; matches gains_from_estimate (the !(target>0) test is NaN-safe).
double[3] gainsFromEstimate(const double[] est) {
    double target = (est[0] + est[1] + est[2]) / 3.0;
    double[3] g = [1.0, 1.0, 1.0];
    if (!(target > 0.0)) return g;
    for (int c = 0; c < 3; ++c)
        if (est[c] > 0.0) g[c] = target / est[c];
    return g;
}

// Shades-of-Gray Minkowski p-norm illuminant estimate on interleaved RGB:
// est[c] = (mean over pixels of |v|^p)^(1/p). p=4 default; C++ divides by the
// pixel count rgb.size() (== rgb.length/3 in the interleaved D slice).
double[3] shadesEstimate(const double[] rgb, double p = 4.0) {
    size_t npx = rgb.length / 3;
    double[3] acc = [0.0, 0.0, 0.0];
    for (size_t i = 0; i < npx; ++i) {
        for (int c = 0; c < 3; ++c) {
            double v = rgb[3 * i + c];
            acc[c] += pow(abs(v), p);
        }
    }
    for (int c = 0; c < 3; ++c)
        acc[c] = pow(acc[c] / cast(double)npx, 1.0 / p);
    return acc;
}

// First-order Gray-Edge (Minkowski p=1): interior (2 px margin) mean absolute
// adjacent-pixel difference (right + lower neighbours), per channel. A
// textureless image gives a zero estimate; gainsFromEstimate then returns unit.
double[3] grayedgeEstimate(const double[] rgb, int w, int h) {
    double[3] acc = [0.0, 0.0, 0.0];
    long cnt = 0;
    for (int y = 2; y < h - 2; ++y) {
        for (int x = 2; x < w - 2; ++x) {
            for (int c = 0; c < 3; ++c) {
                acc[c] += abs(rgb[rgbIdx(y, x, c, w)] - rgb[rgbIdx(y, x + 1, c, w)]);
                acc[c] += abs(rgb[rgbIdx(y, x, c, w)] - rgb[rgbIdx(y + 1, x, c, w)]);
            }
            cnt += 2; // two neighbours per interior pixel (right + lower)
        }
    }
    double[3] est = [0.0, 0.0, 0.0];
    if (cnt > 0)
        for (int c = 0; c < 3; ++c) est[c] = acc[c] / cast(double)cnt;
    return est;
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // gains: all-zero and NaN estimate -> unit gains (NaN-safe guard).
    double[3] e0 = [0.0, 0.0, 0.0];
    double[3] gu0 = gainsFromEstimate(e0[]);
    foreach (v; gu0) assert(nearAbs(v, 1.0, 1e-15));
    double[3] enan = [double.nan, 0.4, 0.2];
    double[3] gnan = gainsFromEstimate(enan[]);
    foreach (v; gnan) assert(nearAbs(v, 1.0, 1e-15));

    // gains: positive estimates -> est*g lands on the common target; smallest
    // estimate gets the largest gain.
    double[3] est = [0.8, 0.4, 0.2];
    double[3] g = gainsFromEstimate(est[]);
    double target = (0.8 + 0.4 + 0.2) / 3.0;
    for (int c = 0; c < 3; ++c) assert(nearAbs(est[c] * g[c], target, 1e-12));
    assert(g[2] > g[1] && g[1] > g[0]);

    // shades: constant image p=4 returns the constant per channel.
    enum int NP = 8;
    double[] rgb = new double[3 * NP];
    foreach (i; 0 .. NP) {
        rgb[3 * i + 0] = 0.8;
        rgb[3 * i + 1] = 0.4;
        rgb[3 * i + 2] = 0.2;
    }
    double[3] sh = shadesEstimate(rgb, 4.0);
    assert(nearAbs(sh[0], 0.8, 1e-12) && nearAbs(sh[1], 0.4, 1e-12) && nearAbs(sh[2], 0.2, 1e-12));

    // shades: R half 0 / half 1 -> (mean R^4)^(1/4) = (0.5)^(1/4); G/B constant.
    // Also catches the /Npx (rgb.length/3) mean divisor vs an interleaved-length divisor.
    double[] rgb2 = new double[3 * NP];
    foreach (i; 0 .. NP) {
        rgb2[3 * i + 0] = (i < NP / 2) ? 0.0 : 1.0;
        rgb2[3 * i + 1] = 0.4;
        rgb2[3 * i + 2] = 0.2;
    }
    double[3] sh2 = shadesEstimate(rgb2, 4.0);
    assert(nearAbs(sh2[0], pow(0.5, 0.25), 1e-12));
    assert(nearAbs(sh2[1], 0.4, 1e-12) && nearAbs(sh2[2], 0.2, 1e-12));

    // grayedge: textureless constant image -> zero gradient estimate -> unit gains.
    enum int W = 10, H = 10;
    double[] con = new double[3 * W * H];
    foreach (ref v; con) v = 0.5;
    double[3] ge0 = grayedgeEstimate(con, W, H);
    foreach (v; ge0) assert(nearAbs(v, 0.0, 1e-15));

    // grayedge: R=x horizontal ramp, G/B constant. Right diff=1, lower diff=0,
    // est[R] = Ninterior*1 / (2*Ninterior) = 0.5; G/B zero. gains: target=1/6,
    // gR=(1/6)/0.5=1/3, zero G/B channels keep unit gain. This single-axis edge
    // is the known Gray-Edge biased-edge case; asserted for formula fidelity.
    double[] ramp = new double[3 * W * H];
    foreach (y; 0 .. H) {
        foreach (x; 0 .. W) {
            ramp[rgbIdx(cast(int)y, cast(int)x, 0, W)] = cast(double)x;
            ramp[rgbIdx(cast(int)y, cast(int)x, 1, W)] = 0.4;
            ramp[rgbIdx(cast(int)y, cast(int)x, 2, W)] = 0.2;
        }
    }
    double[3] ge = grayedgeEstimate(ramp, W, H);
    assert(nearAbs(ge[0], 0.5, 1e-12));
    assert(nearAbs(ge[1], 0.0, 1e-15) && nearAbs(ge[2], 0.0, 1e-15));
    double[3] gg = gainsFromEstimate(ge[]);
    assert(nearAbs(gg[0], 1.0 / 3.0, 1e-12));
    assert(nearAbs(gg[1], 1.0, 1e-15) && nearAbs(gg[2], 1.0, 1e-15));
}

void main() {
    writeln("wb_stats D unittests OK (gains/shades-of-gray/gray-edge illuminant stats)");
}
