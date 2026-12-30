// wb_apply.d -- D2 port of the white-balance application/saturation stage from
// pwm.cpp: wb_auto_gains (~119-127, gray-world image means -> gains) and
// apply_wb (~227-229, in-place gain with [0,max_dn] clamp), plus the dem_ok
// tail test (~1605-1614). Interleaved std::array<double,3> RGB -> D double[]
// (index 3*(y*w+x)+c), no C++ interop.
//
// wb_auto_gains shares the target/ratio normalization with the illuminant-
// estimate gains_from_estimate (wb_stats.d); they are distinct C++ functions
// (image channel means vs an illuminant estimate) and are ported separately for
// standalone fidelity. apply_wb's saturation clamp is the new operator here.
// Phobos-only (std.math/std.stdio). DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\wb_apply.d -of=wba.exe && wba.exe
import std.math : abs;
import std.stdio : writeln;

// Gray-world auto gains: per-channel image mean scaled to the common mean.
// g[c]=target/mean[c] for positive means, else unit. Divides by pixel count
// rgb.length/3 (the C++ rgb.size() = number of std::array pixels).
double[3] wbAutoGains(const double[] rgb) {
    size_t npx = rgb.length / 3;
    double[3] mean = [0.0, 0.0, 0.0];
    for (size_t i = 0; i < npx; ++i)
        for (int c = 0; c < 3; ++c)
            mean[c] += rgb[3 * i + c];
    for (int c = 0; c < 3; ++c)
        mean[c] /= cast(double)npx;
    double target = (mean[0] + mean[1] + mean[2]) / 3.0;
    double[3] gains = [1.0, 1.0, 1.0];
    for (int c = 0; c < 3; ++c)
        if (mean[c] > 0.0) gains[c] = target / mean[c];
    return gains;
}

// In-place white balance: rgb *= gains, clamped to [0, maxDn] (C++ apply_wb
// std::min(std::max(p*g,0),max_dn)). gains length 3, interleaved RGB.
void applyWb(double[] rgb, const double[] gains, double maxDn) {
    size_t npx = rgb.length / 3;
    for (size_t i = 0; i < npx; ++i) {
        for (int c = 0; c < 3; ++c) {
            double v = rgb[3 * i + c] * gains[c];
            if (v < 0.0) v = 0.0;
            if (v > maxDn) v = maxDn;
            rgb[3 * i + c] = v;
        }
    }
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // dem_ok tail part 1: constant {2000,1000,500} chart -> gray-world gains
    // equalise every channel to target=(2000+1000+500)/3 after apply_wb(4095).
    enum int NP = 256; // 16*16 as in the C++ dem_ok test
    double[] flat = new double[3 * NP]; // every element assigned below (no NaN holes)
    foreach (i; 0 .. NP) {
        flat[3 * i + 0] = 2000.0;
        flat[3 * i + 1] = 1000.0;
        flat[3 * i + 2] = 500.0;
    }
    double[3] gains = wbAutoGains(flat);
    assert(nearAbs(gains[0], 7.0 / 12.0, 1e-12)); // (3500/3)/2000
    assert(nearAbs(gains[1], 7.0 / 6.0, 1e-12));  // (3500/3)/1000
    assert(nearAbs(gains[2], 7.0 / 3.0, 1e-12));  // (3500/3)/500

    applyWb(flat, gains[], 4095.0);
    double target = (2000.0 + 1000.0 + 500.0) / 3.0; // 1166.666...
    foreach (i; 0 .. NP) {
        assert(nearAbs(flat[3 * i + 0], target, 1e-6));
        assert(nearAbs(flat[3 * i + 1], target, 1e-6));
        assert(nearAbs(flat[3 * i + 2], target, 1e-6));
    }

    // dem_ok tail part 2: manual gains {2,1,1} on {3000,1000,500}; R=6000
    // clamps to the 4095 full-well ceiling, G/B scale normally.
    double[3] one = [3000.0, 1000.0, 500.0];
    double[3] cg = [2.0, 1.0, 1.0];
    applyWb(one[], cg[], 4095.0);
    assert(nearAbs(one[0], 4095.0, 1e-9)); // C++ one[0][0]==4095
    assert(nearAbs(one[1], 1000.0, 1e-12));
    assert(nearAbs(one[2], 500.0, 1e-12));
}

// WB failure spread metric (evaluate_wb_methods / spread_pct_of pwm.cpp ~230-234):
// 100*(max-min)/mean across the 3 channels; mean<=0 (e.g. all zero) -> 0.
double spreadPctOf(const double[] v) {
    if (v.length == 0) return 0.0;
    double mx = v[0], mn = v[0], sum = 0.0;
    foreach (x; v) {
        if (x > mx) mx = x;
        if (x < mn) mn = x;
        sum += x;
    }
    double mean = sum / cast(double)v.length;
    return mean > 0.0 ? 100.0 * (mx - mn) / mean : 0.0;
}

unittest {
    assert(nearAbs(spreadPctOf([0.5, 0.5, 0.5]), 0.0, 1e-12));
    // [2000,1000,500]: mean 3500/3, spread 100*1500/(3500/3) = 900/7 ~128.5714.
    assert(nearAbs(spreadPctOf([2000.0, 1000.0, 500.0]), 900.0 / 7.0, 1e-3));
    // Degenerate all-zero mean -> 0 (C++ mean>0 guard), no div-by-zero.
    assert(nearAbs(spreadPctOf([0.0, 0.0, 0.0]), 0.0, 1e-15));
    // Larger channel spread -> larger metric (monotonic sanity).
    assert(spreadPctOf([2.0, 1.0, 1.0]) > spreadPctOf([1.1, 1.0, 0.9]));
}

void main() {
    writeln("wb_apply D unittests OK (gray-world auto gains + apply_wb [0,max_dn] clamp, dem_ok tail)");
}
