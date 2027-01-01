// hdr_tone_map.d -- NEW camera HDR tone-mapping experiment in the D research
// style (not a line-by-line pwm.cpp port). Scene-linear HDR values (which may
// exceed 1) are compressed to the display [0,1] range with the global Reinhard
// operator, an exposure-in-stops scale, and a luminance-driven RGB mapping
// that re-applies the luma compression ratio to preserve channel ratios
// (chromaticity) for near-neutral pixels. tone_curve.d handles the [0,1]
// transfer encoding; this module handles the HDR range compression before it.
//
// Phobos-only (std.math/std.stdio). DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\hdr_tone_map.d -of=hm.exe && hm.exe
import std.math : pow, abs;
import std.stdio : writeln;

struct HmRgb { double r, g, b; }

double clamp01(double x) { return x < 0.0 ? 0.0 : (x > 1.0 ? 1.0 : x); }

// Linear-light multiplier for an exposure change in stops: +1 stop doubles.
double exposureGain(double stops) { return pow(2.0, stops); }

// Global Reinhard: Ld = L/(1+L), maps [0,inf) -> [0,1).
double reinhard(double lum) {
    if (lum <= 0.0) return 0.0;
    return lum / (1.0 + lum);
}

// Rec.709 linear luma.
double luma709(double r, double g, double b) {
    return 0.2126 * r + 0.7152 * g + 0.0722 * b;
}

// Exposure-scale then Reinhard-compress the luma, and scale RGB by the same
// factor so r:g:b ratios are preserved (then clamp to the display gamut).
HmRgb toneMapLuminance(double r, double g, double b, double exposureStops) {
    double y = luma709(r, g, b);
    if (y <= 0.0) return HmRgb(0.0, 0.0, 0.0);
    double ys = y * exposureGain(exposureStops);
    double yd = reinhard(ys);
    double factor = yd / y; // exposure is folded into yd
    return HmRgb(clamp01(r * factor), clamp01(g * factor), clamp01(b * factor));
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // Exposure gain.
    assert(nearAbs(exposureGain(1.0), 2.0, 1e-12));
    assert(nearAbs(exposureGain(-1.0), 0.5, 1e-12));
    assert(nearAbs(exposureGain(0.0), 1.0, 1e-12));

    // Reinhard known values and range/monotonicity.
    assert(reinhard(0.0) == 0.0);
    assert(nearAbs(reinhard(1.0), 0.5, 1e-12));
    assert(nearAbs(reinhard(3.0), 0.75, 1e-12));
    assert(reinhard(1_000_000.0) < 1.0 && reinhard(1_000_000.0) > 0.99999);
    double prev = -1.0;
    for (int i = 0; i <= 100; ++i) {
        double y = reinhard(i / 10.0); // 0..10
        assert(y >= prev - 1e-15 && y >= 0.0 && y < 1.0);
        prev = y;
    }

    // Neutral gray maps to equal channels = Reinhard(exposure*value).
    HmRgb gray = toneMapLuminance(0.8, 0.8, 0.8, 0.0);
    assert(nearAbs(gray.r, reinhard(0.8), 1e-12));
    assert(nearAbs(gray.r, gray.g, 1e-12) && nearAbs(gray.g, gray.b, 1e-12));

    // +1 exposure stop brightens a mid-gray mapped value.
    HmRgb g0 = toneMapLuminance(0.4, 0.4, 0.4, 0.0);
    HmRgb g1 = toneMapLuminance(0.4, 0.4, 0.4, 1.0);
    assert(g1.r > g0.r);
    assert(nearAbs(g1.r, reinhard(0.8), 1e-12));

    // Black stays black.
    HmRgb black = toneMapLuminance(0.0, 0.0, 0.0, 2.0);
    assert(black.r == 0.0 && black.g == 0.0 && black.b == 0.0);

    // Near-neutral HDR pixel: common luma factor preserves r:g:b ratios and
    // stays inside gamut (no clamp on these values).
    HmRgb warm = toneMapLuminance(2.0, 1.8, 1.5, 0.0);
    assert(warm.r <= 1.0 && warm.g <= 1.0 && warm.b <= 1.0);
    assert(nearAbs(warm.r * 1.8, warm.g * 2.0, 1e-9)); // r/g = 2.0/1.8
    assert(nearAbs(warm.g * 1.5, warm.b * 1.8, 1e-9)); // g/b = 1.8/1.5

    // Saturated HDR primary is clamped into [0,1] without NaN.
    HmRgb primary = toneMapLuminance(5.0, 0.0, 0.0, 0.0);
    assert(primary.r >= 0.0 && primary.r <= 1.0);
    assert(primary.g == 0.0 && primary.b == 0.0);
}

void main() {
    HmRgb m = toneMapLuminance(2.0, 1.8, 1.5, 0.0);
    writeln("HDR warm-neutral -> (", m.r, ",", m.g, ",", m.b, ") reinhard(1)=", reinhard(1.0));
    writeln("hdr_tone_map D unittests OK (exposure + Reinhard + luma-ratio RGB)");
}
