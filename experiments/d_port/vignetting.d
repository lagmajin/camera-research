// vignetting.d -- D2 port of the natural cosine-fourth lens-shading field from
// experiments/pwm_rolling_shutter/pwm.cpp (apply_vignetting, lines ~1174-1190).
// Companion to coc_bridge.d / optics_math.d / wave_math.d; NOT a full pwm.cpp port.
//
// The C++ multiplies an achromatic pre-CFA RGB buffer by the per-pixel scalar
// gain. This module ports both the scalar gain field vignettingFactor and the
// interleaved-RGB image operator vignettingApplyRgb (apply_vignetting).
// Phobos-only (std.math/std.stdio). Mirrors the C++ vig_ok
// anchors: exact centre gain 1, diagonal-corner gain cos^4(30deg)=0.5625,
// monotonic non-increasing outward, and corner_angle<=0 is identity/off.
// Verified with DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\vignetting.d -of=vignetting.exe ^
//     && vignetting.exe
import std.math : abs, cos, sqrt;
import std.stdio : writeln;

enum double VIG_PI = 3.14159265358979323846;

// Natural cos^4 chief-ray field: theta(r) maps linearly from normalised image
// radius (0 centre -> theta_corner at the half-diagonal r_corner). Returns the
// multiplicative lens-shading gain in [0,1]. corner_angle_deg<=0 or a degenerate
// geometry is identity (1.0), matching the C++ early returns.
double vignettingFactor(int x, int y, int w, int h, double cornerAngleDeg) {
    if (cornerAngleDeg <= 0.0 || w <= 0 || h <= 0) return 1.0;
    double thCorner = cornerAngleDeg * VIG_PI / 180.0;
    if (thCorner <= 0.0) return 1.0;
    double cx = (w - 1) * 0.5, cy = (h - 1) * 0.5;
    double rCorner = sqrt(cx * cx + cy * cy);
    if (rCorner <= 0.0) return 1.0;
    double dx = x - cx, dy = y - cy;
    double r = sqrt(dx * dx + dy * dy);
    double th = thCorner * (r / rCorner);
    double c = cos(th);
    if (c < 0.0) c = 0.0; // valid for normal/rectilinear range th < ~90 deg
    return c * c * c * c; // cos^4
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // Odd grid so the image centre is an exact integer pixel (matches vig_ok).
    enum int W = 65, H = 65, CX = 32, CY = 32;

    // Exact centre unchanged.
    assert(nearAbs(vignettingFactor(CX, CY, W, H, 30.0), 1.0, 1e-12));

    // Diagonal corner is at the half-diagonal -> theta=30deg -> cos^4 = 9/16.
    double cor = vignettingFactor(0, 0, W, H, 30.0);
    assert(nearAbs(cor, 0.5625, 1e-9));
    assert(nearAbs(vignettingFactor(W - 1, H - 1, W, H, 30.0), 0.5625, 1e-9));

    // Radial monotonic non-increase along the horizontal centre ray, all in (0,1].
    double gC = vignettingFactor(CX, CY, W, H, 30.0); // centre
    double g1 = vignettingFactor(48, CY, W, H, 30.0); // dx=+16
    double g2 = vignettingFactor(64, CY, W, H, 30.0); // dx=+32 edge midpoint
    assert(gC >= g1 && g1 >= g2);
    assert(gC <= 1.0 + 1e-12 && g2 > 0.0 && g2 < 1.0);
    // Edge midpoint is closer than the diagonal corner, so it falls off less.
    assert(g2 > cor);

    // Off / non-positive angle is identity everywhere (C++ early return).
    assert(vignettingFactor(0, 0, W, H, 0.0) == 1.0);
    assert(vignettingFactor(0, 0, W, H, -5.0) == 1.0);
    assert(vignettingFactor(CX, CY, W, H, 0.0) == 1.0);
}

// Interleaved-RGB image operator for apply_vignetting (pwm.cpp ~1174-1190):
// the achromatic pre-CFA lens-shading multiply the field-only port note above
// deferred. Row-major RGBRGB... length 3*w*h; computes the same cos^4 chief-ray
// field inline and scales all three channels by it. angle<=0 / empty / bad
// geometry is an identity no-op via the C++ early returns.
void vignettingApplyRgb(double[] rgb, int w, int h, double cornerAngleDeg) {
    if (cornerAngleDeg <= 0.0 || rgb.length == 0 || w <= 0 || h <= 0) return;
    double thCorner = cornerAngleDeg * VIG_PI / 180.0;
    if (thCorner <= 0.0) return;
    double cx = (w - 1) * 0.5, cy = (h - 1) * 0.5;
    double rCorner = sqrt(cx * cx + cy * cy);
    if (rCorner <= 0.0) return;
    for (int y = 0; y < h; ++y) {
        for (int x = 0; x < w; ++x) {
            double dx = x - cx, dy = y - cy, r = sqrt(dx * dx + dy * dy);
            double th = thCorner * (r / rCorner);
            double c = cos(th);
            if (c < 0.0) c = 0.0; // valid for normal/rectilinear range th < ~90 deg
            double f = c * c * c * c; // cos^4
            size_t base = 3 * (cast(size_t)y * w + x);
            rgb[base + 0] *= f;
            rgb[base + 1] *= f;
            rgb[base + 2] *= f;
        }
    }
}

unittest {
    enum int W = 65, H = 65, CX = 32, CY = 32;

    // Fully assigned interleaved RGB (distinct channels -> catches broadcast bugs).
    double[] rgb = new double[3 * W * H];
    foreach (i; 0 .. W * H) {
        rgb[3 * i + 0] = 0.9;
        rgb[3 * i + 1] = 0.8;
        rgb[3 * i + 2] = 0.7;
    }
    vignettingApplyRgb(rgb, W, H, 30.0);

    // Image centre f=1 -> all channels unchanged.
    size_t ctr = 3 * (CY * W + CX);
    assert(nearAbs(rgb[ctr + 0], 0.9, 1e-12));
    assert(nearAbs(rgb[ctr + 1], 0.8, 1e-12));
    assert(nearAbs(rgb[ctr + 2], 0.7, 1e-12));

    // Diagonal corner f=cos^4(30)=0.5625, achromatic across R/G/B.
    size_t cor = 3 * (0 * W + 0);
    assert(nearAbs(rgb[cor + 0], 0.9 * 0.5625, 1e-9));
    assert(nearAbs(rgb[cor + 1], 0.8 * 0.5625, 1e-9));
    assert(nearAbs(rgb[cor + 2], 0.7 * 0.5625, 1e-9));

    // angle<=0 early return leaves the buffer bit-identical.
    double[] z = new double[3 * W * H];
    foreach (i; 0 .. W * H) {
        z[3 * i + 0] = 0.9;
        z[3 * i + 1] = 0.8;
        z[3 * i + 2] = 0.7;
    }
    double[] z0 = z.dup;
    vignettingApplyRgb(z, W, H, 0.0);
    foreach (i; 0 .. z.length) assert(z[i] == z0[i]);
}

void main() {
    writeln("ctr=", vignettingFactor(32, 32, 65, 65, 30.0),
            " corner=", vignettingFactor(0, 0, 65, 65, 30.0),
            " (expect 1 and 0.5625)");
    writeln("vignetting D unittests OK");
}
