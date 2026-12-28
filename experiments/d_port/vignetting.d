// vignetting.d -- D2 port of the natural cosine-fourth lens-shading field from
// experiments/pwm_rolling_shutter/pwm.cpp (apply_vignetting, lines ~1174-1190).
// Companion to coc_bridge.d / optics_math.d / wave_math.d; NOT a full pwm.cpp port.
//
// The C++ multiplies an achromatic pre-CFA RGB buffer by the per-pixel scalar
// gain; the channel loop is an image-path detail, so this pure module ports the
// gain field only. Phobos-only (std.math/std.stdio). Mirrors the C++ vig_ok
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

void main() {
    writeln("ctr=", vignettingFactor(32, 32, 65, 65, 30.0),
            " corner=", vignettingFactor(0, 0, 65, 65, 30.0),
            " (expect 1 and 0.5625)");
    writeln("vignetting D unittests OK");
}
