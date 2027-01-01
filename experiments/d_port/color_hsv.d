// color_hsv.d -- NEW camera colour-representation experiment in the D research
// style (not a line-by-line pwm.cpp port): exact RGB <-> HSV conversion and an
// HSV-space saturation scale (a common camera colour-grading / saturation
// step). Deterministic, closed-form, with known-answer hue anchors and
// round-trip invariants. Complements tone_curve.d (transfer encoding) with a
// colour-model transform.
//
// Phobos-only (std.math/std.stdio). DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\color_hsv.d -of=ch.exe && ch.exe
import std.math : floor, abs;
import std.stdio : writeln;

struct Rgb { double r, g, b; }
struct Hsv { double h, s, v; } // h in degrees [0,360), s,v in [0,1]

Rgb rgbClamp(double r, double g, double b) {
    double cl(double x) { return x < 0.0 ? 0.0 : (x > 1.0 ? 1.0 : x); }
    return Rgb(cl(r), cl(g), cl(b));
}

Hsv rgbToHsv(Rgb c) {
    double r = c.r, g = c.g, b = c.b;
    double mx = r;
    if (g > mx) mx = g;
    if (b > mx) mx = b;
    double mn = r;
    if (g < mn) mn = g;
    if (b < mn) mn = b;
    double delta = mx - mn;

    Hsv hsv;
    hsv.v = mx;
    hsv.s = mx <= 0.0 ? 0.0 : delta / mx;
    if (delta <= 1e-15) { hsv.h = 0.0; return hsv; } // achromatic

    double h;
    if (mx == r) {
        h = 60.0 * ((g - b) / delta);
    } else if (mx == g) {
        h = 60.0 * ((b - r) / delta + 2.0);
    } else {
        h = 60.0 * ((r - g) / delta + 4.0);
    }
    if (h < 0.0) h += 360.0; // red sector with b>g wraps toward magenta
    hsv.h = h;
    return hsv;
}

Rgb hsvToRgb(Hsv hsv) {
    double h = hsv.h;
    while (h >= 360.0) h -= 360.0;
    while (h < 0.0) h += 360.0;
    double s = hsv.s < 0.0 ? 0.0 : (hsv.s > 1.0 ? 1.0 : hsv.s);
    double v = hsv.v < 0.0 ? 0.0 : (hsv.v > 1.0 ? 1.0 : hsv.v);

    double c = v * s;
    double hp = h / 60.0;
    double x = c * (1.0 - abs((hp - floor(hp / 2.0) * 2.0) - 1.0));
    double r1, g1, b1;
    int sec = cast(int)floor(hp);
    if (sec < 0) sec = 0;
    if (sec >= 6) sec = 5;
    if (sec == 0)      { r1 = c; g1 = x; b1 = 0.0; }
    else if (sec == 1) { r1 = x; g1 = c; b1 = 0.0; }
    else if (sec == 2) { r1 = 0.0; g1 = c; b1 = x; }
    else if (sec == 3) { r1 = 0.0; g1 = x; b1 = c; }
    else if (sec == 4) { r1 = x; g1 = 0.0; b1 = c; }
    else               { r1 = c; g1 = 0.0; b1 = x; }
    double m = v - c;
    return Rgb(r1 + m, g1 + m, b1 + m);
}

// Scale HSV saturation by factor (clamped to s in [0,1]); hue/value preserved.
Rgb scaleSaturation(Rgb inRgb, double factor) {
    Hsv h = rgbToHsv(inRgb);
    h.s = h.s * factor;
    if (h.s < 0.0) h.s = 0.0;
    if (h.s > 1.0) h.s = 1.0;
    return hsvToRgb(h);
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // Pure/secondary colour hue anchors (S=V=1).
    Hsv red = rgbToHsv(Rgb(1, 0, 0));
    Hsv green = rgbToHsv(Rgb(0, 1, 0));
    Hsv blue = rgbToHsv(Rgb(0, 0, 1));
    Hsv yellow = rgbToHsv(Rgb(1, 1, 0));
    Hsv cyan = rgbToHsv(Rgb(0, 1, 1));
    Hsv magenta = rgbToHsv(Rgb(1, 0, 1));
    assert(nearAbs(red.h, 0.0, 1e-9) && nearAbs(red.s, 1, 1e-12) && nearAbs(red.v, 1, 1e-12));
    assert(nearAbs(green.h, 120.0, 1e-9));
    assert(nearAbs(blue.h, 240.0, 1e-9));
    assert(nearAbs(yellow.h, 60.0, 1e-9));
    assert(nearAbs(cyan.h, 180.0, 1e-9));
    assert(nearAbs(magenta.h, 300.0, 1e-9));

    // Achromatic colours: saturation 0, value = max channel; hue convention 0.
    Hsv gray = rgbToHsv(Rgb(0.5, 0.5, 0.5));
    Hsv white = rgbToHsv(Rgb(1, 1, 1));
    Hsv black = rgbToHsv(Rgb(0, 0, 0));
    assert(gray.s == 0.0 && nearAbs(gray.v, 0.5, 1e-12) && gray.h == 0.0);
    assert(white.s == 0.0 && white.v == 1.0);
    assert(black.s == 0.0 && black.v == 0.0);

    // RGB -> HSV -> RGB round trip over a fixed colour grid.
    double[6] vals = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0];
    foreach (r; vals) foreach (g; vals) foreach (b; vals) {
        Rgb orig = Rgb(r, g, b);
        Rgb back = hsvToRgb(rgbToHsv(orig));
        assert(nearAbs(back.r, r, 1e-9) && nearAbs(back.g, g, 1e-9) &&
               nearAbs(back.b, b, 1e-9));
    }

    // Saturation factor 1 is identity; factor 0 makes a muted colour gray at V.
    Rgb muted = Rgb(0.8, 0.3, 0.2);
    Rgb same = scaleSaturation(muted, 1.0);
    assert(nearAbs(same.r, muted.r, 1e-9) && nearAbs(same.g, muted.g, 1e-9) &&
           nearAbs(same.b, muted.b, 1e-9));
    Rgb grayed = scaleSaturation(muted, 0.0);
    assert(nearAbs(grayed.r, 0.8, 1e-9) && nearAbs(grayed.g, 0.8, 1e-9) &&
           nearAbs(grayed.b, 0.8, 1e-9));

    // Boosting saturation on a low-saturation colour stays in gamut [0,1].
    Rgb boosted = scaleSaturation(Rgb(0.6, 0.55, 0.5), 3.0);
    assert(boosted.r >= 0.0 && boosted.r <= 1.0 &&
           boosted.g >= 0.0 && boosted.g <= 1.0 &&
           boosted.b >= 0.0 && boosted.b <= 1.0);
}

void main() {
    Hsv h = rgbToHsv(Rgb(0.8, 0.3, 0.2));
    writeln("rgb(0.8,0.3,0.2) -> HSV h=", h.h, " s=", h.s, " v=", h.v);
    writeln("color_hsv D unittests OK (RGB<->HSV anchors, grid round-trip, saturation)");
}
