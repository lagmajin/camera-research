// tone_curve.d -- NEW camera tone/colour-encoding experiment in the D research
// style (not a line-by-line pwm.cpp port): the linear-light sensor values are
// mapped to encoded image values by the standard sRGB transfer function and a
// simple power gamma, and the Rec.709 luma weights are verified. This is the
// deterministic display/encoding step after exposure and white balance; the
// project's own gamma option lives in the C++ pipeline, while this module
// independently checks the canonical transfer math with known-answer tests.
//
// Phobos-only (std.math/std.stdio). DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\tone_curve.d -of=tc.exe && tc.exe
import std.math : pow;
import std.stdio : writeln;

// sRGB linear-light -> encoded sRGB (OETF). Piecewise: linear near black,
// 2.4 power curve otherwise. Input/output in [0,1].
double srgbEncode(double lin) {
    if (lin <= 0.0) return 0.0;
    if (lin >= 1.0) return 1.0;
    if (lin <= 0.0031308) return 12.92 * lin;
    return 1.055 * pow(lin, 1.0 / 2.4) - 0.055;
}

// Encoded sRGB -> linear light (EOTF), the exact inverse of srgbEncode.
double srgbDecode(double enc) {
    if (enc <= 0.0) return 0.0;
    if (enc >= 1.0) return 1.0;
    if (enc <= 0.04045) return enc / 12.92;
    return pow((enc + 0.055) / 1.055, 2.4);
}

// Simple display gamma: encode linear with exponent 1/gamma, decode with gamma.
double gammaEncode(double lin, double gamma) {
    if (lin <= 0.0) return 0.0;
    if (lin >= 1.0) return 1.0;
    return pow(lin, 1.0 / gamma);
}
double gammaDecode(double enc, double gamma) {
    if (enc <= 0.0) return 0.0;
    if (enc >= 1.0) return 1.0;
    return pow(enc, gamma);
}

// Rec.709 / sRGB luma from linear R,G,B (linear-light coefficients).
double rec709Luma(double r, double g, double b) {
    return 0.2126 * r + 0.7152 * g + 0.0722 * b;
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // Endpoints.
    assert(srgbEncode(0.0) == 0.0 && srgbEncode(1.0) == 1.0);
    assert(srgbDecode(0.0) == 0.0 && srgbDecode(1.0) == 1.0);

    // Known mid-tone anchors (standard sRGB values).
    assert(nearAbs(srgbEncode(0.5), 0.735357, 1e-4));
    assert(nearAbs(srgbDecode(0.5), 0.214041, 1e-4));

    // Piecewise boundary continuity: linear branch value ~= power branch.
    assert(nearAbs(srgbEncode(0.0031308), 0.04045, 1e-4));
    assert(nearAbs(srgbDecode(0.04045), 0.0031308, 1e-4));

    // Encode/decode round trip over a grid (including the linear toe).
    for (int i = 0; i <= 40; ++i) {
        double x = i / 40.0;
        assert(nearAbs(srgbDecode(srgbEncode(x)), x, 1e-9));
    }

    // Encoding is monotone non-decreasing.
    double prev = -1.0;
    for (int i = 0; i <= 100; ++i) {
        double y = srgbEncode(i / 100.0);
        assert(y >= prev - 1e-15);
        prev = y;
    }

    // Gamma power round trip for a typical 2.2 display gamma.
    for (int i = 0; i <= 20; ++i) {
        double x = i / 20.0;
        assert(nearAbs(gammaDecode(gammaEncode(x, 2.2), 2.2), x, 1e-9));
    }
    // gammaEncode(0.25,2) == sqrt(0.25) = 0.5 (exact power check).
    assert(nearAbs(gammaEncode(0.25, 2.0), 0.5, 1e-12));

    // Rec.709 luma: white sums to 1, black 0, green dominates.
    assert(nearAbs(rec709Luma(1, 1, 1), 1.0, 1e-12));
    assert(rec709Luma(0, 0, 0) == 0.0);
    double lr = rec709Luma(1, 0, 0);
    double lg = rec709Luma(0, 1, 0);
    double lb = rec709Luma(0, 0, 1);
    assert(nearAbs(lr, 0.2126, 1e-12) && nearAbs(lg, 0.7152, 1e-12) &&
           nearAbs(lb, 0.0722, 1e-12));
    assert(lg > lr && lr > lb);
}

void main() {
    writeln("sRGB encode(0.5)=", srgbEncode(0.5),
            " decode(0.5)=", srgbDecode(0.5),
            " luma(white)=", rec709Luma(1, 1, 1));
    writeln("tone_curve D unittests OK (sRGB OETF/EOTF, gamma round-trip, Rec.709 luma)");
}
