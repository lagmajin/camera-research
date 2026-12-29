// chromatic_aberration.d -- D2 port of the lateral (transverse) chromatic
// aberration coordinate field and per-channel radial-magnification convention
// from experiments/pwm_rolling_shutter/pwm.cpp
// (warp_radial_scale_plane / apply_chromatic_aberration, ~lines 282-318).
// Companion to distortion.d (monochromatic Brown-Conrady field) and imgwarp.d
// (bilinear edge-replicate image resampler); this module ports the pure scalar
// source-coordinate map + RGB scale convention only, not the image sampler.
//
// Phobos-only (std.math/std.stdio). Symmetric first-order research proxy:
// R magnified by (1+ca), G = 1, B by (1-ca); real lens signs/ratios are
// prescription dependent (see the C++ CA/distortion caveats). No C++ interop.
// Verified with DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\chromatic_aberration.d -of=ca.exe ^
//     && ca.exe
import std.math : abs;
import std.stdio : writeln;

struct CaSrc { double x, y; }

// Backward radial-scale map for one channel of magnification s:
// output pixel (x,y) samples the ideal source at centre + (offset)/s, because
// the forward radial magnification is r' = s*r (inverse map divides by s).
// Mirrors warp_radial_scale_plane in pwm.cpp. s=1 is identity.
CaSrc caSourceXY(int x, int y, int w, int h, double s) {
    CaSrc r;
    r.x = 0.0; r.y = 0.0;
    if (w <= 0 || h <= 0) return r;
    double cx = (w - 1) * 0.5, cy = (h - 1) * 0.5;
    double dx = x - cx, dy = y - cy;
    r.x = cx + dx / s;
    r.y = cy + dy / s;
    return r;
}

// C++ apply_chromatic_aberration channel order c=0,1,2 = R,G,B with scales
// {1+ca, 1, 1-ca} (bayer R=0,G=1,B=2). ca=0 -> all 1 (identity / early return).
double[3] caChannelScales(double ca) {
    double[3] s = [1.0 + ca, 1.0, 1.0 - ca];
    return s;
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    enum int W = 49, H = 49, CX = 24, CY = 24; // odd grid, centre integer (matches ca_ok r10 geometry)

    // s=1 identity off-axis; centre fixed for any scale.
    CaSrc id = caSourceXY(34, 24, W, H, 1.0);
    assert(nearAbs(id.x, 34.0, 1e-9) && nearAbs(id.y, 24.0, 1e-9));
    CaSrc ctr = caSourceXY(CX, CY, W, H, 1.1);
    assert(nearAbs(ctr.x, CX, 1e-9) && nearAbs(ctr.y, CY, 1e-9));

    // R channel s=1.1: source offset dx/s is smaller -> inward sampling, sy unchanged for dy=0.
    CaSrc sR = caSourceXY(34, 24, W, H, 1.1); // dx=+10
    assert(sR.x < 34.0 && sR.x > CX);
    assert(nearAbs(sR.x, CX + 10.0 / 1.1, 1e-6));
    assert(nearAbs(sR.y, CY, 1e-9));

    // B channel s=0.9: dx/s larger -> outward source sampling (opposite fringe direction).
    CaSrc sB = caSourceXY(34, 24, W, H, 0.9);
    assert(sB.x > 34.0);
    assert(nearAbs(sB.x, CX + 10.0 / 0.9, 1e-6));

    // RGB per-channel magnification convention.
    double[3] sc = caChannelScales(0.1);
    assert(nearAbs(sc[0], 1.1, 1e-12) && nearAbs(sc[1], 1.0, 1e-12) && nearAbs(sc[2], 0.9, 1e-12));
    double[3] sc0 = caChannelScales(0.0);
    foreach (v; sc0) assert(nearAbs(v, 1.0, 1e-12));
}

void main() {
    CaSrc a = caSourceXY(34, 24, 49, 49, 1.1);
    CaSrc b = caSourceXY(34, 24, 49, 49, 0.9);
    writeln("CA field r10: s1.1 sx=", a.x, " s0.9 sx=", b.x, " (expect ~33.09 / ~35.11, cy=24)");
    writeln("chromatic_aberration D unittests OK");
}
