// distortion.d -- D2 port of the pure geometric lens-distortion field and the
// inverse radial calibration math from experiments/pwm_rolling_shutter/pwm.cpp
// (warp_distortion_plane field ~lines 327-357, distort_forward_radius /
// estimate_k1_ls ~381-396). Companion to the other d_port modules; NOT a full
// pwm.cpp port: the bilinear edge-replicate image resampler and the RGB channel
// loop are image-path details and are intentionally not ported.
//
// First-order Brown-Conrady-style radial + decentering/tangential inverse map.
// Research proxy, not a calibrated lens prescription; barrel/pincushion k1 sign
// is mapping/convention dependent (see the C++ distortion README caveat).
// Phobos-only (std.math/std.stdio). Verified with DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\distortion.d -of=distortion.exe ^
//     && distortion.exe
import std.math : abs, sqrt;
import std.stdio : writeln;

struct SrcXY { double x, y; }

// Stable small root of (ru*k1/R^2) rd^2 - rd + ru = 0: the forward (ideal ru ->
// distorted rd) radius branch, inverse of the backward warp ru=rd/(1+k1(rd/R)^2).
double distortForwardRadius(double ru, double k1, double R) {
    if (R <= 0.0 || ru == 0.0) return ru;
    double disc = 1.0 - 4.0 * k1 * (ru / R) * (ru / R);
    if (disc < 0.0) disc = 0.0; // clamp the out-of-valid-range large-distortion branch
    return 2.0 * ru / (1.0 + sqrt(disc));
}

// Backward-map field: output pixel (x,y) in a w*h image -> ideal source sample
// coordinate, mirroring warp_distortion_plane with p1=p2=0 radial/tangential.
SrcXY distortionSourceXY(int x, int y, int w, int h,
                          double k1, double p1 = 0.0, double p2 = 0.0) {
    SrcXY r;
    r.x = 0.0; r.y = 0.0;
    if (w <= 0 || h <= 0) return r;
    double cx = (w - 1) * 0.5, cy = (h - 1) * 0.5;
    double rc = sqrt(cx * cx + cy * cy);
    if (rc <= 0.0) return r;
    double dx = x - cx, dy = y - cy;
    double rd = sqrt(dx * dx + dy * dy);
    double rn = rd / rc;
    double scale = 1.0 + k1 * rn * rn;
    if (scale <= 1e-6) scale = 1e-6; // keep inverse map finite for large |k1|
    double inv = 1.0 / scale;
    double xu = dx * inv, yu = dy * inv;
    double xn = dx / rc, yn = dy / rc, r2 = rn * rn;
    double txn = 2.0 * p1 * xn * yn + p2 * (r2 + 2.0 * xn * xn);
    double tyn = p1 * (r2 + 2.0 * yn * yn) + 2.0 * p2 * xn * yn;
    r.x = cx + xu - txn * rc;
    r.y = cy + yu - tyn * rc;
    return r;
}

// Linear least-squares k1 through the origin from ideal ru / distorted rd
// correspondences normalized by half-diagonal R: y=rd-ru = k1*(ru rd^2/R^2).
double estimateK1Ls(const double[] ru, const double[] rd, double R) {
    if (R <= 0.0 || ru.length != rd.length || ru.length == 0) return 0.0;
    double num = 0.0, den = 0.0;
    for (size_t i = 0; i < ru.length; ++i) {
        double xx = ru[i] * rd[i] * rd[i] / (R * R);
        double yy = rd[i] - ru[i];
        num += xx * yy;
        den += xx * xx;
    }
    return den > 0.0 ? num / den : 0.0;
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    enum int W = 65, H = 65, CX = 32, CY = 32;
    double R = sqrt(32.0 * 32.0 + 32.0 * 32.0); // half-diagonal, matches C++ dist/tang tests

    // Zero coefficients: backward field is the identity, even off-axis.
    SrcXY s0 = distortionSourceXY(52, 32, W, H, 0.0, 0.0, 0.0);
    assert(nearAbs(s0.x, 52.0, 1e-9) && nearAbs(s0.y, 32.0, 1e-9));

    // Image centre maps to itself for any radial/tangential coefficients.
    SrcXY sc = distortionSourceXY(CX, CY, W, H, 0.3, 0.02, -0.01);
    assert(nearAbs(sc.x, CX, 1e-9) && nearAbs(sc.y, CY, 1e-9));

    // k1>0 radial inverse samples closer to the centre (source offset inward).
    SrcXY sk = distortionSourceXY(52, 32, W, H, 0.3, 0.0, 0.0);
    assert(sk.x < 52.0 && sk.x > CX);

    // Tangential p1 shifts the off-axis y map; with dy=0,p2=0 the x term txn is 0.
    SrcXY st0 = distortionSourceXY(52, 32, W, H, 0.0, 0.0, 0.0);
    SrcXY stp = distortionSourceXY(52, 32, W, H, 0.0, 0.02, 0.0);
    assert(nearAbs(stp.x, st0.x, 1e-9));
    assert(abs(stp.y - st0.y) > 1e-6);

    // Forward/inverse radius round-trip and LS calibration recovery for +-k1.
    const double[4] ks = [0.30, -0.30, 0.05, -0.05];
    const double[5] us = [8.0, 12.0, 16.0, 20.0, 24.0];
    foreach (k; ks) {
        double[5] ru;
        double[5] rd;
        foreach (i, u; us) {
            ru[i] = u;
            rd[i] = distortForwardRadius(u, k, R);
            double back = rd[i] / (1.0 + k * (rd[i] / R) * (rd[i] / R));
            assert(nearAbs(back, u, 1e-9));
        }
        double ke = estimateK1Ls(ru[], rd[], R);
        assert(nearAbs(ke, k, 1e-6));
    }
}

void main() {
    SrcXY s = distortionSourceXY(52, 32, 65, 65, 0.3, 0.0, 0.0);
    writeln("distortion field x=52,y=32 k1=0.3 -> sx=", s.x, " sy=", s.y,
            " (expect sx<52, sx>32; centre fixed)");
    writeln("distortion D unittests OK");
}
