// diffraction.d -- D2 port of the pure scalar diffraction / resolution helpers
// from experiments/pwm_rolling_shutter/pwm.cpp (Airy-core Gaussian sigma, Airy
// diameter, incoherent diffraction cutoff, cy/mm<->cy/px, and the circular-
// aperture OTF/MTF closed form). Companion to coc_bridge/optics_math/wave_math/
// vignetting; NOT a full pwm.cpp port (no FFT or PSF image; the MTF50 bisection
// root diffraction_mtf50_x is included).
//
// Phobos-only (std.math/std.stdio). Numeric anchors mirror the C++ optics_ok /
// --mtf-report / --otf-report measured values. Verified with DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\diffraction.d -of=diffraction.exe ^
//     && diffraction.exe
import std.math : abs, acos, sqrt;
import std.stdio : writeln;

enum double DIFF_PI = 3.14159265358979323846;

// Gaussian Airy-core width proxy used by the image PSF path: sigma ~= 0.44 lambda N.
// lambda_nm -> lambda_um = nm*1e-3. (C++ diffraction_sigma_um.)
double diffractionSigmaUm(double lambdaNm, double fNumber) {
    return 0.44 * (lambdaNm * 1e-3) * fNumber;
}

// Airy first-zero diameter in the sensor plane: 2.44 lambda N (lambda in um).
double airyDiameterUm(double lambdaNm, double fNumber) {
    return 2.44 * (lambdaNm * 1e-3) * fNumber;
}

// Incoherent diffraction cutoff spatial frequency, cycles/mm: f_c = 1/(lambda_mm N),
// with lambda_mm = lambda_nm*1e-6 -> f_c = 1e6/(lambda_nm N). (C++ cutoff helper.)
double diffractionCutoffCyMm(double lambdaNm, double fNumber) {
    return 1.0e6 / (lambdaNm * fNumber);
}

// Convert cy/mm at a given pixel pitch (um) to cycles/pixel.
double cyclesMmToCyclesPx(double fcMm, double pitchUm) {
    return fcMm * pitchUm * 1e-3; // pitch_mm = pitch_um*1e-3
}

// Normalized circular-aperture incoherent OTF/MTF, nu = f/f_c in [0,1]:
// MTF(nu) = (2/pi)(acos nu - nu sqrt(1-nu^2)); 1 at nu=0, 0 at/after cutoff.
// (C++ diffraction_mtf_norm; standard diffraction-limited circular pupil.)
double diffractionMtfNorm(double nu) {
    if (nu <= 0.0) return 1.0;
    if (nu >= 1.0) return 0.0;
    double root = sqrt(1.0 - nu * nu);
    return (2.0 / DIFF_PI) * (acos(nu) - nu * root);
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // Airy-core sigma anchors from the C++ optics_ok / image PSF path.
    assert(nearAbs(diffractionSigmaUm(550.0, 2.8), 0.6776, 1e-3)); // G 0.44*0.55*2.8
    assert(nearAbs(diffractionSigmaUm(630.0, 2.8), 0.7762, 1e-3)); // R
    assert(nearAbs(diffractionSigmaUm(470.0, 2.8), 0.5790, 1e-3)); // B
    assert(nearAbs(diffractionSigmaUm(550.0, 8.0), 1.936, 1e-3));  // f/8

    // Airy diameter is 2.44/0.44 ~= 5.55x the Gaussian sigma proxy (same lambda,N).
    assert(nearAbs(airyDiameterUm(550.0, 2.8), 3.7576, 1e-3));

    // Diffraction cutoff and cy/mm -> cy/px at 1um pitch (mtf report: 649.35, 0.6494).
    double fc = diffractionCutoffCyMm(550.0, 2.8);
    assert(nearAbs(fc, 649.35, 0.1));
    assert(nearAbs(cyclesMmToCyclesPx(fc, 1.0), 0.6494, 1e-3));

    // Analytic circular-aperture MTF anchors (--mtf-report / --otf-report).
    assert(nearAbs(diffractionMtfNorm(0.4), 0.5046, 2e-3));
    assert(nearAbs(diffractionMtfNorm(0.5), 0.391, 2e-3));
    assert(nearAbs(diffractionMtfNorm(0.1875), 0.7627, 2e-3));
    assert(nearAbs(diffractionMtfNorm(0.4062), 0.4974, 2e-3));
    assert(nearAbs(diffractionMtfNorm(0.5938), 0.2911, 2e-3));
    assert(nearAbs(diffractionMtfNorm(0.8125), 0.0947, 2e-3));

    // Endpoints and monotonic non-increase over the passband.
    assert(diffractionMtfNorm(0.0) == 1.0);
    assert(diffractionMtfNorm(1.0) == 0.0);
    assert(diffractionMtfNorm(1.5) == 0.0);
    double prev = 1.0;
    for (int i = 1; i <= 20; ++i) {
        double nu = i / 20.0;
        double m = diffractionMtfNorm(nu);
        assert(m <= prev + 1e-12);
        prev = m;
    }
}

// Normalized frequency x50 where MTF=0.5 by bisection (C++ diffraction_mtf50_x
// ~1157-1165). MTF is monotone decreasing on [0,1], MTF(0)=1>0.5, MTF(1)=0<0.5.
double diffractionMtf50X() {
    double lo = 0.0, hi = 1.0;
    for (int it = 0; it < 60; ++it) {
        double mid = (lo + hi) * 0.5;
        if (diffractionMtfNorm(mid) > 0.5) lo = mid;
        else hi = mid;
    }
    return (lo + hi) * 0.5;
}

unittest {
    double x50 = diffractionMtf50X();
    // Half-power point: MTF(x50) ~= 0.5 to bisection precision.
    assert(nearAbs(diffractionMtfNorm(x50), 0.5, 1e-9));
    // Bracketed by the verified anchors: MTF(0.4)=0.5046>0.5, MTF(0.4062)=0.4974<0.5.
    assert(x50 > 0.4 && x50 < 0.4062);
    assert(nearAbs(x50, 0.404, 2e-3));
}

void main() {
    writeln("sigma550 f2.8=", diffractionSigmaUm(550.0, 2.8),
            " fc=", diffractionCutoffCyMm(550.0, 2.8), " cy/mm",
            " MTF(0.4)=", diffractionMtfNorm(0.4), " (expect ~0.678, 649.35, 0.5046)");
    writeln("diffraction D unittests OK");
}
