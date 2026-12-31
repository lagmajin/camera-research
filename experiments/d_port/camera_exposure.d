// camera_exposure.d -- NEW standalone camera-physics experiment in the D
// research style (NOT a line-by-line port of pwm.cpp): deterministic exposure
// value / exposure-triangle relationships and the photon-shot + read-noise SNR
// model that underlies the sensor/quantize path. The stochastic noise SAMPLING
// (Poisson/Gaussian draws) stays in the C++ sensor path; here we verify the
// closed-form variance/SNR and exposure identities with known-answer tests.
//
// Phobos-only (std.math/std.stdio). Verified with DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\camera_exposure.d -of=ce.exe && ce.exe
import std.math : log, log10, sqrt, exp;
import std.stdio : writeln;

enum double LN2 = 0.693147180559945309417;

double log2x(double x) { return log(x) / LN2; }
double exp2x(double e) { return exp(e * LN2); }

// Exposure Value at ISO 100 for f-number N and shutter time t seconds:
// EV100 = log2(N^2 / t). f/1 @ 1 s = EV0; sunny-16 f/16 @ ~1/125 = EV15.
double ev100(double apertureN, double shutterS) {
    return log2x(apertureN * apertureN / shutterS);
}

// Inverse: shutter time (s) that yields target EV100 at aperture N: t=N^2/2^EV.
double shutterForEv100(double apertureN, double ev) {
    return apertureN * apertureN / exp2x(ev);
}

// Exposure stops between two light levels (ratio): +1 stop per doubling.
double exposureStops(double ratio) { return log2x(ratio); }

// ISO brightness/noise-gain in stops relative to ISO 100: log2(ISO/100).
double isoGainStops(double iso) { return log2x(iso / 100.0); }

// Poisson shot-noise variance equals the signal (electrons); read noise adds
// r^2. Total variance in electrons^2.
double photonVariance(double signalE, double readNoiseE) {
    return signalE + readNoiseE * readNoiseE;
}

// Signal-to-noise ratio in electrons: S / sqrt(S + r^2).
double photonSnr(double signalE, double readNoiseE) {
    double v = photonVariance(signalE, readNoiseE);
    if (v <= 0.0) return 0.0; // no signal and no read noise -> define SNR 0 (avoid 0/0)
    return signalE / sqrt(v);
}

// Amplitude SNR in decibels: 20 log10(SNR).
double snrDb(double snr) { return 20.0 * log10(snr); }

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // --- Exposure value anchors ---
    assert(nearAbs(ev100(1.0, 1.0), 0.0, 1e-12));                 // f/1, 1 s
    assert(nearAbs(ev100(16.0, 1.0 / 125.0), 15.0, 0.05));         // sunny 16 ~ EV15

    // Reciprocity: f/2 @ 1/100 and f/4 @ 1/25 both give N^2/t = 400 -> same EV.
    assert(nearAbs(ev100(2.0, 1.0 / 100.0), ev100(4.0, 1.0 / 25.0), 1e-9));

    // Inverse shutter <-> EV round trip.
    double t = shutterForEv100(2.8, 10.0);
    assert(nearAbs(ev100(2.8, t), 10.0, 1e-9));

    // Stops and ISO gain.
    assert(nearAbs(exposureStops(2.0), 1.0, 1e-12));
    assert(nearAbs(exposureStops(0.5), -1.0, 1e-12));
    assert(nearAbs(isoGainStops(100.0), 0.0, 1e-12));
    assert(nearAbs(isoGainStops(200.0), 1.0, 1e-12));
    assert(nearAbs(isoGainStops(400.0), 2.0, 1e-12));

    // --- Photon + read noise SNR ---
    // Shot-only: variance = S, SNR = sqrt(S) = 100 at S=10000.
    assert(nearAbs(photonVariance(10000.0, 0.0), 10000.0, 1e-9));
    assert(nearAbs(photonSnr(10000.0, 0.0), 100.0, 1e-9));

    // Read noise r=10 adds r^2=100 variance; SNR matches the closed form and
    // is below the shot-only value.
    assert(nearAbs(photonSnr(10000.0, 10.0), 10000.0 / sqrt(10100.0), 1e-9));
    assert(photonSnr(10000.0, 10.0) < photonSnr(10000.0, 0.0));

    // Zero signal with read noise -> SNR 0 (no division by zero).
    assert(nearAbs(photonSnr(0.0, 5.0), 0.0, 1e-15));

    // Low light: read noise dominates, so SNR is well below the shot-only sqrt(S).
    assert(photonSnr(10.0, 10.0) < sqrt(10.0));

    // SNR grows monotonically with signal at fixed read noise.
    assert(photonSnr(1000.0, 8.0) > photonSnr(100.0, 8.0));

    // SNR 100 (amplitude ratio) -> 40 dB.
    assert(nearAbs(snrDb(100.0), 40.0, 1e-9));
}

void main() {
    writeln("sunny16 EV100(f16,1/125)=", ev100(16.0, 1.0 / 125.0),
            " shotSNR(10000e)=", photonSnr(10000.0, 0.0),
            " SNRdB(100)=", snrDb(100.0));
    writeln("camera_exposure D unittests OK (EV/reciprocity/stops/ISO + photon-read SNR)");
}
