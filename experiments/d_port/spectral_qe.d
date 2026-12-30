// spectral_qe.d -- D2 port of the remaining spectral integration/QE consumer
// from experiments/common/spectral_qe.hpp (shared by pwm.cpp): trapz (~22-25),
// spectrum_flat_n (~36), spectrum_mono (~37-43), kChannels/channel_qe (~44-53),
// electrons_per_sec (~55-61) and channel_electrons_per_sec (~63-67). The grid
// constructor and Planck blackbody live in spectral_blackbody.d; here every
// function takes the Grid.lambda wavelength slice (Grid{vector} -> D double[]).
//
// The channel QE curves are the EXISTING in-repo synthetic Gaussians (documented
// in the spectral_qe README), NOT measured data; the non-numerical channel name
// labels are dropped. Photon flux is proportional to S(lambda)*lambda, so
// electrons = photon_rate * int(S*lambda*QE) / int(S*lambda). Phobos-only.
// DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\spectral_qe.d -of=sqe.exe && sqe.exe
import std.math : exp;
import std.exception : assertThrown;
import std.stdio : writeln;

struct Channel { double peak, mu, sigma; }

// Trapezoidal integral of y over the wavelength grid (C++ trapz).
double trapz(const double[] lambda, const double[] y) {
    double s = 0.0;
    for (size_t i = 1; i < lambda.length; ++i)
        s += (lambda[i] - lambda[i - 1]) * 0.5 * (y[i] + y[i - 1]);
    return s;
}

// Flat (all-ones) illuminant spectrum on a grid.
double[] spectrumFlatN(const double[] lambda) {
    double[] s = new double[lambda.length];
    foreach (ref v; s) v = 1.0; // D new[] float-init is NaN; C++ vector(size,1.0) fills
    return s;
}

// Single-bin delta at the nearest grid wavelength to target_nm (C++ spectrum_mono).
double[] spectrumMono(const double[] lambda, double targetNm) {
    double[] s = new double[lambda.length];
    foreach (ref v; s) v = 0.0; // sparse delta: all but one bin must be zero (not NaN)
    size_t best = 0;
    double bd = 1e300;
    foreach (i; 0 .. lambda.length) {
        double dd = lambda[i] - targetNm;
        if (dd < 0.0) dd = -dd;
        if (dd < bd) { bd = dd; best = i; }
    }
    s[best] = 1.0;
    return s;
}

// Synthetic Gaussian channel QE: peak * exp(-0.5 ((lambda-mu)/sigma)^2).
double[] channelQe(const double[] lambda, Channel c) {
    double[] q = new double[lambda.length]; // every index assigned in the loop
    foreach (i; 0 .. lambda.length) {
        double d = (lambda[i] - c.mu) / c.sigma;
        q[i] = c.peak * exp(-0.5 * d * d);
    }
    return q;
}

// electrons/sec for spectrum S and QE curve, total incident photon_rate.
// Throws when the spectrum has no photon flux on the grid (C++ !(d>0) throw).
double electronsPerSec(const double[] lambda, const double[] S,
                       const double[] QE, double photonRate) {
    double[] num = new double[lambda.length];
    double[] den = new double[lambda.length];
    foreach (i; 0 .. lambda.length) {
        den[i] = S[i] * lambda[i];
        num[i] = den[i] * QE[i];
    }
    double denInt = trapz(lambda, den);
    if (!(denInt > 0.0)) throw new Exception("spectrum has no photon flux on grid");
    return photonRate * trapz(lambda, num) / denInt;
}

// Per-channel (R,G,B) electrons/sec for one illuminant; synthetic kChannels.
double[3] channelElectronsPerSec(const double[] lambda, const double[] S, double photonRate) {
    Channel[3] kCh = [ Channel(0.55, 630.0, 50.0),   // R peak/mu/sigma
                       Channel(0.60, 532.0, 45.0),   // G
                       Channel(0.50, 465.0, 40.0) ]; // B
    double[3] outv;
    foreach (c; 0 .. 3) {
        double[] q = channelQe(lambda, kCh[c]);
        outv[c] = electronsPerSec(lambda, S, q, photonRate);
    }
    return outv;
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // coarse 380..780 step40 grid (11 bins), built inline (makeGrid is in
    // spectral_blackbody.d; standalone file -> local test grid).
    double[] g;
    for (double l = 380.0; l <= 780.0 + 1e-9; l += 40.0) g ~= l;
    assert(g.length == 11);

    // trapz: constant -> width 400; linear y=lambda -> exact integral 0.5(780^2-380^2).
    double[] ones = new double[g.length];
    foreach (ref v; ones) v = 1.0;
    assert(nearAbs(trapz(g, ones), 400.0, 1e-9));
    assert(nearAbs(trapz(g, g.dup), 0.5 * (780.0 * 780.0 - 380.0 * 380.0), 1e-6));

    // flat + mono helpers.
    double[] f = spectrumFlatN(g);
    assert(f.length == 11);
    foreach (v; f) assert(nearAbs(v, 1.0, 1e-15));
    double[] m = spectrumMono(g, 555.0); // nearest grid: 540 (dist15) over 580 (dist25)
    double msum = 0.0;
    foreach (i; 0 .. g.length) {
        msum += m[i];
        if (i == 4) assert(nearAbs(m[i], 1.0, 1e-15)); // g[4]=540
        else        assert(nearAbs(m[i], 0.0, 1e-15));
    }
    assert(nearAbs(msum, 1.0, 1e-15));

    // Gaussian QE on a fine 1nm grid: peak at mu, peak*e^-1/2 at mu+-sigma, symmetric.
    double[] gf;
    for (double l = 380.0; l <= 780.0 + 1e-9; l += 1.0) gf ~= l;
    Channel rCh = Channel(0.55, 630.0, 50.0);
    double[] q = channelQe(gf, rCh);
    size_t i630 = 0, i580 = 0, i680 = 0;
    foreach (i; 0 .. gf.length) {
        if (nearAbs(gf[i], 630.0, 0.5)) i630 = i;
        if (nearAbs(gf[i], 580.0, 0.5)) i580 = i;
        if (nearAbs(gf[i], 680.0, 0.5)) i680 = i;
    }
    assert(nearAbs(q[i630], 0.55, 1e-9));
    assert(nearAbs(q[i580], 0.55 * exp(-0.5), 1e-6));
    assert(nearAbs(q[i680], 0.55 * exp(-0.5), 1e-6));
    assert(nearAbs(q[i580], q[i680], 1e-12));
    foreach (v; q) assert(v > 0.0 && v <= 0.55 + 1e-12);

    // electrons: QE=1 everywhere -> lambda-weighted ratio is exactly 1 -> photon_rate.
    double[] qe1 = new double[g.length];
    foreach (ref v; qe1) v = 1.0;
    double e = electronsPerSec(g, ones, qe1, 1e8);
    assert(nearAbs(e, 1e8, 1e-6));

    // zero-flux spectrum -> no photon integral -> throw.
    double[] zero = new double[g.length];
    foreach (ref v; zero) v = 0.0;
    assertThrown!Exception(electronsPerSec(g, zero, qe1, 1e8));

    // per-channel electrons on a flat illuminant: positive and <= rate*peak.
    double[3] ce = channelElectronsPerSec(g, ones, 1e8);
    double[3] peaks = [0.55, 0.60, 0.50];
    foreach (c; 0 .. 3) {
        assert(ce[c] > 0.0);
        assert(ce[c] <= 1e8 * peaks[c] + 1e-6);
    }
}

void main() {
    writeln("spectral_qe D unittests OK (trapz/flat/mono, synthetic Gaussian QE, electrons/sec ratio + throw)");
}
