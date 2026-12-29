// spectral_blackbody.d -- D2 port of the data-free spectral illuminant core
// from experiments/common/spectral_qe.hpp (shared by pwm.cpp via
// spectral::spectrum_blackbody at pwm.cpp ~1193/1581): make_grid (~16-21) and
// spectrum_blackbody (~27-35). The C++ Grid{vector<double> lambda} wrapper maps
// directly to a D double[] slice. The synthetic Gaussian channel-QE /
// electrons-per-sec integration (channel_qe, electrons_per_sec, kChannels) is
// the data-consumer side and is intentionally NOT ported here.
//
// The Planck shape is arbitrary-scale (the 2hc^2 prefactor is omitted in the
// C++ source), so absolute values are not physical radiance; the wavelength
// dependence, the c2=hc/k constant and the temperature/peak behaviour are.
// Phobos-only (std.math/std.exception/std.stdio). DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\spectral_blackbody.d -of=bb.exe && bb.exe
import std.math : expm1, pow;
import std.exception : assertThrown;
import std.stdio : writeln;

// Wavelength grid in nm from 380 to 780 inclusive (C++ make_grid). step<=0 throws.
double[] makeGrid(double stepNm) {
    if (stepNm <= 0.0) throw new Exception("invalid step");
    double[] g;
    for (double l = 380.0; l <= 780.0 + 1e-9; l += stepNm)
        g ~= l;
    return g;
}

// Planck blackbody spectral shape on a wavelength grid (nm), temperature K.
// s[i] = 1/(lambda^5 * expm1(c2/(lambda*T))), c2 = hc/k in nm*K. Arbitrary scale.
double[] spectrumBlackbody(const double[] lambdaNm, double tempK) {
    enum double c2 = 1.438776877e7; // hc/k in nm*K
    double[] s = new double[lambdaNm.length]; // every index assigned below
    foreach (i; 0 .. lambdaNm.length) {
        double l = lambdaNm[i];
        double x = c2 / (l * tempK);
        s[i] = 1.0 / (pow(l, 5.0) * expm1(x));
    }
    return s;
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // grid construction + validation
    double[] g40 = makeGrid(40.0); // 380,420,...,780
    assert(g40.length == 11);
    assert(nearAbs(g40[0], 380.0, 1e-9));
    assert(nearAbs(g40[$ - 1], 780.0, 1e-9));
    assertThrown!Exception(makeGrid(0.0));
    assertThrown!Exception(makeGrid(-5.0));

    // Wien displacement: Planck B_lambda peak lambda*T = c2/x_root,
    // x_root solves 5(1-e^-x)=x -> 4.9651142317. At 5800 K peak ~ 500 nm.
    double[] g5 = makeGrid(5.0);
    double[] s5800 = spectrumBlackbody(g5, 5800.0);
    assert(s5800.length == g5.length);
    size_t bi = 0;
    double bv = -1.0;
    foreach (i, v; s5800) {
        assert(v > 0.0);
        if (v > bv) { bv = v; bi = i; }
    }
    double wienNm = 1.438776877e7 / (4.9651142317 * 5800.0); // ~499.6 nm
    assert(nearAbs(g5[bi], wienNm, 10.0)); // 5 nm grid + discrete argmax tolerance

    // Planck B_lambda is strictly increasing in T at every fixed wavelength:
    // hotter blackbody -> larger expm1 denominator inverse -> larger shape.
    double[] l40 = makeGrid(40.0);
    double[] s3200 = spectrumBlackbody(l40, 3200.0);
    double[] s6500 = spectrumBlackbody(l40, 6500.0);
    assert(s3200.length == l40.length && s6500.length == l40.length);
    foreach (i; 0 .. l40.length)
        assert(s6500[i] > s3200[i]);
}

void main() {
    double[] g = makeGrid(5.0);
    double[] s = spectrumBlackbody(g, 5800.0);
    size_t bi = 0;
    double bv = -1.0;
    foreach (i, v; s) if (v > bv) { bv = v; bi = i; }
    writeln("blackbody T=5800K grid peak ~", g[bi], " nm (Wien ~500 nm); spectral_blackbody D unittests OK");
}
