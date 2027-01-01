// flash_exposure.d -- NEW camera flash / guide-number exposure experiment in
// the D research style (not a line-by-line pwm.cpp port). Deterministic flash
// photography relationships: the guide number GN = f_number * subject distance
// (at the rated ISO), ISO scaling of GN, the aperture/distance triangle, and
// inverse-square irradiance falloff with its exposure-stop change. Complements
// camera_exposure.d (ambient EV / photon SNR) with the artificial-light case.
//
// Phobos-only (std.math/std.stdio). DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\flash_exposure.d -of=fe.exe && fe.exe
import std.math : sqrt, log;
import std.stdio : writeln;

enum double FE_LN2 = 0.693147180559945309417;

double log2x(double x) { return log(x) / FE_LN2; }

// Guide number at ISO 100 (metres): GN100 = aperture N * distance (m).
double guideNumber100(double apertureN, double distanceM) {
    return apertureN * distanceM;
}

// Guide number at an arbitrary ISO: GN_ISO = GN100 * sqrt(ISO/100).
double guideNumberForIso(double gn100, double iso) {
    return gn100 * sqrt(iso / 100.0);
}

// Required f-number for correct flash exposure: N = GN / distance.
double requiredAperture(double guideNumber, double distanceM) {
    return guideNumber / distanceM;
}

// Required subject distance for a given f-number: d = GN / N.
double requiredDistance(double guideNumber, double apertureN) {
    return guideNumber / apertureN;
}

// Required f-number directly from GN100, distance and ISO.
double requiredApertureIso(double gn100, double distanceM, double iso) {
    return guideNumberForIso(gn100, iso) / distanceM;
}

// Flash irradiance ratio at distance d2 relative to d1: I2/I1 = (d1/d2)^2
// (inverse-square law).
double flashIrradianceRatio(double d1, double d2) {
    double r = d1 / d2;
    return r * r;
}

// Exposure-stop change between two distances: log2(I2/I1) = 2 log2(d1/d2).
// Moving farther gives a negative value (less light).
double flashStopsChange(double d1, double d2) {
    return log2x(flashIrradianceRatio(d1, d2));
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // Classic GN 40 (m, ISO100) at 5 m -> f/8.
    assert(nearAbs(guideNumber100(8.0, 5.0), 40.0, 1e-12));
    assert(nearAbs(requiredAperture(40.0, 5.0), 8.0, 1e-12));
    assert(nearAbs(requiredDistance(40.0, 8.0), 5.0, 1e-12));

    // ISO scaling: ISO400 doubles GN vs ISO100; ISO800 gives sqrt(8).
    assert(nearAbs(guideNumberForIso(40.0, 400.0), 80.0, 1e-12));
    assert(nearAbs(guideNumberForIso(40.0, 800.0), 40.0 * sqrt(8.0), 1e-9));

    // Full triangle at ISO100 and ISO400 for a 5 m subject.
    assert(nearAbs(requiredApertureIso(40.0, 5.0, 100.0), 8.0, 1e-12));
    assert(nearAbs(requiredApertureIso(40.0, 5.0, 400.0), 16.0, 1e-12));

    // Aperture <-> distance round trip at fixed GN.
    double n = requiredAperture(52.0, 6.5);
    assert(nearAbs(requiredDistance(52.0, n), 6.5, 1e-9));

    // Doubling the distance halves the required f-number (open ~2 stops).
    double nNear = requiredAperture(40.0, 5.0);
    double nFar = requiredAperture(40.0, 10.0);
    assert(nearAbs(nFar, nNear / 2.0, 1e-12));

    // Inverse-square: double distance -> quarter light = -2 stops;
    // half distance -> 4x light = +2 stops; unchanged distance -> 0.
    assert(nearAbs(flashIrradianceRatio(5.0, 10.0), 0.25, 1e-12));
    assert(nearAbs(flashStopsChange(5.0, 10.0), -2.0, 1e-12));
    assert(nearAbs(flashIrradianceRatio(5.0, 2.5), 4.0, 1e-12));
    assert(nearAbs(flashStopsChange(5.0, 2.5), +2.0, 1e-12));
    assert(nearAbs(flashStopsChange(7.0, 7.0), 0.0, 1e-12));
}

void main() {
    writeln("GN40 @5m ISO100 -> f/", requiredApertureIso(40.0, 5.0, 100.0),
            " ; ISO400 -> f/", requiredApertureIso(40.0, 5.0, 400.0),
            " ; double distance stops=", flashStopsChange(5.0, 10.0));
    writeln("flash_exposure D unittests OK (GN/ISO/aperture/distance + inverse-square stops)");
}
