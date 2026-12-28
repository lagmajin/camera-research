// coc_bridge.d -- tiny D2 port of the thin-lens CoC image-distance and the
// CoC(mm) <-> defocus-disk radius(px) helpers from
// experiments/pwm_rolling_shutter/pwm.cpp (coc_image_mm / coc_mm_to_defocus_radius_px).
//
// This is a bounded, verified subset -- NOT a full pwm.cpp port. The C++ uses
// std::vector/std::array/templates/lambdas/overloading/mt19937 which are not
// extern(C++) ABI-compatible with D; a full port is a separate manual effort or
// an extern(C) wrapper. See d_port/README.md.
//
// Build/run (Windows, DMD64 v2.114.0):
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe <repo>\experiments\d_port\coc_bridge.d -of=coc_bridge.exe && coc_bridge.exe
import std.math : abs;
import std.stdio : writeln;

// Geometric image-plane CoC diameter (mm) for an object at u focused at s.
// A=f/N entrance pupil; image distances vs=fs/(s-f), vu=fu/(u-f); similar triangles.
double cocImageMm(double f, double N, double s, double u) {
    if (!(f > 0.0 && N > 0.0 && s > f && u > f)) return 0.0;
    double vs = f*s/(s-f);
    double vu = f*u/(u-f);
    return (f/N) * abs(vs-vu)/vu;
}

// CoC diameter (mm) <-> uniform defocus-disk kernel radius (sensor px), via pixel pitch (um).
// disk radius = (CoC_diameter/2) / pixel_pitch_mm = coc_um / (2 pitch_um).
double cocMmToDefocusRadiusPx(double cocMm, double pitchUm) {
    return pitchUm > 0.0 ? cocMm*1000.0/(2.0*pitchUm) : 0.0;
}
double defocusRadiusPxToCocMm(double radiusPx, double pitchUm) {
    return radiusPx*2.0*pitchUm/1000.0;
}

void main() {
    // Same scenario/numbers as the C++ bridge_ok / dof report: 50mm f/2.8, focus 5m, object 20m.
    double coc = cocImageMm(50.0, 2.8, 5000.0, 20000.0); // ~0.1353 mm
    double r5  = cocMmToDefocusRadiusPx(coc, 5.0);       // ~13.53 px at 5um pitch
    double anc = cocMmToDefocusRadiusPx(0.030, 5.0);     // 30um CoC / 5um -> diameter 6px -> r=3
    double rt  = defocusRadiusPxToCocMm(cocMmToDefocusRadiusPx(coc, 5.0), 5.0);

    writeln("coc=", coc, " r5um=", r5, " anchor30um/5um=", anc, " roundtrip_coc=", rt);

    assert(abs(anc-3.0) < 1e-9);
    assert(abs(r5-13.53) < 0.05);
    assert(abs(rt-coc) < 1e-9);
    writeln("D coc_bridge OK");
}
