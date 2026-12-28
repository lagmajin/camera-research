// optics_math.d -- D2 port of a small, pure optics-math subset of
// experiments/pwm_rolling_shutter/pwm.cpp (thin-lens CoC, CoC<->defocus-disk
// radius bridge, depth-of-field limits, and the uniform geometric defocus
// disk PSF normalization). Companion to coc_bridge.d; NOT a full pwm.cpp port.
//
// No C++ std::vector/std::array/templates/lambdas/mt19937 are used, so this is
// plain from-scratch D (Phobos only). Verified with DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\optics_math.d -of=optics_math.exe ^
//     && optics_math.exe
// Expected: "optics_math D unittests OK" (runtime asserts run before main).
import std.math : abs;
import std.stdio : writeln;

// ---- thin-lens / circle of confusion (mirrors coc_image_mm in pwm.cpp) ----
double cocImageMm(double f, double N, double s, double u) {
    if (!(f > 0.0 && N > 0.0 && s > f && u > f)) return 0.0;
    double vs = f * s / (s - f);
    double vu = f * u / (u - f);
    return (f / N) * abs(vs - vu) / vu;
}

// CoC diameter (mm) <-> uniform defocus-disk kernel radius (sensor px),
// via pixel pitch (um). disk radius = (CoC_diameter/2)/pixel_pitch_mm.
double cocMmToDefocusRadiusPx(double cocMm, double pitchUm) {
    return pitchUm > 0.0 ? cocMm * 1000.0 / (2.0 * pitchUm) : 0.0;
}
double defocusRadiusPxToCocMm(double radiusPx, double pitchUm) {
    return radiusPx * 2.0 * pitchUm / 1000.0;
}

// ---- depth of field / hyperfocal limits (mirrors dof_limits in pwm.cpp) ----
struct DoFLimits { double H, DN, DF, dof; bool farInf; }

DoFLimits dofLimits(double f, double N, double c, double s) {
    DoFLimits L;
    L.H = f * f / (N * c) + f;
    double dn = L.H + s - 2.0 * f;
    L.DN = dn > 0.0 ? s * (L.H - f) / dn : 0.0;
    if (s >= L.H) {
        L.farInf = true;
        L.DF = double.infinity;
        L.dof = double.infinity;
    } else {
        double d = L.H - s;
        L.DF = d > 0.0 ? s * (L.H - f) / d : double.infinity;
        L.dof = L.DF - L.DN;
    }
    return L;
}

// ---- uniform geometric defocus disk (mirrors defocus_disk_blur mask/cnt) ----
// Writes a (2R+1)^2 flat kernel: 1/cnt on in-disk offsets (dx^2+dy^2 <= R^2),
// 0 elsewhere; cnt is the number of in-disk taps. Returns cnt, or -1 if the
// caller buffer is too small. Edge-replicate sampling is an image-path concern
// and is intentionally not part of this pure normalization helper.
int diskKernel(double* dst, int maxN, int R) {
    int KW = 2 * R + 1;
    int n = KW * KW;
    if (n > maxN) return -1;
    int cnt = 0;
    for (int dy = -R; dy <= R; ++dy)
        for (int dx = -R; dx <= R; ++dx)
            if (dx * dx + dy * dy <= R * R + 1e-9) ++cnt;
    int kk = 0;
    for (int dy = -R; dy <= R; ++dy) {
        for (int dx = -R; dx <= R; ++dx) {
            bool inside = dx * dx + dy * dy <= R * R + 1e-9; // D reserves `in`/`out`
            dst[kk++] = inside ? 1.0 / cnt : 0.0;
        }
    }
    return cnt;
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    // CoC / defocus bridge, same scenario and measured values as C++ bridge_ok.
    double coc = cocImageMm(50.0, 2.8, 5000.0, 20000.0);
    assert(nearAbs(coc, 0.135281, 1e-4));
    assert(nearAbs(cocMmToDefocusRadiusPx(coc, 5.0), 13.53, 0.02));
    assert(nearAbs(cocMmToDefocusRadiusPx(0.030, 5.0), 3.0, 1e-9)); // 30um/5um -> r=3px
    assert(nearAbs(defocusRadiusPxToCocMm(cocMmToDefocusRadiusPx(coc, 5.0), 5.0), coc, 1e-9));

    // DoF limits vs the C++ --dof-report (50mm f/2.8, c=0.03mm, focus 5m).
    DoFLimits L = dofLimits(50.0, 2.8, 0.03, 5000.0);
    assert(!L.farInf);
    assert(nearAbs(L.H,  29812.0, 1.0));
    assert(nearAbs(L.DN,  4287.0, 1.0));
    assert(nearAbs(L.DF,  5998.0, 1.0));

    // Defocus disk PSF normalization: R=2 -> 13 in-disk taps, weights 1/13, sum 1.
    double[25] w;
    w[] = 0.0;
    int cnt = diskKernel(w.ptr, 25, 2);
    assert(cnt == 13);
    double sum = 0.0; int nz = 0;
    foreach (x; w) { sum += x; if (x > 1e-12) ++nz; }
    assert(nz == 13);
    assert(nearAbs(sum, 1.0, 1e-12));
    foreach (x; w) if (x > 1e-12) assert(nearAbs(x, 1.0 / 13.0, 1e-12));
}

void main() {
    writeln("optics_math D unittests OK");
}
