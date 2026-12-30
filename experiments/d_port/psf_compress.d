// psf_compress.d -- D2 port of the Issue #3 synthetic low-rank PSF bank
// compression research core: run_psf_compress_demo (pwm.cpp ~476-593) plus the
// psf_centroid_rel helper (~416-423) and the cyclic Jacobi eigensolver
// (~424-475, inlined from the verified jacobi_eigen.d so this file compiles
// standalone with one `dmd -unittest`; the d_port modules do not import each
// other). Phobos-only (std.math/std.stdio).
//
// Deterministic, no RNG, no measured HAIP/led-research data: a 15x15 rank-2
// mixture bank of a sharp (sigma 1.2) and wide (sigma 4.0) Gaussian, six
// halo fractions h={0,.05,.10,.20,.30,.40}. Gram M^T M (6x6) -> Jacobi
// eigenvectors V (right singular vectors); rank-r reconstruction is the
// projector V_r V_r^T. The D unittest mirrors the C++ psf_compress_ok gates
// (rank==2, rel_rms2<1e-8, rel_rms1>rel_rms2, flux/cent/neg rank2<1e-8,
// const_dev<1e-10, centroid helper, |ee_r2-ee_orig|<1e-6). The printf report
// (~595-609) is intentionally not ported. Verified subset, not a full pwm.cpp
// port. DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\psf_compress.d -of=psc.exe && psc.exe
import std.math : sqrt, abs, exp;
import std.stdio : writeln;

// ---- cyclic Jacobi symmetric eigendecomposition (verified jacobi_eigen.d) ----
void jacobiEigenSymmetric(double[][] Ain, out double[] eigOut, out double[][] vOut) {
    int n = cast(int)Ain.length;
    double[][] A = new double[][n];
    foreach (i; 0 .. n) A[i] = Ain[i].dup;
    double[][] V = new double[][n];
    foreach (i; 0 .. n) {
        V[i] = new double[n];
        foreach (ref v; V[i]) v = 0.0; // C++ vector(n,0.0): off-diagonal starts 0, not D NaN
        V[i][i] = 1.0;
    }
    enum int MAX_SWEEPS = 120;
    for (int sweep = 0; sweep < MAX_SWEEPS; ++sweep) {
        double off = 0.0;
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q)
                off += A[p][q] * A[p][q];
        if (off < 1e-28) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double apq = A[p][q];
                if (abs(apq) < 1e-15) continue;
                double app = A[p][p], aqq = A[q][q];
                double tau = (aqq - app) / (2.0 * apq);
                double t;
                if (tau >= 0.0) t = 1.0 / (tau + sqrt(1.0 + tau * tau));
                else            t = -1.0 / (-tau + sqrt(1.0 + tau * tau));
                double c = 1.0 / sqrt(1.0 + t * t);
                double s = t * c;
                for (int i = 0; i < n; ++i) if (i != p && i != q) {
                    double aip = A[i][p], aiq = A[i][q];
                    double nip = c * aip - s * aiq;
                    double niq = s * aip + c * aiq;
                    A[i][p] = nip; A[p][i] = nip;
                    A[i][q] = niq; A[q][i] = niq;
                }
                double app2 = c * c * app + s * s * aqq - 2.0 * c * s * apq;
                double aqq2 = s * s * app + c * c * aqq + 2.0 * c * s * apq;
                A[p][p] = app2; A[q][q] = aqq2;
                A[p][q] = 0.0; A[q][p] = 0.0;
                for (int k = 0; k < n; ++k) {
                    double vkp = V[k][p], vkq = V[k][q];
                    V[k][p] = c * vkp - s * vkq;
                    V[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    double[] diag = new double[n];
    int[] idx = new int[n];
    for (int i = 0; i < n; ++i) { diag[i] = A[i][i]; idx[i] = i; }
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            if (diag[idx[j]] > diag[idx[i]]) {
                int tmp = idx[i]; idx[i] = idx[j]; idx[j] = tmp;
            }
    double[] ev = new double[n];
    double[][] eV = new double[][n];
    foreach (k; 0 .. n) eV[k] = new double[n];
    for (int j = 0; j < n; ++j) {
        ev[j] = diag[idx[j]];
        for (int k = 0; k < n; ++k) eV[k][j] = V[k][idx[j]];
    }
    eigOut = ev;
    vOut = eV;
}

// Mass-weighted centroid of a T*T kernel relative to tile centre, in pixels.
void psfCentroidRel(const double[] k, int T, out double cx, out double cy) {
    int c = (T - 1) / 2;
    double s = 0.0, wx = 0.0, wy = 0.0;
    for (int y = 0; y < T; ++y) for (int x = 0; x < T; ++x) {
        double v = k[y * T + x];
        s += v;
        wx += cast(double)(x - c) * v;
        wy += cast(double)(y - c) * v;
    }
    cx = s > 1e-300 ? wx / s : 0.0;
    cy = s > 1e-300 ? wy / s : 0.0;
}

// Encircled energy within radius 2.5 px of centre (R^2 = 6.25).
double encircled(const double[] kern, int T, int cc) {
    double tot = 0.0, inside = 0.0;
    const double R2 = 2.5 * 2.5;
    for (int y = 0; y < T; ++y) for (int x = 0; x < T; ++x) {
        double v = kern[y * T + x];
        tot += v;
        double dx = x - cc, dy = y - cc;
        if (dx * dx + dy * dy <= R2) inside += v;
    }
    return tot > 1e-300 ? inside / tot : 0.0;
}

int clampInt(int v, int mm) {
    if (v < 0) return 0;
    if (v > mm - 1) return mm - 1;
    return v;
}

double[][] zerosMat(int n, int m) {
    double[][] A = new double[][n];
    foreach (i; 0 .. n) {
        A[i] = new double[m];
        foreach (ref v; A[i]) v = 0.0;
    }
    return A;
}

struct PsfCompressResultD {
    bool ok = false;
    int tile = 0, samples = 0, rank = 0;
    double[3] relRms = [0.0, 0.0, 0.0];
    double[3] fluxErr = [0.0, 0.0, 0.0];
    double[3] centErr = [0.0, 0.0, 0.0];
    double[3] negMass = [0.0, 0.0, 0.0];
    double eeOrig = 0.0, eeR1 = 0.0, eeR2 = 0.0, constDev = 0.0;
    bool centroidHelperOk = false;
    long memFull = 0, memRank2 = 0;
}

PsfCompressResultD runPsfCompress() {
    PsfCompressResultD R;
    enum int T = 15, N = T * T, m = 6, CC = (T - 1) / 2;
    R.tile = T; R.samples = m;

    // --- deterministic rank-2 mixture bank ---
    const double sigS = 1.2, sigH = 4.0;
    double[] gs = new double[N], gh = new double[N];
    double ss = 0.0, sh = 0.0;
    for (int y = 0; y < T; ++y) for (int x = 0; x < T; ++x) {
        int r2 = (x - CC) * (x - CC) + (y - CC) * (y - CC);
        double vs = exp(-cast(double)r2 / (2.0 * sigS * sigS));
        double vh = exp(-cast(double)r2 / (2.0 * sigH * sigH));
        gs[y * T + x] = vs; gh[y * T + x] = vh;
        ss += vs; sh += vh;
    }
    for (int i = 0; i < N; ++i) { gs[i] /= ss; gh[i] /= sh; }

    double[6] hh = [0.0, 0.05, 0.10, 0.20, 0.30, 0.40];
    double[][] M = zerosMat(N, m);
    for (int i = 0; i < N; ++i) for (int j = 0; j < m; ++j)
        M[i][j] = (1.0 - hh[j]) * gs[i] + hh[j] * gh[i];
    R.memFull = cast(long)N * m;

    // --- Gram G = M^T M (m x m) ---
    double[][] G = zerosMat(m, m);
    for (int p = 0; p < m; ++p) for (int q = 0; q < m; ++q) {
        double s = 0.0;
        for (int i = 0; i < N; ++i) s += M[i][p] * M[i][q];
        G[p][q] = s;
    }

    double[] eig;
    double[][] V;
    jacobiEigenSymmetric(G, eig, V);
    double eigmax = eig.length > 0 ? (eig[0] > 0.0 ? eig[0] : 0.0) : 0.0;
    int rank = 0;
    for (int j = 0; j < m; ++j) {
        double evj = eig[j] > 0.0 ? eig[j] : 0.0;
        if (evj > 1e-12 * eigmax) ++rank;
    }
    R.rank = rank;

    double normM2 = 0.0;
    for (int i = 0; i < N; ++i) for (int j = 0; j < m; ++j)
        normM2 += M[i][j] * M[i][j];

    double[] halo = new double[N];
    for (int i = 0; i < N; ++i) halo[i] = M[i][m - 1];
    R.eeOrig = encircled(halo, T, CC);

    // --- rank-r projector reconstruction and metrics for r=1,2,3 ---
    for (int ri = 0; ri < 3; ++ri) {
        int r = ri + 1;
        double[][] P = zerosMat(m, m); // Vr Vr^T projector
        for (int k = 0; k < m; ++k) for (int l = 0; l < m; ++l) {
            double s = 0.0;
            for (int j = 0; j < r; ++j) s += V[k][j] * V[l][j];
            P[k][l] = s;
        }
        double[][] Mr = zerosMat(N, m);
        for (int i = 0; i < N; ++i) for (int j = 0; j < m; ++j) {
            double v = 0.0;
            for (int k = 0; k < m; ++k) v += M[i][k] * P[k][j];
            Mr[i][j] = v;
        }
        double se = 0.0, flux = 0.0, centMax = 0.0, neg = 0.0;
        for (int j = 0; j < m; ++j) {
            double cs = 0.0, negj = 0.0;
            double[] col = new double[N];
            for (int i = 0; i < N; ++i) {
                double v = Mr[i][j];
                col[i] = v;
                cs += v;
                double diff = v - M[i][j];
                se += diff * diff;
                if (v < 0.0) negj += -v;
            }
            double fe = cs - 1.0;
            if (fe < 0.0) fe = -fe;
            if (fe > flux) flux = fe;
            if (negj > neg) neg = negj;
            double cx = 0.0, cy = 0.0;
            psfCentroidRel(col, T, cx, cy);
            double ax = cx < 0.0 ? -cx : cx;
            double ay = cy < 0.0 ? -cy : cy;
            double cm = ax > ay ? ax : ay;
            if (cm > centMax) centMax = cm;
            if (j == m - 1) {
                double ee = encircled(col, T, CC);
                if (ri == 0) R.eeR1 = ee;
                if (ri == 1) R.eeR2 = ee;
            }
        }
        double denom = normM2 > 1e-300 ? normM2 : 1e-300;
        R.relRms[ri] = sqrt(se / denom);
        R.fluxErr[ri] = flux;
        R.centErr[ri] = centMax;
        R.negMass[ri] = neg;
    }
    R.memRank2 = cast(long)N * 2 + cast(long)m * 2;

    // --- uniform-field flux: blend 4 PSFs (weights sum 1), constant 8x8 image ---
    {
        int[4] bidx = [1, 2, 3, 4];
        double[4] bw = [0.1, 0.2, 0.3, 0.4];
        double[] b = new double[N];
        foreach (ref v; b) v = 0.0;
        for (int q = 0; q < 4; ++q)
            for (int i = 0; i < N; ++i)
                b[i] += bw[q] * M[i][bidx[q]];
        enum int IH = 8, IW = 8;
        const double cval = 0.3;
        double[] img = new double[IH * IW];
        foreach (ref v; img) v = cval;
        double dev = 0.0;
        for (int oy = 0; oy < IH; ++oy) for (int ox = 0; ox < IW; ++ox) {
            double acc = 0.0;
            for (int ky = 0; ky < T; ++ky) for (int kx = 0; kx < T; ++kx) {
                int sy = clampInt(oy + ky - CC, IH);
                int sx = clampInt(ox + kx - CC, IW);
                acc += b[ky * T + kx] * img[sy * IW + sx];
            }
            double d = acc - cval;
            if (d < 0.0) d = -d;
            if (d > dev) dev = d;
        }
        R.constDev = dev;
    }

    // --- centroid helper positive control: delta at offset (-1,+2) ---
    {
        double[] dlt = new double[N];
        foreach (ref v; dlt) v = 0.0;
        int px = CC - 1, py = CC + 2;
        dlt[py * T + px] = 1.0;
        double hcx = 0.0, hcy = 0.0;
        psfCentroidRel(dlt, T, hcx, hcy);
        R.centroidHelperOk = abs(hcx + 1.0) < 1e-9 && abs(hcy - 2.0) < 1e-9;
    }

    R.ok = (rank == 2)
        && R.relRms[1] < 1e-8
        && R.relRms[0] > R.relRms[1]
        && R.fluxErr[1] < 1e-8
        && R.centErr[1] < 1e-8
        && R.negMass[1] < 1e-8
        && R.constDev < 1e-10
        && R.centroidHelperOk
        && abs(R.eeR2 - R.eeOrig) < 1e-6;
    return R;
}

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

unittest {
    PsfCompressResultD pc = runPsfCompress();
    assert(pc.rank == 2);
    assert(pc.relRms[1] < 1e-8);
    assert(pc.relRms[0] > pc.relRms[1]);
    assert(pc.fluxErr[1] < 1e-8);
    assert(pc.centErr[1] < 1e-8);
    assert(pc.negMass[1] < 1e-8);
    assert(pc.constDev < 1e-10);
    assert(pc.centroidHelperOk);
    assert(abs(pc.eeR2 - pc.eeOrig) < 1e-6);
    assert(pc.ok);
}

void main() {
    PsfCompressResultD pc = runPsfCompress();
    writeln("psf_compress D: rank=", pc.rank,
            " relrms1/2/3=", pc.relRms[0], "/", pc.relRms[1], "/", pc.relRms[2],
            " constdev=", pc.constDev, " eeOrig=", pc.eeOrig, " eeR2=", pc.eeR2,
            " helper=", pc.centroidHelperOk, " ok=", pc.ok);
    writeln("psf_compress D unittests OK (Issue #3 synthetic rank-2 bank + Jacobi rank-r compression gates)");
}
