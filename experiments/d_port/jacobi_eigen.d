// jacobi_eigen.d -- D2 port of the cyclic Jacobi symmetric eigen-decomposition
// from pwm.cpp (jacobi_eigen_symmetric ~424-475). This is the deterministic,
// no-RNG, no-LAPACK numerical core behind the Issue #3 low-rank PSF/SVD
// compression research (the Gram G=M^T M is 6x6; eigenvalues = sigma^2 and V are
// the right singular vectors). The synthetic PSF bank / Gram build / rank
// compression / metrics / report (run_psf_compress_demo ~476-609) are a separate,
// larger unit and are NOT ported here.
//
// std::vector<std::vector<double>> -> D jagged double[][]. The C++ A matrix is
// passed by value (mutable working copy); the D port deep-dups the input so the
// caller's matrix is likewise not mutated. On return eigOut[j] are eigenvalues
// sorted descending and vOut[k][j] is component k of the matching orthonormal
// eigenvector j (eigenvectors as columns). Phobos-only (std.math/std.stdio).
// Verified with DMD64 v2.114.0:
//   cd /d %TEMP% && C:\D\dmd2\windows\bin64\dmd.exe -unittest ^
//     W:\Sim\camera-research\experiments\d_port\jacobi_eigen.d -of=je.exe && je.exe
import std.math : sqrt, abs;
import std.stdio : writeln;

void jacobiEigenSymmetric(double[][] Ain, out double[] eigOut, out double[][] vOut) {
    int n = cast(int)Ain.length;
    double[][] A = new double[][n];
    foreach (i; 0 .. n) A[i] = Ain[i].dup; // value-param working copy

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
                A[p][p] = app2;
                A[q][q] = aqq2;
                A[p][q] = 0.0;
                A[q][p] = 0.0;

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

    // Descending selection sort of idx by diag (n tiny; mirrors std::sort desc).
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

bool nearAbs(double a, double b, double tol) {
    double d = a - b;
    if (d < 0.0) d = -d;
    return d <= tol;
}

// Independent linear-algebra invariants for a symmetric matrix:
// eigen-equation A v_j = eig_j v_j, orthonormal eigenvectors V^T V = I, and
// reconstruction A = V diag(eig) V^T.
void checkEigenInvariants(double[][] M, double[] eig, double[][] V, double tol) {
    int n = cast(int)M.length;
    for (int j = 0; j < n; ++j) {
        // A v_j = eig_j v_j
        for (int i = 0; i < n; ++i) {
            double av = 0.0;
            for (int k = 0; k < n; ++k) av += M[i][k] * V[k][j];
            assert(nearAbs(av, eig[j] * V[i][j], tol));
        }
        // V^T V = I (column j vs every column i)
        for (int i = 0; i < n; ++i) {
            double dot = 0.0;
            for (int k = 0; k < n; ++k) dot += V[k][i] * V[k][j];
            assert(nearAbs(dot, i == j ? 1.0 : 0.0, tol));
        }
    }
    // A = V diag(eig) V^T
    for (int i = 0; i < n; ++i) {
        for (int jj = 0; jj < n; ++jj) {
            double recon = 0.0;
            for (int k = 0; k < n; ++k)
                recon += V[i][k] * eig[k] * V[jj][k];
            assert(nearAbs(recon, M[i][jj], tol));
        }
    }
}

unittest {
    // Already-diagonal 3x3: eigenvalues are the diagonal, descending [3,2,1].
    double[][] M1 = [ [3.0, 0.0, 0.0],
                      [0.0, 1.0, 0.0],
                      [0.0, 0.0, 2.0] ];
    double[] e1; double[][] V1;
    jacobiEigenSymmetric(M1, e1, V1);
    assert(e1.length == 3);
    assert(nearAbs(e1[0], 3.0, 1e-9) && nearAbs(e1[1], 2.0, 1e-9) && nearAbs(e1[2], 1.0, 1e-9));
    // Input not mutated (deep copy) and still the original diagonal.
    assert(nearAbs(M1[0][0], 3.0, 1e-15) && nearAbs(M1[1][1], 1.0, 1e-15) && nearAbs(M1[2][2], 2.0, 1e-15));

    // Known 2x2 symmetric [[2,1],[1,2]] -> eigenvalues 3 and 1.
    double[][] M2 = [ [2.0, 1.0],
                      [1.0, 2.0] ];
    double[] e2; double[][] V2;
    jacobiEigenSymmetric(M2, e2, V2);
    assert(e2.length == 2);
    assert(nearAbs(e2[0], 3.0, 1e-9) && nearAbs(e2[1], 1.0, 1e-9));
    checkEigenInvariants(M2, e2, V2, 1e-8);

    // General fixed symmetric 3x3 (no RNG): Jacobi converges; invariants hold.
    double[][] M3 = [ [4.0, 1.0, 2.0],
                      [1.0, 3.0, 0.0],
                      [2.0, 0.0, 5.0] ];
    double[] e3; double[][] V3;
    jacobiEigenSymmetric(M3, e3, V3);
    assert(e3.length == 3);
    // Descending order and positive trace consistency (sum eig == trace 12).
    assert(e3[0] >= e3[1] && e3[1] >= e3[2]);
    double tr = e3[0] + e3[1] + e3[2];
    assert(nearAbs(tr, 12.0, 1e-8));
    checkEigenInvariants(M3, e3, V3, 1e-7);
}

void main() {
    writeln("jacobi_eigen D unittests OK (cyclic Jacobi symmetric eigendecomp: diag/2x2/3x3, Av=lv, V^TV=I, A=VL V^T)");
}
