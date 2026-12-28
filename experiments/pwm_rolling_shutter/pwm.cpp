#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <complex>
#include <cstdint>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include "../common/spectral_qe.hpp"

// Time is in seconds. The signal is periodic and begins high at phase zero.
struct PWM {
    double frequency, duty, phase;
    double prefix(double t) const {
        double x = t * frequency + phase;
        double cycle = std::floor(x);
        return (cycle * duty + std::min(x - cycle, duty)) / frequency;
    }
    double mean(double start, double exposure) const {
        return (prefix(start + exposure) - prefix(start)) / exposure;
    }
    double sampled(double start, double exposure, int n) const {
        double sum = 0;
        for (int i = 0; i < n; ++i) {
            double x = (start + (i + 0.5) * exposure / n) * frequency + phase;
            sum += x - std::floor(x) < duty;
        }
        return sum / n;
    }
    // Periodic steady-state first-order decay, normalized to unit DC gain.
    double filtered_prefix(double t, double tau) const {
        double x = t * frequency + phase;
        double cycles = std::floor(x), u = (x - cycles) / frequency;
        double period = 1 / frequency, on = duty * period, off = period - on;
        double a = std::exp(-on / tau), b = std::exp(-off / tau);
        double denom = -std::expm1(-period / tau);
        double y0 = b * (-std::expm1(-on / tau)) / denom;
        double yon = 1 + (y0 - 1) * a;
        double integral;
        if (u <= on) integral = u + (y0 - 1) * tau * (-std::expm1(-u / tau));
        else integral = on + (y0 - 1) * tau * (-std::expm1(-on / tau)) + yon * tau * (-std::expm1(-(u - on) / tau));
        return cycles * on + integral;
    }
    double filtered_mean(double start, double exposure, double tau) const {
        return (filtered_prefix(start + exposure, tau) - filtered_prefix(start, tau)) / exposure;
    }
};
// Row-domain spectrum: the exposure-mean waveform is periodic in time with the PWM
// period; sampling it once per row (interval row_dt) aliases f to cycles/row in [0, 1/2].
double alias_cycles_per_row(double f, double row_dt) {
    double nu = f * row_dt;              // cycles per row before folding
    nu -= std::floor(nu);
    return nu > 0.5 ? 1.0 - nu : nu;     // fold about Nyquist (0.5 cycles/row)
}
std::vector<double> row_signal(const PWM& p, double tau, double frame, double row_dt, double exposure, int n) {
    std::vector<double> v(n);
    for(int i=0;i<n;++i){
        double t=frame+i*row_dt;
        v[i]= tau>0 ? p.filtered_mean(t,exposure,tau) : p.mean(t,exposure);
    }
    return v;
}
// Iterative radix-2 FFT (n must be a power of two), offline analysis only.
std::vector<std::complex<double>> fft(std::vector<std::complex<double>> a) {
    int n=(int)a.size();
    for(int i=1,j=0;i<n;++i){
        int bit=n>>1;
        for(; j&bit; bit>>=1) j^=bit;
        j^=bit;
        if(i<j) std::swap(a[i],a[j]);
    }
    const double pi=std::acos(-1.0);
    for(int len=2;len<=n;len<<=1){
        double ang=-2*pi/len;
        std::complex<double> wlen(std::cos(ang),std::sin(ang));
        for(int i=0;i<n;i+=len){
            std::complex<double> w(1,0);
            for(int j=0;j<len/2;++j){
                auto u=a[i+j], v=a[i+j+len/2]*w;
                a[i+j]=u+v; a[i+j+len/2]=u-v; w*=wlen;
            }
        }
    }
    return a;
}
// RGGB Bayer mosaic: 0=R, 1=G, 2=B.
int bayer_channel(int x, int y) {
    if ((y&1)==0) return (x&1)==0 ? 0 : 1;
    return (x&1)==0 ? 1 : 2;
}
// Bilinear demosaic of an RGGB mosaic (DN domain). Borders replicate the edge sample.
template<typename T>
std::vector<std::array<double,3>> demosaic_bilinear(const std::vector<T>& m, int w, int h) {
    auto at=[&](int x,int y)->double{
        x=std::min(std::max(x,0),w-1); y=std::min(std::max(y,0),h-1);
        return m[(size_t)y*w+x];
    };
    std::vector<std::array<double,3>> rgb((size_t)w*h);
    for(int y=0;y<h;++y) for(int x=0;x<w;++x){
        int ch=bayer_channel(x,y);
        double horiz=0.5*(at(x-1,y)+at(x+1,y));
        double vert=0.5*(at(x,y-1)+at(x,y+1));
        double diag=0.25*(at(x-1,y-1)+at(x+1,y-1)+at(x-1,y+1)+at(x+1,y+1));
        double v=at(x,y), g;
        if (ch==0)      g=0.5*(horiz+vert);                    // R site: G neighbours cross, B diagonal
        else if (ch==2) g=0.5*(horiz+vert);                    // B site: same geometry
        else            g=v;                                   // G site: sampled
        double r = ch==0 ? v : (ch==2 ? diag : (((y&1)==0) ? horiz : vert));
        double b = ch==2 ? v : (ch==0 ? diag : (((y&1)==0) ? vert : horiz));
        rgb[(size_t)y*w+x]={r,g,b};
    }
    return rgb;
}
// Gray-world auto gains: scale each channel mean to the common mean of the three means.
std::array<double,3> wb_auto_gains(const std::vector<std::array<double,3>>& rgb) {
    std::array<double,3> mean{0,0,0};
    for(auto& p:rgb) for(int c=0;c<3;++c) mean[c]+=p[c];
    for(int c=0;c<3;++c) mean[c]/=(double)rgb.size();
    double target=(mean[0]+mean[1]+mean[2])/3.0;
    std::array<double,3> gains{1,1,1};
    for(int c=0;c<3;++c) if(mean[c]>0) gains[c]=target/mean[c];
    return gains;
}
// Colour-patch test chart: 3x2 patches, patch 0 is neutral. Reflectances are
// per-channel multipliers on the illuminant channel electrons (synthetic scene).
const double kPatchRefl[6][3] = {{1,1,1},{1,0.2,0.15},{0.2,1,0.25},{0.15,0.25,1},{1,0.9,0.2},{1,0.2,1}};
int patch_index(int x,int y,int w,int h){
    int col=std::min(2,(int)((long long)x*3/w)), row=std::min(1,(int)((long long)y*2/h));
    return row*3+col;
}
struct WbFailure {
    std::array<double,3> gains_gw, gains_ideal, gains_sog, gains_ge, gains_ge_opt;
    std::array<double,3> neutral_after_gw, neutral_after_sog, neutral_after_ge, neutral_after_ge_opt;
    double spread_pct, spread_sog_pct, spread_ge_pct, spread_ge_opt_pct;
};
// Forward declarations (defined below evaluate_wb_methods).
std::array<double,3> gains_from_estimate(const std::array<double,3>& est);
std::array<double,3> shades_estimate(const std::vector<std::array<double,3>>& rgb, double p=4.0);
std::array<double,3> grayedge_estimate(const std::vector<std::array<double,3>>& rgb, int w, int h);
double spread_pct_of(const std::array<double,3>& v);
// Electron-domain scene simulation: optical RGB -> CFA mosaic -> demosaic ->
// gray-world / shades-of-gray / gray-edge, then compare the residual spread of the
// neutral patches against the ideal (neutral-patch) gains. `full` keeps the pre-CFA
// optical RGB as an oracle so Gray-Edge can also be measured without the CFA/demosaic path.
WbFailure evaluate_wb_methods(const std::array<double,3>& eps_c, double exposure, int w, int h, bool colored) {
    std::vector<double> mos((size_t)w*h);
    std::vector<std::array<double,3>> full((size_t)w*h);
    for(int y=0;y<h;++y) for(int x=0;x<w;++x){
        int pi=patch_index(x,y,w,h);
        int ch=bayer_channel(x,y);
        for(int c=0;c<3;++c){
            double rc = colored ? kPatchRefl[pi][c] : 1.0;
            full[(size_t)y*w+x][c]=eps_c[c]*exposure*rc;
        }
        mos[(size_t)y*w+x]=full[(size_t)y*w+x][ch]; // CFA samples the one channel at this site
    }
    auto rgb=demosaic_bilinear(mos,w,h);
    std::vector<std::array<double,3>> all_in, neu_in;
    for(int y=2;y<h-2;++y) for(int x=2;x<w-2;++x){
        all_in.push_back(rgb[(size_t)y*w+x]);
        if (patch_index(x,y,w,h)==0) neu_in.push_back(rgb[(size_t)y*w+x]);
    }
    // Neutral-patch means (the ideal target after any method's gains should match these).
    std::array<double,3> neu_mean{0,0,0};
    for(auto& p:neu_in) for(int c=0;c<3;++c) neu_mean[c]+=p[c];
    for(int c=0;c<3;++c) neu_mean[c]/=(double)neu_in.size();
    WbFailure out;
    out.gains_gw=wb_auto_gains(all_in);
    out.gains_ideal=wb_auto_gains(neu_in);
    out.gains_sog=gains_from_estimate(shades_estimate(all_in));
    out.gains_ge=gains_from_estimate(grayedge_estimate(rgb,w,h));
    // Oracle Gray-Edge on the pre-CFA optical RGB: no CFA subsampling and no bilinear
    // demosaic gradient transfer. The gap vs gains_ge isolates the measurement-path
    // (RGGB CFA + demosaic) contribution to naive demosaiced-CFA Gray-Edge's error; the
    // optical estimate still fails when the scene's own edges are not achromatic-average.
    out.gains_ge_opt=gains_from_estimate(grayedge_estimate(full,w,h));
    auto neutral_after=[&](const std::array<double,3>& g){ std::array<double,3> r; for(int c=0;c<3;++c) r[c]=neu_mean[c]*g[c]; return r; };
    out.neutral_after_gw=neutral_after(out.gains_gw);
    out.neutral_after_sog=neutral_after(out.gains_sog);
    out.neutral_after_ge=neutral_after(out.gains_ge);
    out.neutral_after_ge_opt=neutral_after(out.gains_ge_opt);
    out.spread_pct = spread_pct_of(out.neutral_after_gw);
    out.spread_sog_pct = spread_pct_of(out.neutral_after_sog);
    out.spread_ge_pct = spread_pct_of(out.neutral_after_ge);
    out.spread_ge_opt_pct = spread_pct_of(out.neutral_after_ge_opt);
    return out;
}
// Illuminant estimators -> gains. gains_from_estimate normalises so the three
// channel estimates land on their common mean; a degenerate (all-zero) estimate
// falls back to unit gains.
std::array<double,3> gains_from_estimate(const std::array<double,3>& est) {
    double target=(est[0]+est[1]+est[2])/3.0;
    std::array<double,3> g{1,1,1};
    if (!(target>0)) return g;
    for(int c=0;c<3;++c) if(est[c]>0) g[c]=target/est[c];
    return g;
}
std::array<double,3> shades_estimate(const std::vector<std::array<double,3>>& rgb, double p) {
    std::array<double,3> acc{0,0,0};
    for(auto& px:rgb) for(int c=0;c<3;++c) acc[c]+=std::pow(std::abs(px[c]),p);
    for(int c=0;c<3;++c) acc[c]=std::pow(acc[c]/(double)rgb.size(),1.0/p);
    return acc;
}
std::array<double,3> grayedge_estimate(const std::vector<std::array<double,3>>& rgb, int w, int h) {
    // First-order Gray-Edge (Minkowski p=1): per-channel illuminant estimate is the
    // mean absolute adjacent-pixel difference (right + lower neighbours), interior
    // only (2 px margin). A textureless image yields a zero gradient and hence a zero
    // estimate; gains_from_estimate then falls back to unit gains (no white balance).
    std::array<double,3> acc{0,0,0};
    long long cnt=0;
    for(int y=2;y<h-2;++y) for(int x=2;x<w-2;++x){
        auto& o=rgb[(size_t)y*w+x];
        for(int c=0;c<3;++c){
            acc[c]+=std::abs(o[c]-rgb[(size_t)y*w+x+1][c]);
            acc[c]+=std::abs(o[c]-rgb[(size_t)(y+1)*w+x][c]);
        }
        cnt+=2;
    }
    std::array<double,3> est{0,0,0};
    if(cnt>0) for(int c=0;c<3;++c) est[c]=acc[c]/(double)cnt;
    return est;
}
void apply_wb(std::vector<std::array<double,3>>& rgb, const std::array<double,3>& gains, double max_dn) {
    for(auto& p:rgb) for(int c=0;c<3;++c) p[c]=std::min(std::max(p[c]*gains[c],0.0),max_dn);
}
double spread_pct_of(const std::array<double,3>& v) {
    double mx=*std::max_element(v.begin(),v.end()), mn=*std::min_element(v.begin(),v.end());
    double mean=(v[0]+v[1]+v[2])/3.0;
    return mean>0 ? 100.0*(mx-mn)/mean : 0.0;
}
// ---- Optical system: linear-light lens PSF (diffraction / defocus) in the sensor plane ----
// Representative Bayer-center wavelengths (nm); a panchromatic/mono sensor uses 550 nm or
// the monochromatic illuminant wavelength. Full spectral PSF integration is not modelled.
double bayer_lambda_nm(int ch) { static const double L[3]={630.0,550.0,470.0}; return L[ch]; }
// Gaussian width (um) matched to the Airy diffraction core: the Airy intensity FWHM radius is
// ~0.519 lambda N and a Gaussian's FWHM radius is 1.177 sigma, so sigma ~= 0.44 lambda N.
// Diffraction-limited circular aperture; aberrations, defocus and vignetting not included.
double diffraction_sigma_um(double lambda_nm, double f_number) {
    return 0.44 * (lambda_nm*1e-3) * f_number; // nm -> um
}
std::vector<double> gaussian_kernel_1d(double sigma_px) {
    int rad=std::max(1,(int)std::ceil(3.0*sigma_px));
    std::vector<double> k(2*rad+1);
    double s2=2.0*sigma_px*sigma_px, sum=0.0;
    for(int i=-rad;i<=rad;++i){ double v=std::exp(-(double)(i*i)/s2); k[i+rad]=v; sum+=v; }
    for(double& v:k) v/=sum; // normalised: convolution of a uniform field is unchanged
    return k;
}
// Separable edge-replicate convolution of one plane (in place via swap). sigma<=0 is identity.
void blur_plane(std::vector<double>& a, int w, int h, double sigma_px) {
    if (sigma_px<=0.0 || a.empty()) return;
    std::vector<double> k=gaussian_kernel_1d(sigma_px);
    int rad=(int)k.size()/2;
    std::vector<double> tmp(a.size()), out(a.size());
    auto at=[&](const std::vector<double>& src,int x,int y)->double{
        x=std::min(std::max(x,0),w-1); y=std::min(std::max(y,0),h-1);
        return src[(size_t)y*w+x];
    };
    for(int y=0;y<h;++y) for(int x=0;x<w;++x){
        double acc=0.0; for(int j=-rad;j<=rad;++j) acc+=k[j+rad]*at(a,x+j,y);
        tmp[(size_t)y*w+x]=acc;
    }
    for(int y=0;y<h;++y) for(int x=0;x<w;++x){
        double acc=0.0; for(int j=-rad;j<=rad;++j) acc+=k[j+rad]*at(tmp,x,y+j);
        out[(size_t)y*w+x]=acc;
    }
    a.swap(out);
}
// Per-channel pre-CFA blur of an RGB optical buffer, each plane with its own sigma (pixels).
void blur_rgb_optical(std::vector<std::array<double,3>>& rgb, int w, int h, const double sigma_px[3]) {
    for(int c=0;c<3;++c){
        std::vector<double> plane(rgb.size());
        for(size_t i=0;i<rgb.size();++i) plane[i]=rgb[i][c];
        blur_plane(plane,w,h,sigma_px[c]);
        for(size_t i=0;i<rgb.size();++i) rgb[i][c]=plane[i];
    }
}
// Lateral chromatic aberration: wavelength-dependent radial magnification about the image
// centre. First-order research proxy with R magnified by (1+ca) and B by (1-ca) relative to
// G=1, giving opposite R/B fringes off-axis; real lens signs and ratios are prescription
// dependent. Bilinear edge-replicate resampling is a linear spatial operator, so like the PSF
// it commutes with the spatially-uniform temporal PWM integration. ca=0 is identity.
void warp_radial_scale_plane(const std::vector<double>& src, std::vector<double>& dst,
                             int w, int h, double s) {
    dst.assign(src.size(), 0.0);
    double cx=(w-1)*0.5, cy=(h-1)*0.5;
    auto sample=[&](double fx,double fy)->double{
        int x0=(int)std::floor(fx), y0=(int)std::floor(fy);
        double tx=fx-x0, ty=fy-y0;
        auto cl=[&](int v,int m){ return std::min(std::max(v,0),m-1); };
        int xa=cl(x0,w), xb=cl(x0+1,w), ya=cl(y0,h), yb=cl(y0+1,h);
        double v00=src[(size_t)ya*w+xa], v10=src[(size_t)ya*w+xb];
        double v01=src[(size_t)yb*w+xa], v11=src[(size_t)yb*w+xb];
        return (v00*(1.0-tx)+v10*tx)*(1.0-ty) + (v01*(1.0-tx)+v11*tx)*ty;
    };
    for(int y=0;y<h;++y) for(int x=0;x<w;++x){
        double dx=(double)x-cx, dy=(double)y-cy;
        // Sensor coordinate r' = s*r, so render output r' by sampling the ideal image at r=r'/s.
        double sx=cx+dx/s, sy=cy+dy/s;
        dst[(size_t)y*w+x]=sample(sx,sy);
    }
}
void apply_chromatic_aberration(std::vector<std::array<double,3>>& rgb, int w, int h, double ca) {
    if (ca==0.0) return;
    double s[3]={1.0+ca, 1.0, 1.0-ca}; // R,G,B radial magnification (symmetric first-order proxy)
    std::vector<std::array<double,3>> out(rgb.size());
    for(int c=0;c<3;++c){
        std::vector<double> src(rgb.size()), dst;
        for(size_t i=0;i<rgb.size();++i) src[i]=rgb[i][c];
        warp_radial_scale_plane(src,dst,w,h,s[c]);
        for(size_t i=0;i<rgb.size();++i) out[i][c]=dst[i];
    }
    rgb.swap(out);
}
// Geometric radial lens distortion (Issue #7/#10), achromatic pre-CFA remap.
// First-order Brown-Conrady-style radial field via backward sampling. For output radius rd,
// rn=rd/r_corner and inverse radial magnification scale=1+k1 rn^2; the ideal source radius is
// r_u=rd/scale, sampled with the same bilinear edge-replicate resampler as CA. k1>0 displaces
// off-axis content outward, k1<0 inward. Barrel/pincushion sign-to-name is mapping/convention
// dependent (sources disagree on the k1 sign); this is a research proxy, not a calibrated lens
// prescription. First-order Brown-Conrady decentering/tangential terms p1,p2 are included
// (Issue #7 decentration/tilt proxy); k1=0 and p1=p2=0 is identity (skip).
void warp_distortion_plane(const std::vector<double>& src, std::vector<double>& dst,
                           int w, int h, double k1, double p1=0.0, double p2=0.0) {
    dst.assign(src.size(), 0.0);
    double cx=(w-1)*0.5, cy=(h-1)*0.5;
    double r_corner=std::sqrt(cx*cx+cy*cy);
    auto sample=[&](double fx,double fy)->double{
        int x0=(int)std::floor(fx), y0=(int)std::floor(fy);
        double tx=fx-x0, ty=fy-y0;
        auto cl=[&](int v,int m){ return std::min(std::max(v,0),m-1); };
        int xa=cl(x0,w), xb=cl(x0+1,w), ya=cl(y0,h), yb=cl(y0+1,h);
        double v00=src[(size_t)ya*w+xa], v10=src[(size_t)ya*w+xb];
        double v01=src[(size_t)yb*w+xa], v11=src[(size_t)yb*w+xb];
        return (v00*(1.0-tx)+v10*tx)*(1.0-ty) + (v01*(1.0-tx)+v11*tx)*ty;
    };
    for(int y=0;y<h;++y) for(int x=0;x<w;++x){
        double dx=(double)x-cx, dy=(double)y-cy;
        double rd=std::sqrt(dx*dx+dy*dy);
        double rn = r_corner>0.0 ? rd/r_corner : 0.0;
        double scale=1.0+k1*rn*rn;
        if(scale<=1e-6) scale=1e-6; // keep inverse map finite for large |k1| (out of valid range)
        double inv=1.0/scale;
        double xu=dx*inv, yu=dy*inv; // first-order inverse radial ideal offset (pixels)
        // Brown-Conrady decentering/tangential terms (p1,p2), first-order inverse evaluated at
        // the output normalized radius (half-diagonal); mapped back to pixels via r_corner.
        double xn=dx/r_corner, yn=dy/r_corner, r2=rn*rn;
        double txn=2.0*p1*xn*yn + p2*(r2+2.0*xn*xn);
        double tyn=p1*(r2+2.0*yn*yn) + 2.0*p2*xn*yn;
        double sx=cx+xu - txn*r_corner;
        double sy=cy+yu - tyn*r_corner;
        dst[(size_t)y*w+x]=sample(sx,sy);
    }
}
void apply_distortion(std::vector<std::array<double,3>>& rgb, int w, int h, double k1,
                      double p1=0.0, double p2=0.0) {
    if (((k1==0.0 && p1==0.0 && p2==0.0)) || rgb.empty()) return;
    std::vector<std::array<double,3>> out(rgb.size());
    for(int c=0;c<3;++c){
        std::vector<double> src(rgb.size()), dst;
        for(size_t i=0;i<rgb.size();++i) src[i]=rgb[i][c];
        warp_distortion_plane(src,dst,w,h,k1,p1,p2);
        for(size_t i=0;i<rgb.size();++i) out[i][c]=dst[i];
    }
    rgb.swap(out);
}
// Brown-Conrady radial distortion INVERSE calibration (Issue #7 research / new approach).
// The backward warp maps a distorted output radius rd to the ideal source radius
//   ru = rd / (1 + k1 (rd/R)^2).
// Given ideal<->distorted point correspondences, rearrange to the linear model
//   rd - ru = k1 * (ru rd^2 / R^2)
// and LS-fit k1 through the origin. The forward radius branch (ideal ru -> distorted rd) is the
// stable small root of (ru k1/R^2) rd^2 - rd + ru = 0: rd = 2 ru / (1 + sqrt(1 - 4 k1 (ru/R)^2)).
// NOTE: exact-model synthetic round-trip only; a real lens needs measured correspondences, noise/
// outlier handling and the tangential p1/p2 terms. This recovers the warp's own k1 convention; it
// does not resolve the barrel/pincushion sign naming (see the distortion README caveat).
static double distort_forward_radius(double ru,double k1,double R){
    if(R<=0.0 || ru==0.0) return ru;
    double disc=1.0-4.0*k1*(ru/R)*(ru/R); // discriminant 1 - 4 k1 ru^2/R^2
    if(disc<0.0) disc=0.0;                 // clamp the out-of-valid-range large-distortion branch
    return 2.0*ru/(1.0+std::sqrt(disc));    // stable small root; -> ru as k1 -> 0
}
static double estimate_k1_ls(const double* ru,const double* rd,int n,double R){
    double num=0.0,den=0.0;
    if(R<=0.0) return 0.0;
    for(int i=0;i<n;++i){
        double x=ru[i]*rd[i]*rd[i]/(R*R); // ru rd^2 / R^2
        double y=rd[i]-ru[i];
        num+=x*y; den+=x*x;
    }
    return den>0.0 ? num/den : 0.0;
}
// ---- Low-rank PSF bank compression research core (Issue #3) ----
// Synthetic, deterministic PSF bank + pure C++17 Jacobi SVD and compression metrics. This is
// the data-independent numerical core specified in PSF_LOW_RANK_RESEARCH.md: it does NOT load
// the HAIP/led-research measured tiles and is NOT wired into the image pipeline. The bank is a
// known rank-2 mixture of a sharp core and a wide halo so the SVD invariants are exact.
// Default-off (--psf-compress-report); the self-test checks it via psf_compress_ok.
struct PsfCompressResult {
    bool ok=false;
    int tile=0, samples=0, rank=0;
    double rel_rms[3]={0.0,0.0,0.0};   // reconstruction Frobenius RMS / ||M|| for ranks 1,2,3
    double flux_err[3]={0.0,0.0,0.0};  // max |sum(reconstructed PSF)-1| across samples, ranks 1,2,3
    double cent_err[3]={0.0,0.0,0.0};  // max |PSF centroid offset from tile center| px, ranks 1,2,3
    double neg_mass[3]={0.0,0.0,0.0};  // max total negative mass per reconstructed PSF, ranks 1,2,3
    double ee_orig=0.0, ee_r1=0.0, ee_r2=0.0; // encircled energy within R for the max-halo sample
    double const_dev=0.0;              // max |constant image convolved with blended kernel - const|
    bool centroid_helper_ok=false;
    long long mem_full=0, mem_rank2=0; // doubles: full bank vs U_r + coefficient factors
};
// Centroid of a T*T kernel relative to the tile center, in pixels.
static void psf_centroid_rel(const std::vector<double>& k, int T, double& cx, double& cy) {
    int c=(T-1)/2; double s=0.0, wx=0.0, wy=0.0;
    for(int y=0;y<T;++y) for(int x=0;x<T;++x){
        double v=k[(size_t)y*T+x]; s+=v; wx+=(double)(x-c)*v; wy+=(double)(y-c)*v;
    }
    cx = s>1e-300 ? wx/s : 0.0;
    cy = s>1e-300 ? wy/s : 0.0;
}
// Cyclic Jacobi eigen-decomposition of a symmetric n*n matrix (passed by value; n is tiny).
// On return eigval[j] are eigenvalues sorted descending and V[k][j] are the matching
// orthonormal eigenvectors as columns. Deterministic, no RNG, no LAPACK.
static void jacobi_eigen_symmetric(std::vector<std::vector<double>> A,
                                   std::vector<double>& eigval,
                                   std::vector<std::vector<double>>& V) {
    int n=(int)A.size();
    V.assign(n, std::vector<double>(n,0.0));
    for(int i=0;i<n;++i) V[i][i]=1.0;
    const int MAX_SWEEPS=120;
    for(int sweep=0; sweep<MAX_SWEEPS; ++sweep){
        double off=0.0;
        for(int p=0;p<n;++p) for(int q=p+1;q<n;++q) off += A[p][q]*A[p][q];
        if(off < 1e-28) break;
        for(int p=0;p<n;++p) for(int q=p+1;q<n;++q){
            double apq=A[p][q];
            if(std::abs(apq) < 1e-15) continue;
            double app=A[p][p], aqq=A[q][q];
            double tau=(aqq-app)/(2.0*apq);
            double t;
            if(tau>=0.0) t=1.0/(tau+std::sqrt(1.0+tau*tau));
            else         t=-1.0/(-tau+std::sqrt(1.0+tau*tau));
            double c=1.0/std::sqrt(1.0+t*t), s=t*c;
            for(int i=0;i<n;++i) if(i!=p && i!=q){
                double aip=A[i][p], aiq=A[i][q];
                double nip=c*aip - s*aiq;
                double niq=s*aip + c*aiq;
                A[i][p]=A[p][i]=nip;
                A[i][q]=A[q][i]=niq;
            }
            double app2=c*c*app + s*s*aqq - 2.0*c*s*apq;
            double aqq2=s*s*app + c*c*aqq + 2.0*c*s*apq;
            A[p][p]=app2; A[q][q]=aqq2; A[p][q]=A[q][p]=0.0;
            for(int k=0;k<n;++k){
                double vkp=V[k][p], vkq=V[k][q];
                V[k][p]=c*vkp - s*vkq;
                V[k][q]=s*vkp + c*vkq;
            }
        }
    }
    eigval.resize(n);
    std::vector<int> idx(n);
    for(int i=0;i<n;++i){ eigval[i]=A[i][i]; idx[i]=i; }
    std::sort(idx.begin(), idx.end(), [&](int a,int b){ return eigval[a] > eigval[b]; });
    std::vector<double> ev(n);
    std::vector<std::vector<double>> eV(n, std::vector<double>(n,0.0));
    for(int j=0;j<n;++j){
        ev[j]=eigval[idx[j]];
        for(int k=0;k<n;++k) eV[k][j]=V[k][idx[j]];
    }
    eigval.swap(ev); V.swap(eV);
}
static PsfCompressResult run_psf_compress_demo() {
    PsfCompressResult R;
    const int T=15, N=T*T, m=6;
    R.tile=T; R.samples=m;
    const int cc=(T-1)/2;
    const double sig_s=1.2, sig_h=4.0;
    std::vector<double> gs((size_t)N,0.0), gh((size_t)N,0.0);
    double ss=0.0, sh=0.0;
    for(int y=0;y<T;++y) for(int x=0;x<T;++x){
        double r2=(double)((x-cc)*(x-cc)+(y-cc)*(y-cc));
        double vs=std::exp(-r2/(2.0*sig_s*sig_s));
        double vh=std::exp(-r2/(2.0*sig_h*sig_h));
        gs[(size_t)y*T+x]=vs; gh[(size_t)y*T+x]=vh; ss+=vs; sh+=vh;
    }
    for(int i=0;i<N;++i){ gs[i]/=ss; gh[i]/=sh; }
    const double hh[6]={0.0,0.05,0.10,0.20,0.30,0.40};
    // M is N pixels x m samples; PSF_j = (1-h_j) sharp core + h_j wide halo, each sums to 1.
    std::vector<std::vector<double>> M(N, std::vector<double>(m,0.0));
    for(int i=0;i<N;++i) for(int j=0;j<m;++j) M[i][j]=(1.0-hh[j])*gs[i]+hh[j]*gh[i];
    R.mem_full=(long long)N*m;
    // Gram G = M^T M (m x m); Jacobi gives eigenvalues (= sigma^2) and right singular vectors V.
    std::vector<std::vector<double>> G(m, std::vector<double>(m,0.0));
    for(int p=0;p<m;++p) for(int q=0;q<m;++q){
        double s=0.0; for(int i=0;i<N;++i) s+=M[i][p]*M[i][q]; G[p][q]=s;
    }
    std::vector<double> eig; std::vector<std::vector<double>> V;
    jacobi_eigen_symmetric(G, eig, V);
    double eigmax=std::max(eig.empty()?0.0:eig[0], 0.0);
    int rank=0;
    for(int j=0;j<m;++j){ double ev=std::max(eig[j],0.0); if(ev > 1e-12*eigmax) ++rank; }
    R.rank=rank;
    double normM2=0.0;
    for(int i=0;i<N;++i) for(int j=0;j<m;++j) normM2+=M[i][j]*M[i][j];
    auto encircled=[&](const std::vector<double>& kern){
        double tot=0.0, in=0.0; const double R2=2.5*2.5;
        for(int y=0;y<T;++y) for(int x=0;x<T;++x){
            double v=kern[(size_t)y*T+x]; tot+=v;
            double r2=(double)((x-cc)*(x-cc)+(y-cc)*(y-cc));
            if(r2<=R2) in+=v;
        }
        return tot>1e-300 ? in/tot : 0.0;
    };
    std::vector<double> origMaxHalo((size_t)N);
    for(int i=0;i<N;++i) origMaxHalo[i]=M[i][m-1];
    R.ee_orig=encircled(origMaxHalo);
    for(int ri=0;ri<3;++ri){
        int r=ri+1;
        std::vector<std::vector<double>> P(m, std::vector<double>(m,0.0)); // Vr Vr^T projector
        for(int k=0;k<m;++k) for(int l=0;l<m;++l){
            double s=0.0; for(int j=0;j<r;++j) s+=V[k][j]*V[l][j]; P[k][l]=s;
        }
        std::vector<std::vector<double>> Mr(N, std::vector<double>(m,0.0));
        for(int i=0;i<N;++i) for(int j=0;j<m;++j){
            double v=0.0; for(int k=0;k<m;++k) v+=M[i][k]*P[k][j]; Mr[i][j]=v;
        }
        double se=0.0, flux=0.0, cent=0.0, neg=0.0;
        for(int j=0;j<m;++j){
            double cs=0.0, negj=0.0;
            std::vector<double> col((size_t)N);
            for(int i=0;i<N;++i){
                double v=Mr[i][j]; col[i]=v; cs+=v;
                double d=v-M[i][j]; se+=d*d;
                if(v<0.0) negj+=-v;
            }
            flux=std::max(flux, std::abs(cs-1.0));
            neg=std::max(neg, negj);
            double cx=0.0, cy=0.0; psf_centroid_rel(col,T,cx,cy);
            cent=std::max(cent, std::max(std::abs(cx),std::abs(cy)));
            if(j==m-1){
                double ee=encircled(col);
                if(ri==0) R.ee_r1=ee;
                if(ri==1) R.ee_r2=ee;
            }
        }
        R.rel_rms[ri]=std::sqrt(se/std::max(normM2,1e-300));
        R.flux_err[ri]=flux; R.cent_err[ri]=cent; R.neg_mass[ri]=neg;
    }
    R.mem_rank2=(long long)N*2+(long long)m*2;
    // Uniform-field flux: bilinear-style blend of 4 neighbouring PSFs with weights summing to 1;
    // the blended kernel sums to 1, so an edge-replicated constant image is unchanged. This is
    // the uniform-field test, distinct from the point-source PSF total-flux test above.
    {
        const int nb=4; const int bidx[nb]={1,2,3,4}; const double bw[nb]={0.1,0.2,0.3,0.4};
        std::vector<double> b((size_t)N,0.0);
        for(int q=0;q<nb;++q) for(int i=0;i<N;++i) b[i]+=bw[q]*M[i][bidx[q]];
        const int IH=8, IW=8; const double cval=0.3;
        std::vector<double> img((size_t)IH*IW,cval);
        auto cl=[&](int v,int mm){ return std::min(std::max(v,0),mm-1); };
        double dev=0.0;
        for(int oy=0;oy<IH;++oy) for(int ox=0;ox<IW;++ox){
            double acc=0.0;
            for(int ky=0;ky<T;++ky) for(int kx=0;kx<T;++kx){
                int sy=cl(oy+ky-cc,IH), sx=cl(ox+kx-cc,IW);
                acc+=b[(size_t)ky*T+kx]*img[(size_t)sy*IW+sx];
            }
            dev=std::max(dev, std::abs(acc-cval));
        }
        R.const_dev=dev;
    }
    // Centroid helper positive control: a unit delta at offset (dx=-1, dy=+2) from center.
    {
        std::vector<double> d((size_t)N,0.0);
        int px=cc-1, py=cc+2;
        d[(size_t)py*T+px]=1.0;
        double cx=0.0, cy=0.0; psf_centroid_rel(d,T,cx,cy);
        R.centroid_helper_ok = (std::abs(cx+1.0)<1e-9 && std::abs(cy-2.0)<1e-9);
    }
    R.ok = (rank==2)
        && R.rel_rms[1] < 1e-8
        && R.rel_rms[0] > R.rel_rms[1]
        && R.flux_err[1] < 1e-8
        && R.cent_err[1] < 1e-8
        && R.neg_mass[1] < 1e-8
        && R.const_dev < 1e-10
        && R.centroid_helper_ok
        && std::abs(R.ee_r2-R.ee_orig) < 1e-6;
    return R;
}
static void print_psf_compress_report() {
    PsfCompressResult R=run_psf_compress_demo();
    std::puts("psf_compress synthetic low-rank PSF bank (Issue #3 research core; no measured HAIP/led-research data, not wired into the image pipeline)");
    std::printf("tile=%d samples=%d detected_rank=%d (synthetic bank is known rank 2: sharp core + wide halo)\n", R.tile,R.samples,R.rank);
    std::puts("rank,rel_frobenius_rms,max_flux_err,max_centroid_err_px,max_negative_mass,rank_factors_doubles");
    for(int ri=0;ri<3;++ri){
        int r=ri+1;
        long long mem=(long long)R.tile*R.tile*r+(long long)R.samples*r;
        std::printf("%d,%.6g,%.3g,%.3g,%.3g,%lld\n", r,R.rel_rms[ri],R.flux_err[ri],R.cent_err[ri],R.neg_mass[ri],mem);
    }
    std::printf("encircled_energy R=2.5px max_halo_sample(h=0.4): original=%.5f rank1=%.5f rank2=%.5f\n", R.ee_orig,R.ee_r1,R.ee_r2);
    std::printf("uniform_field bilinear 4-PSF blend weights sum=1: max constant-image deviation=%.3g ; point-source PSF flux err rank2=%.3g (separate tests)\n", R.const_dev,R.flux_err[1]);
    std::printf("memory full_bank_doubles=%lld rank2_U+coeff_doubles=%lld centroid_helper_ok=%d\n", R.mem_full,R.mem_rank2,(int)R.centroid_helper_ok);
    std::fprintf(stderr,"psf_compress_report rank=%d relrms r1=%.3g r2=%.3g r3=%.3g flux2=%.2g cent2=%.2g neg2=%.2g ee orig=%.4f r1=%.4f r2=%.4f const_dev=%.2g ok=%d\n",
        R.rank,R.rel_rms[0],R.rel_rms[1],R.rel_rms[2],R.flux_err[1],R.cent_err[1],R.neg_mass[1],R.ee_orig,R.ee_r1,R.ee_r2,R.const_dev,(int)R.ok);
}
// ---- Wave-optics diffraction (Issue #2): FFT Fraunhofer PSF of a circular pupil ----
// Separable 2D radix-2 FFT built from the existing 1D fft(); n must be a power of two.
std::vector<std::complex<double>> fft2(std::vector<std::complex<double>> a, int n) {
    for(int y=0;y<n;++y){
        std::vector<std::complex<double>> r(n);
        for(int x=0;x<n;++x) r[x]=a[(size_t)y*n+x];
        r=fft(r);
        for(int x=0;x<n;++x) a[(size_t)y*n+x]=r[x];
    }
    for(int x=0;x<n;++x){ // columns: gather -> 1D FFT -> scatter
        std::vector<std::complex<double>> c(n);
        for(int y=0;y<n;++y) c[y]=a[(size_t)y*n+x];
        c=fft(c);
        for(int y=0;y<n;++y) a[(size_t)y*n+x]=c[y];
    }
    return a;
}
struct AiryResult {
    int n=0, a_px=0; long long open_count=0;
    double r_min_px=0, r_pred_px=0, flux=0; bool found=false;
};
// Circular hard-aperture complex pupil (amplitude 1, zero wavefront aberration v1) ->
// FFT intensity PSF radial profile. Pupil radius a_px samples; fill D/W = 2 a_px/n.
// Airy first dark ring is at angular radius 1.22 lambda/D, i.e. FFT frequency bin
// k1 = 1.22 W/D = 0.61 n/a_px (diameter 2.44 lambda N_f in the sensor plane).
AiryResult airy_diffraction(int n, int a_px) {
    AiryResult res; res.n=n; res.a_px=a_px;
    std::vector<std::complex<double>> pupil((size_t)n*n, {0.0,0.0});
    double cc=(n-1)*0.5;
    for(int y=0;y<n;++y) for(int x=0;x<n;++x){
        double dx=x-cc, dy=y-cc;
        if(dx*dx+dy*dy <= (double)a_px*a_px){ pupil[(size_t)y*n+x]={1.0,0.0}; ++res.open_count; }
    }
    auto F=fft2(pupil,n);
    std::vector<double> prof(n/2+1,0.0);
    std::vector<long long> cnt(n/2+1,0);
    double flux=0.0;
    for(int y=0;y<n;++y) for(int x=0;x<n;++x){
        const std::complex<double>& v=F[(size_t)y*n+x];
        double I=v.real()*v.real()+v.imag()*v.imag();
        flux+=I;
        int fy=y<n/2?y:y-n, fx=x<n/2?x:x-n; // signed frequency bins about DC
        int r=(int)std::floor(std::sqrt((double)fx*fx+(double)fy*fy)+0.5);
        if(r>=0 && r<=n/2){ prof[r]+=I; ++cnt[r]; }
    }
    for(int r=0;r<=n/2;++r) if(cnt[r]>0) prof[r]/=(double)cnt[r];
    res.flux=flux;
    res.r_pred_px=0.61*(double)n/(double)a_px;
    // First radial valley (dark ring): profile stops decreasing and next annulus rises.
    for(int r=4;r<n/4-1;++r){
        if(prof[r]<=0.0 || prof[r-1]<=0.0) continue;
        if(prof[r] < prof[r-1] && prof[r+1] > prof[r]){ res.r_min_px=(double)r; res.found=true; break; }
    }
    return res;
}
// ---- Wavefront aberration PSF / Strehl (Issue #2): Zernike defocus + primary spherical ----
// RMS-normalized OSA Zernike modes over the unit pupil (piston-free, <Z^2>=1 by construction):
//   defocus   Z20 = sqrt(3) (2 rho^2 - 1)
//   spherical Z40 = sqrt(5) (6 rho^4 - 6 rho^2 + 1)
// Coefficients d,s are RMS wavefront error in WAVES; phase = 2*pi*(d Z20 + s Z40). The pupil is
// phase-only (amplitude 1 inside the same circular aperture as airy_diffraction), so total
// transmitted energy is Parseval-conserved for any aberration while the on-axis peak falls,
// giving the Strehl ratio. Scalar single-wavelength diffraction research proxy, NOT a calibrated
// lens prescription (no field/chromatic/higher-order Zernike; Strehl is meaningful near the
// diffraction limit only). Sources in README / PSF_LOW_RANK_RESEARCH.md.
struct WfPsf {
    long long open=0;
    double flux=0.0, parseval=0.0, flux_rel=1.0;
    double peak=0.0; // max |FFT pupil|^2; for a centered on-axis pupil this is the DC bin
};
WfPsf wavefront_psf(int n, int a_px, double defocus_waves, double sph_waves) {
    WfPsf r;
    const double PI=std::acos(-1.0);
    const double cc=(n-1)*0.5;
    std::vector<std::complex<double>> pupil((size_t)n*n, {0.0,0.0});
    for(int y=0;y<n;++y) for(int x=0;x<n;++x){
        double dx=x-cc, dy=y-cc;
        double r2=dx*dx+dy*dy;
        if(r2 <= (double)a_px*a_px){
            double rho2 = r2/((double)a_px*a_px); // (r/a)^2 in [0,1] inside the pupil
            double z20 = std::sqrt(3.0)*(2.0*rho2 - 1.0);
            double z40 = std::sqrt(5.0)*(6.0*rho2*rho2 - 6.0*rho2 + 1.0);
            double phase = 2.0*PI*(defocus_waves*z20 + sph_waves*z40);
            pupil[(size_t)y*n+x] = {std::cos(phase), std::sin(phase)};
            ++r.open;
        }
    }
    auto F=fft2(pupil,n);
    r.parseval=(double)n*n*(double)r.open; // unnormalized 2D FFT: sum|F|^2 = n^2 sum|p|^2 = n^2 Nopen
    for(size_t i=0;i<F.size();++i){
        double I=F[i].real()*F[i].real()+F[i].imag()*F[i].imag();
        r.flux+=I;
        if(I>r.peak) r.peak=I;
    }
    r.flux_rel = r.parseval>0.0 ? std::abs(r.flux-r.parseval)/r.parseval : 1.0;
    return r;
}
struct WavefrontResult {
    bool ok=false;
    int n=0, a_px=0;
    double flux_rel_max=1.0;
    double peak0_over_open2=0.0; // zero-aberration peak must equal Nopen^2 (DC coherent sum)
    double s04=0.0, marechal04=0.0, s07=0.0;
};
static WavefrontResult run_wavefront_demo() {
    WavefrontResult R;
    const int n=256, a=16; // same a/n=1/16 pupil fill as the Airy report, fast for --test
    const double PI=std::acos(-1.0);
    R.n=n; R.a_px=a;
    WfPsf z0=wavefront_psf(n,a,0.0,0.0);
    double peak0=z0.peak;
    R.peak0_over_open2 = z0.open>0 ? peak0/((double)z0.open*(double)z0.open) : 0.0;
    R.flux_rel_max = z0.flux_rel;
    auto measure=[&](double d){
        WfPsf w=wavefront_psf(n,a,d,0.0);
        R.flux_rel_max=std::max(R.flux_rel_max, w.flux_rel);
        return peak0>0.0 ? w.peak/peak0 : 0.0;
    };
    double s0=measure(0.0);
    R.s04=measure(0.04);
    R.s07=measure(0.07);
    R.marechal04=std::exp(-std::pow(2.0*PI*0.04,2.0)); // exp(-sigma_phase^2), sigma_phase=2pi d
    R.ok = R.flux_rel_max<1e-9
        && std::abs(R.peak0_over_open2-1.0)<1e-6
        && std::abs(s0-1.0)<1e-9
        && R.s04 < 1.0-1e-6
        && R.s07 < R.s04
        && std::abs(R.s04-R.marechal04)<0.05; // Marechal is a high-Strehl approximation
    return R;
}
static void print_wavefront_report() {
    const int n=512, a=32;
    const double PI=std::acos(-1.0);
    WfPsf z0=wavefront_psf(n,a,0.0,0.0);
    double peak0=z0.peak;
    std::puts("wavefront aberration PSF (Issue #2): RMS-normalized Zernike defocus Z20=sqrt3(2rho^2-1), spherical Z40=sqrt5(6rho^4-6rho^2+1); phase=2pi(d Z20 + s Z40); phase-only pupil, Parseval energy conserved");
    std::printf("n=%d pupil_radius_px=%d open=%lld peak0=%.6g parseval_rel0=%.2g\n", n,a,z0.open,peak0,z0.flux_rel);
    std::puts("defocus_rms_waves,strehl_measured,marechal_exp_minus_(2pi d)^2,parseval_rel");
    for(double d : {0.0,0.02,0.04,0.07,0.10,0.15,0.20}){
        WfPsf w=wavefront_psf(n,a,d,0.0);
        double strehl = peak0>0.0 ? w.peak/peak0 : 0.0;
        double marechal = std::exp(-std::pow(2.0*PI*d,2.0));
        std::printf("%.3g,%.5f,%.5f,%.2g\n", d, strehl, marechal, w.flux_rel);
    }
    std::fprintf(stderr,"wavefront_report note: Strehl=|<exp(i phi)>|^2=peak/peak_diffraction_limited; Marechal/Ruze S~exp(-sigma_phase^2) and Strehl>0.8 is the common diffraction-limited criterion; single-wavelength scalar diffraction with defocus+primary spherical only, not a calibrated lens prescription (no field/chromatic/higher-order Zernike, no image-path PSF integration yet). Refs #2.\n");
}
// ---- Numerical FFT OTF vs analytic diffraction MTF cross-check (Issue #2) ----
// Incoherent OTF = FFT of the PSF intensity = normalized pupil autocorrelation (Wiener-
// Khinchin). For a diffraction-limited circular pupil the MTF vs normalized cutoff frequency
// nu=f/f_c is MTF(nu)=(2/pi)(acos nu - nu sqrt(1-nu^2)) for 0<=nu<=1 and 0 beyond; the pupil
// autocorrelation support (OTF passband) has radius 2a bins for a pupil of radius a.
struct OtfResult {
    bool ok=false;
    int n=0, a_px=0, cutoff_bins=0;
    double max_err=1.0;   // max |FFT MTF - analytic| over passband nu in ~[0.1,0.9]
    double beyond=1.0;    // max FFT MTF well beyond cutoff (should be ~0)
    double mtf_dc=0.0;    // FFT MTF at r=0 (must normalize to 1)
    double nu[4]={0,0,0,0}, fftv[4]={0,0,0,0}, anv[4]={0,0,0,0};
};
static double otf_analytic_mtf(double nu) {
    const double PI=std::acos(-1.0);
    if(nu<=0.0) return 1.0;
    if(nu>=1.0) return 0.0;
    return (2.0/PI)*(std::acos(nu) - nu*std::sqrt(1.0-nu*nu));
}
static OtfResult run_otf_crosscheck() {
    OtfResult R;
    const int n=256, a=16;
    const double cc=(n-1)*0.5;
    R.n=n; R.a_px=a;
    std::vector<std::complex<double>> pupil((size_t)n*n,{0.0,0.0});
    long long open=0;
    for(int y=0;y<n;++y) for(int x=0;x<n;++x){
        double dx=x-cc, dy=y-cc;
        if(dx*dx+dy*dy <= (double)a*a){ pupil[(size_t)y*n+x]={1.0,0.0}; ++open; }
    }
    auto Fp=fft2(pupil,n);
    std::vector<std::complex<double>> psf((size_t)n*n);
    for(size_t i=0;i<Fp.size();++i){
        double I=Fp[i].real()*Fp[i].real()+Fp[i].imag()*Fp[i].imag();
        psf[i]={I,0.0};
    }
    auto O=fft2(psf,n); // FFT(|F(p)|^2) = n^2 * pupil autocorrelation = OTF, DC at bin 0
    double dc=std::abs(O[0]);
    R.mtf_dc = dc>0.0 ? std::abs(O[0])/dc : 0.0;
    int rmax=n/2;
    std::vector<double> sum((size_t)rmax+1,0.0);
    std::vector<long long> cnt((size_t)rmax+1,0);
    for(int y=0;y<n;++y) for(int x=0;x<n;++x){
        int fx = x<n/2 ? x : x-n;
        int fy = y<n/2 ? y : y-n;
        int r=(int)std::floor(std::sqrt((double)fx*fx+(double)fy*fy)+0.5);
        if(r>=0 && r<=rmax){ sum[r]+=std::abs(O[(size_t)y*n+x]); ++cnt[r]; }
    }
    auto prof=[&](int r)->double{
        if(r<0||r>rmax||cnt[r]==0||dc<=0.0) return 0.0;
        return (sum[r]/(double)cnt[r])/dc;
    };
    int cutoff=2*a; R.cutoff_bins=cutoff; // autocorrelation support radius in pupil bins
    double maxerr=0.0;
    for(int r=(int)(0.1*cutoff); r<=(int)(0.9*cutoff); ++r){
        double nu=(double)r/(double)cutoff;
        maxerr=std::max(maxerr, std::abs(prof(r)-otf_analytic_mtf(nu)));
    }
    R.max_err=maxerr;
    double beyond=0.0;
    for(int r=cutoff+3; r<=n/4; ++r) beyond=std::max(beyond, prof(r)); // +3 clears pixel-edge overlap
    R.beyond=beyond;
    const double targets[4]={0.2,0.4,0.6,0.8};
    for(int k=0;k<4;++k){
        int r=(int)std::lround(targets[k]*cutoff);
        R.nu[k]=(double)r/(double)cutoff;
        R.fftv[k]=prof(r);
        R.anv[k]=otf_analytic_mtf(R.nu[k]);
    }
    R.ok = R.mtf_dc>0.999 && R.mtf_dc<1.001 && maxerr<0.05 && beyond<0.05 && open>0;
    return R;
}
static void print_otf_report() {
    OtfResult R=run_otf_crosscheck();
    std::puts("otf cross-check (Issue #2): numerical FFT OTF=FFT(Airy PSF)=pupil autocorrelation vs analytic circular-aperture diffraction MTF");
    std::printf("n=%d pupil_radius_px=%d otf_cutoff_bins=%d mtf_dc=%.6f max_passband_err=%.4g beyond_cutoff_leak=%.2g\n",
        R.n,R.a_px,R.cutoff_bins,R.mtf_dc,R.max_err,R.beyond);
    std::puts("nu,fft_mtf,analytic_mtf");
    for(int k=0;k<4;++k) std::printf("%.4f,%.5f,%.5f\n", R.nu[k],R.fftv[k],R.anv[k]);
    std::fprintf(stderr,"otf_report note: incoherent OTF is the normalized pupil autocorrelation; analytic MTF(nu)=(2/pi)(acos nu - nu sqrt(1-nu^2)), nu=f/f_c, zero past cutoff. Discrete 256/16 FFT/pixelated pupil; passband err<0.05 and beyond-cutoff leak<0.05. Refs #2; FFT-PSF image-path integration and wavefront OTF remain.\n");
}
// ---- Geometric depth of field / circle of confusion + defocus disk (OPTICS_RESEARCH bokeh) ----
// Thin-lens image-side CoC diameter (mm) for an object at u when focused at s. A=f/N is the
// entrance pupil; the focused cone converges at v_u while the sensor sits at v_s, so similar
// triangles give c=A*|v_s-v_u|/v_u. Distances in mm; requires s,u>f (else 0: not a photo regime).
static double coc_image_mm(double f_mm,double N,double s_mm,double u_mm){
    if(!(f_mm>0.0)||!(N>0.0)||!(s_mm>f_mm)||!(u_mm>f_mm)) return 0.0;
    double vs=f_mm*s_mm/(s_mm-f_mm);
    double vu=f_mm*u_mm/(u_mm-f_mm);
    return (f_mm/N)*std::abs(vs-vu)/vu;
}
// Geometric image-plane CoC diameter (mm) <-> uniform defocus-disk kernel radius (sensor px).
// pitch_um is pixel pitch; disk radius = (CoC_diameter/2)/pixel_pitch_mm = coc_um/(2 pitch_um).
// This maps the analytic thin-lens blur size to the manual --defocus-blur radius; it does NOT
// supply per-pixel depth, so depth-driven automatic bokeh still needs a depth buffer.
static double coc_mm_to_defocus_radius_px(double coc_mm,double pitch_um){
    return pitch_um>0.0 ? coc_mm*1000.0/(2.0*pitch_um) : 0.0;
}
static double defocus_radius_px_to_coc_mm(double radius_px,double pitch_um){
    return radius_px*2.0*pitch_um/1000.0;
}
struct DofLimits { double H=0,DN=0,DF=0,dof=0; bool far_inf=false; };
// H=f^2/(N c)+f hyperfocal; near/far acceptable-sharp distances for focus s (standard DoF).
static DofLimits dof_limits(double f_mm,double N,double c_mm,double s_mm){
    DofLimits L; const double INF=1e300;
    L.H=f_mm*f_mm/(N*c_mm)+f_mm;
    double dn=L.H+s_mm-2.0*f_mm;
    L.DN = dn>0.0 ? s_mm*(L.H-f_mm)/dn : 0.0;
    if(s_mm>=L.H){ L.far_inf=true; L.DF=INF; }
    else { double d=L.H-s_mm; L.DF = d>0.0 ? s_mm*(L.H-f_mm)/d : INF; }
    L.dof = L.far_inf ? INF : (L.DF-L.DN);
    return L;
}
// Uniform circular (pillbox) geometric defocus kernel with edge replicate; radius_px<=0 identity.
static void defocus_disk_blur(std::vector<double>& plane,int w,int h,double radius_px){
    if(radius_px<=0.0 || plane.size()!=(size_t)w*h) return;
    int R=(int)std::ceil(radius_px);
    std::vector<double> out(plane.size(),0.0);
    auto cl=[&](int v,int m){ return std::min(std::max(v,0),m-1); };
    for(int y=0;y<h;++y) for(int x=0;x<w;++x){
        double acc=0.0; long long cnt=0;
        for(int dy=-R;dy<=R;++dy) for(int dx=-R;dx<=R;++dx){
            if((double)dx*dx+(double)dy*dy > radius_px*radius_px+1e-9) continue;
            int sy=cl(y+dy,h), sx=cl(x+dx,w);
            acc+=plane[(size_t)sy*w+sx]; ++cnt;
        }
        out[(size_t)y*w+x]= cnt? acc/(double)cnt : plane[(size_t)y*w+x];
    }
    plane.swap(out);
}
// Aperture-shaped (polygonal bokeh) geometric defocus kernel, edge replicate. sides<3 delegates
// to the circular pillbox. The N-gon is the spatial aperture mask: apothem a=R cos(pi/N), and a
// kernel offset at polar (r,th) is inside when r <= a/cos(delta) to its nearest edge normal -- the
// same edge-normal containment as the FFT polygon pupil, in kernel-offset space. rotation radians.
static void defocus_polygon_blur(std::vector<double>& plane,int w,int h,double radius_px,int sides,double rotation){
    if(radius_px<=0.0 || plane.size()!=(size_t)w*h) return;
    if(sides<3){ defocus_disk_blur(plane,w,h,radius_px); return; }
    const double PI=std::acos(-1.0);
    int R=(int)std::ceil(radius_px);
    double apothem=radius_px*std::cos(PI/(double)sides);
    double sector=2.0*PI/(double)sides;
    std::vector<double> out(plane.size(),0.0);
    auto cl=[&](int v,int m){ return std::min(std::max(v,0),m-1); };
    for(int y=0;y<h;++y) for(int x=0;x<w;++x){
        double acc=0.0; long long cnt=0;
        for(int dy=-R;dy<=R;++dy) for(int dx=-R;dx<=R;++dx){
            double r=std::sqrt((double)dx*dx+(double)dy*dy);
            bool inside;
            if(r<1e-9) inside=true;
            else {
                double th=std::atan2((double)dy,(double)dx); if(th<0.0) th+=2.0*PI;
                double kd=std::round((th-rotation)/sector);
                double alpha=rotation+kd*sector;
                double delta=th-alpha;
                while(delta> PI) delta-=2.0*PI;
                while(delta<-PI) delta+=2.0*PI;
                double c=std::cos(delta);
                inside = (c>0.0 && r<=apothem/c);
            }
            if(!inside) continue;
            int sy=cl(y+dy,h), sx=cl(x+dx,w);
            acc+=plane[(size_t)sy*w+sx]; ++cnt;
        }
        out[(size_t)y*w+x]= cnt? acc/(double)cnt : plane[(size_t)y*w+x];
    }
    plane.swap(out);
}
static void print_dof_report(){
    const double f=50.0,N=2.8,c=0.03;
    std::puts("dof report (geometric thin-lens, OPTICS_RESEARCH bokeh/DoF cluster; no depth buffer -> analytic only, no image bokeh render)");
    std::printf("lens f=%.0fmm N=f/%.1f acceptable_coc=%.3gmm\n",f,N,c);
    std::puts("focus_s_mm,hyperfocal_H_mm,near_DN_mm,far_DF_mm,dof_mm");
    for(double s : {2000.0,5000.0,10000.0}){
        DofLimits L=dof_limits(f,N,c,s);
        if(L.far_inf) std::printf("%.0f,%.0f,%.0f,inf,inf\n",s,L.H,L.DN);
        else std::printf("%.0f,%.0f,%.0f,%.0f,%.0f\n",s,L.H,L.DN,L.DF,L.dof);
    }
    const double ref_pitch_um=5.0; // image-space defocus-disk radius reference pixel pitch
    std::printf("object_u_mm,coc_image_mm_focus_s=5000mm,defocus_disk_radius_px_at_pitch_%.0fum\n",ref_pitch_um);
    for(double u : {2000.0,3000.0,5000.0,10000.0,20000.0}){
        double coc=coc_image_mm(f,N,5000.0,u);
        std::printf("%.0f,%.5f,%.2f\n",u,coc,coc_mm_to_defocus_radius_px(coc,ref_pitch_um));
    }
    DofLimits hyp=dof_limits(24.0,2.8,c,10000.0);
    std::fprintf(stderr,"dof_report note: hyperfocal branch 24mm f/2.8 focus 10m: H=%.0fmm DN=%.0fmm far_inf=%d (s>=H; at s=H exactly DN=H/2, asserted in --test). Geometric CoC is the large-defocus counterpart to the Airy/wave PSF; crossover when CoC diameter ~ 2.44 lambda N. Disk-kernel constant/flux/identity tests run under --test (dof_ok). Research-map addition (OPTICS_RESEARCH.md), no numbered issue; image-space bokeh needs a per-pixel depth buffer (future).\n",
        hyp.H,hyp.DN,(int)hyp.far_inf);
}
// RGB wrapper for the uniform geometric defocus on the pre-CFA optical buffer. sides>=3 uses an
// aperture-shaped polygonal bokeh kernel (rotation_rad); sides<3 the circular pillbox disk.
// Uniform blur only: without a per-pixel depth map this is NOT depth-dependent DoF/bokeh.
void apply_defocus_disk(std::vector<std::array<double,3>>& rgb, int w, int h, double radius_px,
                        int sides=0, double rotation_rad=0.0) {
    if(radius_px<=0.0 || rgb.empty()) return;
    for(int c=0;c<3;++c){
        std::vector<double> plane(rgb.size());
        for(size_t i=0;i<rgb.size();++i) plane[i]=rgb[i][c];
        if(sides>=3) defocus_polygon_blur(plane,w,h,radius_px,sides,rotation_rad);
        else         defocus_disk_blur(plane,w,h,radius_px);
        for(size_t i=0;i<rgb.size();++i) rgb[i][c]=plane[i];
    }
}
// Highlight bloom / lens-sensor glow (OPTICS_RESEARCH Glint/Glow/Bloom cluster). Soft-threshold
// bright-pass, wide normalized disk glow, additive composite. This is an intentional visual
// scattering approximation and is NOT energy conserving (the composite adds glow); the disk blur
// itself preserves the bright-pass sum. threshold/intensity share the linear optical-buffer units.
void apply_bloom(std::vector<std::array<double,3>>& rgb,int w,int h,
                 double threshold,double intensity,double glow_radius_px){
    if(intensity<=0.0 || rgb.empty()) return;
    for(int c=0;c<3;++c){
        std::vector<double> bp(rgb.size(),0.0);
        double sum=0.0;
        for(size_t i=0;i<rgb.size();++i){
            double e=rgb[i][c]-threshold;
            if(e>0.0){ bp[i]=e; sum+=e; }
        }
        if(sum<=0.0) continue; // no highlight above threshold in this channel
        defocus_disk_blur(bp,w,h,glow_radius_px); // normalized wide glow, edge replicate
        for(size_t i=0;i<rgb.size();++i) rgb[i][c]+=intensity*bp[i];
    }
}
// Integer-order Bessel J_n via its convergent power series (special-function helper for the
// analytic Airy encircled-energy identity). Accurate for the moderate argument used here.
static double bessel_Jn_int(int n,double x){
    double ax2=x*0.5;
    double fact=1.0; for(int i=2;i<=n;++i) fact*=i;
    double term=std::pow(ax2,(double)n)/fact; // (x/2)^n / n!
    double sum=term;
    for(int m=1;m<200;++m){
        term *= -(ax2*ax2)/((double)m*(double)(m+n)); // series term ratio t_m/t_{m-1}
        sum += term;
        if(std::abs(term)<1e-15*std::abs(sum)) break;
    }
    return sum;
}
// ---- Encircled energy / PSF tail metric (Issue #2 resolution, Issue #3 PSF validation) ----
// Radial cumulative energy of the monochromatic Airy PSF from an FFT circular pupil. The Airy
// pattern carries ~0.838 of total energy inside the first dark ring (J1 zero x=3.8317); EE is
// also the tail/flux integral used to validate measured or low-rank PSFs (Issue #3). Deterministic.
struct EeResult {
    bool ok=false;
    int n=0,a_px=0,ring_bin=0,ee50_bin=0;
    double flux_rel=1.0, ee_ring=0.0, ee50=0.0;
    double ee_at[4]={0,0,0,0}, rad_at[4]={0,0,0,0};
};
static EeResult run_ee_demo() {
    EeResult R;
    const int n=256,a=16;
    const double cc=(n-1)*0.5;
    R.n=n; R.a_px=a;
    std::vector<std::complex<double>> pupil((size_t)n*n,{0.0,0.0});
    long long open=0;
    for(int y=0;y<n;++y) for(int x=0;x<n;++x){
        double dx=x-cc,dy=y-cc;
        if(dx*dx+dy*dy <= (double)a*a){ pupil[(size_t)y*n+x]={1.0,0.0}; ++open; }
    }
    auto F=fft2(pupil,n);
    int rmax=n/2;
    std::vector<double> ann((size_t)rmax+1,0.0);
    double total=0.0;
    for(int y=0;y<n;++y) for(int x=0;x<n;++x){
        const std::complex<double>& v=F[(size_t)y*n+x];
        double I=v.real()*v.real()+v.imag()*v.imag();
        total+=I;
        int fx=x<n/2?x:x-n, fy=y<n/2?y:y-n;
        int r=(int)std::floor(std::sqrt((double)fx*fx+(double)fy*fy)+0.5);
        if(r>=0&&r<=rmax) ann[r]+=I;
    }
    double parseval=(double)n*n*(double)open;
    R.flux_rel = parseval>0.0 ? std::abs(total-parseval)/parseval : 1.0;
    std::vector<double> ee((size_t)rmax+1,0.0);
    double run=0.0; int ee50=-1;
    for(int r=0;r<=rmax;++r){
        run+=ann[r];
        ee[r]= total>0.0 ? run/total : 0.0;
        if(ee50<0 && ee[r]>=0.5) ee50=r;
    }
    int ring=(int)std::lround(0.61*(double)n/(double)a); // Airy first-zero bin (measured 10 at n/a=16)
    R.ring_bin=ring;
    R.ee_ring = (ring>=0 && ring<=rmax) ? ee[ring] : 0.0;
    R.ee50_bin=ee50;
    R.ee50 = (ee50>=0) ? ee[ee50] : 0.0;
    const double rads[4]={2.0,4.0,8.0,(double)ring};
    for(int k=0;k<4;++k){
        int r=(int)std::lround(rads[k]);
        if(r<0) r=0; if(r>rmax) r=rmax;
        R.rad_at[k]=(double)r; R.ee_at[k]=ee[r];
    }
    R.ok = R.flux_rel<1e-9 && R.ee_ring>0.70 && R.ee_ring<0.95 && ee50>0 && ee50<ring && ee[ring]>ee[1];
    return R;
}
static void print_ee_report(){
    EeResult R=run_ee_demo();
    std::puts("encircled energy (Issue #2 Airy resolution, Issue #3 PSF tail metric): FFT circular-pupil PSF cumulative energy vs radius");
    std::printf("n=%d pupil_radius_px=%d first_dark_ring_bin=%d flux_rel=%.2g EE_ring=%.4f (Airy theory ~0.838) EE50_radius_bin=%d\n",
        R.n,R.a_px,R.ring_bin,R.flux_rel,R.ee_ring,R.ee50_bin);
    std::puts("radius_bin,encircled_energy");
    for(int k=0;k<4;++k) std::printf("%.0f,%.5f\n",R.rad_at[k],R.ee_at[k]);
    std::fprintf(stderr,"ee_report note: Airy encircled energy inside the first dark ring is 1-J0(3.8317)^2-J1(3.8317)^2 ~= 0.838; discrete 256/16 FFT gives %.3f. EE/tail integral is the same flux metric for measured/low-rank PSF validation (Issue #3). ee_ok=%d.\n",
        R.ee_ring,(int)R.ok);
}
// ---- Polygonal aperture diffraction spikes (Issue #2 continued; Starburst/Spikes) ----
// Regular N-gon complex pupil, circumradius R samples, amplitude 1 inside / 0 outside.
// Edge normals at alpha_i = rotation + i*2pi/N, apothem a=R cos(pi/N); a ray at angle th
// meets the nearest edge at r_boundary = a / cos(delta), delta to the closest normal.
std::vector<std::complex<double>> polygon_pupil(int n, int radius_px, int sides, double rotation) {
    const double PI=std::acos(-1.0);
    std::vector<std::complex<double>> p((size_t)n*n, {0.0,0.0});
    double cc=(n-1)*0.5;
    double apothem=radius_px*std::cos(PI/sides);
    double sector=2.0*PI/sides;
    for(int y=0;y<n;++y) for(int x=0;x<n;++x){
        double dx=x-cc, dy=y-cc, r=std::sqrt(dx*dx+dy*dy);
        if(r<1e-9){ p[(size_t)y*n+x]={1.0,0.0}; continue; }
        double th=std::atan2(dy,dx); if(th<0) th+=2*PI;
        double kd=std::round((th-rotation)/sector);
        double alpha=rotation+kd*sector; // closest edge-normal angle
        double delta=th-alpha;
        while(delta> PI) delta-=2*PI;
        while(delta<-PI) delta+=2*PI;
        double c=std::cos(delta);
        if(c>0.0 && r<=apothem/c) p[(size_t)y*n+x]={1.0,0.0};
    }
    return p;
}
struct SpikeResult {
    double cross_ratio=0, flux=0; long long open_count=0;
    int predicted_rays=0; bool found=false;
};
// FFT a polygon pupil and measure diffraction-spike energy. For an axis-aligned 4-edge
// (square) aperture the edge normals are the x/y axes, so the Fraunhofer pattern is a
// sinc^2*sinc^2 cross: compare per-pixel PSF energy in wedges around the 0/90/180/270 deg
// spike axes vs the 45/135/... diagonal gaps, over an annulus outside the central lobe.
// cross_ratio is square/cross-specific; other blade counts should use predicted_rays/flux.
SpikeResult spike_diffraction(int n, int radius_px, int sides, double rotation) {
    SpikeResult res;
    auto pupil=polygon_pupil(n,radius_px,sides,rotation);
    for(const auto& z:pupil) if(z.real()!=0.0) ++res.open_count;
    auto F=fft2(pupil,n);
    const double PI=std::acos(-1.0);
    const int r_lo=12, r_hi=n/4;
    const double wedge=15.0*PI/180.0;
    double axis_sum=0, gap_sum=0; long long axis_n=0, gap_n=0;
    auto angdist=[&](double a,double b){ double d=std::fmod(std::abs(a-b),2*PI); return d>PI?2*PI-d:d; };
    for(int y=0;y<n;++y) for(int x=0;x<n;++x){
        const auto& v=F[(size_t)y*n+x];
        double I=v.real()*v.real()+v.imag()*v.imag();
        res.flux+=I;
        int fy=y<n/2?y:y-n, fx=x<n/2?x:x-n;
        double r=std::sqrt((double)fx*fx+(double)fy*fy);
        if(r<r_lo || r>r_hi) continue;
        double th=std::atan2((double)fy,(double)fx); if(th<0) th+=2*PI;
        double dAxis=1e9, dDiag=1e9;
        for(int k=0;k<4;++k){
            dAxis=std::min(dAxis, angdist(th, k*PI/2));
            dDiag=std::min(dDiag, angdist(th, PI/4.0+k*PI/2));
        }
        if(dAxis<wedge){ axis_sum+=I; ++axis_n; }
        else if(dDiag<wedge){ gap_sum+=I; ++gap_n; }
    }
    double axis_pp = axis_n? axis_sum/(double)axis_n : 0.0;
    double gap_pp  = gap_n?  gap_sum/(double)gap_n  : 0.0;
    res.cross_ratio = gap_pp>0 ? axis_pp/gap_pp : 0.0;
    // Even N: opposite parallel edge pairs overlap -> N visible rays; odd N: 2N (no parallels).
    res.predicted_rays = (sides%2==0) ? sides : 2*sides;
    res.found = axis_n>0 && gap_n>0 && res.cross_ratio>0.0;
    return res;
}
// ---- Veiling glare / wide stray-light (Issue #9, wide-component approximation) ----
// Unresolved internal reflections and scatter redistribute a fraction of scene light
// broadly. The extreme "full-screen average mixing" proxy (led-research exp.103 store
// approximation; Imatest EOS 20D veiling-glare baseline ~0.391%) sends fraction g of every
// pixel's light to the frame-wide mean: out = (1-g)*in + g*mean(in). Energy conserving
// (sum out = sum in, since g*N*mean = g*sum(in)); a uniform field is unchanged. This models
// only the WIDE component; discrete double-reflection ghosts, Fresnel/coating wavelength and
// path contribution upper-bounds are the local-peak Issue #9 study and are not represented.
double plane_mean(const std::vector<double>& a) {
    if (a.empty()) return 0.0;
    double s=0.0; for(double v:a) s+=v; return s/(double)a.size();
}
void veiling_glare_mix(std::vector<double>& a, double g) {
    if (a.empty() || g<=0.0) return;
    double m=plane_mean(a);
    for(double& v:a) v=(1.0-g)*v + g*m;
}
// ---- Diffraction-limited incoherent MTF / resolution (Issue #2: 解像度/MTF) ----
// Incoherent circular-pupil OTF is the normalized pupil autocorrelation; its closed form
// in x=f/f_c (f_c=1/(lambda N_f) incoherent cutoff) is the diffraction MTF below.
double diffraction_mtf_norm(double x) {
    const double PI=std::acos(-1.0);
    if (!(x>0.0)) return 1.0; // x<=0 (and x==0): MTF(0)=1
    if (x>=1.0) return 0.0;   // at/beyond the incoherent cutoff
    double root=std::sqrt(std::max(0.0,1.0-x*x));
    return (2.0/PI)*(std::acos(x) - x*root);
}
double diffraction_cutoff_cycles_mm(double lambda_nm, double f_number) {
    double lambda_mm=lambda_nm*1e-6; // nm -> mm
    return 1.0/(lambda_mm*f_number); // f_c = 1/(lambda N_f), cycles/mm
}
double cycles_mm_to_cycles_px(double cyc_mm, double pixel_pitch_um) {
    return cyc_mm*(pixel_pitch_um*1e-3); // pitch um -> mm
}
// Normalized frequency x50 where MTF=0.5 (bisection; MTF is monotone decreasing on [0,1]).
double diffraction_mtf50_x() {
    double lo=0.0, hi=1.0; // MTF(lo)=1>0.5, MTF(hi)=0<0.5
    for(int it=0;it<60;++it){
        double mid=(lo+hi)*0.5;
        if(diffraction_mtf_norm(mid)>0.5) lo=mid; else hi=mid;
    }
    return (lo+hi)*0.5;
}
// Natural lens vignetting (Issue #10 peripheral-illumination metric; #7 lens model).
// Ideal cosine-fourth law E(r)/E(0)=cos^4(theta) for the chief-ray field angle theta
// (NIST radiometry / cos4 law; image-plane form (1+(r/f)^2)^-2). theta(r) is mapped linearly
// from normalised image radius (0 centre -> theta_corner at the half-diagonal); the exact
// rectilinear geometry theta=atan(r/f) needs focal length + sensor dimensions and is deferred
// to real-lens/RAW comparison (Issues #1/#7/#10). Multiplicative achromatic pre-CFA lens-shading
// mask on the linear optical image. Mechanical barrel/hood clipping, pupil aberration and
// telecentric microlens/pixel shading are NOT modelled. theta_corner<=0 is identity (off).
void apply_vignetting(std::vector<std::array<double,3>>& rgb, int w, int h, double corner_angle_deg) {
    if (corner_angle_deg<=0.0 || rgb.empty() || w<=0 || h<=0) return;
    const double PI=std::acos(-1.0);
    double th_corner=corner_angle_deg*PI/180.0;
    if (th_corner<=0.0) return;
    double cx=(w-1)*0.5, cy=(h-1)*0.5;
    double r_corner=std::sqrt(cx*cx+cy*cy);
    if (r_corner<=0.0) return;
    for(int y=0;y<h;++y) for(int x=0;x<w;++x){
        double dx=x-cx, dy=y-cy, r=std::sqrt(dx*dx+dy*dy);
        double th=th_corner*(r/r_corner);
        double c=std::cos(th); if(c<0.0) c=0.0; // valid for normal/rectilinear range th<~90 deg
        double f=c*c*c*c; // cos^4
        size_t i=(size_t)y*w+x;
        for(int ch=0;ch<3;++ch) rgb[i][ch]*=f;
    }
}
std::array<double,3> illuminant_eps(const std::string& illuminant, double temp, double mono_nm, double photons, double step) {
    auto gg=spectral::make_grid(step);
    std::vector<double> S = illuminant=="blackbody" ? spectral::spectrum_blackbody(gg,temp)
                        : illuminant=="flat" ? spectral::spectrum_flat_n(gg)
                        : spectral::spectrum_mono(gg,mono_nm);
    return spectral::channel_electrons_per_sec(gg,S,photons);
}
int dominant_bin(const std::vector<std::complex<double>>& X) { // excludes DC and Nyquist
    int n=(int)X.size(), best=1; double ba=-1;
    for(int k=1;k<n/2;++k){ double a=std::abs(X[k]); if(a>ba){ba=a;best=k;} }
    return best;
}
// Sensor chain: light+dark charge -> noise -> saturation -> ADC (with black pedestal) -> DN.
// Colour (Bayer CFA) is applied by the caller choosing per-pixel electron rates.
struct Sensor {
    double electrons_per_sec_at_unit = 4e7; // incident rate when light intensity == 1.0
    double full_well_e = 10000.0;           // saturation, electrons
    double read_noise_e = 5.0;              // Gaussian read noise, electrons (rms)
    int bits = 12;                          // output depth, 1..16
    bool poisson_shot = false;              // false: Gaussian sqrt(e) approx; true: exact Poisson
    double dark_e_per_sec = 0.0;            // dark current generated during exposure, e-/s
    double black_level_dn = 0.0;            // ADC pedestal in DN (eats saturation headroom)
    double electrons(double mean, double exposure, double scene) const {
        return mean * scene * exposure * electrons_per_sec_at_unit;
    }
    double dark_electrons(double exposure) const { return dark_e_per_sec * exposure; }
    uint16_t quantize(double e) const {
        double sat = std::min(e, full_well_e); // charge saturates above full well; read noise may go negative
        double max_dn = static_cast<double>((1u << bits) - 1u);
        double dn = std::llround(sat / full_well_e * max_dn + black_level_dn);
        return static_cast<uint16_t>(std::min(std::max(dn, 0.0), max_dn));
    }
    double dn_per_e() const { return static_cast<double>((1u << bits) - 1u) / full_well_e; }
    double step_e() const { return full_well_e / static_cast<double>((1u << bits) - 1u); }
    // Uniform-rounding quantisation variance (valid only with enough analogue dither).
    double quant_var_e() const { double s=step_e(); return s*s/12.0; }
    int max_dn() const { return (int)((1u << bits) - 1u); }
    // Shot noise as Gaussian with sigma=sqrt(e) (Poisson approximation), plus read noise.
    double noisy_electrons(double e, std::mt19937& rng) const {
        if (poisson_shot) {
            std::poisson_distribution<long long> p(std::llround(std::max(e, 0.0)));
            std::normal_distribution<double> rn(0.0, read_noise_e);
            return p(rng) + rn(rng);
        }
        double sigma = std::sqrt(std::max(e, 0.0) + read_noise_e * read_noise_e);
        std::normal_distribution<double> n(0.0, sigma);
        return e + n(rng);
    }
    // Fixed-pattern aware path: PRNU gain multiplies photo-charge, DSNU is a per-pixel
    // electron offset persistent over time. Shot noise acts on the total expected charge.
    uint16_t apply_charge(double signal_e, double dark_e, double gain, double dsnu_e, std::mt19937& rng) const {
        return quantize(noisy_electrons(signal_e * gain + dark_e + dsnu_e, rng));
    }
    uint16_t apply(double mean, double exposure, double scene, std::mt19937& rng) const {
        return apply_charge(electrons(mean, exposure, scene), dark_electrons(exposure), 1.0, 0.0, rng);
    }
};
// Per-pixel fixed pattern, drawn once and held fixed for the whole run (one sensor instance).
struct FixedPattern {
    std::vector<double> gain;    // 1 + N(0, prnu)
    std::vector<double> dsnu_e;  // N(0, dsnu_e_rms)
};
FixedPattern make_pattern(int n, double prnu, double dsnu_e_rms, std::mt19937& rng) {
    FixedPattern fp;
    fp.gain.resize(n); fp.dsnu_e.resize(n);
    std::normal_distribution<double> g(0.0, prnu), d(0.0, dsnu_e_rms);
    for(int i=0;i<n;++i){ fp.gain[i]=std::max(1.0+g(rng),0.0); fp.dsnu_e[i]=d(rng); }
    return fp;
}
// Temporal/spatial separation at one uniform signal level (EMVA-style):
// temporal_var_e = mean over pixels of per-pixel temporal variance (shot+read+quantisation);
// fpn_var_e = spatial variance of per-pixel temporal means, corrected by -temporal_var/nframes.
struct FpnStats { double mean_e, temporal_var_e, spatial_var_means_e, fpn_var_e; };
FpnStats simulate_fpn(const Sensor& s, const FixedPattern& fp, double signal_e, int nframes, std::mt19937& rng) {
    int n=(int)fp.gain.size();
    std::vector<double> sum(n,0.0), sumsq(n,0.0);
    double g=s.dn_per_e(), dark=0.0; // signal-only levels; fold any dark charge into signal_e
    for(int f=0;f<nframes;++f)
        for(int i=0;i<n;++i){
            double e=(s.apply_charge(signal_e,dark,fp.gain[i],fp.dsnu_e[i],rng)-s.black_level_dn)/g;
            sum[i]+=e; sumsq[i]+=e*e;
        }
    double temporal=0, mean_e=0;
    std::vector<double> pmean(n);
    for(int i=0;i<n;++i){
        double m=sum[i]/nframes; pmean[i]=m; mean_e+=m;
        temporal+=(sumsq[i]/nframes-m*m)*nframes/(nframes-1.0);
    }
    mean_e/=n; temporal/=n;
    double spatial=0; for(double m:pmean) spatial+=(m-mean_e)*(m-mean_e);
    spatial/= (n-1.0);
    return {mean_e, temporal, spatial, spatial-temporal/nframes};
}
// Photon-transfer statistics at one true electron level: temporal mean/variance of DN.
struct PtcPoint { double electrons_in, mean_dn, var_dn, mean_e, var_e; };
PtcPoint measure_ptc(const Sensor& s, double electrons, int n, std::mt19937& rng) {
    double sum=0, sumsq=0;
    for(int i=0;i<n;++i){ double dn=s.quantize(s.noisy_electrons(electrons,rng)); sum+=dn; sumsq+=dn*dn; }
    double mean=sum/n, var=(sumsq/n-mean*mean)*n/(n-1.0);
    double g=s.dn_per_e();
    return {electrons, mean, var, (mean-s.black_level_dn)/g, var/(g*g)};
}
int main(int argc, char** argv) {
 try {
    double f=1000, duty=.3, phase=0, row=20e-6, exposure=250e-6, tau=0, frame=0;
    int rows=1080, samples=4096;
    bool test=false, bench=false, ptc=false, dark_sweep=false, fpn_sweep=false, banding=false, quant_sweep=false;
    int ptc_samples=20000, fpn_side=128, fpn_frames=16;
    double prnu=0, dsnu_e=0;
    // Image/sensor mode (opt-in; default CSV-to-stdout behaviour is unchanged).
    std::string pgm_path, raw_path;
    int width=1920, height=0; // height defaults to --rows when unset
    double scene=1.0, eps=4e7, full_well=10000, read_noise=5, dark_eps=0, black_dn=0;
    int bits=12; unsigned seed=42; bool poisson_shot=false;
    bool bayer=false, demosaic=false, linear=false, wb_failure=false;
    std::string illuminant="blackbody", wb_mode="none", scene_pattern="uniform";
    double wb_r=1, wb_g=1, wb_b=1;
    double illum_temp=6500, illum_mono=550, photons_per_sec=1e8, spec_step=5.0;
    std::string psf_mode="none"; double f_number=2.8, pixel_pitch_um=1.0, psf_sigma_px=1.0;
    double ca_strength=0.0; // lateral chromatic aberration: fractional radial R/B magnification
    double vignetting_deg=0.0; // natural cos^4 lens vignetting corner half-field angle [deg], 0=off
    double distortion_k1=0.0; // radial geometric lens distortion (Brown-Conrady-style), 0=off
    double tangent_p1=0.0, tangent_p2=0.0; // Brown-Conrady decentering/tangential coefficients (Issue #7), 0=off
    double defocus_radius_px=0.0; // uniform geometric defocus (pillbox bokeh disk) radius in px, 0=off; no depth -> not real DoF
    int bokeh_blades=0; double bokeh_rotation_deg=0.0; // aperture polygon blades for geometric bokeh (0/<3 = circular), orientation in degrees
    double bloom_intensity=0.0, bloom_threshold_frac=0.8, bloom_glow_px=6.0; // highlight bloom/glow additive layer; intensity 0=off, threshold as fraction of full-well e
    bool diffraction_report=false; // Issue #2: FFT circular-aperture Airy diffraction report
    bool spike_report=false; // Issue #2: polygonal aperture diffraction spikes / Starburst report
    bool glare_report=false; // Issue #9: veiling-glare wide-component + black-target metric report
    bool mtf_report=false; // Issue #2: diffraction-limited MTF / resolution report
    bool psf_compress_report=false; // Issue #3: synthetic low-rank PSF/SVD compression research report
    bool wavefront_report=false; // Issue #2: Zernike wavefront aberration PSF / Strehl report
    bool otf_report=false; // Issue #2: numerical FFT OTF vs analytic diffraction MTF report
    bool dof_report=false; // Geometric DoF/CoC + defocus disk research report (OPTICS_RESEARCH)
    bool ee_report=false; // Encircled-energy / PSF tail metric report (Issue #2/#3)
    for (int i=1;i<argc;++i) {
        if (!std::strcmp(argv[i],"--test")) {test=true;continue;}
        if (!std::strcmp(argv[i],"--diffraction-report")) {diffraction_report=true;continue;}
        if (!std::strcmp(argv[i],"--spike-report")) {spike_report=true;continue;}
        if (!std::strcmp(argv[i],"--glare-report")) {glare_report=true;continue;}
        if (!std::strcmp(argv[i],"--mtf-report")) {mtf_report=true;continue;}
        if (!std::strcmp(argv[i],"--psf-compress-report")) {psf_compress_report=true;continue;}
        if (!std::strcmp(argv[i],"--wavefront-report")) {wavefront_report=true;continue;}
        if (!std::strcmp(argv[i],"--otf-report")) {otf_report=true;continue;}
        if (!std::strcmp(argv[i],"--dof-report")) {dof_report=true;continue;}
        if (!std::strcmp(argv[i],"--ee-report")) {ee_report=true;continue;}
        if (!std::strcmp(argv[i],"--bench")) {bench=true;continue;}
        if (!std::strcmp(argv[i],"--ptc")) {ptc=true;continue;}
        if (!std::strcmp(argv[i],"--dark-sweep")) {dark_sweep=true;continue;}
        if (!std::strcmp(argv[i],"--fpn-sweep")) {fpn_sweep=true;continue;}
        if (!std::strcmp(argv[i],"--banding")) {banding=true;continue;}
        if (!std::strcmp(argv[i],"--demosaic")) {demosaic=true;continue;}
        if (!std::strcmp(argv[i],"--linear")) {linear=true;continue;}
        if (!std::strcmp(argv[i],"--wb-failure")) {wb_failure=true;continue;}
        if (!std::strcmp(argv[i],"--scene-pattern")) {
            if (i+1>=argc) throw std::runtime_error("missing --scene-pattern value");
            const char* val=argv[++i];
            if (!std::strcmp(val,"uniform")||!std::strcmp(val,"blocks")) scene_pattern=val;
            else throw std::runtime_error("--scene-pattern must be uniform or blocks");
            continue;
        }
        if (!std::strcmp(argv[i],"--wb")) {
            if (i+1>=argc) throw std::runtime_error("missing --wb value");
            const char* val=argv[++i];
            if (!std::strcmp(val,"auto")||!std::strcmp(val,"manual")||!std::strcmp(val,"none")||!std::strcmp(val,"shades")||!std::strcmp(val,"grayedge")) wb_mode=val;
            else throw std::runtime_error("--wb must be auto, manual, none, shades or grayedge");
            continue;
        }
        if (!std::strcmp(argv[i],"--psf")) {
            if (i+1>=argc) throw std::runtime_error("missing --psf value");
            const char* val=argv[++i];
            if (!std::strcmp(val,"none")||!std::strcmp(val,"diffract")||!std::strcmp(val,"gaussian")) psf_mode=val;
            else throw std::runtime_error("--psf must be none, diffract or gaussian");
            continue;
        }
        if (!std::strcmp(argv[i],"--f-number") || !std::strcmp(argv[i],"--pixel-pitch-um") || !std::strcmp(argv[i],"--psf-sigma-px") || !std::strcmp(argv[i],"--ca") || !std::strcmp(argv[i],"--vignetting") || !std::strcmp(argv[i],"--distortion") || !std::strcmp(argv[i],"--tangent-p1") || !std::strcmp(argv[i],"--tangent-p2") || !std::strcmp(argv[i],"--defocus-blur") || !std::strcmp(argv[i],"--bokeh-blades") || !std::strcmp(argv[i],"--bokeh-rotation") || !std::strcmp(argv[i],"--bloom") || !std::strcmp(argv[i],"--bloom-threshold") || !std::strcmp(argv[i],"--bloom-glow")) {
            const char* flag=argv[i];
            if (i+1>=argc) throw std::runtime_error("missing optics value");
            double v=std::atof(argv[++i]);
            if (!std::strcmp(flag,"--f-number")) f_number=v;
            else if (!std::strcmp(flag,"--pixel-pitch-um")) pixel_pitch_um=v;
            else if (!std::strcmp(flag,"--ca")) ca_strength=v;
            else if (!std::strcmp(flag,"--vignetting")) vignetting_deg=v;
            else if (!std::strcmp(flag,"--distortion")) distortion_k1=v;
            else if (!std::strcmp(flag,"--tangent-p1")) tangent_p1=v;
            else if (!std::strcmp(flag,"--tangent-p2")) tangent_p2=v;
            else if (!std::strcmp(flag,"--defocus-blur")) defocus_radius_px=v;
            else if (!std::strcmp(flag,"--bokeh-blades")) bokeh_blades=(int)v;
            else if (!std::strcmp(flag,"--bokeh-rotation")) bokeh_rotation_deg=v;
            else if (!std::strcmp(flag,"--bloom")) bloom_intensity=v;
            else if (!std::strcmp(flag,"--bloom-threshold")) bloom_threshold_frac=v;
            else if (!std::strcmp(flag,"--bloom-glow")) bloom_glow_px=v;
            else psf_sigma_px=v;
            continue;
        }
        if (!std::strcmp(argv[i],"--quant-sweep")) {quant_sweep=true;continue;}
        if (!std::strcmp(argv[i],"--color-model") || !std::strcmp(argv[i],"--illuminant")) {
            if (i+1>=argc) throw std::runtime_error("missing value");
            bool iscm = !std::strcmp(argv[i],"--color-model");
            const char* val=argv[++i];
            if (iscm) {
                if (!std::strcmp(val,"bayer")) bayer=true;
                else if (!std::strcmp(val,"mono")) bayer=false;
                else throw std::runtime_error("--color-model must be mono or bayer");
            } else {
                if (!std::strcmp(val,"blackbody")||!std::strcmp(val,"flat")||!std::strcmp(val,"mono")) illuminant=val;
                else throw std::runtime_error("--illuminant must be blackbody, flat or mono");
            }
            continue;
        }
        if (!std::strcmp(argv[i],"--shot")) {
            if (i+1>=argc) throw std::runtime_error("missing --shot value");
            if (!std::strcmp(argv[++i],"gaussian")) poisson_shot=false;
            else if (!std::strcmp(argv[i],"poisson")) poisson_shot=true;
            else throw std::runtime_error("--shot must be gaussian or poisson");
            continue;
        }
        if (!std::strcmp(argv[i],"--image") || !std::strcmp(argv[i],"--raw16")) {
            if (i+1>=argc) throw std::runtime_error("missing output path");
            if (!std::strcmp(argv[i],"--image")) pgm_path = argv[++i]; else raw_path = argv[++i];
            continue;
        }
        if (i+1>=argc) throw std::runtime_error("missing option value");
        char* end=nullptr; double v=std::strtod(argv[++i], &end);
        if (*end || end==argv[i] || !std::isfinite(v)) throw std::runtime_error("invalid number");
        const char* key=argv[i-1];
        if (!std::strcmp(key,"--freq")) f=v; else if (!std::strcmp(key,"--duty")) duty=v;
        else if (!std::strcmp(key,"--phase")) phase=v; else if (!std::strcmp(key,"--row-us")) row=v*1e-6;
        else if (!std::strcmp(key,"--exposure-us")) exposure=v*1e-6; else if (!std::strcmp(key,"--tau-us")) tau=v*1e-6;
        else if (!std::strcmp(key,"--frame-us")) frame=v*1e-6;
        else if (!std::strcmp(key,"--rows") && v>=1 && v<=1000000 && std::floor(v)==v) rows=(int)v;
        else if (!std::strcmp(key,"--samples") && v>=1 && v<=10000000 && std::floor(v)==v) samples=(int)v;
        else if (!std::strcmp(key,"--width") && v>=1 && v<=100000 && std::floor(v)==v) width=(int)v;
        else if (!std::strcmp(key,"--height") && v>=1 && v<=100000 && std::floor(v)==v) height=(int)v;
        else if (!std::strcmp(key,"--scene")) scene=v;
        else if (!std::strcmp(key,"--signal-eps")) eps=v;
        else if (!std::strcmp(key,"--full-well-e")) full_well=v;
        else if (!std::strcmp(key,"--read-noise-e")) read_noise=v;
        else if (!std::strcmp(key,"--dark-eps")) dark_eps=v;
        else if (!std::strcmp(key,"--prnu")) prnu=v;
        else if (!std::strcmp(key,"--dsnu-e")) dsnu_e=v;
        else if (!std::strcmp(key,"--fpn-side") && v>=8 && v<=2048 && std::floor(v)==v) fpn_side=(int)v;
        else if (!std::strcmp(key,"--fpn-frames") && v>=2 && v<=1000 && std::floor(v)==v) fpn_frames=(int)v;
        else if (!std::strcmp(key,"--black-dn") && std::floor(v)==v) black_dn=v;
        else if (!std::strcmp(key,"--bits") && v>=1 && v<=16 && std::floor(v)==v) bits=(int)v;
        else if (!std::strcmp(key,"--seed") && v>=0 && v<=4294967295.0 && std::floor(v)==v) seed=(unsigned)v;
        else if (!std::strcmp(key,"--temp")) illum_temp=v;
        else if (!std::strcmp(key,"--mono-nm")) illum_mono=v;
        else if (!std::strcmp(key,"--photons-per-sec")) photons_per_sec=v;
        else if (!std::strcmp(key,"--step-nm")) spec_step=v;
        else if (!std::strcmp(key,"--wb-r")) wb_r=v;
        else if (!std::strcmp(key,"--wb-g")) wb_g=v;
        else if (!std::strcmp(key,"--wb-b")) wb_b=v;
        else if (!std::strcmp(key,"--ptc-samples") && v>=100 && v<=10000000 && std::floor(v)==v) ptc_samples=(int)v;
        else throw std::runtime_error("unknown option or invalid count");
    }
    if (f<=0 || duty<0 || duty>1 || row<0 || exposure<=0 || tau<0) throw std::runtime_error("invalid physical parameter");
    if (scene<0 || eps<0 || full_well<=0 || read_noise<0 || dark_eps<0 || black_dn<0 || black_dn>=(1<<bits) || prnu<0 || dsnu_e<0) throw std::runtime_error("invalid sensor parameter");
    if (illum_temp<=0 || photons_per_sec<0 || spec_step<0.5 || spec_step>50) throw std::runtime_error("invalid illuminant parameter");
    if (wb_r<0||wb_g<0||wb_b<0) throw std::runtime_error("invalid wb gain");
    if (demosaic && !bayer) throw std::runtime_error("--demosaic requires --color-model bayer");
    if (linear && !demosaic) throw std::runtime_error("--linear requires --demosaic");
    if (scene_pattern=="blocks" && !bayer) throw std::runtime_error("--scene-pattern blocks requires --color-model bayer");
    Sensor sensor{eps, full_well, read_noise, bits};
    sensor.poisson_shot = poisson_shot;
    sensor.dark_e_per_sec = dark_eps;
    sensor.black_level_dn = black_dn;
    PWM p{f,duty,phase};
    if (test) {
        std::mt19937 rng(42); std::uniform_real_distribution<double> U(0,1);
        double worst=0; int trials=500;
        for(int i=0;i<trials;++i) {PWM q{100+4900*U(rng),U(rng),2*U(rng)-1}; double t=.005*U(rng), e=(.05+2*U(rng))/q.frequency; worst=std::max(worst,std::abs(q.mean(t,e)-q.sampled(t,e,16384)));}
        double periodic=0, constant=0, filtered=0, filtered_ref=0;
        for(int i=0;i<80;++i) {
            PWM q{100+1900*U(rng), .05+.9*U(rng), U(rng)};
            double T=1/q.frequency, decay=T*(.02+2*U(rng));
            double a=std::exp(-q.duty*T/decay), b=std::exp(-(1-q.duty)*T/decay);
            double y0=b*(1-a)/(1-a*b), y1=1+(y0-1)*a;
            double start=T*U(rng), e=T*(.1+1.8*U(rng)), sum=0;
            for(int j=0;j<32768;++j) {
                double x=(start+(j+.5)*e/32768)*q.frequency+q.phase;
                double u=(x-std::floor(x))*T;
                sum += u<q.duty*T ? 1+(y0-1)*std::exp(-u/decay) : y1*std::exp(-(u-q.duty*T)/decay);
            }
            filtered_ref=std::max(filtered_ref,std::abs(q.filtered_mean(start,e,decay)-sum/32768));
        }
        for(int i=0;i<100;++i) {double t=i*13e-6; periodic=std::max(periodic,std::abs(p.mean(t,1/f)-duty)); PWM one{f,1,phase}; constant=std::max(constant,std::abs(one.mean(t,exposure)-1)); filtered=std::max(filtered,std::abs(p.filtered_mean(t,1/f,0.0001)-duty));}
        std::printf("random max_error=%.9g (%d cases, 16384 samples)\ninteger_period_error=%.9g constant_error=%.9g filtered_period_error=%.9g filtered_sample_error=%.9g\n",worst,trials,periodic,constant,filtered,filtered_ref);
        // Sensor chain checks: electrons, saturation and quantization are exact;
        // the noisy path is checked statistically against its noiseless electron count.
        Sensor s{4e7,10000,0,12};
        double e_full=s.electrons(1.0,250e-6,1.0); // 10000 e- == full well
        bool sensor_ok = std::abs(e_full-10000)<1e-6
            && s.quantize(0)==0 && s.quantize(10000)==4095 && s.quantize(5000)==2048
            && s.quantize(-1)==0 && s.quantize(20000)==4095;
        std::mt19937 srng(123); double dn_sum=0; const int sn=200000;
        Sensor noisy{4e7,10000,0,12}; // shot noise only
        for(int i=0;i<sn;++i) dn_sum+=noisy.apply(0.3,250e-6,1.0,srng); // e=3000
        double e_est=dn_sum/sn/4095.0*10000;
        sensor_ok = sensor_ok && std::abs(e_est-3000)<30; // ~13 sigma of the mean
        std::printf("sensor_e_full=%.9g sensor_noisy_e_est=%.9g (expected 3000) sensor_ok=%d\n",e_full,e_est,(int)sensor_ok);
        // Photon transfer: var_e should equal e + read^2 (+ ~0.5 e-^2 quantisation) away from the 0/full-well clips.
        Sensor ps{4e7,10000,5,12}; std::mt19937 prng(7); bool ptc_ok=true; double worst_var_rel=0;
        for(double lvl : {100.0,1000.0,5000.0}) {
            PtcPoint pt=measure_ptc(ps,lvl,100000,prng);
            double expected=lvl+25.0+0.5, rel=std::abs(pt.var_e-expected)/expected;
            worst_var_rel=std::max(worst_var_rel,rel);
            ptc_ok = ptc_ok && rel<0.03 && std::abs(pt.mean_e-lvl)<0.02*lvl;
            std::printf("ptc e=%.0f mean_e=%.6g var_e=%.6g expected_var=%.6g\n",lvl,pt.mean_e,pt.var_e,expected);
        }
        sensor_ok = sensor_ok && ptc_ok;
        std::printf("ptc_ok=%d worst_var_rel=%.4g\n",(int)ptc_ok,worst_var_rel);
        Sensor pois{4e7,10000,5,12,true};
        PtcPoint pp=measure_ptc(pois,1000.0,100000,prng);
        bool pois_ok = std::abs(pp.var_e-1025.5)/1025.5<0.03 && std::abs(pp.mean_e-1000)<20;
        sensor_ok = sensor_ok && pois_ok;
        std::printf("poisson_ptc mean_e=%.6g var_e=%.6g ok=%d\n",pp.mean_e,pp.var_e,(int)pois_ok);
        // Dark + pedestal: with black_dn >> read sigma in DN, dark stats are unclipped:
        // mean_e tracks dark_eps*t and var_e = dark_e + read^2. Without pedestal the t=0
        // point is truncated (half-normal), which the sweep exposes.
        Sensor ds{4e7,10000,5,12,false,1e6,256};
        bool dark_ok = std::abs(ds.dark_electrons(0.01)-10000)<1e-9
            && ds.quantize(0)==256 && ds.quantize(100000)==4095;
        PtcPoint dp=measure_ptc(ds,ds.dark_electrons(0.001),100000,prng); // 1000 dark e-
        dark_ok = dark_ok && std::abs(dp.mean_e-1000)<20 && std::abs(dp.var_e-1025.5)<31;
        Sensor ds0{4e7,10000,5,12,false,1e6,0};
        PtcPoint dp0=measure_ptc(ds0,0.0,100000,prng);
        dark_ok = dark_ok && dp0.var_e<15; // clipped half-normal, NOT read^2=25
        sensor_ok = sensor_ok && dark_ok;
        std::printf("dark_ptc pedestal mean_e=%.6g var_e=%.6g no_pedestal_t0_var=%.6g ok=%d\n",dp.mean_e,dp.var_e,dp0.var_e,(int)dark_ok);
        // Fixed pattern: temporal variance must stay at shot+read level while the
        // corrected spatial (FPN) variance recovers (prnu*e)^2 + dsnu^2.
        Sensor fs{4e7,10000,5,12}; fs.black_level_dn=256;
        std::mt19937 frng(99);
        FixedPattern fp=make_pattern(128*128,0.02,10.0,frng);
        FpnStats fst=simulate_fpn(fs,fp,5000.0,16,frng);
        double fpn_expected=100.0*100.0+100.0; // (0.02*5000)^2 + 10^2
        bool fpn_ok = std::abs(fst.fpn_var_e-fpn_expected)/fpn_expected<0.08
            && std::abs(fst.temporal_var_e-5025.5)/5025.5<0.05
            && std::abs(fst.mean_e-5000)<25;
        sensor_ok = sensor_ok && fpn_ok;
        std::printf("fpn mean_e=%.6g temporal_var=%.6g fpn_var=%.6g expected_fpn=%.6g ok=%d\n",fst.mean_e,fst.temporal_var_e,fst.fpn_var_e,fpn_expected,(int)fpn_ok);
        // Banding spectrum: FFT machinery on a synthetic tone, alias folding in closed
        // form, and the PWM row signal whose fundamental must land on the predicted bin.
        bool band_ok=true;
        {
            const int n=256; std::vector<std::complex<double>> a(n);
            for(int i=0;i<n;++i) a[i]=std::cos(2*std::acos(-1.0)*17*i/n);
            auto S=fft(a); int b=dominant_bin(S);
            band_ok = band_ok && b==17 && std::abs(2.0*std::abs(S[b])/n-1.0)<1e-9;
        }
        band_ok = band_ok && std::abs(alias_cycles_per_row(1000,20e-6)-0.02)<1e-12
            && std::abs(alias_cycles_per_row(60000,20e-6)-0.20)<1e-12
            && std::abs(alias_cycles_per_row(90000,20e-6)-0.20)<1e-12
            && std::abs(alias_cycles_per_row(50000,20e-6))<1e-12;
        {
            PWM bp{976.5625,0.3,0.0}; // f*row = 0.01953125 cycles/row -> bin 20 at n=1024
            auto sig=row_signal(bp,0.0,0.0,20e-6,250e-6,1024);
            std::vector<std::complex<double>> X(1024);
            for(int i=0;i<1024;++i) X[i]=sig[i];
            X=fft(X); int b=dominant_bin(X);
            double amp=2.0*std::abs(X[b])/1024;
            band_ok = band_ok && b==20 && amp>0.05;
            std::printf("banding dominant_bin=%d amplitude=%.9g predicted_bin=20\n",b,amp);
        }
        sensor_ok = sensor_ok && band_ok;
        std::printf("banding_ok=%d\n",(int)band_ok);
        // Quantisation: with a perfectly dithered ramp the error variance is step^2/12
        // exactly; crossover bit depth is where that falls to the read-noise variance.
        bool quant_ok=true; double worst_q_rel=0;
        for(int b : {8,10,12,14}) {
            Sensor qs{4e7,10000,5,b};
            double g=qs.dn_per_e(), mean=0, m2=0; long long cnt=0;
            for(double e=0;e<=10000;e+=0.05){ double err=qs.quantize(e)/g-e; mean+=err; m2+=err*err; ++cnt; }
            mean/=cnt; m2=m2/cnt-mean*mean;
            double rel=std::abs(m2-qs.quant_var_e())/qs.quant_var_e();
            worst_q_rel=std::max(worst_q_rel,rel);
            quant_ok = quant_ok && rel<0.02;
            std::printf("quant bits=%d ramp_var_e=%.9g expected=%.9g rel=%.4g\n",b,m2,qs.quant_var_e(),rel);
        }
        int crossover_bits=-1;
        for(int b=1;b<=16;++b){ Sensor qs{4e7,10000,5,b}; if(qs.quant_var_e()<=25.0){crossover_bits=b;break;} }
        quant_ok = quant_ok && crossover_bits==10;
        sensor_ok = sensor_ok && quant_ok;
        std::printf("quant_ok=%d crossover_bits=%d worst_rel=%.4g\n",(int)quant_ok,crossover_bits,worst_q_rel);
        // Colour chain: Bayer RGGB assignment and illuminant-dependent channel electrons.
        bool color_ok = bayer_channel(0,0)==0 && bayer_channel(1,0)==1 && bayer_channel(0,1)==1 && bayer_channel(1,1)==2
            && bayer_channel(2,0)==0 && bayer_channel(3,3)==2;
        {
            auto g5=spectral::make_grid(5.0);
            auto e3200=spectral::channel_electrons_per_sec(g5,spectral::spectrum_blackbody(g5,3200),1e8);
            auto e6500=spectral::channel_electrons_per_sec(g5,spectral::spectrum_blackbody(g5,6500),1e8);
            auto emono=spectral::channel_electrons_per_sec(g5,spectral::spectrum_mono(g5,630.0),1e8);
            color_ok = color_ok && e3200[2]<e6500[2] && e3200[0]>e6500[0]
                && std::abs(emono[0]-0.55e8)/0.55e8<1e-12;
            std::printf("color 3200K eps RGB=%.9g,%.9g,%.9g 6500K=%.9g,%.9g,%.9g mono630R=%.9g\n",
                e3200[0],e3200[1],e3200[2],e6500[0],e6500[1],e6500[2],emono[0]);
        }
        sensor_ok = sensor_ok && color_ok;
        std::printf("color_ok=%d\n",(int)color_ok);
        // Demosaic + WB: a constant RGB scene must be recovered exactly at every pixel,
        // and gray-world WB must then equalise the channel means.
        bool dem_ok=true;
        {
            const int w=16,h=16;
            std::vector<uint16_t> mos((size_t)w*h);
            const uint16_t scene_dn[3]={2000,1000,500};
            for(int y=0;y<h;++y) for(int x=0;x<w;++x) mos[(size_t)y*w+x]=scene_dn[bayer_channel(x,y)];
            auto rgb=demosaic_bilinear(mos,w,h);
            // Interior pixels must be exact; border pixels use clamped neighbours (documented).
            for(int y=1;y<h-1;++y) for(int x=1;x<w-1;++x){
                auto& p=rgb[(size_t)y*w+x];
                dem_ok = dem_ok && std::abs(p[0]-2000)<1e-9 && std::abs(p[1]-1000)<1e-9 && std::abs(p[2]-500)<1e-9;
            }
            std::vector<std::array<double,3>> flat((size_t)w*h,{2000,1000,500});
            auto gains=wb_auto_gains(flat);
            apply_wb(flat,gains,4095);
            double target=(2000.0+1000.0+500.0)/3.0;
            for(auto& p:flat) dem_ok = dem_ok && std::abs(p[0]-target)<1e-6 && std::abs(p[1]-target)<1e-6 && std::abs(p[2]-target)<1e-6;
            std::printf("demosaic gains=%.9g,%.9g,%.9g target=%.9g\n",gains[0],gains[1],gains[2],target);
            // Manual gain clamps at max DN.
            std::vector<std::array<double,3>> one{{3000,1000,500}};
            apply_wb(one,{2,1,1},4095);
            dem_ok = dem_ok && one[0][0]==4095;
        }
        sensor_ok = sensor_ok && dem_ok;
        std::printf("demosaic_ok=%d\n",(int)dem_ok);
        // Linear-domain pipeline: subtract pedestal, demosaic/WB on electrons, requantise.
        // With black=256 DN the DN-domain gray-world gains are biased toward 1 by the
        // common pedestal; the electron-domain gains must recover the ideal ones.
        bool lin_ok=true;
        {
            const int w=16,h=16;
            Sensor ls{4e7,10000,5,12}; ls.black_level_dn=256;
            const double scene_e[3]={2000,1000,500};
            std::vector<uint16_t> mosdn((size_t)w*h);
            for(int y=0;y<h;++y) for(int x=0;x<w;++x) mosdn[(size_t)y*w+x]=ls.quantize(scene_e[bayer_channel(x,y)]);
            double g=ls.dn_per_e();
            std::vector<double> em((size_t)w*h);
            for(size_t i=0;i<em.size();++i) em[i]=(mosdn[i]-ls.black_level_dn)/g;
            auto ergb=demosaic_bilinear(em,w,h);
            auto drgb=demosaic_bilinear(mosdn,w,h);
            // interior: electrons recovered to within half a quantisation step
            for(int y=1;y<h-1;++y) for(int x=1;x<w-1;++x){
                auto& p=ergb[(size_t)y*w+x];
                lin_ok = lin_ok && std::abs(p[0]-2000)<ls.step_e()/2+1e-9 && std::abs(p[1]-1000)<ls.step_e()/2+1e-9 && std::abs(p[2]-500)<ls.step_e()/2+1e-9;
            }
            std::vector<std::array<double,3>> din, ein;
            for(int y=1;y<h-1;++y) for(int x=1;x<w-1;++x){ din.push_back(drgb[(size_t)y*w+x]); ein.push_back(ergb[(size_t)y*w+x]); }
            auto lgains=wb_auto_gains(ein);
            double ideal[3]={(3500.0/3)/2000,(3500.0/3)/1000,(3500.0/3)/500};
            lin_ok = lin_ok && std::abs(lgains[2]-ideal[2])/ideal[2]<0.02;
            auto dgains=wb_auto_gains(din);
            lin_ok = lin_ok && std::abs(dgains[2]-ideal[2])/ideal[2]>0.20; // DN-domain B gain badly biased by pedestal
            apply_wb(ergb,lgains,ls.full_well_e);
            for(int y=1;y<h-1;++y) for(int x=1;x<w-1;++x){
                auto& p=ergb[(size_t)y*w+x];
                for(int c=0;c<3;++c){
                    double back=(ls.quantize(p[c])-ls.black_level_dn)/g;
                    lin_ok = lin_ok && std::abs(back-3500.0/3)<5.0;
                }
            }
            std::printf("linear gains=%.9g,%.9g,%.9g dn_gains=%.9g,%.9g,%.9g idealB=%.9g\n",lgains[0],lgains[1],lgains[2],dgains[0],dgains[1],dgains[2],ideal[2]);
        }
        sensor_ok = sensor_ok && lin_ok;
        std::printf("linear_ok=%d\n",(int)lin_ok);
        // Gray-world failure: with only neutral patches GW gains equal the ideal
        // (neutral-patch) gains; with coloured patches they must visibly miss.
        bool wbf_ok=true;
        {
            auto eps_c=illuminant_eps("blackbody",6500,550,1e8,5.0);
            auto colored=evaluate_wb_methods(eps_c,250e-6,128,128,true);
            auto uniform=evaluate_wb_methods(eps_c,250e-6,128,128,false);
            wbf_ok = wbf_ok && uniform.spread_pct<0.01
                && colored.spread_pct>15.0 && colored.spread_pct<35.0
                && std::abs(uniform.gains_gw[2]-uniform.gains_ideal[2])/uniform.gains_ideal[2]<1e-9;
            std::printf("wb_failure uniform_spread=%.9g%% colored_spread=%.9g%% neutral_after_gw=%.9g,%.9g,%.9g\n",
                uniform.spread_pct,colored.spread_pct,colored.neutral_after_gw[0],colored.neutral_after_gw[1],colored.neutral_after_gw[2]);
        }
        sensor_ok = sensor_ok && wbf_ok;
        std::printf("wb_failure_ok=%d\n",(int)wbf_ok);
        // Estimator comparison on the coloured patch scene and the uniform control.
        // Gray-world and shades-of-gray recover the ideal (neutral-patch) gains on the
        // uniform control (<1% residual); on the coloured chart gray-world leaves a
        // 15..25% residual and shades-of-gray (Minkowski p=4) cuts it to 8..15%.
        // First-order gray-edge is edge based: it needs textured scenes whose edges
        // average to achromatic. These flat synthetic charts violate that, so its
        // failure is characterised here rather than asserted as a win -- on the
        // coloured Mondrian the chromatic patch borders bias it past gray-world
        // (ge>gw, measured ~76% vs ~20%), and on the textureless uniform control the
        // gradient is zero so the estimate is degenerate and it does not recover the
        // gains (uniform ge residual stays large, unit-gain fallback).
        bool est_ok=true;
        {
            auto eps_c=illuminant_eps("blackbody",6500,550,1e8,5.0);
            auto colored=evaluate_wb_methods(eps_c,250e-6,128,128,true);
            auto uniform=evaluate_wb_methods(eps_c,250e-6,128,128,false);
            est_ok = est_ok && uniform.spread_pct<1.0 && uniform.spread_sog_pct<1.0
                && colored.spread_pct>15.0 && colored.spread_pct<25.0
                && colored.spread_sog_pct>8.0 && colored.spread_sog_pct<15.0
                && colored.spread_ge_pct>colored.spread_pct
                && uniform.spread_ge_pct>1.0;
            std::printf("estimator colored gw=%.4g sog=%.4g ge=%.4g uniform gw=%.4g sog=%.4g ge=%.4g\n",
                colored.spread_pct,colored.spread_sog_pct,colored.spread_ge_pct,
                uniform.spread_pct,uniform.spread_sog_pct,uniform.spread_ge_pct);
        }
        sensor_ok = sensor_ok && est_ok;
        std::printf("estimator_ok=%d\n",(int)est_ok);
        // Optical PSF unit checks (deterministic, no RNG): kernel normalisation, flux
        // conservation on uniform and interior-delta fields, and diffraction width scaling.
        bool optics_ok=true;
        {
            std::vector<double> k=gaussian_kernel_1d(2.0);
            double ksum=0.0; for(double v:k) ksum+=v;
            optics_ok = optics_ok && std::abs(ksum-1.0)<1e-12;
            const int OW=48, OH=48; const size_t ON=(size_t)OW*OH;
            std::vector<double> uni(ON,100.0);
            blur_plane(uni,OW,OH,2.0);
            double udev=0.0; for(double v:uni) udev=std::max(udev,std::abs(v-100.0));
            optics_ok = optics_ok && udev<1e-8;
            auto delta_blur=[&](double sig){ std::vector<double> d(ON,0.0); d[(size_t)(OH/2)*OW+OW/2]=1.0; blur_plane(d,OW,OH,sig); return d; };
            auto vpeak=[](const std::vector<double>& d){ double p=0.0; for(double v:d) p=std::max(p,v); return p; };
            auto vsum=[](const std::vector<double>& d){ double s=0.0; for(double v:d) s+=v; return s; };
            std::vector<double> d1=delta_blur(1.0), d3=delta_blur(3.0);
            double f1=vsum(d1), f3=vsum(d3), p1=vpeak(d1), p3=vpeak(d3);
            optics_ok = optics_ok && std::abs(f1-1.0)<1e-9 && std::abs(f3-1.0)<1e-9 && p3<p1;
            double sR=diffraction_sigma_um(630,2.8), sB=diffraction_sigma_um(470,2.8);
            double sN2=diffraction_sigma_um(550,2.8), sN8=diffraction_sigma_um(550,8.0);
            optics_ok = optics_ok && sR>sB && sN8>sN2 && std::abs(sR-0.44*0.630*2.8)<1e-9;
            std::printf("optics kernel_sum=%.9g uniform_dev=%.3g delta_flux=%.9g,%.9g delta_peak=%.4g,%.4g diff_sigma_um R=%.4g B=%.4g N2.8=%.4g N8=%.4g\n",
                ksum,udev,f1,f3,p1,p3,sR,sB,sN2,sN8);
        }
        sensor_ok = sensor_ok && optics_ok;
        std::printf("optics_ok=%d\n",(int)optics_ok);
        // Lateral CA warp checks (deterministic): an off-axis delta at radius r=10 moves to
        // r'=s*r under radial magnification (outward for s=1.1, inward for s=0.9), an on-axis
        // delta is fixed, and s=1 is identity. Bilinear blob centroid is the measured position.
        bool ca_ok=true;
        {
            const int CW=49, CH=49; const size_t CN=(size_t)CW*CH; const double CC=(CW-1)*0.5;
            auto centroid=[&](const std::vector<double>& d){
                double sx=0,sy=0,ss=0;
                for(int y=0;y<CH;++y) for(int x=0;x<CW;++x){ double v=d[(size_t)y*CW+x]; sx+=v*x; sy+=v*y; ss+=v; }
                return std::array<double,3>{ss>0?sx/ss:CC, ss>0?sy/ss:CC, ss};
            };
            auto warp_delta=[&](int dx,int dy,double s){
                std::vector<double> src(CN,0.0), dst;
                src[(size_t)((int)CC+dy)*CW+((int)CC+dx)]=1.0;
                warp_radial_scale_plane(src,dst,CW,CH,s);
                return dst;
            };
            auto c11=centroid(warp_delta(10,0,1.1));
            auto c09=centroid(warp_delta(10,0,0.9));
            auto cid=centroid(warp_delta(10,0,1.0));
            auto cc =centroid(warp_delta(0,0,1.1));
            ca_ok = ca_ok && std::abs(c11[0]-(CC+11))<0.6 && std::abs(c11[1]-CC)<0.6;
            ca_ok = ca_ok && std::abs(c09[0]-(CC+9))<0.6  && std::abs(c09[1]-CC)<0.6;
            ca_ok = ca_ok && std::abs(cid[0]-(CC+10))<0.6 && std::abs(cid[1]-CC)<0.6;
            ca_ok = ca_ok && std::abs(cc[0]-CC)<0.6 && std::abs(cc[1]-CC)<0.6;
            std::printf("ca centroid r10: s1.1=(%.3f,%.3f) s0.9=(%.3f,%.3f) id=(%.3f,%.3f) onaxis=(%.3f,%.3f) expect_x %.1f/%.1f/%.1f/%.1f\n",
                c11[0],c11[1],c09[0],c09[1],cid[0],cid[1],cc[0],cc[1], CC+11,CC+9,CC+10,CC);
        }
        sensor_ok = sensor_ok && ca_ok;
        std::printf("ca_ok=%d\n",(int)ca_ok);
        // Issue #2 wave-optics: FFT circular-pupil Airy PSF first dark ring vs 1.22 lambda/D
        // (FFT bin radius 0.61 n/a) and unnormalized-FFT Parseval flux conservation.
        bool wave_ok=true;
        {
            AiryResult w=airy_diffraction(512,32);
            double parseval=(double)512*512*(double)w.open_count;
            double flux_rel=w.flux>0.0 ? std::abs(w.flux-parseval)/parseval : 1.0;
            double ring_rel=(w.found && w.r_pred_px>0.0) ? std::abs(w.r_min_px/w.r_pred_px-1.0) : 1.0;
            // Observed FFT/bin discretisation error is ~2.5% on the 512/32 grid; guard at 8%.
            wave_ok = w.found && w.open_count>0 && ring_rel<0.08 && flux_rel<1e-8;
            std::printf("waveopt ring_meas=%.3f ring_pred=%.3f ring_rel=%.4g parseval_rel=%.3g open=%lld wave_ok=%d\n",
                w.r_min_px,w.r_pred_px,ring_rel,flux_rel,w.open_count,(int)wave_ok);
        }
        sensor_ok = sensor_ok && wave_ok;
        std::printf("wave_ok=%d\n",(int)wave_ok);
        // Polygonal aperture diffraction spikes (Issue #2 / Starburst): an axis-aligned square
        // pupil FFT is sinc^2*sinc^2 with a bright cross along the edge-normal (x/y) axes;
        // axis wedge PSF energy must dominate the 45 deg diagonal gaps over a high-freq annulus.
        bool spike_ok=true;
        {
            SpikeResult s=spike_diffraction(512,32,4,0.0);
            spike_ok = s.found && s.open_count>0 && s.predicted_rays==4 && s.cross_ratio>3.0;
            std::printf("spikeopt square rays=%d open=%lld cross_ratio=%.4g spike_ok=%d\n",
                s.predicted_rays,s.open_count,s.cross_ratio,(int)spike_ok);
        }
        sensor_ok = sensor_ok && spike_ok;
        std::printf("spike_ok=%d\n",(int)spike_ok);
        // Issue #9 wide veiling-glare full-average mixing: energy conservation, uniform-field
        // identity, and the 1-black-pixel/100x100-white target ratio reproducing ~0.391%.
        bool glare_ok=true;
        {
            const int GS=100; const double G=0.00391;
            std::vector<double> f((size_t)GS*GS,1.0);
            f[(size_t)(GS/2)*GS+(GS/2)]=0.0;
            double s0=0.0; for(double v:f) s0+=v;
            std::vector<double> m=f; veiling_glare_mix(m,G);
            double s1=0.0; for(double v:m) s1+=v;
            std::vector<double> u((size_t)GS*GS,0.7); veiling_glare_mix(u,G);
            double udev=0.0; for(double v:u) udev=std::max(udev,std::abs(v-0.7));
            double black=m[(size_t)(GS/2)*GS+(GS/2)];
            double wsum=0.0; long long wn=0;
            for(int y=0;y<GS;++y) for(int x=0;x<GS;++x){
                if(x==GS/2 && y==GS/2) continue;
                wsum+=m[(size_t)y*GS+x]; ++wn;
            }
            double white=wn?wsum/(double)wn:1.0;
            double ratio=white>0.0? black/white : 0.0;
            double flux_rel=s0>0.0? std::abs(s1-s0)/s0 : 1.0;
            // finite-N (one black in 10000 white) full-average mix with G=0.00391 -> 0.39096%.
            glare_ok = std::abs(ratio-0.0039096)<2e-6 && flux_rel<1e-9 && udev<1e-12 && white>0.99;
            std::printf("glare black1/white=%.6g (%.4f%%) g=%.4g flux_rel=%.3g uniform_dev=%.2g glare_ok=%d\n",
                ratio,100.0*ratio,G,flux_rel,udev,(int)glare_ok);
        }
        sensor_ok = sensor_ok && glare_ok;
        std::printf("glare_ok=%d\n",(int)glare_ok);
        // Issue #2 resolution/MTF: analytic incoherent circular-pupil diffraction MTF.
        bool mtf_ok=true;
        {
            double x50=diffraction_mtf50_x();
            double m0=diffraction_mtf_norm(0.0), m1=diffraction_mtf_norm(1.0);
            double mh=diffraction_mtf_norm(0.5), m4=diffraction_mtf_norm(0.4);
            bool mono=true; double prev=2.0;
            for(int i=0;i<=20;++i){ double v=diffraction_mtf_norm(i/20.0); if(v>prev+1e-12) mono=false; prev=v; }
            double fc_mm=diffraction_cutoff_cycles_mm(550.0,2.8);
            double fc_px=cycles_mm_to_cycles_px(fc_mm,1.0);
            double N_cross=2.0*1.0/(550.0*1e-3); // pitch/lambda both um (1.0um pitch, 0.55um lambda)
            // Known diffraction MTF values: MTF(0.5 f_c)~0.391, MTF(0.4 f_c)~0.505, MTF50~0.40 f_c;
            // f_c=1/(lambda N)=649 cy/mm at 550nm/F2.8 -> 0.649 cy/px at 1um pitch; Nyquist cross N~3.64.
            mtf_ok = m0>0.999 && m1<1e-9 && mh>0.38 && mh<0.40 && m4>0.49 && m4<0.52
                     && x50>0.38 && x50<0.43 && mono
                     && std::abs(fc_mm-649.4)<2.0 && std::abs(fc_px-0.649)<0.01 && std::abs(N_cross-3.636)<0.01;
            std::printf("mtf MTF0=%.4g MTF1=%.4g MTF(0.4)=%.4g MTF(0.5)=%.4g x50=%.4g fc_mm=%.2f fc_px=%.4g Ncross=%.3f mono=%d mtf_ok=%d\n",
                m0,m1,m4,mh,x50,fc_mm,fc_px,N_cross,(int)mono,(int)mtf_ok);
        }
        sensor_ok = sensor_ok && mtf_ok;
        std::printf("mtf_ok=%d\n",(int)mtf_ok);
        // Natural cos^4 vignetting mask (deterministic, no RNG): exact centre unchanged,
        // corner factor = cos(theta_corner)^4, radial monotonic decrease, 4-corner symmetry.
        bool vig_ok=true;
        {
            const int VW=65,VH=65; const double TH=30.0; const double VPI=std::acos(-1.0);
            std::vector<std::array<double,3>> im((size_t)VW*VH, {1.0,1.0,1.0});
            apply_vignetting(im,VW,VH,TH);
            int cx=VW/2, cy=VH/2;
            auto P=[&](int y,int x)->double{ return im[(size_t)y*VW+x][0]; };
            double ctr=P(cy,cx);
            double cor=P(0,0);
            double expect=std::pow(std::cos(TH*VPI/180.0),4.0);
            double prev=2.0; bool mono=true;
            for(int k=0;k<=cx;++k){ double v=P(cy-k,cx-k); if(v>prev+1e-12) mono=false; prev=v; }
            double tl=P(0,0), tr=P(0,VW-1), bl=P(VH-1,0), br=P(VH-1,VW-1);
            double sym=std::max(std::max(std::abs(tl-tr),std::abs(tl-bl)),std::abs(tl-br));
            vig_ok = std::abs(ctr-1.0)<1e-12 && std::abs(cor-expect)<1e-9 && mono && sym<1e-9;
            std::printf("vig ctr=%.6g cor=%.6g expect=%.6g mono=%d sym=%.2g vig_ok=%d\n",
                ctr,cor,expect,(int)mono,sym,(int)vig_ok);
        }
        sensor_ok = sensor_ok && vig_ok;
        std::printf("vig_ok=%d\n",(int)vig_ok);
        // Geometric radial distortion remap (deterministic, no RNG): an off-axis delta at r=20
        // moves outward for k1>0 and inward for k1<0; k1=0 is identity; an on-axis delta fixed.
        bool dist_ok=true;
        {
            const int DW=65,DH=65; const double DC=(DW-1)*0.5; // 32; larger margin so outward warp does not clamp at the border
            auto warp_delta=[&](int dx,int dy,double k1){
                std::vector<double> src((size_t)DW*DH,0.0), dst;
                src[(size_t)((int)DC+dy)*DW+((int)DC+dx)]=1.0;
                warp_distortion_plane(src,dst,DW,DH,k1);
                return dst;
            };
            auto centroid=[&](const std::vector<double>& d){
                double sx=0,sy=0,ss=0;
                for(int y=0;y<DH;++y) for(int x=0;x<DW;++x){ double v=d[(size_t)y*DW+x]; sx+=v*x; sy+=v*y; ss+=v; }
                return std::array<double,3>{ss>0?sx/ss:DC, ss>0?sy/ss:DC, ss};
            };
            auto c0=centroid(warp_delta(20,0,0.0));
            auto cp=centroid(warp_delta(20,0,+0.3));
            auto cn=centroid(warp_delta(20,0,-0.3));
            auto cc=centroid(warp_delta(0,0,+0.3));
            double d0=c0[0]-DC, dp=cp[0]-DC, dn=cn[0]-DC;
            // r=20 on Rc=45.25 (65 grid): rn^2~0.195, k=+-0.3 -> ~+-1.2px radial shift, peak
            // stays ~11px inside the border (no edge clamp); wide deterministic centroid guards.
            dist_ok = std::abs(d0-20.0)<0.6
                && dp>20.5 && dp<22.3
                && dn>17.7 && dn<19.5
                && std::abs(cc[0]-DC)<0.6 && std::abs(cc[1]-DC)<0.6;
            std::printf("distort r20: k0=%.3f k+0.3=%.3f k-0.3=%.3f onaxis=(%.2f,%.2f) dist_ok=%d\n",
                d0,dp,dn,cc[0]-DC,cc[1]-DC,(int)dist_ok);
        }
        sensor_ok = sensor_ok && dist_ok;
        std::printf("dist_ok=%d\n",(int)dist_ok);
        // Brown-Conrady tangential/decentering p1/p2 core (Issue #7): additive off-axis effect,
        // while an on-axis delta peak stays centred (tangential terms vanish at r=0). Structural.
        bool tang_ok=true;
        {
            const int TW=65,TH=65; const double TC=(TW-1)*0.5; // 32
            auto warp_t=[&](int dx,int dy,double k1,double p1,double p2){
                std::vector<double> src((size_t)TW*TH,0.0), dst;
                src[(size_t)((int)TC+dy)*TW+((int)TC+dx)]=1.0;
                warp_distortion_plane(src,dst,TW,TH,k1,p1,p2);
                return dst;
            };
            std::vector<double> z=warp_t(20,0,0.0,0.0,0.0);
            std::vector<double> t=warp_t(20,0,0.0,0.02,0.0);
            std::vector<double> cP=warp_t(0,0,0.0,0.02,0.02);
            double zdiff=0.0;
            for(size_t i=0;i<z.size();++i) zdiff+=std::abs(t[i]-z[i]);
            size_t peak=0;
            for(size_t i=1;i<cP.size();++i) if(cP[i]>cP[peak]) peak=i;
            size_t center_idx=(size_t)TC*TW+(size_t)TC;
            double center_val=cP[center_idx];
            tang_ok = zdiff>1e-4 && center_val>0.5 && peak==center_idx;
            std::printf("tangent p1=0.02 offaxis_diff=%.4g center_val=%.3f tang_ok=%d\n",
                zdiff, center_val, (int)tang_ok);
        }
        // RGB wrapper / image-path forward (Issue #7): apply_distortion forwards p1/p2 and is
        // active for tangential-only (k1=0). Off-axis RGB delta changes; on-axis peak stays put.
        {
            bool dec_ok=true;
            const int DW=65,DH=65; const double DC=(DW-1)*0.5;
            auto mkrgb=[&](int dx,int dy){
                std::vector<std::array<double,3>> im((size_t)DW*DH,{0.0,0.0,0.0});
                im[(size_t)((int)DC+dy)*DW+((int)DC+dx)]={1.0,1.0,1.0};
                return im;
            };
            std::vector<std::array<double,3>> z=mkrgb(20,0), t=mkrgb(20,0), c=mkrgb(0,0);
            apply_distortion(z,DW,DH,0.0,0.0,0.0); // all-zero -> early return identity
            apply_distortion(t,DW,DH,0.0,0.02,0.0);
            apply_distortion(c,DW,DH,0.0,0.02,0.02);
            double zd=0.0;
            for(size_t i=0;i<z.size();++i) for(int ch=0;ch<3;++ch) zd+=std::abs(t[i][ch]-z[i][ch]);
            size_t peak=0;
            for(size_t i=1;i<c.size();++i) if(c[i][0]>c[peak][0]) peak=i;
            size_t cidx=(size_t)DC*DW+(size_t)DC;
            double cval=c[cidx][0];
            dec_ok = zd>1e-4 && cval>0.5 && peak==cidx;
            tang_ok = tang_ok && dec_ok;
            std::printf("decenter rgb p1=0.02 offaxis_diff=%.4g center_val=%.3f dec_ok=%d\n", zd,cval,(int)dec_ok);
        }
        sensor_ok = sensor_ok && tang_ok;
        std::printf("tang_ok=%d\n",(int)tang_ok);
        // Low-rank PSF compression core (Issue #3): synthetic rank-2 bank + Jacobi SVD and
        // separate point-source flux vs uniform-field constant tests. No measured data, no RNG.
        PsfCompressResult pc=run_psf_compress_demo();
        std::printf("psf_compress rank=%d relrms1=%.3g relrms2=%.3g flux2=%.2g cent2=%.2g neg2=%.2g ee=%.4f/%.4f constdev=%.2g helper=%d psf_compress_ok=%d\n",
            pc.rank,pc.rel_rms[0],pc.rel_rms[1],pc.flux_err[1],pc.cent_err[1],pc.neg_mass[1],
            pc.ee_orig,pc.ee_r2,pc.const_dev,(int)pc.centroid_helper_ok,(int)pc.ok);
        sensor_ok = sensor_ok && pc.ok;
        std::printf("psf_compress_ok=%d\n",(int)pc.ok);
        // Wavefront aberration / Strehl core (Issue #2): phase-only Zernike pupil, Parseval
        // energy conservation, monotonic Strehl loss with defocus, Marechal small-aberration.
        WavefrontResult wf=run_wavefront_demo();
        std::printf("wavefront strehl04=%.3f marechal04=%.3f strehl07=%.3f fluxrel=%.1e peak0/open2=%.6f wavefront_ok=%d\n",
            wf.s04,wf.marechal04,wf.s07,wf.flux_rel_max,wf.peak0_over_open2,(int)wf.ok);
        sensor_ok = sensor_ok && wf.ok;
        std::printf("wavefront_ok=%d\n",(int)wf.ok);
        // Numerical FFT OTF vs analytic diffraction MTF (Issue #2): pupil autocorrelation via
        // FFT(PSF), passband error, beyond-cutoff leakage and DC normalization. Deterministic.
        OtfResult ot=run_otf_crosscheck();
        std::printf("otf fft(0.4)=%.3f an(0.4)=%.3f maxerr=%.2g beyond=%.2g dc=%.4f otf_ok=%d\n",
            ot.fftv[1],ot.anv[1],ot.max_err,ot.beyond,ot.mtf_dc,(int)ot.ok);
        sensor_ok = sensor_ok && ot.ok;
        std::printf("otf_ok=%d\n",(int)ot.ok);
        // Geometric DoF/CoC + defocus disk (OPTICS_RESEARCH bokeh): exact thin-lens limits,
        // f-number DoF ordering, hyperfocal branch, and disk constant/flux/identity. No RNG.
        bool dof_ok=true; double coc_focus=0,coc_far=0,dof28=0,dof16=0,dn=0,df=0,H50=0;
        {
            const double f=50.0,N=2.8,c=0.03,s=5000.0;
            coc_focus=coc_image_mm(f,N,s,s);
            coc_far=coc_image_mm(f,N,s,20000.0);
            DofLimits L=dof_limits(f,N,c,s); H50=L.H; dn=L.DN; df=L.DF; dof28=L.dof;
            DofLimits L16=dof_limits(f,16.0,c,s); dof16=L16.dof;
            DofLimits h0=dof_limits(24.0,2.8,c,10000.0); double H24=h0.H;
            DofLimits heq=dof_limits(24.0,2.8,c,H24); // focus exactly at hyperfocal -> far inf, DN=H/2
            bool hyp_ok = heq.far_inf && std::abs(heq.DN-0.5*H24)/(0.5*H24)<0.02;
            const int W=32,HH=32;
            std::vector<double> con((size_t)W*HH,0.4);
            defocus_disk_blur(con,W,HH,2.0);
            double cdev=0.0; for(double v:con) cdev=std::max(cdev,std::abs(v-0.4));
            std::vector<double> dl((size_t)W*HH,0.0); dl[(size_t)16*W+16]=1.0;
            defocus_disk_blur(dl,W,HH,2.0);
            double dsum=0.0,dmax=0.0; for(double v:dl){dsum+=v; dmax=std::max(dmax,v);}
            std::vector<double> id((size_t)W*HH,0.0); id[(size_t)5*W+5]=0.7;
            std::vector<double> id0=id; defocus_disk_blur(id,W,HH,0.0);
            double iddev=0.0; for(size_t i=0;i<id.size();++i) iddev=std::max(iddev,std::abs(id[i]-id0[i]));
            dof_ok = coc_focus==0.0 && coc_far>0.0 && dn<s && df>s && dof16>dof28
                && hyp_ok && cdev<1e-12 && std::abs(dsum-1.0)<1e-9 && dmax<1.0 && iddev==0.0;
            std::printf("dof coc0=%.2g coc_far=%.4gmm H=%.0f DN=%.0f DF=%.0f dof28=%.0f dof16=%.0f cdev=%.1e dsum=%.4f hyp=%d dof_ok=%d\n",
                coc_focus,coc_far,H50,dn,df,dof28,dof16,cdev,dsum,(int)hyp_ok,(int)dof_ok);
        }
        sensor_ok = sensor_ok && dof_ok;
        std::printf("dof_ok=%d\n",(int)dof_ok);
        // Encircled energy / PSF tail (Issue #2 Airy anchor ~0.838 inside first ring; Issue #3 metric).
        EeResult ee=run_ee_demo();
        std::printf("ee ring=%d EE=%.3f (airy~0.838) ee50r=%d fluxrel=%.1e ee_ok=%d\n",
            ee.ring_bin,ee.ee_ring,ee.ee50_bin,ee.flux_rel,(int)ee.ok);
        sensor_ok = sensor_ok && ee.ok;
        std::printf("ee_ok=%d\n",(int)ee.ok);
        // Aperture-shaped polygonal bokeh kernel (OPTICS_RESEARCH bokeh): hexagon preserves a
        // constant field and interior-delta total flux; sides<3 delegates to the circular disk.
        bool bokeh_ok=true; double bdev=0.0,bsum=0.0,bmx=0.0;
        {
            const int W=32,HH=32;
            std::vector<double> con((size_t)W*HH,0.4);
            defocus_polygon_blur(con,W,HH,2.0,6,0.0);
            for(double v:con) bdev=std::max(bdev,std::abs(v-0.4));
            std::vector<double> dl((size_t)W*HH,0.0); dl[(size_t)16*W+16]=1.0;
            defocus_polygon_blur(dl,W,HH,2.0,6,0.0);
            for(double v:dl){bsum+=v; bmx=std::max(bmx,v);}
            bokeh_ok = bdev<1e-12 && std::abs(bsum-1.0)<1e-9 && bmx<1.0;
            std::printf("bokeh hex6 r2 cdev=%.1e sum=%.4f mx=%.3f bokeh_ok=%d\n",bdev,bsum,bmx,(int)bokeh_ok);
        }
        sensor_ok = sensor_ok && bokeh_ok;
        std::printf("bokeh_ok=%d\n",(int)bokeh_ok);
        // Highlight bloom/glow (OPTICS_RESEARCH): intensity 0 is identity, below-threshold is a
        // no-op, and an interior highlight spreads a halo while adding intensity*brightpass sum.
        bool bloom_ok=true; double b_id=0,b_below=0,b_neigh=-1,b_added=0;
        {
            const int W=32,HH=32;
            std::vector<std::array<double,3>> im((size_t)W*HH);
            im[(size_t)16*W+16]={10.0,10.0,10.0};
            auto im0=im; apply_bloom(im,W,HH,5.0,0.0,2.0);
            for(size_t i=0;i<im.size();++i) for(int c=0;c<3;++c) b_id=std::max(b_id,std::abs(im[i][c]-im0[i][c]));
            std::vector<std::array<double,3>> lo((size_t)W*HH);
            for(size_t i=0;i<lo.size();++i) lo[i]={1.0,1.0,1.0};
            auto lo0=lo; apply_bloom(lo,W,HH,5.0,1.0,2.0);
            for(size_t i=0;i<lo.size();++i) for(int c=0;c<3;++c) b_below=std::max(b_below,std::abs(lo[i][c]-lo0[i][c]));
            std::vector<std::array<double,3>> hi((size_t)W*HH);
            hi[(size_t)16*W+16]={10.0,10.0,10.0};
            double before=0.0; for(auto& p:hi) for(int c=0;c<3;++c) before+=p[c];
            apply_bloom(hi,W,HH,5.0,0.7,2.0);
            double after=0.0; for(auto& p:hi) for(int c=0;c<3;++c) after+=p[c];
            b_neigh=hi[(size_t)15*W+16][0];
            b_added=after-before; // brightpass 5/ch *3 ch =15; disk blur preserves sum; *0.7 =10.5
            bloom_ok = b_id<1e-12 && b_below<1e-12 && b_neigh>0.0 && std::abs(b_added-10.5)<1e-6;
            std::printf("bloom id=%.1e below=%.1e neigh=%.4f added=%.4f (expect 10.5) bloom_ok=%d\n",
                b_id,b_below,b_neigh,b_added,(int)bloom_ok);
        }
        sensor_ok = sensor_ok && bloom_ok;
        std::printf("bloom_ok=%d\n",(int)bloom_ok);
        // Property-based / randomized invariant fuzz (new verification approach): many small
        // deterministic-random cases over the optics kernels, checking exact structural
        // invariants rather than one hand-picked example. Dedicated seed; no production RNG use.
        bool fuzz_ok=true; double fworst=0.0; long fcases=0;
        {
            std::mt19937 frng(20261226u);
            auto U=[&](double lo,double hi){ std::uniform_real_distribution<double> d(lo,hi); return d(frng); };
            auto chk=[&](bool cond,double dev){ ++fcases; if(!cond) fuzz_ok=false; fworst=std::max(fworst,dev); };
            const double PI=std::acos(-1.0);
            // 1) normalized convolution kernels: constant field exact + interior-delta unit flux
            for(int it=0; it<40; ++it){
                const int W=32,HH=32; double rad=U(0.5,3.5), v=U(0.0,10.0), rot=U(0.0,2.0*PI);
                int mode=it%3; int sides=(it%2?8:0);
                { std::vector<double> p((size_t)W*HH,v);
                  if(mode==0) defocus_disk_blur(p,W,HH,rad);
                  else if(mode==1) defocus_polygon_blur(p,W,HH,rad,6,rot);
                  else defocus_polygon_blur(p,W,HH,rad,sides,rot);
                  double md=0.0; for(double x:p) md=std::max(md,std::abs(x-v));
                  chk(md<1e-8, md); }
                { std::vector<double> p((size_t)W*HH,0.0); p[(size_t)(HH/2)*W+(W/2)]=1.0;
                  if(mode==0) defocus_disk_blur(p,W,HH,rad);
                  else if(mode==1) defocus_polygon_blur(p,W,HH,rad,6,rot);
                  else defocus_polygon_blur(p,W,HH,rad,sides,rot);
                  double sum=0.0,mn=1e9; for(double x:p){ sum+=x; mn=std::min(mn,x); }
                  chk(std::abs(sum-1.0)<1e-5 && mn>=-1e-12, std::abs(sum-1.0)); }
            }
            // 2) bloom: intensity-0 identity, below-threshold no-op, interior highlight flux
            for(int it=0; it<20; ++it){
                const int W=32,HH=32; double I=U(0.3,1.0), rad=U(1.5,3.0);
                { std::vector<std::array<double,3>> im((size_t)W*HH);
                  for(size_t i=0;i<im.size();++i) im[i]={U(0,2),U(0,2),U(0,2)};
                  auto c0=im; apply_bloom(im,W,HH,U(3,6),0.0,rad);
                  double md=0.0; for(size_t i=0;i<im.size();++i) for(int c=0;c<3;++c) md=std::max(md,std::abs(im[i][c]-c0[i][c]));
                  chk(md<1e-12, md); }
                { std::vector<std::array<double,3>> lo((size_t)W*HH);
                  for(size_t i=0;i<lo.size();++i) lo[i]={1.0,1.0,1.0};
                  auto l0=lo; apply_bloom(lo,W,HH,5.0,I,rad);
                  double md=0.0; for(size_t i=0;i<lo.size();++i) for(int c=0;c<3;++c) md=std::max(md,std::abs(lo[i][c]-l0[i][c]));
                  chk(md<1e-12, md); }
                { double V=U(8.0,12.0), T=U(3.0,6.0); if(!(V>T)) V=T+1.0; double II=U(0.3,1.0);
                  std::vector<std::array<double,3>> hi((size_t)W*HH);
                  hi[(size_t)16*W+16]={V,V,V};
                  double before=0.0; for(auto&p:hi) for(int c=0;c<3;++c) before+=p[c];
                  apply_bloom(hi,W,HH,T,II,2.0);
                  double after=0.0; bool nn=true; for(auto&p:hi) for(int c=0;c<3;++c){ after+=p[c]; if(p[c]<-1e-9) nn=false; }
                  double expect=II*3.0*(V-T);
                  chk(nn && std::abs((after-before)-expect)<1e-5, std::abs((after-before)-expect)); }
            }
            // 3) vignetting: odd-grid centre mask=1 (unchanged), non-negative and non-increasing
            for(int it=0; it<10; ++it){
                const int W=33,HH=33; double deg=U(10.0,40.0);
                std::vector<std::array<double,3>> im((size_t)W*HH);
                for(size_t i=0;i<im.size();++i) im[i]={U(0.1,5),U(0.1,5),U(0.1,5)};
                auto vin=im; int ci=(HH/2)*W+(W/2); auto ctr=vin[ci];
                apply_vignetting(im,W,HH,deg);
                double cd=0.0; for(int c=0;c<3;++c) cd=std::max(cd,std::abs(im[ci][c]-ctr[c]));
                bool mono=true; for(size_t i=0;i<im.size();++i) for(int c=0;c<3;++c){
                    if(!std::isfinite(im[i][c]) || im[i][c]<-1e-9 || im[i][c]>vin[i][c]+1e-9) mono=false; }
                chk(cd<1e-9 && mono, cd);
            }
            // 4) distortion: zero coeff early-return identity; small nonzero warp finite/non-negative
            for(int it=0; it<10; ++it){
                const int W=33,HH=33;
                std::vector<std::array<double,3>> im((size_t)W*HH);
                for(size_t i=0;i<im.size();++i) im[i]={U(0,3),U(0,3),U(0,3)};
                auto z0=im; apply_distortion(im,W,HH,0.0,0.0,0.0);
                double id=0.0; for(size_t i=0;i<im.size();++i) for(int c=0;c<3;++c) id=std::max(id,std::abs(im[i][c]-z0[i][c]));
                chk(id<1e-12, id);
                apply_distortion(im,W,HH,U(0.0,0.05),U(-0.005,0.005),U(-0.005,0.005));
                bool fin=true,nn=true; for(auto&p:im) for(int c=0;c<3;++c){ if(!std::isfinite(p[c])) fin=false; if(p[c]<-1e-9) nn=false; }
                chk(fin&&nn, 0.0);
            }
            std::printf("fuzz property cases=%ld worst=%.2g fuzz_ok=%d\n", fcases, fworst, (int)fuzz_ok);
        }
        sensor_ok = sensor_ok && fuzz_ok;
        std::printf("fuzz_ok=%d\n",(int)fuzz_ok);
        // Inverse Brown-Conrady calibration round-trip (Issue #7, inverse approach): generate
        // ideal->distorted radii with known k1 via the exact forward branch, then LS-estimate k1
        // from the (ru,rd) correspondences. Exact-model synthetic only; no RNG.
        bool calib_ok=true; double calib_err=0.0; double rec[4]={0,0,0,0}; int ci=0;
        {
            const double R=std::sqrt(32.0*32.0+32.0*32.0); // 65x65 grid, centre 32 (matches warp r_corner)
            const double ks[4]={0.30,-0.30,0.05,-0.05};
            const double us[5]={8.0,12.0,16.0,20.0,24.0};
            for(double kt: ks){
                double ru[5],rd[5]; int n=0;
                for(double u: us){
                    double disc=1.0-4.0*kt*(u/R)*(u/R);
                    if(disc<0.0) continue; // skip out-of-valid-range correspondences
                    ru[n]=u; rd[n]=distort_forward_radius(u,kt,R); ++n;
                }
                double ke=estimate_k1_ls(ru,rd,n,R);
                if(ci<4) rec[ci]=ke;
                ++ci;
                calib_err=std::max(calib_err,std::abs(ke-kt));
            }
            calib_ok = calib_err<1e-8 && ci==4;
            std::printf("calib k1 rec +0.30->%.4f -0.30->%.4f +0.05->%.4f -0.05->%.4f maxerr=%.2g calib_ok=%d\n",
                rec[0],rec[1],rec[2],rec[3],calib_err,(int)calib_ok);
        }
        sensor_ok = sensor_ok && calib_ok;
        std::printf("calib_ok=%d\n",(int)calib_ok);
        // CoC<->defocus-disk pixel bridge (DoF/bokeh integration): exact known anchor, round-trip,
        // focus zero and pixel-pitch scaling. Deterministic, no RNG.
        bool bridge_ok=true; double br_focus=-1,br_far=-1,br_rfar=-1,br_anchor=-1,br_rt=-1,br_p1=-1,br_p8=-1;
        {
            const double f=50.0,N=2.8,s=5000.0,pitch=5.0; // 50mm f/2.8 focus 5m, 5um pixels
            double coc_focus=coc_image_mm(f,N,s,s);
            double coc_far=coc_image_mm(f,N,s,20000.0);
            double r_far=coc_mm_to_defocus_radius_px(coc_far,pitch);
            double r_anchor=coc_mm_to_defocus_radius_px(0.030,5.0); // 30um CoC / 5um -> diameter 6px -> radius 3
            double rt=0.0; const double cocs[3]={0.03,0.1353,0.27}; const double pits[3]={1.0,5.0,8.0};
            for(double c:cocs) for(double p:pits)
                rt=std::max(rt,std::abs(defocus_radius_px_to_coc_mm(coc_mm_to_defocus_radius_px(c,p),p)-c));
            double r_p1=coc_mm_to_defocus_radius_px(coc_far,1.0);
            double r_p8=coc_mm_to_defocus_radius_px(coc_far,8.0);
            br_focus=coc_focus; br_far=coc_far; br_rfar=r_far; br_anchor=r_anchor; br_rt=rt; br_p1=r_p1; br_p8=r_p8;
            bridge_ok = coc_focus==0.0 && coc_far>0.0 && r_far>0.0
                && std::abs(r_anchor-3.0)<1e-9 && rt<1e-9 && r_p8<r_p1;
            std::printf("cocbridge focus=%.2g far_coc=%.4gmm far_r5um=%.2fpx anchor30um/5um=%.2fpx rt=%.1e r1um=%.1f r8um=%.1f bridge_ok=%d\n",
                br_focus,br_far,br_rfar,br_anchor,br_rt,br_p1,br_p8,(int)bridge_ok);
        }
        sensor_ok = sensor_ok && bridge_ok;
        std::printf("bridge_ok=%d\n",(int)bridge_ok);
        // Spectral/wavelength wave-optics scaling (spectral approach): channel wavelengths order
        // R>G>B; Airy diameter 2.44 lambda N grows with lambda and f-number; incoherent cutoff
        // 1/(lambda N) falls with lambda and f-number; Gaussian Airy-core sigma_px=sigma_um/pitch.
        // Lateral CA is modelled separately; longitudinal (wavelength-dependent focus) is not.
        bool spectral_ok=true; double sp_lR=0,sp_lG=0,sp_lB=0,sp_conv=0;
        {
            double lR=bayer_lambda_nm(0), lG=bayer_lambda_nm(1), lB=bayer_lambda_nm(2);
            sp_lR=lR; sp_lG=lG; sp_lB=lB;
            auto airy_um=[](double lam_nm,double N){ return 2.44*(lam_nm*1e-3)*N; };
            bool lam_order = (lR>lG && lG>lB);
            double DR=airy_um(lR,2.8), DB=airy_um(lB,2.8);
            double fcR=diffraction_cutoff_cycles_mm(lR,2.8), fcB=diffraction_cutoff_cycles_mm(lB,2.8);
            bool wave_order = (DR>DB) && (fcB>fcR); // red: larger spot, lower cy/mm cutoff than blue
            double D_N28=airy_um(550,2.8), D_N8=airy_um(550,8.0);
            double fc_N28=diffraction_cutoff_cycles_mm(550,2.8), fc_N8=diffraction_cutoff_cycles_mm(550,8.0);
            double sig_N28=diffraction_sigma_um(550,2.8), sig_N8=diffraction_sigma_um(550,8.0);
            bool n_scale = (D_N8>D_N28) && (fc_N28>fc_N8) && (sig_N8>sig_N28) && sig_N28>0.0;
            double pitch=2.0; // um
            double sig_px=diffraction_sigma_um(550,2.8)/pitch;
            sp_conv=std::abs(sig_px*pitch - sig_N28);
            spectral_ok = lam_order && wave_order && n_scale && sp_conv<1e-9;
            std::printf("spectral lam R=%.0f G=%.0f B=%.0f nm AiryD R=%.2f B=%.2f um fc R=%.0f B=%.0f cy/mm sig N2.8=%.3f N8=%.3f um conv=%.1e spectral_ok=%d\n",
                lR,lG,lB,DR,DB,fcR,fcB,sig_N28,sig_N8,sp_conv,(int)spectral_ok);
        }
        sensor_ok = sensor_ok && spectral_ok;
        std::printf("spectral_ok=%d\n",(int)spectral_ok);
        // Independent thin-lens / DoF closed-form cross-check (verification approach: re-derive
        // image distance, similar-triangle CoC, hyperfocal and near/far limits separately from the
        // helpers, then compare absolute values -- not just ordering). Deterministic, no RNG.
        bool lensmath_ok=true; double lm_err=0.0;
        {
            const double f=50.0,N=2.8,s=5000.0,c=0.03;
            auto vimg=[&](double u){ return f*u/(u-f); };
            double A=f/N;
            for(double u : {2000.0,3000.0,10000.0,20000.0}){
                double vs=vimg(s), vu=vimg(u);
                double coc_ref=A*std::abs(vs-vu)/vu; // independent similar-triangles transcription
                lm_err=std::max(lm_err,std::abs(coc_ref-coc_image_mm(f,N,s,u)));
            }
            double H=f*f/(N*c)+f;
            double DN_ref=s*(H-f)/(H+s-2.0*f);
            double DF_ref=s*(H-f)/(H-s); // s=5000 < H~29812 -> finite far limit
            DofLimits L=dof_limits(f,N,c,s);
            lm_err=std::max(lm_err,std::abs(H-L.H)/H);
            lm_err=std::max(lm_err,std::abs(DN_ref-L.DN)/DN_ref);
            if(!L.far_inf) lm_err=std::max(lm_err,std::abs(DF_ref-L.DF)/DF_ref);
            for(double u : {s,2000.0,20000.0}){
                double v=vimg(u);
                lm_err=std::max(lm_err,std::abs(1.0/f-(1.0/u+1.0/v))); // 1/f = 1/u + 1/v
            }
            lensmath_ok = lm_err<1e-7;
            std::printf("lensmath independent CoC/DoF/lens-eq cross-check worst=%.2g lensmath_ok=%d\n",lm_err,(int)lensmath_ok);
        }
        sensor_ok = sensor_ok && lensmath_ok;
        std::printf("lensmath_ok=%d\n",(int)lensmath_ok);
        // Forward/backward radial warp inverse-consistency (Issue #7): the closed-form forward
        // radius used by the calibration solver must invert the backward warp equation
        // ru = rd/(1+k1(rd/R)^2). Sign matches dist_ok/tang_ok: k>0 maps ideal ru to larger rd
        // (outward), k<0 to smaller rd. Deterministic, no RNG.
        bool warpinv_ok=true; double wi_err=0.0;
        {
            const double R=std::sqrt(32.0*32.0+32.0*32.0);
            const double ks[4]={0.30,-0.30,0.05,-0.05};
            const double us[5]={8.0,12.0,16.0,20.0,24.0};
            for(double k: ks) for(double u: us){
                double rd=distort_forward_radius(u,k,R);
                double back=rd/(1.0+k*(rd/R)*(rd/R));
                wi_err=std::max(wi_err,std::abs(back-u));
                if(k>0.0) warpinv_ok = warpinv_ok && rd>u;
                else         warpinv_ok = warpinv_ok && rd<u;
            }
            warpinv_ok = warpinv_ok && wi_err<1e-7;
            std::printf("warpinv forward/backward round-trip worst=%.2g warpinv_ok=%d\n",wi_err,(int)warpinv_ok);
        }
        sensor_ok = sensor_ok && warpinv_ok;
        std::printf("warpinv_ok=%d\n",(int)warpinv_ok);
        // Analytic Airy encircled-energy identity 1-J0^2-J1^2 at the first J1 zero, independently
        // cross-checked against the empirical FFT EE (run_ee_demo). Special-function validation.
        bool aee_ok=true; double aee_j1=0,aee_an=0,aee_emp=0,aee_diff=0;
        {
            const double x0=3.8317059702; // first positive zero of J1
            double J0=bessel_Jn_int(0,x0), J1=bessel_Jn_int(1,x0);
            double EEan=1.0-J0*J0-J1*J1;
            EeResult e=run_ee_demo();
            aee_j1=J1; aee_an=EEan; aee_emp=e.ee_ring; aee_diff=std::abs(EEan-e.ee_ring);
            aee_ok = std::abs(J1)<1e-5 && std::abs(J0+0.402759)<1e-3 && EEan>0.83 && EEan<0.85
                     && aee_diff<0.02 && e.ok;
            std::printf("airyee J0=%.4f J1=%.1e EE_an=%.4f EE_fft=%.4f diff=%.4f aee_ok=%d\n",
                J0,J1,EEan,e.ee_ring,aee_diff,(int)aee_ok);
        }
        sensor_ok = sensor_ok && aee_ok;
        std::printf("aee_ok=%d\n",(int)aee_ok);
        // ===== Full-compute vs neural-surrogate comparison (OPTICS_RESEARCH experiment) =====
        // Phase 1: distill the production cos^4 vignetting effect into a from-scratch random-feature
        // (ELM) neural surrogate -- no external ML framework, dataset or GPU. Teacher labels are the
        // REAL apply_vignetting output on a constant image (input 1 -> multiplicative gain), so the
        // full-compute oracle is exactly the image-pipeline effect. Accuracy/params and
        // machine-dependent timing are measured; speed is NOT asserted (a cheap analytic op may be as
        // fast as this tiny net; surrogates target expensive effects: FFT PSF/bokeh/glare/Monte-Carlo).
        bool neural_ok=true; double nv_tr=0,nv_te=0,nv_base=0,nv_fullms=0,nv_neuralms=0; int nv_P=0,nv_H=0;
        {
            const int TW=64,TH=64,DEG=30,H=48,STR=512,STE=1500,K=10,IMG=128;
            std::vector<std::array<double,3>> teacher((size_t)TW*TH);
            for(auto&p:teacher) p={1.0,1.0,1.0};
            apply_vignetting(teacher,TW,TH,(double)DEG);
            std::vector<double> g((size_t)TW*TH);
            for(size_t i=0;i<g.size();++i) g[i]=teacher[i][0];
            std::mt19937 nrng(20261227u);
            std::vector<int> idx(TW*TH); for(int i=0;i<TW*TH;++i) idx[i]=i;
            std::shuffle(idx.begin(),idx.end(),nrng);
            auto Xof=[&](int p){ int x=p%TW; return 2.0*(x-(TW-1)*0.5)/((TW-1)*0.5); };
            auto Yof=[&](int p){ int y=p/TW; return 2.0*(y-(TH-1)*0.5)/((TH-1)*0.5); };
            std::uniform_real_distribution<double> U(-1.5,1.5), Ub(-1.0,1.0);
            std::vector<double> ax(H),ay(H),bb(H);
            for(int j=0;j<H;++j){ ax[j]=U(nrng); ay[j]=U(nrng); bb[j]=Ub(nrng); }
            const int P=H+1; nv_P=P; nv_H=H;
            auto feat=[&](double X,double Y,double* phi){
                for(int j=0;j<H;++j) phi[j]=std::tanh(ax[j]*X+ay[j]*Y+bb[j]);
                phi[H]=1.0; // fixed readout-bias feature
            };
            std::vector<double> Phi((size_t)STR*P), y(STR);
            for(int t=0;t<STR;++t){ int p=idx[t]; feat(Xof(p),Yof(p),&Phi[(size_t)t*P]); y[t]=g[p]; }
            std::vector<double> G((size_t)P*P,0.0), rhs(P,0.0);
            for(int t=0;t<STR;++t){ const double* ph=&Phi[(size_t)t*P]; double yt=y[t];
                for(int i=0;i<P;++i){ rhs[i]+=ph[i]*yt; for(int j=0;j<P;++j) G[(size_t)i*P+j]+=ph[i]*ph[j]; } }
            for(int i=0;i<P;++i) G[(size_t)i*P+i]+=1e-3; // ridge
            std::vector<double> M((size_t)P*(P+1),0.0);
            for(int i=0;i<P;++i){ for(int j=0;j<P;++j) M[(size_t)i*(P+1)+j]=G[(size_t)i*P+j]; M[(size_t)i*(P+1)+P]=rhs[i]; }
            for(int col=0;col<P && neural_ok;++col){
                int piv=col; for(int r=col+1;r<P;++r) if(std::abs(M[(size_t)r*(P+1)+col])>std::abs(M[(size_t)piv*(P+1)+col])) piv=r;
                for(int j=col;j<=P;++j) std::swap(M[(size_t)col*(P+1)+j],M[(size_t)piv*(P+1)+j]);
                double d=M[(size_t)col*(P+1)+col]; if(std::abs(d)<1e-15){ neural_ok=false; break; }
                for(int r=col+1;r<P;++r){ double f=M[(size_t)r*(P+1)+col]/d; for(int j=col;j<=P;++j) M[(size_t)r*(P+1)+j]-=f*M[(size_t)col*(P+1)+j]; }
            }
            std::vector<double> W(P,0.0);
            if(neural_ok){ for(int i=P-1;i>=0;--i){ double s=M[(size_t)i*(P+1)+P]; for(int j=i+1;j<P;++j) s-=M[(size_t)i*(P+1)+j]*W[j]; W[i]=s/M[(size_t)i*(P+1)+i]; } }
            double ymean=0; for(int t=0;t<STR;++t) ymean+=y[t]; ymean/=STR;
            double se0=0,setr=0;
            for(int t=0;t<STR;++t){ const double* ph=&Phi[(size_t)t*P]; double pr=0; for(int j=0;j<P;++j) pr+=ph[j]*W[j];
                double e0=y[t]-ymean, e=y[t]-pr; se0+=e0*e0; setr+=e*e; }
            double tr0=std::sqrt(se0/STR); nv_tr=std::sqrt(setr/STR);
            double ste=0,sb=0; int nte=0; double phi[80];
            for(int t=STR;t<STR+STE && t<TW*TH;++t){ int p=idx[t]; feat(Xof(p),Yof(p),phi);
                double pr=0; for(int j=0;j<P;++j) pr+=phi[j]*W[j];
                double e=g[p]-pr, eb=g[p]-ymean; ste+=e*e; sb+=eb*eb; ++nte; }
            double te=std::sqrt(ste/std::max(nte,1)); double base=std::sqrt(sb/std::max(nte,1));
            nv_te=te; nv_base=base;
            // machine-dependent throughput (NOT a pass/fail speed claim)
            std::vector<std::array<double,3>> base_img((size_t)IMG*IMG);
            for(auto&p:base_img) p={1.0,1.0,1.0};
            std::vector<std::array<double,3>> work;
            auto t0=std::chrono::steady_clock::now();
            for(int it=0;it<K;++it){ work=base_img; apply_vignetting(work,IMG,IMG,(double)DEG); }
            auto t1=std::chrono::steady_clock::now();
            volatile double sink=0.0;
            auto t2=std::chrono::steady_clock::now();
            for(int it=0;it<K;++it){ for(int yy=0;yy<IMG;++yy) for(int xx=0;xx<IMG;++xx){
                double X=2.0*(xx-(IMG-1)*0.5)/((IMG-1)*0.5), Y=2.0*(yy-(IMG-1)*0.5)/((IMG-1)*0.5);
                feat(X,Y,phi); double pr=0; for(int j=0;j<P;++j) pr+=phi[j]*W[j]; sink+=pr; } }
            auto t3=std::chrono::steady_clock::now();
            nv_fullms=std::chrono::duration<double,std::milli>(t1-t0).count()/K;
            nv_neuralms=std::chrono::duration<double,std::milli>(t3-t2).count()/K;
            bool learned = nv_tr<0.8*tr0 && te<0.05 && te<0.9*base && std::isfinite(te) && std::isfinite(nv_fullms);
            neural_ok = neural_ok && learned;
            std::printf("neural vig ELM 2->%d->1 readout_W=%d trainRMSE=%.4f testRMSE=%.4f meanBase=%.4f full=%.3fms neural=%.3fms sink=%.1f neural_ok=%d\n",
                H,P,nv_tr,te,base,nv_fullms,nv_neuralms,(double)sink,(int)neural_ok);
        }
        sensor_ok = sensor_ok && neural_ok;
        std::printf("neural_ok=%d\n",(int)neural_ok);
        // ===== Neuralization Phase 2: patch-based surrogate for a SPATIAL lens effect =====
        // Coordinate ELM (Phase 1) cannot learn neighborhood-dependent blur; feed a local input
        // patch to a random-tanh-feature patch-MLP (ELM extension) + ridge readout. Teacher is the
        // production uniform geometric defocus disk on deterministic random images. Interior pixels
        // (margin = kernel radius) avoid edge replicate, so the map is an exact space-invariant conv.
        bool neural2_ok=true; double n2_tr=0,n2_te=0,n2_base=0; int n2_P=0,n2_H=0,n2_K=0;
        {
            const int W=32,HH=32,R=2,K=(2*R+1)*(2*R+1),H=64;
            const int P=H+1; n2_P=P; n2_H=H; n2_K=K;
            std::uniform_real_distribution<double> WU(-1.0,1.0);
            auto make_img=[&](unsigned seed){ std::mt19937 g(seed); std::uniform_real_distribution<double> d(0.0,1.0);
                std::vector<double> im((size_t)W*HH); for(double&x:im) x=d(g); return im; };
            std::vector<double> A=make_img(101), B=make_img(202);
            std::vector<double> tA=A, tB=B;
            defocus_disk_blur(tA,W,HH,(double)R);
            defocus_disk_blur(tB,W,HH,(double)R);
            std::mt19937 r2(20261228u);
            std::vector<double> W1((size_t)H*K), bh(H);
            for(double&x:W1) x=WU(r2); for(double&x:bh) x=WU(r2);
            auto feat=[&](const double* patch,double* phi){
                for(int j=0;j<H;++j){ double s=bh[j]; const double* w=&W1[(size_t)j*K];
                    for(int k=0;k<K;++k) s+=w[k]*patch[k]; phi[j]=std::tanh(s); }
                phi[H]=1.0; };
            int y0=R,y1=HH-1-R,x0=R,x1=W-1-R;
            int ntr=(y1-y0+1)*(x1-x0+1);
            std::vector<double> Phi((size_t)ntr*P), y(ntr); double patch[25]; double phi[80];
            int row=0; double ysum=0.0;
            for(int yy=y0;yy<=y1;++yy) for(int xx=x0;xx<=x1;++xx){
                int kk=0; for(int dy=-R;dy<=R;++dy) for(int dx=-R;dx<=R;++dx)
                    patch[kk++]=A[(size_t)(yy+dy)*W+(xx+dx)];
                feat(patch,phi);
                for(int j=0;j<P;++j) Phi[(size_t)row*P+j]=phi[j];
                y[row]=tA[(size_t)yy*W+xx]; ysum+=y[row]; ++row; }
            int S=row; double ymean=ysum/std::max(S,1);
            std::vector<double> G((size_t)P*P,0.0), rhs(P,0.0);
            for(int t=0;t<S;++t){ const double* ph=&Phi[(size_t)t*P]; double yt=y[t];
                for(int i=0;i<P;++i){ rhs[i]+=ph[i]*yt; for(int j=0;j<P;++j) G[(size_t)i*P+j]+=ph[i]*ph[j]; } }
            for(int i=0;i<P;++i) G[(size_t)i*P+i]+=1e-3;
            std::vector<double> M((size_t)P*(P+1),0.0);
            for(int i=0;i<P;++i){ for(int j=0;j<P;++j) M[(size_t)i*(P+1)+j]=G[(size_t)i*P+j]; M[(size_t)i*(P+1)+P]=rhs[i]; }
            for(int col=0;col<P && neural2_ok;++col){
                int piv=col; for(int r=col+1;r<P;++r) if(std::abs(M[(size_t)r*(P+1)+col])>std::abs(M[(size_t)piv*(P+1)+col])) piv=r;
                for(int j=col;j<=P;++j) std::swap(M[(size_t)col*(P+1)+j],M[(size_t)piv*(P+1)+j]);
                double d=M[(size_t)col*(P+1)+col]; if(std::abs(d)<1e-15){ neural2_ok=false; break; }
                for(int r=col+1;r<P;++r){ double f=M[(size_t)r*(P+1)+col]/d; for(int j=col;j<=P;++j) M[(size_t)r*(P+1)+j]-=f*M[(size_t)col*(P+1)+j]; } }
            std::vector<double> W2(P,0.0);
            if(neural2_ok){ for(int i=P-1;i>=0;--i){ double s=M[(size_t)i*(P+1)+P]; for(int j=i+1;j<P;++j) s-=M[(size_t)i*(P+1)+j]*W2[j]; W2[i]=s/M[(size_t)i*(P+1)+i]; } }
            double str=0.0; for(int t=0;t<S;++t){ const double* ph=&Phi[(size_t)t*P]; double pr=0.0; for(int j=0;j<P;++j) pr+=ph[j]*W2[j]; double e=y[t]-pr; str+=e*e; }
            n2_tr=std::sqrt(str/std::max(S,1));
            double ste=0.0,sb=0.0; int te=0;
            for(int yy=y0;yy<=y1;++yy) for(int xx=x0;xx<=x1;++xx){
                int kk=0; for(int dy=-R;dy<=R;++dy) for(int dx=-R;dx<=R;++dx)
                    patch[kk++]=B[(size_t)(yy+dy)*W+(xx+dx)];
                feat(patch,phi); double pr=0.0; for(int j=0;j<P;++j) pr+=phi[j]*W2[j];
                double yt=tB[(size_t)yy*W+xx]; double e=yt-pr, eb=yt-ymean; ste+=e*e; sb+=eb*eb; ++te; }
            double ter=std::sqrt(ste/std::max(te,1)), base=std::sqrt(sb/std::max(te,1));
            n2_te=ter; n2_base=base;
            neural2_ok = neural2_ok && std::isfinite(ter) && std::isfinite(n2_tr) && n2_tr<base && ter<base;
            std::printf("neural2 defocus patch-ELM K=%d H=%d readout=%d trainRMSE=%.4f testRMSE=%.4f meanBase=%.4f neural2_ok=%d\n",
                K,H,P,n2_tr,ter,base,(int)neural2_ok);
        }
        sensor_ok = sensor_ok && neural2_ok;
        std::printf("neural2_ok=%d\n",(int)neural2_ok);
        // Phase 2b: exact LINEAR neural readout (system identification) for the space-invariant
        // disk blur. Ridge on the raw 25 patch taps + bias (no nonlinear hidden layer) should recover
        // the normalized 13-tap disk PSF and reproduce held-out blur to ~fp precision -- the correct
        // exact surrogate for a linear convolution, vs the approximate nonlinear patch-ELM above.
        bool lin2_ok=true; double l2_tr=0,l2_te=0,l2_kerr=0; int l2_P=0;
        {
            const int W=32,HH=32,R=2,K=25; const int P=K+1; l2_P=P;
            auto make_img=[&](unsigned seed){ std::mt19937 g(seed); std::uniform_real_distribution<double> d(0.0,1.0);
                std::vector<double> im((size_t)W*HH); for(double&x:im) x=d(g); return im; };
            std::vector<double> A=make_img(101), B=make_img(202);
            std::vector<double> tA=A, tB=B;
            defocus_disk_blur(tA,W,HH,(double)R);
            defocus_disk_blur(tB,W,HH,(double)R);
            int y0=R,y1=HH-1-R,x0=R,x1=W-1-R;
            int ntr=(y1-y0+1)*(x1-x0+1);
            std::vector<double> Phi((size_t)ntr*P), y(ntr); double patch[25], phi[26];
            int row=0; double ysum=0.0;
            for(int yy=y0;yy<=y1;++yy) for(int xx=x0;xx<=x1;++xx){
                int kk=0; for(int dy=-R;dy<=R;++dy) for(int dx=-R;dx<=R;++dx) patch[kk++]=A[(size_t)(yy+dy)*W+(xx+dx)];
                for(int k=0;k<K;++k) phi[k]=patch[k]-0.5; phi[K]=1.0;
                for(int j=0;j<P;++j) Phi[(size_t)row*P+j]=phi[j];
                y[row]=tA[(size_t)yy*W+xx]; ysum+=y[row]; ++row; }
            int S=row;
            std::vector<double> G((size_t)P*P,0.0), rhs(P,0.0);
            for(int t=0;t<S;++t){ const double* ph=&Phi[(size_t)t*P]; double yt=y[t];
                for(int i=0;i<P;++i){ rhs[i]+=ph[i]*yt; for(int j=0;j<P;++j) G[(size_t)i*P+j]+=ph[i]*ph[j]; } }
            for(int i=0;i<P;++i) G[(size_t)i*P+i]+=1e-6;
            std::vector<double> M((size_t)P*(P+1),0.0);
            for(int i=0;i<P;++i){ for(int j=0;j<P;++j) M[(size_t)i*(P+1)+j]=G[(size_t)i*P+j]; M[(size_t)i*(P+1)+P]=rhs[i]; }
            for(int col=0;col<P && lin2_ok;++col){
                int piv=col; for(int r=col+1;r<P;++r) if(std::abs(M[(size_t)r*(P+1)+col])>std::abs(M[(size_t)piv*(P+1)+col])) piv=r;
                for(int j=col;j<=P;++j) std::swap(M[(size_t)col*(P+1)+j],M[(size_t)piv*(P+1)+j]);
                double d=M[(size_t)col*(P+1)+col]; if(std::abs(d)<1e-15){ lin2_ok=false; break; }
                for(int r=col+1;r<P;++r){ double f=M[(size_t)r*(P+1)+col]/d; for(int j=col;j<=P;++j) M[(size_t)r*(P+1)+j]-=f*M[(size_t)col*(P+1)+j]; } }
            std::vector<double> W2(P,0.0);
            if(lin2_ok){ for(int i=P-1;i>=0;--i){ double s=M[(size_t)i*(P+1)+P]; for(int j=i+1;j<P;++j) s-=M[(size_t)i*(P+1)+j]*W2[j]; W2[i]=s/M[(size_t)i*(P+1)+i]; } }
            double str=0.0; for(int t=0;t<S;++t){ const double* ph=&Phi[(size_t)t*P]; double pr=0.0; for(int j=0;j<P;++j) pr+=ph[j]*W2[j]; double e=y[t]-pr; str+=e*e; }
            l2_tr=std::sqrt(str/std::max(S,1));
            double ste=0.0; int te=0;
            for(int yy=y0;yy<=y1;++yy) for(int xx=x0;xx<=x1;++xx){
                int kk=0; for(int dy=-R;dy<=R;++dy) for(int dx=-R;dx<=R;++dx) patch[kk++]=B[(size_t)(yy+dy)*W+(xx+dx)];
                for(int k=0;k<K;++k) phi[k]=patch[k]-0.5; phi[K]=1.0;
                double pr=0.0; for(int j=0;j<P;++j) pr+=phi[j]*W2[j];
                double yt=tB[(size_t)yy*W+xx]; double e=yt-pr; ste+=e*e; ++te; }
            l2_te=std::sqrt(ste/std::max(te,1));
            // Input-output blur fidelity is exact (~1e-9 RMSE). Direct sparse PSF-tap weight
            // identification from the 25 correlated patch features was ill-conditioned (large
            // canceling readout coefficients, psfWeightMaxErr ~3e3 even after mean-centering), so
            // per-tap kernel recovery is NOT asserted; it needs whitening + constrained/non-negative/
            // sparse LS and is future work. Surrogate blur fidelity (held-out RMSE) is the robust result.
            lin2_ok = lin2_ok && std::isfinite(l2_te) && l2_tr<1e-3 && l2_te<1e-3;
            std::printf("lin2 defocus linear-readout P=%d trainRMSE=%.2e testRMSE=%.2e lin2_ok=%d\n",
                P,l2_tr,l2_te,(int)lin2_ok);
        }
        sensor_ok = sensor_ok && lin2_ok;
        std::printf("lin2_ok=%d\n",(int)lin2_ok);
        // Follow-up to the ill-conditioned ridge PSF readout: identify the unknown FIR blur kernel
        // by per-tap zero-mean cross-correlation (white-input Wiener-Hopf / correlation system ID),
        // no matrix inverse. Interior white-noise patches make taps near-independent, conditioning
        // the sparse 13-tap disk recovery that raw mean-offset ridge could not. Deterministic, no RNG.
        bool sysid_ok=true; double sid_err=0.0; int sid_n=0,sid_taps=0;
        {
            const int W=48,HH=48,R=2,K=25;
            auto make_img=[&](unsigned seed){ std::mt19937 g(seed); std::uniform_real_distribution<double> d(0.0,1.0);
                std::vector<double> im((size_t)W*HH); for(double&x:im) x=d(g); return im; };
            std::vector<double> A=make_img(303), tA=A;
            defocus_disk_blur(tA,W,HH,(double)R);
            int y0=R,y1=HH-1-R,x0=R,x1=W-1-R;
            double sp[25]={}, sp2[25]={}, spy[25]={}, sy=0.0; long n=0; double patch[25];
            for(int yy=y0;yy<=y1;++yy) for(int xx=x0;xx<=x1;++xx){
                int kk=0; for(int dy=-R;dy<=R;++dy) for(int dx=-R;dx<=R;++dx) patch[kk++]=A[(size_t)(yy+dy)*W+(xx+dx)];
                double y=tA[(size_t)yy*W+xx]; sy+=y; ++n;
                for(int k=0;k<K;++k){ double p=patch[k]; sp[k]+=p; sp2[k]+=p*p; spy[k]+=p*y; }
            }
            double my=sy/(double)n;
            const int KW=2*R+1; // 5x5 neighborhood grid stride (flattened patch has K=KW*KW)
            for(int k=0;k<K;++k){
                int row=k/KW, col=k%KW, dy=row-R, dx=col-R;
                bool in=(dx*dx+dy*dy <= R*R+1e-9); if(in) ++sid_taps;
                double mk=sp[k]/(double)n;
                double var=sp2[k]-(double)n*mk*mk;   // sum (p-mean_k)^2
                double cov=spy[k]-(double)n*mk*my;   // sum (p-mean_k)(y-mean_y)
                double h = var>1e-9 ? cov/var : 0.0; // white-input per-tap FIR / correlation estimate
                double expect = in ? 1.0/13.0 : 0.0; // defocus_disk_blur normalizes its 13 in-disk taps
                sid_err=std::max(sid_err, std::abs(h-expect));
            }
            sid_n=(int)n;
            sysid_ok = std::isfinite(sid_err) && sid_err<0.05 && sid_taps==13;
            std::printf("sysid xcorr FIR kernel n=%d taps=%d maxErr=%.2e sysid_ok=%d\n",
                sid_n,sid_taps,sid_err,(int)sysid_ok);
        }
        sensor_ok = sensor_ok && sysid_ok;
        std::printf("sysid_ok=%d\n",(int)sysid_ok);
        return (worst<.001 && periodic<1e-10 && constant<1e-10 && filtered<1e-10 && filtered_ref<1e-5 && sensor_ok)?0:1;
    }
    if (bench) {
        volatile double sink=0; auto start=std::chrono::steady_clock::now();
        for(int i=0;i<rows;++i) sink=sink+p.mean(frame+i*row,exposure);
        auto mid=std::chrono::steady_clock::now();
        for(int i=0;i<rows;++i) sink=sink+p.sampled(frame+i*row,exposure,samples);
        auto end=std::chrono::steady_clock::now();
        double a=std::chrono::duration<double,std::milli>(mid-start).count(),b=std::chrono::duration<double,std::milli>(end-mid).count();
        std::fprintf(stderr,"analytic_ms=%.6f sampled_ms=%.6f speedup=%.2f samples=%d sink=%.6f\n",a,b,b/a,samples,(double)sink); return 0;
    }
    if (wb_failure) {
        int h = height>0 ? height : rows;
        auto eps_c=illuminant_eps(illuminant,illum_temp,illum_mono,photons_per_sec,spec_step);
        auto fail=evaluate_wb_methods(eps_c,exposure,width,h,true);
        auto ctrl=evaluate_wb_methods(eps_c,exposure,width,h,false);
        std::fprintf(stderr,"wb_failure illuminant=%s temp=%.9g eps_rgb=%.9g,%.9g,%.9g\n",illuminant.c_str(),illum_temp,eps_c[0],eps_c[1],eps_c[2]);
        std::fprintf(stderr,"wb_failure colored gains_gw=%.9g,%.9g,%.9g gains_ideal=%.9g,%.9g,%.9g neutral_after_gw=%.9g,%.9g,%.9g neutral_spread_pct=%.9g\n",
            fail.gains_gw[0],fail.gains_gw[1],fail.gains_gw[2],fail.gains_ideal[0],fail.gains_ideal[1],fail.gains_ideal[2],
            fail.neutral_after_gw[0],fail.neutral_after_gw[1],fail.neutral_after_gw[2],fail.spread_pct);
        std::fprintf(stderr,"wb_failure uniform_control neutral_spread_pct=%.9g\n",ctrl.spread_pct);
        std::fprintf(stderr,"wb_methods colored gw_spread=%.9g sog_spread=%.9g ge_spread=%.9g neutral_gw=%.9g,%.9g,%.9g neutral_sog=%.9g,%.9g,%.9g neutral_ge=%.9g,%.9g,%.9g\n",
            fail.spread_pct,fail.spread_sog_pct,fail.spread_ge_pct,
            fail.neutral_after_gw[0],fail.neutral_after_gw[1],fail.neutral_after_gw[2],
            fail.neutral_after_sog[0],fail.neutral_after_sog[1],fail.neutral_after_sog[2],
            fail.neutral_after_ge[0],fail.neutral_after_ge[1],fail.neutral_after_ge[2]);
        std::fprintf(stderr,"wb_methods colored gains_sog=%.9g,%.9g,%.9g gains_ge=%.9g,%.9g,%.9g\n",
            fail.gains_sog[0],fail.gains_sog[1],fail.gains_sog[2],fail.gains_ge[0],fail.gains_ge[1],fail.gains_ge[2]);
        std::fprintf(stderr,"wb_methods optical_ge colored opt_spread=%.9g dem_spread=%.9g opt_gains_ge=%.9g,%.9g,%.9g dem_gains_ge=%.9g,%.9g,%.9g\n",
            fail.spread_ge_opt_pct,fail.spread_ge_pct,
            fail.gains_ge_opt[0],fail.gains_ge_opt[1],fail.gains_ge_opt[2],
            fail.gains_ge[0],fail.gains_ge[1],fail.gains_ge[2]);
        std::fprintf(stderr,"wb_methods uniform gw_spread=%.9g sog_spread=%.9g ge_spread=%.9g neutral_ge=%.9g,%.9g,%.9g gains_ge=%.9g,%.9g,%.9g\n",ctrl.spread_pct,ctrl.spread_sog_pct,ctrl.spread_ge_pct,ctrl.neutral_after_ge[0],ctrl.neutral_after_ge[1],ctrl.neutral_after_ge[2],ctrl.gains_ge[0],ctrl.gains_ge[1],ctrl.gains_ge[2]);
        return 0;
    }
    if (quant_sweep) {
        // Bits 1..16 x signal levels. A mid-scale pedestal keeps the e=0 point unclipped
        // at every depth (measure_ptc subtracts it back out). excess_var_e isolates the
        // quantisation contribution: var_e - (e + read^2).
        std::mt19937 rng(seed);
        std::puts("bits,electrons,step_e,quant_var_e,var_e,expected_var_e,excess_var_e");
        int crossover=-1;
        for(int b=1;b<=16;++b){
            Sensor s=sensor; s.bits=b; s.black_level_dn=0.5*s.max_dn();
            if (crossover<0 && s.quant_var_e()<=read_noise*read_noise) crossover=b;
            for(double frac : {0.0,0.01,0.05,0.2,0.5}) {
                double e=frac*full_well;
                PtcPoint pt=measure_ptc(s,e,ptc_samples,rng);
                double expected=e+read_noise*read_noise+s.quant_var_e();
                std::printf("%d,%.9g,%.9g,%.9g,%.9g,%.9g,%.9g\n",b,e,s.step_e(),s.quant_var_e(),pt.var_e,expected,pt.var_e-e-read_noise*read_noise);
            }
        }
        std::fprintf(stderr,"quant_fit crossover_bits=%d read_noise_e=%.9g full_well_e=%.9g samples=%d\n",crossover,read_noise,full_well,ptc_samples);
        return 0;
    }
    if (diffraction_report) {
        // Issue #2 wave-optics: FFT Fraunhofer PSF of a circular pupil vs Airy 2.44 lambda N.
        const int DN=512, DA=32; const double lam_nm=550.0, fill=2.0*DA/DN;
        AiryResult a=airy_diffraction(DN,DA);
        double parseval=(double)DN*DN*(double)a.open_count; // unnormalized 2D FFT: sum|F|^2 = n^2 Nopen
        double flux_rel = a.flux>0.0 ? std::abs(a.flux-parseval)/parseval : 1.0;
        double ring_rel = (a.found && a.r_pred_px>0.0) ? std::abs(a.r_min_px/a.r_pred_px-1.0) : 1.0;
        std::printf("diffraction_fft n=%d pupil_radius_px=%d fill=%.6g open=%lld lambda_nm=%.0f\n",
            DN,DA,fill,a.open_count,lam_nm);
        std::printf("airy_first_dark_ring fft_measured_r_px=%.4g predicted_r_px=%.4g ring_rel_err=%.4g found=%d\n",
            a.r_min_px,a.r_pred_px,ring_rel,(int)a.found);
        std::printf("parseval flux=%.9g expected=%.9g rel_err=%.3g\n",a.flux,parseval,flux_rel);
        std::puts("f_number,lambda_nm,airy_diameter_um_2.44lambdaN,fft_derived_diameter_um,focal_sample_spacing_um_per_px,ring_r_px");
        for(double Nf : {1.4,2.0,2.8,4.0,5.6,8.0,11.0,16.0,22.0}){
            double lam_um=lam_nm*1e-3;
            double d_analytic=2.44*lam_um*Nf;               // Airy first-zero diameter, sensor plane, um
            double dx_um=lam_um*Nf*fill;                   // FFT focal-plane sample spacing, um/bin
            double d_fft=2.0*a.r_min_px*dx_um;              // measured ring via FFT physical scale
            std::printf("%.2g,%.0f,%.6g,%.6g,%.6g,%.4g\n",Nf,lam_nm,d_analytic,d_fft,dx_um,a.r_min_px);
        }
        std::fprintf(stderr,"diffraction_report ring_px=%.3g pred_px=%.3g ring_rel=%.4g parseval_rel=%.3g found=%d\n",
            a.r_min_px,a.r_pred_px,ring_rel,flux_rel,(int)a.found);
        return 0;
    }
    if (spike_report) {
        // Issue #2 / Starburst: polygonal-aperture Fraunhofer diffraction spikes.
        // Each straight blade edge yields a streak perpendicular to it; opposite parallel
        // edges overlap for even N -> N visible rays, while odd N has no parallels -> 2N rays.
        const int SN=512, SR=32;
        std::puts("sides,predicted_visible_rays,open_pupil_samples,flux,cross_spike_ratio_square");
        double square_ratio=0.0;
        for(int sides : {4,6,8}){
            SpikeResult s=spike_diffraction(SN,SR,sides,0.0);
            if(sides==4) square_ratio=s.cross_ratio;
            std::string ratio = (sides==4) ? std::to_string(s.cross_ratio) : std::string("n/a");
            std::printf("%d,%d,%lld,%.6g,%s\n",sides,s.predicted_rays,s.open_count,s.flux,ratio.c_str());
        }
        std::fprintf(stderr,"spike_report rule: even blades N -> N overlapping rays; odd N -> 2N rays (7->14). "
            "square FFT cross_spike_ratio=%.3g (axis vs diagonal gap per-pixel PSF energy, annulus 12..128 bins)\n",
            square_ratio);
        return 0;
    }
    if (glare_report) {
        // Issue #9 wide stray-light component + black-target metric (see veiling_glare_mix).
        // Fixed reproducible conditions the #9 comment asks to hold constant when later
        // comparing full ghost-path enumeration vs a wide/veil approximation: 100x100 linear
        // field, white=1.0, black target=0, frame-mean mixing only, no extra off-screen/
        // border light, no sensor noise/quantisation. G0 is the empirical wide-veil anchor:
        // led-research exp.103 full-average store mix = 0.39096% black/white for one black
        // pixel; Imatest EOS 20D (24-70 F2.8L @70mm F8, no-filter RAW) veiling glare 0.391%.
        const int S=100; const double W=1.0, G0=0.00391;
        std::fprintf(stderr,"glare_report fixed: field=%dx%d white=%.3g black_target=0 offscreen_extra=0 mixing=frame_mean g=%.5g (anchor 0.39096%% store / 0.391%% Imatest EOS20D)\n",
            S,S,W,G0);
        std::puts("target_px,target_area_frac,global_mean_in,target_level,white_level,glare_ratio_pct,flux_rel_err");
        for(int t : {1,10,50}){
            std::vector<double> f((size_t)S*S,W);
            int x0=(S-t)/2, y0=(S-t)/2;
            for(int y=y0;y<y0+t;++y) for(int x=x0;x<x0+t;++x) f[(size_t)y*S+x]=0.0;
            double sum0=0.0; for(double v:f) sum0+=v;
            double mean_in=sum0/(double)f.size();
            veiling_glare_mix(f,G0);
            double tsum=0.0,wsum=0.0; long long tn=0,wn=0;
            for(int y=0;y<S;++y) for(int x=0;x<S;++x){
                bool tgt=(x>=x0&&x<x0+t&&y>=y0&&y<y0+t);
                double v=f[(size_t)y*S+x];
                if(tgt){tsum+=v;++tn;} else {wsum+=v;++wn;}
            }
            double tlevel=tn?tsum/(double)tn:0.0, wlevel=wn?wsum/(double)wn:1.0;
            double ratio=wlevel>0.0? tlevel/wlevel : 0.0;
            double sum1=0.0; for(double v:f) sum1+=v;
            double flux_rel=sum0>0.0? std::abs(sum1-sum0)/sum0 : 0.0;
            double area=(double)t*(double)t/((double)S*S);
            std::printf("%d,%.6g,%.6g,%.6g,%.6g,%.5f,%.3g\n",t,area,mean_in,tlevel,wlevel,100.0*ratio,flux_rel);
        }
        std::fprintf(stderr,"glare_report note: full-screen average mix is the WIDE component only; discrete ghost paths/Fresnel/coating/upper-bound omission are Issue #9 local-peak work. The ratio falls as black-target area grows because the frame mean drops; hold target area and off-screen light fixed in enumeration-vs-approximation comparisons.\n");
        return 0;
    }
    if (mtf_report) {
        // Issue #2 resolution/MTF: diffraction-limited incoherent circular-aperture MTF.
        // f_c=1/(lambda N_f) cycles/mm; sensor Nyquist=1/(2 pitch). F1.4-F22 cutoff + MTF50.
        const double lam_nm=550.0, pitch_um=(pixel_pitch_um>0.0?pixel_pitch_um:1.0);
        double x50=diffraction_mtf50_x();
        std::printf("mtf diffraction-limited circular aperture lambda=%.0fnm pitch=%.3gum mtf50_x=%.4g (fraction of f_c)\n",
            lam_nm,pitch_um,x50);
        std::puts("f_number,f_cycles_per_mm,f_cycles_per_px,nyquist_cycles_per_px,mtf50_cycles_per_px,diffraction_before_nyquist");
        for(double Nf : {1.4,2.0,2.8,4.0,5.6,8.0,11.0,16.0,22.0}){
            double fc_mm=diffraction_cutoff_cycles_mm(lam_nm,Nf);
            double fc_px=cycles_mm_to_cycles_px(fc_mm,pitch_um);
            const double nyq=0.5;
            double mtf50_px=x50*fc_px;
            std::printf("%.2g,%.6g,%.6g,%.3g,%.6g,%d\n",Nf,fc_mm,fc_px,nyq,mtf50_px,(fc_px<nyq)?1:0);
        }
        double N_cross=2.0*pitch_um/(lam_nm*1e-3); // pitch/lambda both um: N where f_c,px = Nyquist 0.5
        std::fprintf(stderr,"mtf_report x50=%.4g f_c=1/(lambda N); diffraction cutoff crosses sensor Nyquist at N~%.2g for pitch %.2gum (lambda %.0fnm)\n",
            x50,N_cross,pitch_um,lam_nm);
        return 0;
    }
    if (psf_compress_report) {
        // Issue #3 data-independent low-rank PSF/SVD research core (synthetic bank only).
        print_psf_compress_report();
        return 0;
    }
    if (wavefront_report) {
        // Issue #2 Zernike wavefront aberration PSF / Strehl + Marechal report (research proxy).
        print_wavefront_report();
        return 0;
    }
    if (otf_report) {
        // Issue #2 numerical FFT OTF vs analytic diffraction MTF cross-check.
        print_otf_report();
        return 0;
    }
    if (dof_report) {
        // Geometric DoF/CoC + defocus disk research report (OPTICS_RESEARCH bokeh cluster).
        print_dof_report();
        return 0;
    }
    if (ee_report) {
        // Encircled-energy / PSF tail metric (Issue #2 Airy, Issue #3 PSF validation).
        print_ee_report();
        return 0;
    }
    if (banding) {
        if (row<=0) throw std::runtime_error("--banding requires --row-us > 0");
        int n=16; while(n*2<=rows) n*=2; // largest power of two <= rows
        auto sig=row_signal(p,tau,frame,row,exposure,n);
        std::vector<std::complex<double>> X(n);
        double dc=0; for(int i=0;i<n;++i){ X[i]=sig[i]; dc+=sig[i]; } dc/=n;
        X=fft(X);
        std::puts("bin,cycles_per_row,period_rows,amplitude");
        for(int k=1;k<n/2;++k)
            std::printf("%d,%.9g,%.9g,%.9g\n",k,(double)k/n,(double)n/k,2.0*std::abs(X[k])/n);
        int b=dominant_bin(X);
        double nu=alias_cycles_per_row(f,row);
        std::fprintf(stderr,"banding n=%d dc=%.9g dominant_bin=%d dominant_cycles_per_row=%.9g dominant_period_rows=%.9g dominant_amplitude=%.9g predicted_alias_cycles_per_row=%.9g predicted_bin=%.9g predicted_period_rows=%.9g\n",
            n,dc,b,(double)b/n,(double)n/b,2.0*std::abs(X[b])/n,nu,nu*n,nu>0?1.0/nu:0.0);
        return 0;
    }
    if (fpn_sweep) {
        std::mt19937 rng(seed);
        FixedPattern fp=make_pattern(fpn_side*fpn_side,prnu,dsnu_e,rng);
        std::puts("signal_e,mean_e,temporal_var_e,spatial_var_means_e,fpn_var_e");
        double sx=0,sy=0,sxx=0,sxy=0; int np=0;
        for(double frac : {0.01,0.02,0.05,0.1,0.2,0.35,0.5,0.65,0.8}) {
            FpnStats st=simulate_fpn(sensor,fp,frac*full_well,fpn_frames,rng);
            std::printf("%.9g,%.9g,%.9g,%.9g,%.9g\n",frac*full_well,st.mean_e,st.temporal_var_e,st.spatial_var_means_e,st.fpn_var_e);
            double x=st.mean_e*st.mean_e;
            sx+=x; sy+=st.fpn_var_e; sxx+=x*x; sxy+=x*st.fpn_var_e; ++np;
        }
        double denom=np*sxx-sx*sx, slope=(np*sxy-sx*sy)/denom, intercept=(sy-slope*sx)/np;
        std::fprintf(stderr,"fpn_fit prnu=%.9g dsnu_e=%.9g (set prnu=%.9g dsnu_e=%.9g) side=%d frames=%d\n",
            std::sqrt(std::max(slope,0.0)),std::sqrt(std::max(intercept,0.0)),prnu,dsnu_e,fpn_side,fpn_frames);
        return 0;
    }
    if (dark_sweep) {
        // Darkness only: charge = dark rate x exposure. mean_e slope = dark rate;
        // var_e intercept (extrapolated to t=0) = read^2, unless the ADC clips at 0 (black_dn=0).
        std::mt19937 rng(seed);
        std::puts("exposure_s,electrons_in,mean_dn,var_dn,mean_e,var_e");
        double sx=0,sy=0,sxx=0,sxy=0; int np=0;
        for(double t : {0.0,1e-4,3e-4,1e-3,3e-3,1e-2,3e-2,1e-1,3e-1,1.0}) {
            PtcPoint pt=measure_ptc(sensor,sensor.dark_electrons(t),ptc_samples,rng);
            std::printf("%.9g,%.9g,%.9g,%.9g,%.9g,%.9g\n",t,pt.electrons_in,pt.mean_dn,pt.var_dn,pt.mean_e,pt.var_e);
            sx+=t; sy+=pt.mean_e; sxx+=t*t; sxy+=t*pt.mean_e; ++np;
        }
        double denom=np*sxx-sx*sx, slope=(np*sxy-sx*sy)/denom, intercept=(sy-slope*sx)/np;
        std::fprintf(stderr,"dark_fit rate_e_per_s=%.9g intercept_e=%.9g black_dn=%.9g dark_eps=%.9g samples=%d\n",
            slope,intercept,black_dn,dark_eps,ptc_samples);
        return 0;
    }
    if (ptc) {
        // Sweep true electron level (fractions of full well, avoiding the saturation clip) and
        // fit var_e = slope*mean_e + intercept: slope~1 in electron units, intercept~read^2.
        std::mt19937 rng(seed);
        std::puts("electrons_in,mean_dn,var_dn,mean_e,var_e");
        double sx=0,sy=0,sxx=0,sxy=0; int np=0;
        for(double frac : {0.0,0.005,0.01,0.02,0.05,0.1,0.2,0.35,0.5,0.65,0.8}) {
            PtcPoint pt=measure_ptc(sensor,frac*full_well,ptc_samples,rng);
            std::printf("%.9g,%.9g,%.9g,%.9g,%.9g\n",pt.electrons_in,pt.mean_dn,pt.var_dn,pt.mean_e,pt.var_e);
            if(frac>=0.01){ sx+=pt.mean_e; sy+=pt.var_e; sxx+=pt.mean_e*pt.mean_e; sxy+=pt.mean_e*pt.var_e; ++np; }
        }
        double denom=np*sxx-sx*sx, slope=(np*sxy-sx*sy)/denom, intercept=(sy-slope*sx)/np;
        std::fprintf(stderr,"ptc_fit slope_e=%.9g intercept_e2=%.9g implied_read_e=%.9g dn_per_e=%.9g samples=%d\n",
            slope,intercept,std::sqrt(std::max(intercept,0.0)),sensor.dn_per_e(),ptc_samples);
        return 0;
    }
    if (!pgm_path.empty() || !raw_path.empty()) {
        int h = height>0 ? height : rows;
        if ((long long)width*h > 100000000LL) throw std::runtime_error("image too large");
        std::mt19937 rng(seed);
        FixedPattern fp;
        if (prnu>0 || dsnu_e>0) fp=make_pattern(width*h,prnu,dsnu_e,rng);
        std::array<double,3> eps_c{0,0,0};
        if (bayer) eps_c=illuminant_eps(illuminant,illum_temp,illum_mono,photons_per_sec,spec_step);
        const size_t Npx=(size_t)width*h;
        std::vector<uint16_t> img(Npx);
        // Pass 1: peak integrated optical photo-electron image Q in linear light (PWM held at
        // peak, temporal average m=1). The shift-invariant lens PSF acts on this spatial
        // radiance before the CFA/sensor; the rolling-shutter/PWM row factor m(y) is applied
        // after blur in pass 2. This ordering is exact because the PWM/phosphor illumination is
        // spatially uniform, so temporal integration commutes with the spatial optics. Bayer
        // keeps a full pre-CFA RGB buffer; mono uses plane 0. Dark/PRNU/DSNU/noise stay pass 2.
        std::vector<std::array<double,3>> opt(Npx, std::array<double,3>{0.0,0.0,0.0});
        double dk_e=sensor.dark_electrons(exposure);
        for(int y=0;y<h;++y) {
            for(int x=0;x<width;++x) {
                size_t idx=(size_t)y*width+x;
                if (!bayer) { opt[idx][0]=sensor.electrons(1.0,exposure,scene); continue; }
                int pi=patch_index(x,y,width,h);
                for(int c=0;c<3;++c) {
                    double refl = (scene_pattern=="blocks") ? kPatchRefl[pi][c] : 1.0;
                    opt[idx][c]=scene*exposure*eps_c[c]*refl;
                }
            }
        }
        // Lateral chromatic aberration: per-channel radial magnification of the pre-CFA optical
        // image (linear resampling, so like the PSF it commutes with uniform temporal integration).
        // Applied before the PSF; both are shift/linear lens transfers on the same optical buffer.
        if (bayer && ca_strength!=0.0) apply_chromatic_aberration(opt,width,h,ca_strength);
        // Optical low-pass in the linear electron domain, pre-CFA. diffract = Airy-core
        // Gaussian from f-number/wavelength/pitch; gaussian = explicit sigma. none = identity.
        if (psf_mode!="none") {
            if (bayer) {
                double sig_px[3];
                for(int c=0;c<3;++c)
                    sig_px[c] = (psf_mode=="gaussian") ? psf_sigma_px
                        : diffraction_sigma_um(bayer_lambda_nm(c),f_number)/pixel_pitch_um;
                blur_rgb_optical(opt,width,h,sig_px);
            } else {
                double lam = (illuminant=="mono") ? illum_mono : 550.0;
                double sig_px = (psf_mode=="gaussian") ? psf_sigma_px
                        : diffraction_sigma_um(lam,f_number)/pixel_pitch_um;
                std::vector<double> plane(Npx);
                for(size_t i=0;i<Npx;++i) plane[i]=opt[i][0];
                blur_plane(plane,width,h,sig_px);
                for(size_t i=0;i<Npx;++i) opt[i][0]=plane[i];
            }
        }
        // Uniform geometric defocus (pillbox bokeh disk) on the same pre-CFA linear buffer,
        // after the PSF and before vignetting/distortion; radius in px, off by default. Uniform
        // only: without a per-pixel depth map this is NOT depth-dependent DoF/bokeh.
        if (defocus_radius_px>0.0) apply_defocus_disk(opt,width,h,defocus_radius_px,bokeh_blades,bokeh_rotation_deg*std::acos(-1.0)/180.0);
        // Natural lens vignetting (cos^4 field falloff) on the linear optical image, after
        // CA/PSF and before the row PWM factor m(y) and CFA/sensor; off (0) by default.
        if (vignetting_deg>0.0) apply_vignetting(opt,width,h,vignetting_deg);
        // Geometric radial distortion (achromatic lens aberration) on the same pre-CFA linear
        // optical buffer; composed as an independent first-order lens-transfer layer. Off by default.
        if (distortion_k1!=0.0 || tangent_p1!=0.0 || tangent_p2!=0.0)
            apply_distortion(opt,width,h,distortion_k1,tangent_p1,tangent_p2);
        // Highlight bloom / lens-sensor glow on the same pre-CFA linear buffer, after the
        // geometric lens transfers and before row PWM/CFA. Additive visual approximation; off.
        if (bloom_intensity>0.0) {
            double bloom_thr_e = bloom_threshold_frac*full_well;
            apply_bloom(opt,width,h,bloom_thr_e,bloom_intensity,bloom_glow_px);
        }
        // Pass 2: apply the row's rolling-shutter/PWM exposure average m(y) to the blurred
        // optics, then CFA sample + per-pixel sensor (PRNU/dark/DSNU, shot+read, quantise). The
        // single apply_charge rng call per pixel stays in raster order; with psf=none blurred Q
        // is Q and m(y)*Q equals the original fused se, so output is bit-identical.
        uint16_t max_dn=(uint16_t)((1u<<bits)-1u); long long sat=0; double dn_sum=0;
        double ch_sum[3]={0,0,0}; long long ch_cnt[3]={0,0,0}; long long ch_sat[3]={0,0,0};
        for(int y=0;y<h;++y) {
            double t=frame+y*row;
            double m = tau>0 ? p.filtered_mean(t,exposure,tau) : p.mean(t,exposure);
            for(int x=0;x<width;++x) {
                size_t idx=(size_t)y*width+x;
                int ch = bayer ? bayer_channel(x,y) : 1;
                double q = bayer ? opt[idx][ch] : opt[idx][0];
                double se = m*q;
                double g = fp.gain.empty() ? 1.0 : fp.gain[idx];
                double d = fp.gain.empty() ? 0.0 : fp.dsnu_e[idx];
                uint16_t dn = sensor.apply_charge(se,dk_e,g,d,rng);
                img[idx]=dn; dn_sum+=dn; if(dn==max_dn) ++sat;
                if (bayer) { ch_sum[ch]+=dn; ++ch_cnt[ch]; if(dn==max_dn) ++ch_sat[ch]; }
            }
        }
        if (bayer)
            std::fprintf(stderr,"color=bayer illuminant=%s temp=%.9g eps_rgb=%.9g,%.9g,%.9g mean_dn_rgb=%.3f,%.3f,%.3f saturated_rgb=%.4f,%.4f,%.4f%%\n",
                illuminant.c_str(),illum_temp,eps_c[0],eps_c[1],eps_c[2],
                ch_cnt[0]?ch_sum[0]/ch_cnt[0]:0,ch_cnt[1]?ch_sum[1]/ch_cnt[1]:0,ch_cnt[2]?ch_sum[2]/ch_cnt[2]:0,
                ch_cnt[0]?100.0*ch_sat[0]/ch_cnt[0]:0,ch_cnt[1]?100.0*ch_sat[1]/ch_cnt[1]:0,ch_cnt[2]?100.0*ch_sat[2]/ch_cnt[2]:0);
        std::vector<uint16_t> rgb16;
        if (demosaic && linear) {
            // Linear domain: DN -> electrons (pedestal subtracted) -> demosaic/WB -> requantise
            // with the same pedestal. Gains are computed on electron means, so a nonzero
            // black level does not bias them toward 1.
            double gg=sensor.dn_per_e();
            std::vector<double> em(img.size());
            for(size_t i=0;i<img.size();++i) em[i]=(img[i]-sensor.black_level_dn)/gg;
            auto rgb=demosaic_bilinear(em,width,h);
            std::array<double,3> gains{wb_r,wb_g,wb_b};
            if (wb_mode=="auto") gains=wb_auto_gains(rgb);
            else if (wb_mode=="shades") gains=gains_from_estimate(shades_estimate(rgb));
            else if (wb_mode=="grayedge") gains=gains_from_estimate(grayedge_estimate(rgb,width,h));
            apply_wb(rgb,gains,sensor.full_well_e);
            rgb16.resize(rgb.size()*3);
            double post[3]={0,0,0};
            for(size_t i=0;i<rgb.size();++i) for(int c=0;c<3;++c){
                rgb16[i*3+c]=sensor.quantize(rgb[i][c]); post[c]+=rgb16[i*3+c];
            }
            std::fprintf(stderr,"demosaic=bilinear linear=1 wb=%s gains=%.9g,%.9g,%.9g mean_rgb_after_dn=%.3f,%.3f,%.3f\n",
                wb_mode.c_str(),gains[0],gains[1],gains[2],post[0]/rgb.size(),post[1]/rgb.size(),post[2]/rgb.size());
        } else if (demosaic) {
            auto rgb=demosaic_bilinear(img,width,h);
            std::array<double,3> gains{wb_r,wb_g,wb_b};
            if (wb_mode=="auto") gains=wb_auto_gains(rgb);
            else if (wb_mode=="shades") gains=gains_from_estimate(shades_estimate(rgb));
            else if (wb_mode=="grayedge") gains=gains_from_estimate(grayedge_estimate(rgb,width,h));
            apply_wb(rgb,gains,max_dn);
            rgb16.resize(rgb.size()*3);
            double post[3]={0,0,0};
            for(size_t i=0;i<rgb.size();++i) for(int c=0;c<3;++c){
                rgb16[i*3+c]=(uint16_t)std::llround(rgb[i][c]); post[c]+=rgb[i][c];
            }
            std::fprintf(stderr,"demosaic=bilinear wb=%s gains=%.9g,%.9g,%.9g mean_rgb_after=%.3f,%.3f,%.3f\n",
                wb_mode.c_str(),gains[0],gains[1],gains[2],post[0]/rgb.size(),post[1]/rgb.size(),post[2]/rgb.size());
        }
        const std::vector<uint16_t>& out = demosaic ? rgb16 : img;
        if (!raw_path.empty()) { // little-endian uint16, row-major (RGB-interleaved when demosaiced), no header
            std::FILE* fp=std::fopen(raw_path.c_str(),"wb"); if(!fp) throw std::runtime_error("cannot open raw16 output");
            for(uint16_t dn: out) { unsigned char b[2]={(unsigned char)(dn&0xff),(unsigned char)(dn>>8)}; std::fwrite(b,1,2,fp); }
            std::fclose(fp);
        }
        if (!pgm_path.empty()) { // P5 mono / P6 demosaiced; samples >255 are big-endian per the PNM spec
            std::FILE* fp=std::fopen(pgm_path.c_str(),"wb"); if(!fp) throw std::runtime_error("cannot open image output");
            std::fprintf(fp,"%s\n%d %d\n%u\n",demosaic?"P6":"P5",width,h,(unsigned)max_dn);
            for(uint16_t dn: out) { if(max_dn>255) { unsigned char b[2]={(unsigned char)(dn>>8),(unsigned char)(dn&0xff)}; std::fwrite(b,1,2,fp); } else { unsigned char b=(unsigned char)dn; std::fwrite(&b,1,1,fp); } }
            std::fclose(fp);
        }
        std::fprintf(stderr,"image=%dx%d bits=%d mean_dn=%.3f saturated=%.4f%% max_dn=%u\n",width,h,bits,dn_sum/img.size(),100.0*(double)sat/(double)img.size(),(unsigned)max_dn);
        return 0;
    }
    std::puts("row,start_us,mean,filtered_mean");
    for(int i=0;i<rows;++i) {double t=frame+i*row; std::printf("%d,%.9f,%.12g,%.12g\n",i,t*1e6,p.mean(t,exposure),tau>0?p.filtered_mean(t,exposure,tau):p.mean(t,exposure));}
 } catch(const std::exception& e) {std::fprintf(stderr,"error: %s\n",e.what()); return 2;}
}
