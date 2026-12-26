#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

// Shared spectral -> electrons integration (used by spectral_qe and pwm_rolling_shutter).
// Wavelength grid in nm. Illuminant spectra are spectral power densities S(lambda)
// (energy per nm, arbitrary units). Photon flux is proportional to S(lambda)*lambda,
// so channel electrons = photon_rate * int(S*lambda*QE dlambda) / int(S*lambda dlambda).
// Channel QE curves are synthetic Gaussians (documented in the spectral_qe README),
// not measured data.
namespace spectral {
struct Grid { std::vector<double> lambda; };
inline Grid make_grid(double step) {
    if (step<=0) throw std::runtime_error("invalid step");
    Grid g;
    for (double l=380.0;l<=780.0+1e-9;l+=step) g.lambda.push_back(l);
    return g;
}
inline double trapz(const Grid& g, const std::vector<double>& y) {
    double s=0;
    for (size_t i=1;i<g.lambda.size();++i) s+=(g.lambda[i]-g.lambda[i-1])*0.5*(y[i]+y[i-1]);
    return s;
}
inline std::vector<double> spectrum_blackbody(const Grid& g, double temp_k) {
    const double c2=1.438776877e7; // hc/k in nm*K
    std::vector<double> s(g.lambda.size());
    for (size_t i=0;i<g.lambda.size();++i){
        double l=g.lambda[i], x=c2/(l*temp_k);
        s[i]=1.0/(std::pow(l,5.0)*std::expm1(x)); // Planck shape, arbitrary scale
    }
    return s;
}
inline std::vector<double> spectrum_flat_n(const Grid& g) { return std::vector<double>(g.lambda.size(),1.0); }
inline std::vector<double> spectrum_mono(const Grid& g, double target_nm) {
    std::vector<double> s(g.lambda.size(),0.0);
    size_t best=0; double bd=1e300;
    for (size_t i=0;i<g.lambda.size();++i){ double d=std::abs(g.lambda[i]-target_nm); if(d<bd){bd=d;best=i;} }
    s[best]=1.0; // single-bin delta; nearest grid wavelength wins
    return s;
}
struct Channel { const char* name; double peak, mu, sigma; };
inline const Channel kChannels[3] = {{"R",0.55,630.0,50.0},{"G",0.60,532.0,45.0},{"B",0.50,465.0,40.0}};
inline std::vector<double> channel_qe(const Grid& g, const Channel& c) {
    std::vector<double> q(g.lambda.size());
    for (size_t i=0;i<g.lambda.size();++i){
        double d=(g.lambda[i]-c.mu)/c.sigma;
        q[i]=c.peak*std::exp(-0.5*d*d);
    }
    return q;
}
// electrons/sec for a given QE curve and total incident photon rate.
inline double electrons_per_sec(const Grid& g, const std::vector<double>& S, const std::vector<double>& QE, double photon_rate) {
    std::vector<double> num(g.lambda.size()), den(g.lambda.size());
    for (size_t i=0;i<g.lambda.size();++i){ den[i]=S[i]*g.lambda[i]; num[i]=den[i]*QE[i]; }
    double d=trapz(g,den);
    if (!(d>0)) throw std::runtime_error("spectrum has no photon flux on grid");
    return photon_rate*trapz(g,num)/d;
}
// Per-channel electrons/sec (R,G,B) for one illuminant spectrum.
inline std::array<double,3> channel_electrons_per_sec(const Grid& g, const std::vector<double>& S, double photon_rate) {
    std::array<double,3> out{};
    for(int c=0;c<3;++c) out[c]=electrons_per_sec(g,S,channel_qe(g,kChannels[c]),photon_rate);
    return out;
}
} // namespace spectral
