#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

// Spectral -> electrons integration (base-science experiment).
// Wavelength grid in nm. Illuminant spectra are spectral power densities S(lambda)
// (energy per nm, arbitrary units). Photon flux is proportional to S(lambda)*lambda,
// so channel electrons = photon_rate * int(S*lambda*QE dlambda) / int(S*lambda dlambda).
// Channel QE curves are synthetic Gaussians (documented in README), not measured data.
struct Grid { std::vector<double> lambda; };
Grid make_grid(double step) {
    if (step<=0) throw std::runtime_error("invalid step");
    Grid g;
    for (double l=380.0;l<=780.0+1e-9;l+=step) g.lambda.push_back(l);
    return g;
}
double trapz(const Grid& g, const std::vector<double>& y) {
    double s=0;
    for (size_t i=1;i<g.lambda.size();++i) s+=(g.lambda[i]-g.lambda[i-1])*0.5*(y[i]+y[i-1]);
    return s;
}
std::vector<double> spectrum_blackbody(const Grid& g, double temp_k) {
    const double c2=1.438776877e7; // hc/k in nm*K
    std::vector<double> s(g.lambda.size());
    for (size_t i=0;i<g.lambda.size();++i){
        double l=g.lambda[i], x=c2/(l*temp_k);
        s[i]=1.0/(std::pow(l,5.0)*std::expm1(x)); // Planck shape, arbitrary scale
    }
    return s;
}
std::vector<double> spectrum_flat_n(const Grid& g) { return std::vector<double>(g.lambda.size(),1.0); }
std::vector<double> spectrum_mono(const Grid& g, double target_nm) {
    std::vector<double> s(g.lambda.size(),0.0);
    size_t best=0; double bd=1e300;
    for (size_t i=0;i<g.lambda.size();++i){ double d=std::abs(g.lambda[i]-target_nm); if(d<bd){bd=d;best=i;} }
    s[best]=1.0; // single-bin delta; nearest grid wavelength wins
    return s;
}
struct Channel { const char* name; double peak, mu, sigma; };
const Channel kChannels[3] = {{"R",0.55,630.0,50.0},{"G",0.60,532.0,45.0},{"B",0.50,465.0,40.0}};
std::vector<double> channel_qe(const Grid& g, const Channel& c) {
    std::vector<double> q(g.lambda.size());
    for (size_t i=0;i<g.lambda.size();++i){
        double d=(g.lambda[i]-c.mu)/c.sigma;
        q[i]=c.peak*std::exp(-0.5*d*d);
    }
    return q;
}
// electrons/sec for a given QE curve and total incident photon rate.
double electrons_per_sec(const Grid& g, const std::vector<double>& S, const std::vector<double>& QE, double photon_rate) {
    std::vector<double> num(g.lambda.size()), den(g.lambda.size());
    for (size_t i=0;i<g.lambda.size();++i){ den[i]=S[i]*g.lambda[i]; num[i]=den[i]*QE[i]; }
    double d=trapz(g,den);
    if (!(d>0)) throw std::runtime_error("spectrum has no photon flux on grid");
    return photon_rate*trapz(g,num)/d;
}
int main(int argc,char** argv){
 try{
    std::string illuminant="blackbody";
    double temp=6500, mono=550, photons=1e8, step=5.0;
    bool test=false;
    for(int i=1;i<argc;++i){
        if(!std::strcmp(argv[i],"--test")){test=true;continue;}
        if(!std::strcmp(argv[i],"--illuminant")){
            if(i+1>=argc) throw std::runtime_error("missing --illuminant value");
            illuminant=argv[++i]; continue;
        }
        if(i+1>=argc) throw std::runtime_error("missing option value");
        char* end=nullptr; double v=std::strtod(argv[++i],&end);
        if(*end||end==argv[i]||!std::isfinite(v)) throw std::runtime_error("invalid number");
        const char* key=argv[i-1];
        if(!std::strcmp(key,"--temp")) temp=v;
        else if(!std::strcmp(key,"--mono-nm")) mono=v;
        else if(!std::strcmp(key,"--photons-per-sec")) photons=v;
        else if(!std::strcmp(key,"--step-nm")) step=v;
        else throw std::runtime_error("unknown option");
    }
    if(temp<=0||photons<0||step<0.5||step>50) throw std::runtime_error("invalid parameter");
    Grid g=make_grid(step);
    auto get_spectrum=[&](const Grid& gg)->std::vector<double>{
        if(illuminant=="blackbody") return spectrum_blackbody(gg,temp);
        if(illuminant=="flat") return spectrum_flat_n(gg);
        if(illuminant=="mono") return spectrum_mono(gg,mono);
        throw std::runtime_error("--illuminant must be blackbody, flat or mono");
    };
    if(test){
        bool ok=true;
        // Conservation: QE==1 everywhere must give back the incident photon rate exactly.
        {
            auto S=spectrum_blackbody(g,6500);
            std::vector<double> ones(g.lambda.size(),1.0);
            double e=electrons_per_sec(g,S,ones,photons);
            ok = ok && std::abs(e-photons)/photons<1e-12;
            std::printf("qe1_electrons=%.12g expected=%.12g\n",e,photons);
        }
        // Photon weighting: a single-bin mono spectrum must return QE at that wavelength.
        {
            Grid g5=make_grid(5.0);
            auto S=spectrum_mono(g5,630.0);
            double er=electrons_per_sec(g5,S,channel_qe(g5,kChannels[0]),photons);
            double eg=electrons_per_sec(g5,S,channel_qe(g5,kChannels[1]),photons);
            ok = ok && std::abs(er/photons-0.55)<1e-12 && eg>0 && eg<er;
            std::printf("mono630 per_photon R=%.12g G=%.12g\n",er/photons,eg/photons);
        }
        // Analytic Gaussian: flat energy spectrum, Gaussian QE (mu=550, sigma=50).
        // int(lambda*QE) over R ~= mu*sigma*sqrt(2pi); denom int(lambda) over 380..780.
        {
            Grid g1=make_grid(1.0);
            auto S=spectrum_flat_n(g1);
            std::vector<double> q(g1.lambda.size());
            for(size_t i=0;i<g1.lambda.size();++i){ double d=(g1.lambda[i]-550)/50.0; q[i]=std::exp(-0.5*d*d); }
            double got=electrons_per_sec(g1,S,q,photons)/photons;
            double analytic=(550*50*std::sqrt(2*std::acos(-1.0)))/((780*780-380*380)/2.0);
            double rel=std::abs(got-analytic)/analytic;
            ok = ok && rel<0.01;
            std::printf("gauss_qe got=%.12g analytic=%.12g rel=%.4g\n",got,analytic,rel);
        }
        // Wien peak of the 6500 K Planck spectrum must sit near 446 nm.
        {
            auto S=spectrum_blackbody(g,6500);
            size_t bi=0; for(size_t i=1;i<S.size();++i) if(S[i]>S[bi]) bi=i;
            ok = ok && std::abs(g.lambda[bi]-446)<=step;
            std::printf("wien_peak_nm=%.9g\n",g.lambda[bi]);
        }
        // Grid refinement: 5 nm vs 1 nm broadband electrons must agree closely.
        {
            Grid g5=make_grid(5.0), g1=make_grid(1.0);
            double worst=0;
            for(auto& c:kChannels){
                double a=electrons_per_sec(g5,spectrum_blackbody(g5,6500),channel_qe(g5,c),photons);
                double b=electrons_per_sec(g1,spectrum_blackbody(g1,6500),channel_qe(g1,c),photons);
                worst=std::max(worst,std::abs(a-b)/b);
            }
            ok = ok && worst<0.005;
            std::printf("grid_refinement worst_rel=%.4g (5nm vs 1nm)\n",worst);
        }
        std::printf("spectral_ok=%d\n",(int)ok);
        return ok?0:1;
    }
    auto S=get_spectrum(g);
    std::puts("illuminant,channel,wavelength_peak_nm,electrons_per_sec,effective_qe,fraction_of_detected");
    double total=0; double per[3];
    for(int ci=0;ci<3;++ci){ per[ci]=electrons_per_sec(g,S,channel_qe(g,kChannels[ci]),photons); total+=per[ci]; }
    for(int ci=0;ci<3;++ci)
        std::printf("%s,%s,%.9g,%.12g,%.12g,%.12g\n",illuminant.c_str(),kChannels[ci].name,kChannels[ci].mu,per[ci],photons>0?per[ci]/photons:0.0,total>0?per[ci]/total:0.0);
 }catch(const std::exception& e){ std::fprintf(stderr,"error: %s\n",e.what()); return 2; }
}
