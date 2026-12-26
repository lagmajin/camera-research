#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <stdexcept>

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
int main(int argc, char** argv) {
 try {
    double f=1000, duty=.3, phase=0, row=20e-6, exposure=250e-6, tau=0, frame=0;
    int rows=1080, samples=4096;
    bool test=false, bench=false;
    for (int i=1;i<argc;++i) {
        if (!std::strcmp(argv[i],"--test")) {test=true;continue;}
        if (!std::strcmp(argv[i],"--bench")) {bench=true;continue;}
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
        else throw std::runtime_error("unknown option or invalid count");
    }
    if (f<=0 || duty<0 || duty>1 || row<0 || exposure<=0 || tau<0) throw std::runtime_error("invalid physical parameter");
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
        return (worst<.001 && periodic<1e-10 && constant<1e-10 && filtered<1e-10 && filtered_ref<1e-5)?0:1;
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
    std::puts("row,start_us,mean,filtered_mean");
    for(int i=0;i<rows;++i) {double t=frame+i*row; std::printf("%d,%.9f,%.12g,%.12g\n",i,t*1e6,p.mean(t,exposure),tau>0?p.filtered_mean(t,exposure,tau):p.mean(t,exposure));}
 } catch(const std::exception& e) {std::fprintf(stderr,"error: %s\n",e.what()); return 2;}
}
