// A standalone header test. Compare the numerator before division
// with the sum after pinching either or both fermion denominators.
#include "sm_pair_spin.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace hepcat::sm_loop::pair_detail {
namespace {
using matrix=dyad<double>;

// Off the fermion shells and outside the span of the bubble chords.
constexpr std::array<matrix,3> samples{{
    {288,121,121,142},{83,81,81,-13},{-125,-162,-162,87}
}};
}

// Feed the same trial momentum to each ordered pair of numerator slots.
// This test uses double, distinct from the production long double. No
// scalar integral, metric contraction or kinematic fit enters this sum.
template<> template<class F>
void spin<double>::moments(int,bool,F fn) const {
    const slot one{1,{}};
    fn(0,0,one,one);
    for (int i=1;i<=int(samples.size());++i) {
        const slot x{0,samples[i-1]};
        fn(i,0,x,one);
        fn(0,i,one,x);
        fn(i,i,x,x);
    }
}
} // namespace hepcat::sm_loop::pair_detail

namespace {
using namespace hepcat::sm_loop::pair_detail;
using states=spin<double>;

double det(matrix p) { return p.a*p.d-p.b*p.c; }

struct recombine {
    std::array<double,3> first,second,sum{};
    void operator()(int n,int a,int b,double value) {
        if (a<0) return; // metric terms only enter after integration
        for (int i=0;i<int(samples.size());++i) {
            if ((a && a!=i+1) || (b && b!=i+1)) continue;
            sum[i]+=value*(n==4?1:n==3?first[i]:first[i]*second[i]);
        }
    }
};

// Multiply out both spin sums before using either internal shell.
// A mass replaces the momentum dyad between opposite chiral labels.
double direct(const states& t,int in,int out,bool crossed,double mass,
              double invU,double invV,matrix k) {
    const auto r=t.p-k,R=crossed?t.Q-k:t.P+k;
    auto upper=[&](matrix x,matrix y) {
        const int i=t.beam;
        return t.upper(y.at(i)*r.at(1-i)*x.at(i));
    };
    auto lower=[&](matrix x,matrix y) {
        const auto link=in==out?R.at(1-in):matrix{mass,0,0,mass};
        const auto left=crossed?x:y,right=crossed?y:x;
        return t.lower(in,out,left.at(out)*link*right.at(in));
    };
    const auto a=k,b=k-t.L;
    return trace<double>([&](matrix x,matrix y) {
        const auto paired=trace<double>([&](matrix l,matrix h){
            return upper(x,l)*lower(y,h);
        });
        return paired-invV*upper(x,b)*lower(y,b)-invU*upper(a,x)*lower(a,y);
    })+invU*invV*upper(a,b)*lower(a,b);
}
} // namespace

int main() try {
    double worst=0;
    int checks=0;
    for (double m:{173.,.105,4.7,0.}) for (double c:{-.3,.73})
    for (int beam:{0,1}) for (int h:{-1,1}) for (int j:{-1,1}) {
        const double root=500,p=std::sqrt(root*root/4-m*m),f=std::sqrt(root/2+p);
        const states t(root,m,p,std::sqrt((1+c)/2),std::sqrt((1-c)/2),f,m/f,beam,h,j);
        for (int in:{0,1}) for (int out:{0,1}) for (bool crossed:{true,false})
        for (double u:{0.,1/(80.419*80.419)}) for (double v:{0.,1/(91.188*91.188)})
        for (double partner:{0.,.105,4.7,173.}) {
            recombine sink{};
            for (int i=0;i<int(samples.size());++i) {
                const auto k=samples[i];
                sink.first[i]=det(t.p-k);
                sink.second[i]=det(crossed?t.Q-k:t.P+k)-partner*partner;
            }
            t.sew(in,out,crossed,partner,u,v,u!=0,v!=0,sink);
            for (int i=0;i<int(samples.size());++i) {
                const double raw=direct(t,in,out,crossed,partner,u,v,samples[i]);
                const double error=std::abs(sink.sum[i]-raw)/
                    std::max({1.,std::abs(raw),std::abs(sink.sum[i])});
                if (!(error<2.e-10)) {
                    std::cerr<<"External and internal masses "<<m<<" "<<partner
                             <<", cosine "<<c<<", spins "<<beam<<" "<<h<<" "<<j
                             <<", chiralities "<<in<<" "<<out<<", crossed "<<crossed
                             <<", inverse masses "<<u<<" "<<v<<", sample "<<i
                             <<", pinched "<<sink.sum[i]<<", direct "<<raw<<'\n';
                    throw std::runtime_error("Pinched spinor contraction mismatch");
                }
                ++checks;
                worst=std::max(worst,error);
            }
        }
    }
    std::cout<<checks<<" off-shell products, maximum scaled error "<<worst<<'\n';
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
