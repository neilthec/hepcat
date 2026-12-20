#pragma once

// Numerical part of a generated charged-pair project. No HEPCAT library
// or scalar-integral provider is needed for these two matrix elements.
#include "sm_two_mass_photon_kernel.hpp"
#include <spinas.h>

#include <algorithm>
#include <array>
#include <optional>

namespace hepcat::sm_loop {

namespace pair_spinas_detail {
// Keep products in SPINAS, adding the two-spinor adjugation used to
// interchange angle and square insertions at a chiral end.
struct matrix {
    spinas::cmatrix value;
    matrix(cdouble a,cdouble b,cdouble c,cdouble d):value(a,b,c,d) {}
    matrix(const spinas::cmatrix& x):value(x) {}
    cdouble get(int i,int j) const {return value.get(i,j);}
    matrix adj() const {return {get(1,1),-get(0,1),-get(1,0),get(0,0)};}
    matrix at(int i) const {return i?adj():*this;}
    friend matrix operator*(matrix a,const matrix& b){return a.value*b.value;}
    friend matrix operator*(cdouble x,const matrix& a){return x*a.value;}
    friend matrix operator+(const matrix& a,const matrix& b){return a.value+b.value;}
    friend matrix operator-(const matrix& a,const matrix& b){return a.value-b.value;}
};
} // namespace pair_spinas_detail

template<class parameters>
class pair_spinas_base : public spinas::process {
  protected:
    using matrix=pair_spinas_detail::matrix;
    static constexpr bool massive=std::is_same_v<parameters,two_mass_parameters<ldouble>>;
    parameters p_;
    std::optional<ldouble> cosine_;

    void check_energy(ldouble s) const {
        if constexpr(massive) {
            if (s==p_.mh2) throw std::invalid_argument("Point on the Higgs pole");
        }
        if (!(std::isfinite(s) && s>4*p_.m*p_.m && s>4*beam_mass()*beam_mass() && s!=p_.mz2))
            throw std::invalid_argument("Require an open massive pair away from the Z pole");
    }
    static void check_momenta(const ldouble a[],const ldouble b[],const ldouble q[],
                              const ldouble r[],const ldouble k[]=nullptr) {
        for (auto p:{a,b,q,r,k}) if (p && !(p[0]>0))
            throw std::invalid_argument("All external momenta must be future directed");
        for(int j=0;j<4;++j)
            if (!(std::abs((a[j]+b[j])-(q[j]+r[j])-(k?k[j]:0))<=1.e-10L*(a[0]+b[0])))
                throw std::invalid_argument("Momentum imbalance in pair production");
    }

  public:
    explicit pair_spinas_base(parameters p):p_(p) {}
    ldouble beam_mass() const {
        if constexpr(massive) return p_.beam_mass;
        return 0;
    }
    ldouble beam_speed(ldouble s) const {
        return std::sqrt(1-4*beam_mass()*beam_mass()/s);
    }
    ldouble mass() const {return p_.m;}
    ldouble s() const {cosine();return p_.s;}
    ldouble cosine() const {
        if (!cosine_) throw std::logic_error("Set the pair kinematics first");
        return *cosine_;
    }
    void set_kinematics(ldouble s,ldouble z) {
        cosine_.reset();
        check_energy(s);
        if (!(std::abs(z)<=1)) throw std::invalid_argument("Invalid scattering angle");
        p_.s=s;
        cosine_=z;
    }
    void set_momenta(const ldouble a[],const ldouble b[],const ldouble q[],
                     const ldouble r[]) override {
        cosine_.reset();
        check_momenta(a,b,q,r);
        const spinas::particle p1(a,beam_mass()),p2(b,beam_mass()),p3(q,mass()),p4(r,mass());
        const ldouble s=2*(p1.dot(p2)+beam_mass()*beam_mass());
        check_energy(s);
        const ldouble z=(p1.dot(p4)-p1.dot(p3))*2/(s*beam_speed(s)*std::sqrt(1-4*mass()*mass()/s));
        set_kinematics(s,std::clamp(z,ldouble(-1),ldouble(1)));
    }

    // x=2q.k and y=2r.k. The beam angles are measured from k, with q
    // in the xz plane. This evaluation leaves the Born event unchanged.
    pair_photon_terms<ldouble> radiation(ldouble s,ldouble x,ldouble y,ldouble z,
                                         ldouble phi,bool scaled=false) const {
        check_energy(s);
        auto k=p_;
        k.s=s;
        if constexpr(massive)
            return two_mass_photon_kernel<ldouble,matrix>(k,x,y,z,phi,scaled);
        else
            return pair_photon_kernel<ldouble,matrix>(k,x,y,z,phi,scaled);
    }
    ldouble real_amp2(const ldouble a[],const ldouble b[],const ldouble q[],
                      const ldouble r[],const ldouble k[]) const {
        check_momenta(a,b,q,r,k);
        const spinas::particle p1(a,beam_mass()),p2(b,beam_mass()),p3(q,mass()),p4(r,mass()),photon(k,0);
        const ldouble s=2*(p1.dot(p2)+beam_mass()*beam_mass()),x=2*p3.dot(photon),y=2*p4.dot(photon),d=x+y;
        check_energy(s);
        if (!(x>0 && y>0)) throw std::invalid_argument("Require a resolved photon");
        const ldouble root=std::sqrt(s),beta=beam_speed(s);
        const ldouble ak=p1.dot(photon),bk=p2.dot(photon);
        const ldouble z=std::clamp((bk-ak)/((ak+bk)*beta),ldouble(-1),ldouble(1));
        ldouble sine=std::sqrt((1-z)*(1+z));
        if constexpr(massive) {
            // Recover sin(theta) even when the cosine rounds to +/-1.
            // SPINAS evaluates the small dot product without subtracting
            // the energies from two almost parallel momenta.
            if (std::abs(z)>ldouble(.9)) {
                const ldouble both=4*(ak/(ak+bk))*(bk/(ak+bk));
                const ldouble gap=4*beam_mass()*beam_mass()/s;
                sine=std::sqrt(std::max(ldouble(0),both-gap))/beta;
            }
        }
        const ldouble pt2=(x/d)*(y/d)*(s-d)-mass()*mass();
        const ldouble qz=((y/d)*(s-d)/root-(x/d)*root)/2;
        const ldouble den=std::sqrt(std::max(ldouble(0),pt2))*sine;
        // At real couplings and zero widths the unpolarized square is
        // invariant under reflection of the scattering plane.
        const ldouble cp=den==0?1:((s-y-4*p1.dot(p3))/(2*root*beta)-z*qz)/den;
        const ldouble phi=std::acos(std::clamp(cp,ldouble(-1),ldouble(1)));
        if constexpr(massive) {
            auto v=p_;
            v.s=s;
            return two_mass_photon_at_angle<ldouble,matrix>(v,x,y,z,sine,phi,false).total;
        } else {
            return radiation(s,x,y,z,phi).total;
        }
    }
};

class two_mass_spinas : public pair_spinas_base<two_mass_parameters<ldouble>> {
  public:
    using pair_spinas_base::pair_spinas_base;
    pair_photon_terms<ldouble> radiation_at_angle(ldouble s,ldouble x,ldouble y,ldouble z,
                                                  ldouble sine,ldouble phi,bool scaled=false) const {
        auto v=p_;
        v.s=s;
        return two_mass_photon_at_angle<ldouble,matrix>(v,x,y,z,sine,phi,scaled);
    }
    ldouble amp2() const {
        return two_mass_born<ldouble,matrix>(p_,cosine());
    }
};

class pair_spinas : public pair_spinas_base<pair_photon_parameters<ldouble>> {
  public:
    using pair_spinas_base::pair_spinas_base;
    // Twice the physical helicities. The incoming fermion defines +z,
    // with the outgoing fermion at azimuth zero in the pair CM frame.
    cdouble amp(int first,int second,int h,int j) const {
        const ldouble z=cosine();
        for (int t:{first,second,h,j}) if (t!=1 && t!=-1)
            throw std::invalid_argument("Twice a fermion helicity must be +1 or -1");
        if (first==second) return {};
        const ldouble root=std::sqrt(p_.s),k=std::sqrt(p_.s/4-p_.m*p_.m);
        const ldouble c=std::sqrt((1+z)/2),d=std::sqrt((1-z)/2);
        const ldouble large=std::sqrt(root/2+k),small=p_.m/large;
        const spinas::cvector q(h<0?-d:c,h<0?c:d),r(j<0?-d:c,j<0?c:d);
        // The massless incident pair selects a single entry of the
        // dual dyad basis. Sew that end to both outgoing chiralities.
        const matrix beam=first>0?matrix{0,1,0,0}:matrix{0,0,1,0};
        const ldouble upper=first>0?p_.beam_right:p_.beam_left;
        const ldouble photon=p_.beam_charge*p_.final_charge/p_.s;
        const ldouble left=photon+upper*p_.final_left/(p_.s-p_.mz2);
        const ldouble right=photon+upper*p_.final_right/(p_.s-p_.mz2);
        return (-2*root)*(left*(h<0?large:small)*(j>0?large:small)*(q*beam.value*r)
                         -right*(h<0?small:large)*(j>0?small:large)*(q*beam.adj().value*r));
    }
    ldouble amp2() const {
        ldouble sum=0;
        for(int b:{-1,1}) for(int h:{-1,1}) for(int j:{-1,1})
            sum+=std::norm(amp(b,-b,h,j));
        return sum*p_.weight;
    }
};
} // namespace hepcat::sm_loop
