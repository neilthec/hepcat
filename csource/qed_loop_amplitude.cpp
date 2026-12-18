#include "qed_loop_amplitude.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace hepcat::qed_loop {
namespace {

constexpr real pi=3.141592653589793238462643383279502884L;
constexpr value I{0,1};
constexpr real eps=std::numeric_limits<real>::epsilon();
constexpr int metric(unsigned i) { return i==0 ? 1 : -1; }
constexpr mask bit(unsigned j) { return mask{1}<<j; }
bool finite(value x) { return std::isfinite(x.real()) && std::isfinite(x.imag()); }
void require(bool valid,const char* message) {
    if(!valid) throw std::invalid_argument(message);
}
value dot(const momentum& a,const momentum& b) {
    return a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3];
}
momentum axis(unsigned j) {
    momentum a{};
    a[j]=1;
    return a;
}
void add(momentum& a,const momentum& b,value weight=1) {
    for(unsigned i=0;i<4;++i) a[i]+=weight*b[i];
}
momentum scaled(momentum p,value c) {
    for(auto& z:p) z*=c;
    return p;
}
momentum difference(momentum p,const momentum& q) {
    add(p,q,-1);
    return p;
}
void add(wave_pair& a,const wave_pair& b,value weight=1) {
    for(int i:{0,1}) for(int j:{0,1}) a[i][j]+=weight*b[i][j];
}
value pair(const wave_pair& row,const wave_pair& column) {
    value result{};
    for(int i:{0,1}) for(int j:{0,1}) result+=row[i][j]*column[i][j];
    return result;
}

// Multiply a two-component spinor by the momentum insertion at end i.
// For a dual row the multiplication is on the right, without conjugation.
spinor act(const momentum& p,int i,const spinor& u,bool dual) {
    const real s=i?1:-1;
    const value z=s*p[3],x=s*p[1],y=(dual?-s:s)*I*p[2];
    return {(p[0]+z)*u[0]+(x-y)*u[1],(x+y)*u[0]+(p[0]-z)*u[1]};
}
wave_pair insert(const momentum& a,const wave_pair& u,bool dual=false) {
    wave_pair v;
    for(int i:{0,1}) v[i]=act(a,dual?1-i:i,u[1-i],dual);
    return v;
}
// The spin sum has already been performed. The same-end link gives m
// and the opposite-end link gives P. Never form a spinor for virtual P.
wave_pair link(const momentum& p,real mass,const wave_pair& u,bool dual) {
    auto v=insert(p,u,dual);
    add(v,u,mass);
    return v;
}
momentum join(const wave_pair& row,const wave_pair& column) {
    momentum a;
    for(unsigned j=0;j<4;++j)
        a[j]=real(metric(j))*pair(row,insert(axis(j),column));
    return a;
}

struct ends {
    wave_pair charged{};
    momentum photon{};
};
struct tree {
    leg type;
    momentum p{};
    ends current{};
};

unsigned count(mask m) {
    unsigned n=0;
    for(;m;m&=m-1) ++n;
    return n;
}
unsigned inversions(mask a,mask b) {
    unsigned inv=0;
    for(;a;a&=a-1) inv+=count(b&((a&-a)-1));
    return inv;
}

// A rooted current sums every binary split of the indicated charge once.
// Signs are relative to pairing the ordered sources with the ordered sinks,
// with the last excess charge left as the free end. Keep couplings and the
// sign of each photon propagator outside all currents.
class currents {
    std::map<mask,tree> cache_;
    mask sources_=0,sinks_=0;
    real m_;
  public:
    currents(const std::vector<external>& legs,real mass):m_(mass) {
        for(unsigned i=0;i<legs.size();++i) {
            const auto& in=legs[i];
            if(in.type==leg::electron) sources_|=bit(i);
            if(in.type==leg::positron) sinks_|=bit(i);
            cache_[bit(i)]={in.type,in.p,{in.wave,in.polarization}};
        }
    }
    const tree& get(mask group) {
        auto known=cache_.find(group);
        if(known!=cache_.end()) return known->second;
        const int charge=net(group);
        const bool dual=charge<0;
        tree t{charge==0?leg::photon:(dual?leg::positron:leg::electron)};
        for(mask a=group;a;a&=a-1) add(t.p,cache_.at(a&-a).p);
        const value d=dot(t.p,t.p)-(charge==0?0:m_*m_);
        require(std::abs(d)>0,"A tree current lies on an internal pole");
        for(mask a=(group-1)&group;a;a=(a-1)&group) {
            mask b=group^a;
            if(net(a)!=(dual?-1:1) || !possible(a) || !possible(b)) continue;
            const auto& left=get(a).current;
            const auto& right=get(b).current;
            // In a neutral merge a's surplus meets b's surplus. In a
            // charged merge a's surplus passes all complete pairs of b.
            const unsigned swaps=inversions(a&sources_,b&sources_)+
                inversions(a&sinks_,b&sinks_)+count(b&sources_);
            const value scale=(swaps%2?-1.L:1.L)/d;
            if(charge==0) {
                add(t.current.photon,join(right.charged,left.charged),scale);
            } else {
                auto v=insert(right.photon,left.charged,dual);
                add(t.current.charged,link(dual?scaled(t.p,-1):t.p,m_,v,dual),scale);
            }
        }
        return cache_.emplace(group,t).first->second;
    }
  private:
    int net(mask m) const { return int(count(m&sources_))-int(count(m&sinks_)); }
    bool possible(mask m) const { return (m&(sources_|sinks_)) || !(m&(m-1)); }
};

// The exponent records powers of k^0, k^1, k^2 and k^3. A charged
// link raises the degree by at most one. The cut ends are contracted
// before any parameter integration. No numerical fit of loop momenta.
using powers=std::array<unsigned char,4>;
using polynomial=std::map<powers,value>;
using open_word=std::map<powers,ends>;

ends attach(const ends& a,edge incoming,const tree& t) {
    ends out;
    if(incoming==edge::photon)
        out.charged=insert(a.photon,t.current.charged,t.type==leg::positron);
    else if(t.type==leg::photon)
        out.charged=insert(t.current.photon,a.charged,incoming==edge::backward);
    else if(incoming==edge::forward)
        out.photon=join(t.current.charged,a.charged);
    else out.photon=join(a.charged,t.current.charged);
    return out;
}

polynomial numerator(const cycle& c,const std::vector<const tree*>& blocks,
                     const std::vector<momentum>& offsets,real m) {
    polynomial result;
    const bool cut_photon=c.links.back()==edge::photon;
    for(unsigned i=0;i<2;++i) for(unsigned j=0;j<2;++j) {
        open_word current;
        auto& seed=current[powers{}];
        if(cut_photon) seed.photon[2*i+j]=1;
        else seed.charged[i][j]=1;
        edge incoming=c.links.back();
        for(unsigned v=0;v<blocks.size();++v) {
            open_word next;
            const edge outgoing=c.links[v];
            const bool dual=outgoing==edge::backward;
            const real sign=dual?-1:1;
            const auto p=scaled(offsets[v],sign);
            for(const auto& [power,indices]:current) {
                const auto a=attach(indices,incoming,*blocks[v]);
                if(outgoing==edge::photon) {
                    add(next[power].photon,a.photon);
                    continue;
                }
                add(next[power].charged,link(p,m,a.charged,dual));
                for(unsigned b=0;b<4;++b) {
                    auto raised=power;
                    ++raised[b];
                    add(next[raised].charged,insert(axis(b),a.charged,dual),sign);
                }
            }
            current.swap(next);
            incoming=outgoing;
        }
        for(const auto& [power,indices]:current)
            result[power]+=cut_photon?indices.photon[2*i+j]:indices.charged[i][j];
    }
    return result;
}

polynomial laplacian(const polynomial& p) {
    polynomial result;
    for(const auto& [power,c]:p) for(unsigned j=0;j<4;++j) {
        const int r=power[j];
        if(r<2) continue;
        auto lower=power;
        lower[j]-=2;
        result[lower]+=real(metric(j)*r*(r-1))*c;
    }
    return result;
}

struct term {
    powers exponent;
    value coefficient;
};
using expansion=std::vector<std::vector<term>>;

// For each r, store (-1)^(n+r) Box^r N / (4^r r!). The radial integral
// supplies Gamma(n-r-2)/F^(n-r-2) or a subtracted logarithm.
expansion reduce(polynomial p,unsigned n) {
    expansion out;
    real scale=(n%2?-1.L:1.L);
    for(unsigned r=0;!p.empty();++r) {
        out.emplace_back();
        if(n>r+2 && r==0) scale*=std::tgamma(real(n-2));
        for(const auto& [power,c]:p)
            if(c!=value{}) out.back().push_back({power,scale*c});
        scale/=-4.L*(r+1)*(n>r+3?n-r-3:1);
        p=laplacian(p);
    }
    return out;
}

value eval(const std::vector<term>& terms,const momentum& center) {
    value sum{};
    for(const auto& t:terms) {
        value z=t.coefficient;
        for(unsigned j=0;j<4;++j)
            for(unsigned i=0;i<t.exponent[j];++i) z*=center[j];
        sum+=z;
    }
    return sum;
}

// Complex simplex deformation for real invariants. Its tangent displacement
// vanishes at the faces normal to it. F is quadratic, so its imaginary part
// is exactly minus the weighted variance of the gradient times the step.
value determinant(std::vector<value>& a,unsigned n) {
    value d=1;
    for(unsigned i=0;i<n;++i) {
        unsigned best=i;
        for(unsigned k=i+1;k<n;++k)
            if(std::abs(a[k*n+i])>std::abs(a[best*n+i])) best=k;
        if(best!=i) {
            for(unsigned j=i;j<n;++j) std::swap(a[i*n+j],a[best*n+j]);
            d=-d;
        }
        const value pivot=a[i*n+i];
        if(pivot==value{}) return {};
        d*=pivot;
        for(unsigned k=i+1;k<n;++k) {
            const value c=a[k*n+i]/pivot;
            for(unsigned j=i+1;j<n;++j) a[k*n+j]-=c*a[i*n+j];
        }
    }
    return d;
}

struct kernel {
    unsigned n;
    std::vector<momentum> offset;
    std::vector<real> mass2;
    std::vector<value> distances;
    expansion terms;
    value local{};
    real scale=0;
    int sign;
    bool real_invariants=true, above_threshold=false;
    unsigned light=0;

    kernel(const cycle& plan,const std::vector<const tree*>& blocks,
           const parameters& p,real field,int parity)
        :n(unsigned(blocks.size())),offset(n),mass2(n),distances(n*n),sign(parity) {
        const real m=p.mass, mm=m*m;
        const bool closed=std::find(plan.links.begin(),plan.links.end(),edge::photon)
                         ==plan.links.end();
        if(closed) sign=-sign;
        momentum shift{};
        for(unsigned i=0;i<n;++i) {
            add(shift,blocks[i]->p);
            offset[i]=shift;
            mass2[i]=plan.links[i]==edge::photon?p.photon_mass*p.photon_mass:mm;
            scale=std::max(scale,mass2[i]);
            for(unsigned j=0;j<i;++j) {
                const auto diff=difference(shift,offset[j]);
                const auto s=dot(diff,diff);
                if(std::abs(s.imag())>128*eps*std::max(mm,std::abs(s))) real_invariants=false;
                const real threshold=std::sqrt(mass2[i])+std::sqrt(mass2[j]);
                if(s.real()>=threshold*threshold) above_threshold=true;
                distances[i*n+j]=distances[j*n+i]=s;
                scale=std::max(scale,std::abs(s));
            }
        }
        if(real_invariants) for(auto& s:distances) s=s.real();
        light=unsigned(std::min_element(mass2.begin(),mass2.end())-mass2.begin());
        terms=reduce(numerator(plan,blocks,offset,m),n);
        if(n==3) {
            // Delta N = 8 V. Dimensional reduction contributes a finite
            // -1 in addition to the log. The on-shell vertex counterterm
            // equals the electron field subtraction by the Ward identity.
            // The simplex volume is 1/2. Both logs use mu = m here.
            if(terms.size()!=2) throw std::logic_error("Expected a quadratic vertex");
            local=(field-1)*eval(terms[1],{});
        } else if(n==4 && closed) {
            // Subtract the same cycle with all external momentum shifts
            // zero, keeping the probes unchanged. This retains the local
            // term in light-by-light scattering. It is not cut-constructible.
            auto zero=reduce(numerator(plan,blocks,std::vector<momentum>(n),m),n);
            local=-eval(zero[0],{})/(mm*mm)-eval(zero[1],{})/mm;
        }
    }

    value deform(std::vector<value>& x,real step) const {
        require(real_invariants,"Contour deformation requires real pair invariants");
        std::vector<real> g(mass2),a(n);
        for(unsigned i=0;i<n;++i) {
            a[i]=x[i].real();
            for(unsigned j=0;j<n;++j) g[i]-=distances[i*n+j].real()*x[j].real();
        }
        const real mean=std::inner_product(a.begin(),a.end(),g.begin(),real{});
        const value t=-I*(step/scale);
        for(unsigned i=0;i<n;++i) x[i]+=t*a[i]*(g[i]-mean);
        const unsigned h=n-1;
        std::vector<value> jac(h*h);
        for(unsigned j=0;j<h;++j) {
            // x[h] = 1 - sum x[j]. d mean/d x[j] includes the derivative
            // of the gradient, with g[j]-m_j^2 = -(distances*x)[j].
            const real dm=2*(g[j]-g[h])-mass2[j]+mass2[h];
            for(unsigned i=0;i<h;++i) {
                const real dg=distances[i*n+h].real()-distances[i*n+j].real();
                jac[i*h+j]=t*a[i]*(dg-dm);
                if(i==j) jac[i*h+j]+=1.L+t*(g[i]-mean);
            }
        }
        return determinant(jac,h);
    }

    value at(const std::vector<real>& u,real step,real mm,bool concentrate=false) const {
        // A two-body cut can lie entirely between nodes at low orders.
        if(step==0 && real_invariants && above_threshold)
            throw std::domain_error("A physical cut requires a contour deformation");
        std::vector<value> x(n);
        real remainder=1;
        value jac=1;
        // A single very light link concentrates the integral near its
        // simplex corner. Resolve that region with a cubic radial variable.
        unsigned first=0;
        if(concentrate && mass2[light]<mm/16 &&
           std::count(mass2.begin(),mass2.end(),mass2[light])==1) {
            remainder=u[0]*u[0]*u[0];
            x[0]=1-remainder;
            jac=3*u[0]*u[0];
            first=1;
        }
        for(unsigned i=first;i+1<n;++i) {
            jac*=remainder;
            x[i]=u[i]*remainder;
            remainder*=1-u[i];
        }
        x.back()=remainder;
        if(first) std::swap(x[0],x[light]);
        if(step>0) jac*=deform(x,step);
        momentum center{};
        value F{};
        for(unsigned i=0;i<n;++i) {
            add(center,offset[i],-x[i]);
            F+=x[i]*mass2[i];
            for(unsigned j=0;j<i;++j) F-=x[i]*x[j]*distances[i*n+j];
        }
        if(!finite(F) || std::abs(F)<=eps*scale ||
           (real_invariants && F.real()<=0 && (step==0 || F.imag()>=0)))
            throw std::domain_error("Unresolved parameter singularity. Check thresholds and contour.");
        if(!real_invariants && F.real()<=0)
            throw std::domain_error("Complex kinematics outside the positive-real parameter domain");
        value sum=local;
        value power=1;
        for(unsigned j=2;j<n;++j) power/=F;
        for(unsigned r=0;r<terms.size();++r) {
            const value weight=(r+2==n)?-std::log(F/mm):power;
            sum+=eval(terms[r],center)*weight;
            power*=F;
        }
        return real(sign)*jac*sum;
    }
};

using rule=std::vector<std::pair<real,real>>;
rule gauss(unsigned n) {
    require(n>0 && n<=1024,"Gauss order must be between 1 and 1024");
    rule nodes(n);
    for(unsigned k=0;k<(n+1)/2;++k) {
        real x=std::cos(pi*(k+.75L)/(n+.5L)),slope=0;
        for(unsigned it=0;;++it) {
            if(it==64) throw std::runtime_error("Gauss node did not converge");
            real a=1,b=x;
            for(unsigned i=2;i<=n;++i) {
                real next=((2*i-1)*x*b-(i-1)*a)/i;
                a=b;
                b=next;
            }
            slope=n*(a-x*b)/(1-x*x);
            const real dx=b/slope;
            x-=dx;
            if(std::abs(dx)<=4*eps) break;
        }
        const real w=1/((1-x*x)*slope*slope);
        nodes[k]={(1-x)/2,w};
        nodes[n-1-k]={(1+x)/2,w};
    }
    return nodes;
}

struct accumulator {
    value total{},error{};
    void push(value z) {
        const value y=z-error;
        const value next=total+y;
        error=(next-total)-y;
        total=next;
    }
};

value integrate(const kernel& k,const rule& nodes,real deformation,real mm) {
    std::vector<real> u(k.n-1);
    accumulator sum;
    auto visit=[&](auto&& self,unsigned d,real weight)->void {
        if(d==u.size()) {
            sum.push(weight*k.at(u,deformation,mm,true));
            return;
        }
        for(auto [x,w]:nodes) {
            u[d]=x;
            self(self,d+1,weight*w);
        }
    };
    visit(visit,0,1);
    return sum.total;
}

value checked(value z) {
    if(!finite(z)) throw std::runtime_error("Nonfinite one-loop value");
    return z;
}
void check_step(real step) {
    require(step>=0 && std::isfinite(step),"Invalid contour displacement");
}

} // namespace


// Physical electron wave in the rest-spin chart. Cross an outgoing
// electron by reversing its momentum and supplying its two dual rows.
external electron_state(momentum p,real mass,unsigned spin,bool outgoing) {
    require(spin<2 && mass>0 && std::isfinite(mass),"Invalid mass or spin");
    for(auto x:p) require(finite(x),"Nonfinite electron momentum");
    real scale=mass*mass;
    for(auto x:p) scale+=std::norm(x);
    require(std::abs(dot(p,p)-mass*mass)<=256*eps*scale,"Expected on-shell electron");
    const value norm=std::sqrt(2.L*(mass+p[0]));
    require(norm!=value{},"Singular rest-spin chart");
    external state{outgoing?leg::positron:leg::electron,outgoing?scaled(p,-1):p};
    spinor basis{};
    basis[spin]=1;
    for(int i:{0,1}) {
        auto w=act(p,outgoing?1-i:i,basis,outgoing);
        w[spin]+=mass;
        for(int j:{0,1}) state.wave[i][j]=w[j]/norm;
    }
    return state;
}

external helicity_photon(spinor angle,spinor square,int helicity,spinor reference) {
    require(helicity==1 || helicity==-1,"Photon helicity must be +1 or -1");
    auto det=[](spinor a,spinor b){return a[0]*b[1]-a[1]*b[0];};
    auto dyad=[](spinor a,spinor b,value z) {
        // Invert p_0=|a>[b|, with [b|=(b_2,-b_1) and p_0=p^0-p.sigma.
        const auto u=a[0]*b[1],v=-a[0]*b[0],w=a[1]*b[1],t=-a[1]*b[0];
        return scaled({u+t,-v-w,I*(w-v),t-u},z/2.L);
    };
    const value den=helicity>0?det(reference,angle):-det(square,reference);
    require(finite(den) && den!=value{},"Singular photon reference");
    const real root=std::sqrt(2.L);
    const auto pol=helicity>0?dyad(reference,square,root/den)
                             :dyad(angle,reference,root/den);
    return {leg::photon,dyad(angle,square,1),pol};
}

struct prepared_loop::data {
    std::vector<kernel> integrals;
    value bubbles{};
    real factor=1,mm=1;
    std::size_t count=0;
    unsigned dim=0;
};

one_loop::one_loop(const model& cubic,const model& catalog,parameters p)
  : p_(p),bubbles_(cubic,catalog,p) {
    const auto sub=bubbles_.evaluate(0,method::sewing).dimensional;
    field_=sub.delta2_finite*16*pi*pi/(p.charge*p.charge)+2*std::log(p.scale/p.mass);
}

prepared_loop one_loop::assemble(const std::vector<external>& legs,
                                 const cycle_visitor& visitor) const {
    require(legs.size()>=2 && legs.size()<=std::numeric_limits<mask>::digits,
            "Expected between 2 and 64 external particles");
    std::vector<leg> types;
    unsigned pairs=0,sinks=0;
    momentum total{};
    real size=p_.mass;
    for(const auto& a:legs) {
        for(value x:a.p) {
            require(finite(x),"Nonfinite momentum");
            size+=std::abs(x);
        }
        for(value x:a.polarization) require(finite(x),"Nonfinite polarization");
        for(const auto& u:a.wave) for(value x:u) require(finite(x),"Nonfinite wave");
        add(total,a.p);
        pairs+=a.type==leg::electron;
        sinks+=a.type==leg::positron;
        types.push_back(a.type);
    }
    require(pairs==sinks,"Expected equally many electron and positron legs");
    for(value x:total)
        require(std::abs(x)<=256*eps*size,"External momenta must sum to zero");
    auto out=std::make_shared<prepared_loop::data>();
    const real m=p_.mass,e=p_.charge,unit=e*e/(16*pi*pi);
    out->mm=m*m;
    out->factor=(pairs%2?-1.L:1.L)/(16*pi*pi);
    for(std::size_t i=0;i<legs.size();++i) out->factor*=e;
    currents trees(legs,m);
    std::map<real,coefficients> two;
    auto build=[&](const cycle& c) {
        ++out->count;
        const int sign=fermion_sign(c,types);
        std::vector<const tree*> blocks;
        for(auto group:c.blocks) blocks.push_back(&trees.get(group));
        if(c.blocks.size()!=2) {
            out->dim=std::max(out->dim,unsigned(blocks.size()-1));
            out->integrals.emplace_back(c,blocks,p_,field_,sign);
            return;
        }
        // Renormalized bubble insertions include their exact boundary
        // values. They need no simplex variables in the outer quadrature.
        if(blocks[0]->type==leg::positron) std::swap(blocks[0],blocks[1]);
        const auto& p=blocks[0]->p;
        const value s=dot(p,p);
        require(std::abs(s.imag())<=256*eps*std::max(m*m,std::abs(s)),
                "Two-point insertion requires a real invariant");
        auto found=two.find(s.real());
        if(found==two.end())
            found=two.emplace(s.real(),bubbles_.evaluate(s.real(),method::sewing)
                                          .dimensional.on_shell).first;
        const auto& coef=found->second;
        const auto& a=blocks[0]->current;
        const auto& b=blocks[1]->current;
        value insertion{};
        if(blocks[0]->type==leg::photon) {
            // The tensor already includes the closed charged loop sign.
            insertion=(dot(p,a.photon)*dot(p,b.photon)-s*dot(a.photon,b.photon))*coef.Pi;
        } else {
            auto result=insert(p,a.charged);
            insertion=coef.A*pair(b.charged,result)+m*coef.B*pair(b.charged,a.charged);
        }
        out->bubbles+=real(sign)*insertion/unit;
    };
    for_each_cycle(types,[&](const cycle& c) {
        build(c);
        if(visitor) {
            visitor(c,prepared_loop(out));
            const real factor=out->factor;
            out=std::make_shared<prepared_loop::data>();
            out->factor=factor;
            out->mm=m*m;
        }
    });
    return prepared_loop(out);
}

prepared_loop one_loop::prepare(const std::vector<external>& legs) const {
    return assemble(legs,{});
}
void one_loop::visit(const std::vector<external>& legs,const cycle_visitor& visitor) const {
    require(bool(visitor),"Missing one-loop visitor");
    assemble(legs,visitor);
}

std::size_t prepared_loop::cycles() const { return data_->count; }
unsigned prepared_loop::dimension() const { return data_->dim; }

value prepared_loop::sample(const std::vector<real>& cube,real deformation) const {
    check_step(deformation);
    require(cube.size()>=dimension(),"Insufficient integration coordinates");
    for(real x:cube) require(x>0 && x<1,"Integration coordinates must be inside (0,1)");
    accumulator sum;
    sum.push(data_->bubbles);
    for(const auto& k:data_->integrals) sum.push(k.at(cube,deformation,data_->mm));
    return checked(data_->factor*sum.total);
}

value prepared_loop::evaluate(unsigned order,real deformation) const {
    check_step(deformation);
    const auto nodes=gauss(order);
    accumulator sum;
    sum.push(data_->bubbles);
    for(const auto& k:data_->integrals)
        sum.push(integrate(k,nodes,deformation,data_->mm));
    return checked(data_->factor*sum.total);
}

quadrature_check prepared_loop::refine(unsigned first,unsigned last,real abs_tol,
                                      real rel_tol,real deformation) const {
    require(first>0 && last>first && last<=1024 && abs_tol>=0 && rel_tol>=0 &&
            std::isfinite(abs_tol) && std::isfinite(rel_tol),"Invalid refinement options");
    value previous=evaluate(first,deformation);
    for(unsigned order=first;;) {
        order=std::min(2*order,last);
        const value next=evaluate(order,deformation);
        const real change=std::abs(next-previous);
        const bool ok=change<=abs_tol+rel_tol*std::abs(next);
        if(ok || order==last) return {next,change,order,ok};
        previous=next;
    }
}

value one_loop::evaluate(const std::vector<external>& legs,unsigned order,real step) const {
    // Integrate as the cycle planner emits terms. Reuse the rooted
    // currents, Gauss nodes and two-point results throughout this call.
    check_step(step);
    const auto nodes=gauss(order);
    accumulator sum;
    visit(legs,[&](const cycle&,const prepared_loop& term) {
        const auto& d=*term.data_;
        sum.push(d.factor*d.bubbles);
        for(const auto& k:d.integrals) sum.push(d.factor*integrate(k,nodes,step,d.mm));
    });
    return checked(sum.total);
}
value one_loop::sample(const std::vector<external>& legs,
                       const std::vector<real>& cube,real step) const {
    check_step(step);
    accumulator sum;
    visit(legs,[&](const cycle&,const prepared_loop& term) {
        sum.push(term.sample(cube,step));
    });
    return checked(sum.total);
}

} // namespace hepcat::qed_loop
