#include "qed_nlo_matrix_internal.hpp"

namespace hepcat::qed_loop {
namespace {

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
                                 const cycle_visitor& visitor,
                                 const std::vector<sewn_terms>* formula) const {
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
        const auto* exact=formula?&formula->at(out->count):nullptr;
        ++out->count;
        const int sign=fermion_sign(c,types);
        std::vector<const tree*> blocks;
        std::vector<tree> roots;
        if (exact) {
            // Momenta alone determine the integral. The exact coefficients
            // already contain every current attached to its boundary.
            roots.reserve(c.blocks.size());
            for(auto group:c.blocks) {
                tree root{block_type(types,group)};
                for (auto b=group;b;b&=b-1) add(root.p,legs[__builtin_ctzll(b)].p);
                roots.push_back(root);
                blocks.push_back(&roots.back());
            }
        } else for(auto group:c.blocks) blocks.push_back(&trees.get(group));
        if(c.blocks.size()!=2) {
            out->dim=std::max(out->dim,unsigned(blocks.size()-1));
            out->integrals.emplace_back(c,blocks,p_,field_,sign,exact);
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
        if (exact) {
            insertion=coef.A*exact->A+coef.B*exact->B+coef.Pi*exact->Pi;
        } else if(blocks[0]->type==leg::photon) {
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
    if(formula && formula->size()!=out->count) throw std::invalid_argument("Unexpected cycle count");
    return prepared_loop(out);
}

prepared_loop integrate_formula(const one_loop& engine,const std::vector<external>& legs,
                                const std::vector<sewn_terms>& coefficients) {
    return engine.assemble(legs,{},&coefficients);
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
