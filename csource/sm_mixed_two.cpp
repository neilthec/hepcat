#include "sm_mixed_two.hpp"
#include "loop_sewing.hpp"
#include "sm_loop_spin.hpp"
#include "sm_symbolic_inputs.hpp"

#include <array>
#include <map>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
void require(bool ok,const char* message) {
    if (!ok) throw std::invalid_argument(message);
}

// Exact coefficient checks in the same two-component products as the
// arbitrary-boson constructor. Use the independent entries of k (0..3),
// its orthogonal component (4), epsilon (5), half the external momentum
// (6..9), and the unrestricted external vector dyad X (10..13).
// Keep the imaginary unit formal (14) since no such term can survive.
struct poly {
    using powers=std::array<unsigned char,15>;
    std::map<powers,mpq_class> terms;
    poly()=default;
    poly(double x) { if (x!=0) terms[{}]=mpq_class(x); }
    static poly variable(unsigned i) {
        powers m{};
        m.at(i)=1;
        poly x;
        x.terms[m]=1;
        return x;
    }
    void add(const powers& m,const mpq_class& c) {
        if ((terms[m]+=c)==0) terms.erase(m);
    }
    poly& operator+=(const poly& y) {
        for (const auto& [m,c]:y.terms) add(m,c);
        return *this;
    }
    poly& operator-=(const poly& y) {
        for (const auto& [m,c]:y.terms) add(m,-c);
        return *this;
    }
    friend poly operator+(poly x,const poly& y) {return x+=y;}
    friend poly operator-(poly x,const poly& y) {return x-=y;}
    friend poly operator-(const poly& x) {return poly{}-x;}
    friend poly operator*(const poly& x,const poly& y) {
        poly z;
        for (const auto& [m,c]:x.terms) for (const auto& [n,d]:y.terms) {
            auto k=m;
            for (unsigned i=0;i<k.size();++i) k[i]+=n[i];
            z.add(k,c*d);
        }
        return z;
    }
};

using dyad=std::array<poly,4>;
struct end {
    std::string field;
    dyad p,polarization;
};

// Strip the common couplings and measure k and p in units of the common
// nonzero link mass. Thus every scalar vertex and mass has weight one.
// Only the exactly representable constants 0, +/-1, 2 and 1/2 enter.
// The vector vertex on a matter loop is tested for each chirality.
struct unit_ends {
    const model& sm;
    bool right=false;
    double e=1,gz=1,v=2;
    double mass(const std::string&) const {return 1;}
    double scalar(unsigned) const {throw std::logic_error("Unexpected scalar loop");}
    poly imaginary() const {return poly::variable(14);}
    std::pair<double,double> coupling(const model_particle&,const model_particle&,
                                      const std::string& x) const {
        if (x=="h") return {1,1};
        return right?std::pair<double,double>{0,1}:std::pair<double,double>{1,0};
    }
};
using spin=spin_products<unit_ends,end,double,poly,dyad>;

void prove_odd(const poly& x) {
    if (x.terms.empty()) throw std::logic_error("Expected a nontrivial mixed numerator");
    for (const auto& [m,c]:x.terms) {
        // The DR measure and the two denominators are even under k -> -k.
        // Reflect the orthogonal loop momentum too. Do not set X.p to zero.
        unsigned degree=m[0]+m[1]+m[2]+m[3]+m[4];
        if (degree%2==0) throw std::logic_error("Even term in the mixed numerator");
    }
}

std::string field(const model& sm,const std::string& name) {
    if (name=="A" || name=="G") return sm.particle(name+".+").name;
    return sm.particle(name).name;
}
} // namespace

mixed_two_formula sew_mixed_two(const model& sm,const std::string& a,const std::string& b) {
    const auto first=field(sm,a),second=field(sm,b);
    const bool colored=(first=="G.+")!=(second=="G.+");
    const auto x=colored?"G.+":first=="h"?second:first;
    const auto y=colored?(first=="G.+"?second:first):"h";
    require((colored && (y=="A.+" || y=="Z" || y=="h")) ||
            (!colored && (first=="h" || second=="h") && (x=="A.+" || x=="Z")),
            "Expected one adjoint with a neutral singlet, or a neutral vector and a Higgs");
    Algebra arena(&sm.algebra());
    symbolic::inputs d(sm,arena);
    loop_sewing::planner plan(sm);
    loop_sewing::options opt;
    opt.proper_only=true;
    end V{x},S{y};
    spin::word before,after;
    for (unsigned i=0;i<4;++i) {
        auto p=poly::variable(6+i);
        V.p[i]=2*p;
        S.p[i]=-V.p[i];
        V.polarization[i]=poly::variable(10+i);
        before.x[i]=poly::variable(i)-p;
        after.x[i]=poly::variable(i)+p;
    }
    before.x[4]=after.x[4]=poly::variable(4);
    std::size_t fermions=0,vectors=0,traces=0;
    plan.for_each_cycle({x,y},[&](const loop_sewing::cycle& c) {
        require(c.corners.size()==2 && c.corners[0].leaves==1 && c.corners[1].leaves==2,
                "Mixed two-point proof requires a pair of cubic products");
        const auto& link=c.corners[0].next;
        require(link==c.corners[1].next,"Mixed two-point proof needs identical internal species");
        const auto& f=sm.particle(link);
        const std::vector<spin::position> path{{link,link,before,after,{&V}},
                                                {link,link,after,before,{&S}}};
        if (c.closed_fermion) {
            require(f.spin2==1,"Expected a matter pair");
            // Check the actual three-point spinor factors before using
            // linearity in their coefficients. No numerical mass is read.
            d.coupling(f,f,x);
            const auto scalar=d.coupling(f,f,y);
            const auto left=spin::matter({sm,false},path);
            if (colored) {
                require(f.color==3 && left.terms.empty(),"Expected a single traceless generator");
                ++traces;
            } else {
                require(f.mass!="0" && scalar.first==scalar.second,
                        "Expected a diagonal scalar with equal angle and square couplings");
                const auto right=spin::matter({sm,true},path);
                // tr(X adj(K)) = tr(adj(X) K). The axial difference
                // cancels before integration. Each vector trace is odd.
                require(left.terms==right.terms,"Uncanceled axial product");
                const auto tr=spin::dot(spin::word(V.polarization),before+after);
                const auto expected=poly((link==f.name?2:-2)*f.color)*tr;
                require(left.terms==expected.terms,"Unexpected scalar-vector spin trace");
                prove_odd(left);
                ++fermions;
            }
        } else {
            require(!colored && f.name=="W+" && f.mass!="0","Unsupported vector pair");
            d.vector_triplet(x);
            d.vector_higgs(f.name);
            // Reversing k exchanges the equal-mass W products. The
            // scalar end is symmetric and the three-vector end is odd,
            // including both momentum products and the D-dependent trace.
            prove_odd(spin::bosons({sm},path));
            ++vectors;
        }
        return true;
    },opt);
    const auto count=fermions+vectors+traces;
    require(count>0,"No mixed two-point products in this model");
    const amp_expression zero(arena,arena.integer(0),{sm.particle(first).mass,sm.particle(second).mass});
    return {zero,zero,count,vectors,fermions,traces};
}
} // namespace hepcat::sm_loop
