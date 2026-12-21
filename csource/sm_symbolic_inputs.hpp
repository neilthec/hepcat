#pragma once

#include "model.hpp"
#include "sm_ew.hpp"
#include "validation_numeric.hpp"

#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace hepcat::sm_loop::symbolic {

// Exact coefficients of the open tree ends. The destination expression
// may have its own arena, so retain the full scope of each model parameter.
struct inputs {
    const model& sm;
    Algebra& a;
    Id e,gz,v;

    inputs(const model& table,Algebra& arena) : sm(table),a(arena) {
        require(!sm.is_feynman() && !sm.has_sewing_flags(),"Use an elementary constructive model");
        e=parameter("EE");
        const auto sw=parameter("SW");
        gz=a.mul({e,parameter("CW"),a.pow(sw,-1)});
        v=a.mul({a.integer(2),mass("W+"),sw,a.pow(e,-1)});
    }

    Id mass(const std::string& field) const {
        return a.parse(sm.particle(field).mass);
    }

    Id scalar(unsigned n) const {
        require(n==3 || n==4,"Expected a cubic or quartic Higgs end");
        const auto& h=row(std::vector<std::string>(n,"h"));
        require(sm.algebra().format(h.expression)=="1","Unexpected Higgs self-coupling");
        return normalize_parameter_powers(a,a.mul({a.integer(-1),copy(h.factor)}));
    }

    // Strip the two mass normalizations of the massive spin sums
    // from the elementary scalar and vector brackets in model 1.
    Id vector_higgs(const std::string& field) const {
        const auto& r=field=="Z"?row({"Z","Z","h"}):row({"W+","W-","h"});
        const auto& product=sm.algebra().node(r.expression);
        require(product.head=="Times" && product.args.size()==2,"Expected a vector pair");
        const auto x=bracket(product.args[0]),y=bracket(product.args[1]);
        require(x[0]==1 && x[1]==2 && y[0]==1 && y[1]==2 && x[2]!=y[2],
                "Expected one angle and one square bracket");
        return normalize_parameter_powers(a,a.mul({a.integer(-1),copy(r.factor),a.pow(mass(field),2)}));
    }
    Id vector_triplet(const std::string& neutral) const {
        const auto& r=row({"W+","W-",neutral});
        const auto& n=sm.algebra().node(r.expression);
        const bool photon=neutral=="A.+";
        require(photon?(n.head=="Times" && n.args.size()==2):
                (neutral=="Z" && n.head=="Plus" && n.args.size()==6),
                "Expected a minimal three-vector amplitude");
        return normalize_parameter_powers(a,a.mul({a.integer(photon?1:-2),
            divide_by_root_two(copy(r.factor)),mass("W+")}));
    }

    std::pair<Id,Id> coupling(const model_particle& from,const model_particle& to,
                              const std::string& end) const {
        require(from.spin2==1 && to.spin2==1,"Expected a fermion at each open end");
        const auto& vertex=row({from.name,to.antiname,end});
        const auto& boson=sm.particle(end);
        const auto& src=sm.algebra();
        const auto& root=src.node(vertex.expression);
        const Id factor=copy(vertex.factor);
        if (boson.spin2==0) {
            require(root.head=="Plus" && root.args.size()==2,"Expected two scalar brackets");
            const auto first=bracket(root.args[0]), second=bracket(root.args[1]);
            require(first[0]==1 && first[1]==2 && second[0]==1 && second[1]==2 &&
                    first[2]!=second[2],"Expected equal angle and square Yukawa terms");
            const auto y=normalize_parameter_powers(a,a.mul({a.integer(-1),factor}));
            return {y,y};
        }
        require(boson.spin2==2,"Expected a vector or scalar insertion");
        // Remove the common sqrt(2) of the spinor three-point amplitude.
        const auto g=divide_by_root_two(factor);
        if (boson.mass=="0") {
            require(root.head=="Times" && root.args.size()==2,"Expected a minimal emission");
            const bool minus=end!=boson.name;
            const int k=src.node(root.args[0]).head=="SpinorChain"?0:1;
            const auto spin=bracket(root.args[k]);
            const auto& x=src.node(root.args[1-k]);
            require(spin[0]==1 && spin[1]==2 && spin[2]==minus &&
                    x.head.substr(x.head.find_last_of(char(96))+1)==(minus?"xTildeFactor":"xFactor") &&
                    x.args.size()==2 && src.leg(x.args[0])==1 && src.leg(x.args[1])==2,
                    "Unsupported massless vector emission");
            return {g,g};
        }

        // Read chirality from the bracket on leg 1. The bracket on leg 2
        // has the opposite type. Reversing both brackets leaves W- unchanged.
        const Id scale=a.mul({a.integer(-1),g,mass(end)});
        std::array<Id,2> result{a.integer(0),a.integer(0)};
        const auto terms=root.head=="Plus"?root.args:std::vector<Id>{vertex.expression};
        for (Id id:terms) {
            const auto& term=src.node(id);
            require(term.head=="Times","Expected two weak brackets");
            std::vector<Id> factors{scale};
            int chirality=-1;
            unsigned seen=0;
            for (Id k:term.args) {
                if (src.node(k).head!="SpinorChain") {
                    factors.push_back(copy(k));
                    continue;
                }
                const auto [i,j,square]=bracket(k);
                const int leg=i==3?j:j==3?i:0;
                require((leg==1 || leg==2) && !(seen&(1u<<leg)),"Unexpected weak bracket");
                seen|=1u<<leg;
                const int type=square^(leg==2);
                require(chirality<0 || chirality==type,"Inconsistent chiral insertion");
                chirality=type;
                if ((i==3)!=(leg==1)) factors.push_back(a.integer(-1));
            }
            require(seen==6,"Missing a fermion bracket");
            result[chirality]=a.add({result[chirality],normalize_parameter_powers(a,a.mul(factors))});
        }
        return {result[0],result[1]};
    }

  private:
    static void require(bool ok,const char* message) {
        if (!ok) throw std::invalid_argument(message);
    }
    Id copy(Id id) const {
        const auto& src=sm.algebra();
        if (id<a.size() && &a.node(id)==&src.node(id)) return id;
        return a.parse(src.format(id));
    }
    // After separating denominator factors, the same sqrt(2) may occur
    // above or below a fraction bar. Cancel it without approximating it.
    Id divide_by_root_two(Id factor) const {
        const auto half=a.exact(mpq_class(1,2));
        const auto root=a.call("Power",{a.integer(2),half});
        const auto inverse=a.call("Power",{a.integer(2),a.exact(mpq_class(-1,2))});
        const auto flat=normalize_parameter_powers(a,factor);
        const auto& node=a.node(flat);
        auto terms=node.head=="Times"?node.args:std::vector<Id>{flat};
        for (auto& id:terms) if (id==root || id==inverse) {
            id=id==root?a.integer(1):half;
            return a.mul(terms);
        }
        return a.mul({flat,half,root});
    }
    Id parameter(const std::string& name) const {
        for (auto table:{&sm.variables(),&sm.functions()})
            for (const auto& item:*table) if (item.name==name) return copy(item.symbol);
        throw std::invalid_argument("Missing SM parameter "+name);
    }
    const model_vertex& row(const std::vector<std::string>& legs) const {
        const model_vertex* found=nullptr;
        for (const auto& vertex:sm.vertices()) if (vertex.legs==legs) {
            require(!found && !vertex.pending_constructive_derivation,"Ambiguous or pending open end");
            found=&vertex;
        }
        require(found,"Missing elementary interaction");
        return *found;
    }
    std::array<int,3> bracket(Id id) const {
        const auto& src=sm.algebra();
        const auto& chain=src.node(id);
        require(chain.head=="SpinorChain" && chain.args.size()==2,"Expected a simple bracket");
        const auto& x=src.node(chain.args[0]);
        const auto& y=src.node(chain.args[1]);
        require(x.head=="Spinor" && y.head=="Spinor" && x.args.size()==3 && y.args.size()==3 &&
                x.args[1]==y.args[1],"Expected matching bracket ends");
        const auto& type=src.node(x.args[1]).head;
        require(type=="\"Angle\"" || type=="\"Square\"","Unexpected spinor type");
        return {src.leg(x.args[2]),src.leg(y.args[2]),type=="\"Square\""};
    }
};

// Numerical substitution is a separate operation. The symbolic constructor
// above does not consult parameter values or sample a coupling.
inline std::map<std::string,long double> bindings(const model& sm,ew_inputs in,
                                                  long double alpha_s) {
    using R=long double;
    for (R x:{in.mw,in.mz,in.mh,in.scale,in.alpha})
        if (!(x>0 && std::isfinite(x))) throw std::invalid_argument("Invalid SM input");
    if (!(in.mw<in.mz && alpha_s>=0 && std::isfinite(alpha_s)))
        throw std::invalid_argument("Invalid weak angle or strong coupling");
    const R pi=std::acos(-1.L), cw=in.mw/in.mz;
    validation::parameters p{{"EE",std::sqrt(4*pi*in.alpha)},{"GG",std::sqrt(4*pi*alpha_s)},
                             {"SW",std::sqrt((1-cw)*(1+cw))},{"CW",cw},
                             {"MW",in.mw},{"MZ",in.mz},{"Mh",in.mh}};
    constexpr const char* names[]={"t","b","c","s","u","d","e","m","l"};
    for (unsigned i=0;i<in.masses.size();++i) {
        if (!(in.masses[i]>=0 && std::isfinite(in.masses[i])))
            throw std::invalid_argument("Invalid SM fermion mass");
        p[sm.particle(names[i]).mass]=in.masses[i];
    }
    std::map<std::string,R> values;
    for (const auto& [name,value]:validation::model_parameters(sm,p))
        if (value.imag()==0) values.emplace(name,value.real());
    Algebra a;
    for (int sign:{1,-1}) {
        const auto root=a.call("Power",{a.integer(2),a.exact(mpq_class(sign,2))});
        values[a.format(root)]=std::sqrt(sign>0?2.L:.5L);
    }
    return values;
}

inline std::map<std::string,long double> bindings(const model& sm,ew_inputs in) {
    return bindings(sm,in,model_alpha_s(sm));
}
inline std::map<std::string,long double> bindings(const model& sm) {
    return bindings(sm,model_ew_inputs(sm));
}
} // namespace hepcat::sm_loop::symbolic
