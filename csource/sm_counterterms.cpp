#include "sm_counterterms.hpp"
#include "model.hpp"
#include "validation_numeric.hpp"
#include <array>
#include <cmath>
#include <set>
#include <stdexcept>
#include <unordered_map>

namespace hepcat::sm_loop {
namespace {
using C=ct_value::number;
using R=long double;
using V=ct_value;
const R pi=std::acos(-1.L);

bool varied(V x) { return x.uv!=C{} || x.ir!=C{} || x.finite!=C{}; }

V checked(V x) {
    for (auto z:{x.tree,x.uv,x.ir,x.finite})
        if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
            throw std::domain_error("Nonfinite one-loop variation");
    return x;
}

Id delta(Algebra& a,const model_parameter& param) {
    auto args=a.node(param.symbol).args;
    args.at(0)=a.atom("\"Delta"+param.name+"\"");
    return a.call("ModelParameter",std::move(args));
}

// Differentiate the HEPCAT expression graph at fixed external spinors.
// There is one derivative graph with a slot for each changed parameter.
// We evaluate that graph three times with the UV, IR and finite shifts.
class variation {
    Algebra& a;
    Id zero;
    std::unordered_map<Id,Id> cache;
    const std::map<std::string,V>* values=nullptr;
    std::unordered_map<Id,Id> definitions;
    std::set<Id> pending;
    std::array<validation::parameters,3> columns;

    Id derive(Id id) {
        const auto& n=a.node(id);
        const auto& args=n.args;
        const auto h=n.head.substr(n.head.find_last_of('`')+1);
        if (h=="ModelParameter" || !n.compound) {
            if (!values) {
                auto it=definitions.find(id);
                if (it!=definitions.end()) {
                    if (!pending.insert(id).second)
                        throw std::invalid_argument("Cyclic parameter definition");
                    const Id out=diff(it->second);
                    pending.erase(id);
                    return out;
                }
                if (h=="ModelParameter")
                    throw std::invalid_argument("Unrecognized parameter or model scope "+a.format(id));
                return zero;
            }
            const auto it=values->find(a.format(id));
            if (it==values->end() || !varied(it->second)) return zero;
            const auto key="HEPCATct$"+std::to_string(id);
            columns[0][key]=it->second.uv;
            columns[1][key]=it->second.ir;
            columns[2][key]=it->second.finite;
            return a.atom(key);
        }
        if (h=="Plus" || h=="Times") {
            std::vector<Id> sum;
            for (std::size_t i=0;i<args.size();++i) {
                auto d=diff(args[i]);
                if (d==zero) continue;
                if (h=="Times") {
                    // Never form dM/M. A tree factor can be zero while
                    // its first variation is nonzero.
                    auto product=args;
                    product[i]=d;
                    d=a.mul(std::move(product));
                }
                sum.push_back(d);
            }
            return a.add(std::move(sum));
        }
        if ((h=="Power" && args.size()==2) || (h=="Sqrt" && args.size()==1)) {
            mpq_class exponent(1,2);
            if (h=="Power" && !a.number(args[1],exponent))
                throw std::invalid_argument("Counterterms need a constant rational power");
            const auto db=diff(args[0]);
            if (db==zero || !exponent) return zero;
            const auto q=a.exact(exponent);
            --exponent;
            return a.mul({q,a.call("Power",{args[0],a.exact(exponent)}),db});
        }
        if (h=="PropDen" && args.size()==2) {
            if (diff(args[0])!=zero)
                throw std::invalid_argument("The momenta of a counterterm insertion must be fixed");
            return a.mul({a.integer(-2),args[1],diff(args[1])});
        }
        // Brackets, momentum insertions, external masses and color products
        // are fixed. Never silently hold a parameter-dependent node fixed.
        for (auto x:args) if (diff(x)!=zero)
            throw std::invalid_argument("Unsupported parameter variation in "+h);
        return zero;
    }

    Id diff(Id id) {
        auto it=cache.find(id);
        if (it!=cache.end()) return it->second;
        return cache[id]=derive(id);
    }

  public:
    variation(Algebra& arena,const model& sm) : a(arena),zero(a.integer(0)) {
        for (const auto& p:sm.variables())
            cache[p.symbol]=cache[a.atom(p.name)]=delta(a,p);
        for (const auto& p:sm.functions())
            definitions[p.symbol]=definitions[a.atom(p.name)]=p.definition;
    }
    Id symbolic(Id id) { return diff(id); }
    variation(Algebra& arena,const std::map<std::string,V>& entries)
        : a(arena),zero(a.integer(0)),values(&entries) {
        for (const auto& [key,x]:entries) columns[0][key]=x.tree;
        columns[1]=columns[2]=columns[0];
    }
    template<class Eval> V run(Id root,const Eval& eval) {
        const Id derivative=diff(root);
        const C value=eval(root,columns[0]);
        if (derivative==zero) return checked({value});
        return checked({value,eval(derivative,columns[0]),eval(derivative,columns[1]),
                        eval(derivative,columns[2])});
    }
};

constexpr const char* names[]={"t","b","c","s","u","d","e","m","l"};
} // namespace

amp_expression symbolic_parameter_variation(const model& sm,const std::vector<std::string>& legs,
                                             const amp_expression& tree) {
    if (sm.is_feynman()) throw std::invalid_argument("Expected a constructive model");
    if (legs.size()!=tree.particle_count()) throw std::invalid_argument("Different tree multiplicity");
    std::vector<std::string> masses;
    for (const auto& name:legs) masses.push_back(sm.particle(name).mass);
    Algebra a(&sm.algebra());
    const auto root=validation_detail::import_expression(a,tree);
    const auto derivative=variation(a,sm).symbolic(root);
    return amp_expression(a,derivative,masses);
}

ct_value operator+(V a,V b) {
    return {a.tree+b.tree,a.uv+b.uv,a.ir+b.ir,a.finite+b.finite};
}
ct_value operator-(V a) {
    return {-a.tree,-a.uv,-a.ir,-a.finite};
}
ct_value operator-(V a,V b) { return a+(-b); }
ct_value operator*(V a,V b) {
    return {a.tree*b.tree,a.tree*b.uv+a.uv*b.tree,a.tree*b.ir+a.ir*b.tree,
            a.tree*b.finite+a.finite*b.tree};
}
ct_value operator/(V a,V b) {
    if (b.tree==C{}) throw std::domain_error("Sewing at a singular tree denominator");
    const auto q=a.tree/b.tree;
    return {q,(a.uv-q*b.uv)/b.tree,(a.ir-q*b.ir)/b.tree,(a.finite-q*b.finite)/b.tree};
}
ct_value ct_power(V x,int power) {
    if (power<0) x=1/x;
    unsigned n=power<0?0u-static_cast<unsigned>(power):static_cast<unsigned>(power);
    V product=1;
    while (n) {
        if (n&1) product=product*x;
        n>>=1;
        if (n) x=x*x;
    }
    return product;
}
ct_value ct_sqrt(V x) {
    const auto root=std::sqrt(x.tree);
    if (root==C{} && varied(x)) throw std::domain_error("Singular square root variation");
    if (!varied(x)) return root;
    return {root,x.uv/(2.L*root),x.ir/(2.L*root),x.finite/(2.L*root)};
}

qcd_constants qcd_constants::msbar(R alpha_s,unsigned n,ew_term gluon) {
    if (!std::isfinite(alpha_s) || alpha_s<0 || n>6)
        throw std::invalid_argument("Invalid strong coupling or active flavor count");
    return {{-alpha_s*(11-2.L*n/3)/(8*pi),0,{}},gluon};
}

sm_counterterms::sm_counterterms(const model& sm,ew_inputs in,ew_constants ew,
                                 R alpha_s,qcd_constants strong,const matter& shifts) {
    if (sm.is_feynman()) throw std::invalid_argument("Expected a constructive SM model");
    if (!(in.mw>0 && in.mw<in.mz && in.mh>0 && in.alpha>0 && alpha_s>=0))
        throw std::invalid_argument("Invalid SM masses or couplings");
    const auto d=V::variation;
    const R cw=in.mw/in.mz;
    const R sw=std::sqrt((1-cw)*(1+cw));
    // Use the independent model inputs. For example the model determines
    // both MZ = MW/CW and its change from the MW and SW entries below.
    std::map<std::string,V> seeds{
        {"EE",std::sqrt(4*pi*in.alpha)*(1+d(ew.charge))},
        {"SW",sw*(1+d(ew.sine))},
        {"GG",std::sqrt(4*pi*alpha_s)*(1+d(strong.coupling))},
        {"MW",in.mw+d(ew.mw2)/(2*in.mw)},
        {"Mh",in.mh+d(ew.mh2)/(2*in.mh)},
        {"wW",0},{"wZ",0},{"wt",0},{"wh",0}
    };
    for (unsigned i=0;i<in.masses.size();++i) {
        const auto& f=sm.particle(names[i]);
        const auto it=shifts.find(f.name);
        if (it==shifts.end()) throw std::invalid_argument("Missing mass shift for "+f.name);
        if (!(in.masses[i]>=0)) throw std::invalid_argument("Negative or invalid mass for "+f.name);
        seeds[f.mass]=in.masses[i]+d(it->second.mass);
    }
    const auto defaults=validation::model_parameters(sm);
    Algebra a(&sm.algebra());
    auto store=[&](const model_parameter& p,V x) {
        params_[p.name]=params_[a.format(p.symbol)]=checked(x);
    };
    for (const auto& p:sm.variables()) {
        const auto key=a.format(p.symbol);
        auto it=seeds.find(p.name);
        if (it==seeds.end()) it=seeds.find(key);
        store(p,it!=seeds.end()?it->second:V(defaults.at(key)));
        slots_[a.format(delta(a,p))]=params_.at(key);
    }
    // Respect dependency order even if the file defines a function below
    // the first expression referring to it.
    std::map<Id,const model_parameter*> functions;
    for (const auto& p:sm.functions()) functions[p.symbol]=&p;
    std::map<Id,bool> pending;
    auto resolve=[&](auto& self,Id id)->void {
        auto it=functions.find(id);
        if (it==functions.end()) {
            const auto& n=a.node(id);
            if (n.head!="ModelParameter") for (auto child:n.args) self(self,child);
            return;
        }
        const auto& p=*it->second;
        if (params_.count(p.name)) return;
        if (pending[id]) throw std::invalid_argument("Cyclic parameter definition");
        pending[id]=true;
        self(self,p.definition);
        store(p,variation(a,params_).run(p.definition,[&](Id root,const auto& parameters){
            return validation::evaluate_scalar(a,root,parameters);
        }));
        pending[id]=false;
    };
    for (const auto& p:sm.functions()) resolve(resolve,p.symbol);
    for (const auto& p:sm.particles()) {
        if (p.spin2>2) continue;
        masses_[p.name]=masses_[p.antiname]=p.mass=="0"?V{}:parameter(p.mass);
        if (p.spin2!=1) continue;
        auto it=shifts.find(p.name);
        if (it==shifts.end()) throw std::invalid_argument("Missing fermion field shift for "+p.name);
        angles_[p.name]=squares_[p.antiname]=checked(d(it->second.left));
        squares_[p.name]=angles_[p.antiname]=checked(d(it->second.right));
    }
    for (const auto& field:{"A","A.+","A.-"}) angles_[field]=checked(d(ew.aa));
    for (const auto& field:{"G","G.+","G.-"}) angles_[field]=checked(d(strong.gluon));
    angles_["Z"]=checked(d(ew.zz));
    angles_["W+"]=angles_["W-"]=checked(d(ew.ww));
    angles_["h"]=checked(d(ew.hh));
    masses_["A"]=masses_["G"]=0;
    za_=checked(d(ew.za)); az_=checked(d(ew.az)); tadpole_=checked(d(ew.tadpole));
}

sm_counterterms sm_counterterms::on_shell(const model& sm,ew_inputs in,R alpha_s,qcd_constants strong) {
    const auto ew=electroweak(sm,in).on_shell();
    const fermion_loop charged(sm,in,alpha_s);
    matter fermions;
    for (const auto& p:sm.particles())
        if (p.spin2==1) fermions[p.name]=charged.on_shell(p.name);
    return {sm,in,ew,alpha_s,strong,fermions};
}

sm_counterterms sm_counterterms::closed_fermions(const model& sm,ew_inputs in,R alpha_s,
                                                    qcd_constants strong) {
    const auto ew=electroweak(sm,in).on_shell(ew_sector::fermions);
    matter fermions;
    for (const auto& p:sm.particles())
        if (p.spin2==1) fermions[p.name]={};
    return {sm,in,ew,alpha_s,strong,fermions};
}

ct_value sm_counterterms::parameter(const std::string& name) const { return params_.at(name); }
ct_value sm_counterterms::mass(const std::string& name) const { return masses_.at(name); }
ct_value sm_counterterms::pole(C s,const std::string& field) const {
    return 1/(s-ct_power(mass(field),2));
}

ct_value sm_counterterms::scalar_potential(unsigned legs) const {
    if (legs!=3 && legs!=4) throw std::invalid_argument("Expected three or four Higgs ends");
    const auto v=2*mass("W+")*parameter("SW")/parameter("EE");
    // The pole location shifts by delta Mh^2. Only the potential has
    // the additional change of curvature delta t / v.
    return -3*(ct_power(mass("h"),2)+tadpole_/v)/ct_power(v,int(legs)-2);
}

ct_value sm_counterterms::insert(const fields& external,const tree_block& tree) const {
    if (!tree) throw std::invalid_argument("Missing open tree product");
    ct_value diagonal;
    for (const auto& leg:external) {
        if (!angles_.count(leg.field)) throw std::invalid_argument("Unknown external field "+leg.field);
        if (leg.end!=ct_end::none && leg.end!=ct_end::angle && leg.end!=ct_end::square)
            throw std::invalid_argument("Invalid counterterm spinor end");
        if (squares_.count(leg.field)!=(leg.end!=ct_end::none))
            throw std::invalid_argument("Specify the angle or square end of each fermion only");
        diagonal=diagonal+(leg.end==ct_end::square?squares_:angles_).at(leg.field);
    }
    auto out=(1+diagonal/2)*tree(external);
    fields replaced=external;
    for (std::size_t i=0;i<external.size();++i) {
        const auto& name=external[i].field;
        const bool photon=name=="A" || name=="A.+" || name=="A.-";
        if (!photon && name!="Z") continue;
        const auto mix=photon?za_:az_; // first subscript labels the bare end
        if (!varied(mix)) continue;
        replaced[i].field=photon?"Z":"A";
        out=out+(mix/2)*tree(replaced);
        replaced[i]=external[i];
    }
    return checked(out);
}

ct_value sm_counterterms::differentiate(const amp_expression& expression,const validation::point& point,
                                       const std::vector<int>& colors) const {
    if (expression.particle_count()!=point.momenta.size())
        throw std::invalid_argument("Amplitude and point have different external multiplicities");
    Algebra a;
    const auto root=validation_detail::import_expression(a,expression);
    return variation(a,params_).run(root,[&](Id id,const auto& parameters) {
        return validation::expression_evaluator(a,id,parameters,colors)(point);
    });
}
ct_value sm_counterterms::evaluate_variation(const amp_expression& expression,const validation::point& point,
                                           const std::vector<int>& colors) const {
    if (expression.particle_count()!=point.momenta.size())
        throw std::invalid_argument("Amplitude and point have different external multiplicities");
    Algebra a;
    const auto root=validation_detail::import_expression(a,expression);
    validation::parameters values;
    for (const auto& [key,x]:params_) values[key]=x.tree;
    auto evaluate=[&](C V::*component) {
        for (const auto& [slot,x]:slots_) values[slot]=x.*component;
        return validation::expression_evaluator(a,root,values,colors)(point);
    };
    return checked({{},evaluate(&V::uv),evaluate(&V::ir),evaluate(&V::finite)});
}
} // namespace hepcat::sm_loop
