// Collect the regular differences of on-shell spin sums before enumerating
// the trees. Each modified join uses both of its cubics. Representing it as
// one local product makes overlapping joins impossible, even on long lines.
#include "sewing_blocks.hpp"
#include "generation_current.hpp"
#include "generation_sew.hpp"
#include "model_expression.hpp"
#include "amp_expression.hpp"
#include <algorithm>
#include <set>
#include <stdexcept>

namespace hepcat::generation {
namespace {
using legs = std::vector<std::string>;
using ids = std::vector<Id>;
using key = std::pair<std::string, std::string>;
legs sorted(legs v) {
    std::sort(v.begin(), v.end());
    return v;
}
[[noreturn]] void unsupported(const legs& names, const std::string& why) {
    std::string msg = "Cannot derive sewing products from cubics for";
    for (auto& n : names) msg += " " + n;
    throw std::invalid_argument(msg + ". " + why);
}
bool parameter(const Algebra& a, Id id) {
    const auto& n = a.node(id);
    if (n.head == "ModelParameter") return true;
    if (!n.compound) { mpq_class v; return a.number(id, v); }
    return (n.head == "Plus" || n.head == "Times" || n.head == "Power" || n.head == "Rational") &&
           std::all_of(n.args.begin(), n.args.end(), [&](Id k) { return parameter(a,k); });
}
Id pair_product(Algebra& a, int i, int j) {
    ids factors;
    for (const char* type : {"\"Angle\"", "\"Square\""}) {
        auto spin = [&](int k) {
            return a.call("Spinor",{a.atom("\"Spin\""),a.atom(type),a.integer(k)});
        };
        factors.push_back(a.call("SpinorChain",{spin(i),spin(j)}));
    }
    return a.mul(factors);
}
legs masses(Algebra& a, const model& m, const legs& p) {
    legs names;
    ids values;
    for (const auto& n : p) {
        names.push_back(m.particle(n).mass);
        values.push_back(a.parse(names.back()));
    }
    a.setKinematics(std::move(values),{});
    return names;
}

// For a scalar amplitude in partial fractions, project onto the constant
// by setting each inverse propagator to zero. Verify the *entire* remainder
// against the cubic exchanges before accepting the projection.
Id constant_part(Algebra& a, Id e, const legs& p) {
    const auto& n = a.node(e);
    if (parameter(a,e)) return e;
    if (n.head=="Power" && n.args.size()==2 && n.args[1]==a.integer(-1) &&
        a.node(n.args[0]).head=="PropDen") return a.integer(0);
    if (n.head!="Plus" && n.head!="Times")
        unsupported(p,"Expected a scalar constant and simple scalar poles.");
    ids terms;
    for (Id x : n.args) terms.push_back(constant_part(a,x,p));
    return n.head=="Plus" ? a.add(terms) : a.mul(terms);
}

void scalar_input(matched_vertices& out, const model& from, const model_vertex& row,
                  bool local, std::vector<legs>& selected) {
    const auto& p = row.legs;
    if (row.pending_constructive_derivation) unsupported(p,"Unfinished scalar input.");
    Algebra a(&from.algebra());
    auto names = masses(a,from,p);
    Id full = a.mul({row.factor,row.expression});
    Id value = local ? full : constant_part(a,full,p);
    if (!parameter(a,value)) unsupported(p,"Only momentum-independent scalar interactions are supported.");
    if (!local) {
        Algebra exchange(&out.vertices.algebra());
        masses(exchange,out.vertices,p);
        ids terms;
        for (auto& tree : spinor_tree_plans(out.vertices,p))
            terms.push_back(sew_four_point_current(exchange,out.vertices,p,tree));
        amp_expression poles(exchange,exchange.add(terms),names);
        amp_expression difference(a,a.add({full,a.mul({a.integer(-1),value})}),names);
        identity_check_options check;
        check.samples=8;
        check.seed=746239;
        if (!poles.check_identity(difference,check).passed())
            unsupported(p,"Scalar exchange terms disagree with the supplied cubics.");
    }
    if (value==a.integer(0)) return;
    out.vertices=add_local_remainder(out.vertices,p,amp_expression(a,value,names));
    selected.push_back(p);
    ++out.corrections;
}

// The cyclic coefficient multiplies the normalized three-vector product.
// In the equal-mass x representation the conversion is -M/2. The massive
// six-triangle representation contains the three inverse wave masses.
struct corner {
    std::string neutral;
    Id cyclic;
    bool light;
    int sign;
};

struct collector {
    const model& m;
    Algebra a;
    matched_vertices out;
    std::map<key,std::vector<corner>> gauge;
    std::map<key,std::map<std::string,Id>> scalar;
    std::map<std::string,key> neutral_owner;
    std::set<std::string> adjoints;
    explicit collector(const model& cubic) : m(cubic),a(&cubic.algebra()),out{cubic,0,{},{},true} {}

    void add(const legs& p, Id expression) {
        auto names = masses(a,m,p);
        out.vertices=add_local_remainder(out.vertices,p,amp_expression(a,expression,names));
        ++out.corrections;
    }

    void read(const model_vertex& row) {
        const auto& p=row.legs;
        if (p.size()!=3 || row.pending_constructive_derivation) unsupported(p,"Expected complete cubic rows.");
        std::vector<int> vector;
        for (int i=0;i<3;++i) {
            const auto& part=m.particle(p[i]);
            if (part.spin2==1) return; // unchanged matter joins
            if (part.spin2==2) vector.push_back(i);
            else if (part.spin2!=0) unsupported(p,"Unsupported spin.");
        }
        if (vector.empty()) return;
        if (vector.size()==1)
            unsupported(p,"Derivative scalar currents require an independent sewing prescription.");
        const auto& first=m.particle(p[vector.front()]);
        if (vector.size()==3 && first.color==8 && first.mass=="0" &&
            std::all_of(p.begin(),p.end(),[&](auto& n){return m.particle(n).name==first.name;})) {
            adjoints.insert(first.name);
            return;
        }
        for (auto& n:p)
            if (m.particle(n).color!=1) unsupported(p,"Unsupported color representation.");
        if (!parameter(a,row.factor)) unsupported(p,"Expected a scalar coupling.");
        if (vector.size()==2) {
            int i=vector[0],j=vector[1];
            const auto& h=p[3-i-j];
            if (first.mass=="0" || m.antiparticle(p[i])!=p[j] || m.antiparticle(h)!=h ||
                row.expression!=pair_product(a,i+1,j+1))
                unsupported(p,"Expected a real scalar and the minimal massive vector pair.");
            if (!scalar[{first.name,first.antiname}].emplace(h,row.factor).second)
                unsupported(p,"Ambiguous scalar coupling.");
            return;
        }
        // A charged massive pair can couple to several neutral eigenstates.
        // Use the same oriented slots for all of them, including both light
        // helicities. More general Lie algebras require their own Jacobi check.
        int i=-1,j=-1;
        for (int r=0;r<3;++r) for (int s=0;s<3;++s) {
            const auto& v=m.particle(p[r]);
            if (v.mass!="0" && v.name!=v.antiname && v.name==p[r] && v.antiname==p[s]) {
                i=r; j=s;
            }
        }
        if (i<0) unsupported(p,"Expected a conjugate massive pair.");
        const int k=3-i-j;
        const auto& neutral=m.particle(p[k]);
        key charged{p[i],p[j]};
        if (!neutral_owner.emplace(neutral.name,charged).second && neutral_owner.at(neutral.name)!=charged)
            unsupported(p,"A shared neutral generator needs a full algebra check.");
        Id mass=a.parse(m.particle(p[i]).mass);
        const bool light=neutral.mass=="0";
        const int sign=j==(i+1)%3?1:-1;
        Id c;
        if (light) {
            const bool plus=p[k]==neutral.name;
            const auto ij=std::to_string(i+1)+std::to_string(j+1);
            const auto form=plus?"x"+ij+"*<"+ij+">^2":"xt"+ij+"*["+ij+"]^2";
            if (neutral.name==neutral.antiname ||
                row.expression!=model_detail::parse_expression(a,form,a.atom("\"sew\""),{true,true,true}))
                unsupported(p,"Expected the two minimal helicity partners.");
            c=a.mul({a.exact(mpq_class(-1,2)),mass,row.factor});
        } else {
            auto coef=massive_vector_cubic_factor(a,m,row);
            if (neutral.name!=neutral.antiname || !coef) unsupported(p,"Expected the minimal cyclic triangle sum.");
            c=a.mul({a.integer(sign),row.factor,*coef,a.pow(mass,2),a.parse(neutral.mass)});
        }
        auto& set=gauge[charged];
        if (std::any_of(set.begin(),set.end(),[&](const auto& x){return x.neutral==p[k];}))
            unsupported(p,"Duplicate vector coupling.");
        set.push_back({p[k],c,light,sign});
    }

    // Some elementary tables also give the local term in the crossed
    // convention. Accept it only if the supplied cubics already imply it.
    // Never silently discard an independent interaction in an extended model.
    void check_redundant(const model_vertex& row) {
        const auto& p=row.legs;
        std::vector<int> v;
        legs h;
        for (int i=0;i<4;++i) {
            if (m.particle(p[i]).spin2==2) v.push_back(i);
            else if (m.particle(p[i]).spin2==0) h.push_back(p[i]);
        }
        if (v.size()!=2 || h.size()!=2 || row.pending_constructive_derivation ||
            m.antiparticle(p[v[0]])!=p[v[1]] ||
            row.expression!=pair_product(a,v[0]+1,v[1]+1))
            unsupported(p,"Independent quartics require explicit sewing inputs.");
        const auto& first=m.particle(p[v[0]]);
        auto it=scalar.find({first.name,first.antiname});
        if (it==scalar.end() || !it->second.count(h[0]) || !it->second.count(h[1]))
            unsupported(p,"No corresponding pair of minimal scalar couplings.");
        const Id crossed=a.mul({a.exact(mpq_class(1,2)),it->second.at(h[0]),it->second.at(h[1])});
        if (normalize_parameter_powers(a,row.factor)!=normalize_parameter_powers(a,crossed))
            unsupported(p,"The local coefficient differs from the crossed spin sum.");
    }

    void scalar_joins() {
        // Write f <ij>[ij] with one mass mark on either vector, each
        // with weight 1/2. A double mark changes M^2 J to M^2 J - I.
        // There are two scalar attachment orders, including identical legs.
        for (auto& [pair,vertices]:scalar)
            for (auto x=vertices.begin();x!=vertices.end();++x)
                for (auto y=x;y!=vertices.end();++y) {
                    Id coeff=a.mul({a.exact(mpq_class(-1,2)),x->second,y->second});
                    // The planner attaches identical bosons in reverse slot
                    // order. Reverse both brackets together (two minus signs)
                    // so the resulting product shares projections with its cubic.
                    Id product=pair.first==pair.second ? pair_product(a,4,3) : pair_product(a,3,4);
                    add({x->first,y->first,pair.first,pair.second},a.mul({coeff,product}));
                }
    }
    void gauge_joins() {
        // Sum the double-curl differences 4 c_L c_R H. The alternating
        // part cancels by Jacobi. Both charged orders give the tensor Q.
        auto q=[&](int i,int j,int k,int l) {
            auto b=[&](int x,int y){return pair_product(a,x,y);};
            return a.add({a.mul({a.integer(2),b(i,j),b(k,l)}),
                          a.mul({a.integer(-1),b(i,k),b(j,l)}),
                          a.mul({a.integer(-1),b(i,l),b(j,k)})});
        };
        for (auto& [pair,corners]:gauge) {
            const auto& [u,v]=pair;
            const Id mass=a.parse(m.particle(u).mass);
            ids charged;
            for (const auto& x:corners) {
                if (x.light) {
                    const auto& light=m.particle(x.neutral);
                    auto conjugate=std::find_if(corners.begin(),corners.end(),
                        [&](auto& y){return m.antiparticle(x.neutral)==y.neutral;});
                    if (conjugate==corners.end() || conjugate->cyclic!=x.cyclic)
                        unsupported({u,v,x.neutral},"Missing or inconsistent helicity partner.");
                    if (x.neutral!=light.name) continue;
                }
                charged.push_back(a.mul({a.integer(2),a.pow(x.cyclic,2)}));
            }
            add({u,u,v,v},a.mul({a.add(charged),a.pow(mass,-4),q(1,2,3,4)}));
            for (auto x=corners.begin();x!=corners.end();++x) for (auto y=x;y!=corners.end();++y) {
                const legs names{u,v,x->neutral,y->neutral};
                if (!x->light && !y->light) {
                    add(names,a.mul({a.integer(-2),x->cyclic,y->cyclic,a.pow(mass,-2),
                        a.pow(a.parse(m.particle(x->neutral).mass),-1),
                        a.pow(a.parse(m.particle(y->neutral).mass),-1),q(1,2,3,4)}));
                } else {
                    // Like helicities already include the double mark in
                    // resolved emission. Keep the opposite pair for a cut
                    // with both helicities, even when one end is internal.
                    if (x->neutral==y->neutral) continue;
                    mpq_class weight=-2;
                    for (auto c:{x,y}) {
                        if (c->light) weight*=mpq_class(-1,2);
                        else weight*=c->sign;
                    }
                    out.open_contacts[sorted(names)]={-weight,weight,0};
                    ++out.corrections;
                }
            }
        }
        for (const auto& name:adjoints) {
            if (!minimal_adjoint_pair(m,name))
                unsupported({name},"Expected a single conjugate pair of minimal adjoint interactions.");
            // After extracting the common exchange factor -c_L c_R,
            // the surviving antisymmetric difference 2 c_L c_R R has weight -2.
            out.adjoint_contacts.emplace(name,-2);
            ++out.corrections;
        }
    }
};
} // namespace

matched_vertices collect_cubic_sewings(const model& cubic, const model& input, bool elementary,
                                        std::vector<legs>& selected) {
    collector builder(cubic);
    for (const auto& row:cubic.vertices()) builder.read(row);
    std::set<legs> quartics;
    for (const auto& row:input.vertices()) {
        if (row.legs.size()==3) continue;
        if (row.legs.size()!=4) unsupported(row.legs,"Independent higher interactions require explicit inputs.");
        if (!quartics.insert(sorted(row.legs)).second) unsupported(row.legs,"Ambiguous quartic.");
        if (std::all_of(row.legs.begin(),row.legs.end(),[&](auto& n){return cubic.particle(n).spin2==0;})) {
            scalar_input(builder.out,input,row,elementary,selected);
        } else if (elementary) builder.check_redundant(row);
        else unsupported(row.legs,"Expected only scalar four-point inputs.");
    }
    builder.scalar_joins();
    builder.gauge_joins();
    return std::move(builder.out);
}
} // namespace hepcat::generation
