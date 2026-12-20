#include "sm_boson_formula.hpp"
#include "sm_loop_spin.hpp"
#include "sm_symbolic_inputs.hpp"
#include "loop_symbolic_integral.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using namespace loop_sewing;
using C=integral::complex;
using vec=std::array<Id,4>;

// Keep a scoped algebra for the arithmetic operators of the shared spin
// transfer. Only Ids in the owning arena escape a construction call.
thread_local Algebra* arena=nullptr;
struct scope {
    Algebra* old;
    explicit scope(Algebra& a):old(arena) {arena=&a;}
    ~scope() {arena=old;}
    scope(const scope&)=delete;
};
struct scalar {
    Id id;
    scalar(long double x=0) {
        // The only non-integral literal in the spin transfers is 1/2.
        const auto n=long(2*x);
        if(n!=2*x) throw std::invalid_argument("Inexact spin coefficient");
        mpq_class q(n,2);
        q.canonicalize();
        id=arena->exact(q);
    }
    static scalar get(Id x) { scalar s; s.id=x; return s; }
    explicit operator bool() const {return id!=arena->integer(0);}
    scalar operator-() const {return get(arena->mul({arena->integer(-1),id}));}
    scalar& operator+=(scalar b) {id=arena->add({id,b.id}); return *this;}
    scalar& operator*=(scalar b) {id=arena->mul({id,b.id}); return *this;}
    friend scalar operator*(scalar x,scalar y) {return x*=y;}
    friend scalar operator+(scalar x,scalar y) {return x+=y;}
    friend scalar operator-(scalar x,scalar y) {return x+=-y;}
    friend scalar operator/(scalar x,scalar y) {return x*get(arena->pow(y.id,-1));}
};

struct poly {
    std::map<integral::powers,scalar> terms;
    poly()=default;
    poly(long double x):poly(scalar(x)) {}
    poly(scalar x) { if(x) terms[{}]=x; }
    static poly variable(unsigned j) {
        poly p;
        integral::powers k{};
        k.at(j)=1;
        p.terms[k]=1;
        return p;
    }
    void push(const integral::powers& e,scalar x) {
        if(!x) return;
        auto& v=terms[e];
        v+=x;
        if(!v) terms.erase(e);
    }
    poly& operator+=(const poly& p) { for(auto& [e,x]:p.terms) push(e,x); return *this; }
    poly& operator-=(const poly& p) { for(auto& [e,x]:p.terms) push(e,-x); return *this; }
    poly& operator*=(scalar v) {
        if(!v) terms.clear();
        else for(auto& [e,x]:terms) x*=v;
        return *this;
    }
    friend poly operator+(poly a,const poly& b) {return a+=b;}
    friend poly operator-(poly a,const poly& b) {return a-=b;}
    friend poly operator-(poly a) {return a*=scalar(-1);}
    friend poly operator*(scalar x,poly b) {return b*=x;}
    friend poly operator*(const poly& a,const poly& b) {
        poly c;
        for(auto& [k,x]:a.terms) for(auto& [l,y]:b.terms) if(k[5]+l[5]<=1) {
            integral::powers e{};
            for(int i=0;i<6;++i) e[i]=k[i]+l[i];
            c.push(e,x*y);
        }
        return c;
    }
};
struct ends {
    std::string field;
    std::array<scalar,4> p,polarization;
};
struct symbolic_input {
    const model& sm;
    symbolic::inputs input;
    scalar e,gz,v;
    symbolic_input(const model& m,Algebra& a):sm(m),input(m,a),
        e(scalar::get(input.e)),gz(scalar::get(input.gz)),v(scalar::get(input.v)) {}
    auto mass(const std::string& f) const {return scalar::get(input.mass(f));}
    auto scalar(unsigned n) const -> hepcat::sm_loop::scalar {return hepcat::sm_loop::scalar::get(input.scalar(n));}
    auto imaginary() const {return hepcat::sm_loop::scalar::get(arena->atom("I"));}
    auto coupling(const model_particle& x,const model_particle& y,const std::string& f) const {
        const auto [l,r]=input.coupling(x,y,f);
        return std::make_pair(hepcat::sm_loop::scalar::get(l),hepcat::sm_loop::scalar::get(r));
    }
};
using transfer=spin_products<symbolic_input,ends,scalar,poly>;
struct expression {
    std::vector<vec> shifts;
    std::vector<Id> masses;
    std::map<integral::powers,Id> numerator;
    integral::symbolic_result radial;
};
}

struct boson_formula::data {
    model sm;
    Algebra a;
    species labels,masses;
    std::vector<expression> records;
    Id pole,regular;
    data(const model& model_in,species names,ew_sector sector,const std::string& circulating)
        :sm(model_in),labels(std::move(names)) {
        if(labels.empty() || labels.size()>64 || sector<ew_sector::bosons || sector>ew_sector::full)
            throw std::invalid_argument("Expected supported boson ends and sector");
        if(!circulating.empty()) {
            const auto& f=sm.particle(circulating);
            if(f.name!=circulating || f.name=="G.+" || (f.spin2!=1 && f.name!="W+" &&
               f.name!="Z" && f.name!="A.+" && f.name!="h") ||
               (sector!=ew_sector::full && (sector==ew_sector::fermions)!=(f.spin2==1)))
                throw std::invalid_argument("Invalid circulating particle or sector");
        }
        scope s(a);
        symbolic_input d(sm,a);
        unsigned gluons=0;
        std::vector<ends> external;
        for(unsigned i=0;i<labels.size();++i) {
            const auto& f=sm.particle(labels[i]);
            if(f.name!="h" && f.name!="Z" && f.name!="W+" && f.name!="A.+" && f.name!="G.+")
                throw std::invalid_argument("Unsupported external boson");
            if(f.name=="G.+" && ++gluons>2) throw std::invalid_argument("Need explicit color trace");
            masses.push_back(f.mass);
            auto& leg=external.emplace_back();
            leg.field=labels[i];
            for(unsigned j=0;j<4;++j) {
                auto indices=std::vector<Id>{a.integer(i+1),a.integer(1+j/2),a.integer(1+j%2)};
                leg.p[j]=scalar::get(a.call("LoopP",indices));
                if(f.name!="h") leg.polarization[j]=scalar::get(a.call("LoopPolarization",indices));
            }
        }
        planner plan(sm);
        options opt;
        opt.proper_only=true;
        std::vector<Id> uv,finite;
        plan.for_each_configuration(labels,[&](const configuration& t) {
            const auto& corners=t.loop.corners;
            if(sector!=ew_sector::full && t.loop.closed_fermion!=(sector==ew_sector::fermions)) return true;
            if(!circulating.empty() && std::any_of(corners.begin(),corners.end(),
                [&](auto& c){return sm.particle(c.next).name!=circulating;})) return true;
            expression record;
            std::vector<transfer::position> path;
            auto before=transfer::word::moving({});
            auto previous=&corners.back();
            for(const auto& c:corners) {
                if(sm.particle(c.next).name=="G.+")
                    throw std::invalid_argument("An internal gluon needs an ordered color calculation");
                std::array<scalar,4> q{};
                for(auto b=c.shift;b;b&=b-1)
                    for(int j=0;j<4;++j) q[j]+=external.at(__builtin_ctzll(b)).p[j];
                record.shifts.push_back({q[0].id,q[1].id,q[2].id,q[3].id});
                record.masses.push_back(d.mass(c.next).id);
                transfer::position pos{previous->next,c.next,before,transfer::word::moving(q),{}};
                for(auto* arm:c.attachment.children) {
                    if(!arm->terms.empty()) throw std::logic_error("Expected a proper loop");
                    pos.ends.push_back(&external.at(__builtin_ctzll(arm->leaves)));
                }
                before=pos.after;
                previous=&c;
                path.push_back(std::move(pos));
            }
            const auto p=t.loop.closed_fermion?transfer::matter(d,path):transfer::bosons(d,path);
            if(p.terms.empty()) return true;
            const auto weight=a.mul({a.exact(mpq_class(t.sign(),16*t.loop.symmetry_divisor)),
                                     a.pow(a.atom("Pi"),-2)});
            for(auto& [k,x]:p.terms) record.numerator.emplace(k,a.mul({weight,x.id}));
            std::vector<Id> m2;
            for(auto mass:record.masses) m2.push_back(a.pow(mass,2));
            record.radial=integral::symbolic_moment(a,record.numerator,record.shifts,m2,
                                                    a.pow(a.atom("LoopMu"),2));
            uv.push_back(record.radial.uv);
            finite.push_back(record.radial.finite);
            records.push_back(std::move(record));
            return true;
        },opt);
        pole=a.add(uv);
        regular=a.add(finite);
    }
    amp_expression copy(Id id) const {return amp_expression(a,id,masses);}
};

boson_formula::boson_formula(const model& m,species l,ew_sector s,const std::string& f)
    :storage(std::make_shared<data>(m,std::move(l),s,f)) {}
std::size_t boson_formula::products() const {return storage->records.size();}
amp_expression boson_formula::uv() const {return storage->copy(storage->pole);}
amp_expression boson_formula::finite() const {return storage->copy(storage->regular);}
amp_expression boson_formula::uv(std::size_t i) const {return storage->copy(storage->records.at(i).radial.uv);}
amp_expression boson_formula::finite(std::size_t i) const {return storage->copy(storage->records.at(i).radial.finite);}

product_result boson_formula::evaluate(const std::vector<boson_end>& external,ew_inputs in,
                                      integral::settings opt,long double alpha_s) const {
    const auto& d=*storage;
    if(external.size()!=d.labels.size()) throw std::invalid_argument("Unexpected boson multiplicity");
    loop_dyad total{};
    long double scale=1;
    for(unsigned i=0;i<external.size();++i) {
        const auto& end=external[i];
        if(end.field!=d.labels[i] || (end.field!="h" && end.polarization==loop_dyad{}))
            throw std::invalid_argument("Wrong field order or missing polarization");
        for(int j=0;j<4;++j) {
            if(!std::isfinite(std::abs(end.p[j])) || !std::isfinite(std::abs(end.polarization[j])))
                throw std::invalid_argument("Nonfinite external dyad");
            total[j]+=end.p[j];
            scale+=std::abs(end.p[j]);
        }
    }
    for(auto z:total) if(std::abs(z)>256*std::numeric_limits<long double>::epsilon()*scale)
        throw std::invalid_argument("External momenta must sum to zero");
    opt.scale=in.scale;
    const auto pars=symbolic::bindings(d.sm,in,alpha_s);
    const auto& a=d.a;
    std::map<Id,C> cache;
    auto get=[&](auto&& self,Id id)->C {
        if(auto it=cache.find(id);it!=cache.end()) return it->second;
        const auto& n=a.node(id);
        C x{};
        mpq_class q;
        if(a.number(id,q)) x=std::stold(q.get_num().get_str())/std::stold(q.get_den().get_str());
        else if(n.head=="Pi") x=std::acos(-1.L);
        else if(n.head=="I") x=C(0,1);
        else if(n.head=="LoopP" || n.head=="LoopPolarization") {
            auto index=[&](unsigned j){return std::stoul(a.node(n.args.at(j)).head)-1;};
            const auto& end=external.at(index(0));
            x=(n.head=="LoopP"?end.p:end.polarization).at(2*index(1)+index(2));
        } else if(n.head=="Plus") {for(auto child:n.args) x+=self(self,child);}
        else if(n.head=="Times") {x=1; for(auto child:n.args) x*=self(self,child);}
        else if(n.head=="Power") {
            const C base=self(self,n.args.at(0));
            if(!a.number(n.args.at(1),q)) throw std::logic_error("Unknown coefficient power");
            if(q.get_den()==1) x=std::pow(base,int(q.get_num().get_si()));
            else x=std::pow(base,static_cast<long double>(q.get_d()));
        } else {
            const auto name=a.format(id);
            auto it=pars.find(name);
            if(it==pars.end()) throw std::logic_error("Missing SM parameter "+name);
            x=it->second;
        }
        return cache[id]=x;
    };
    product_result out;
    for(auto& p:d.records) {
        integral::polynomial poly;
        for(auto& [k,id]:p.numerator) poly.terms[k]=get(get,id);
        std::vector<integral::link> links;
        for(unsigned i=0;i<p.shifts.size();++i) {
            loop_dyad q;
            for(int j=0;j<4;++j) q[j]=get(get,p.shifts[i][j]);
            links.push_back({q,get(get,p.masses[i]).real()});
        }
        out.loop+=integral::moment_integral(links,poly,opt).evaluate();
        ++out.products;
    }
    return out;
}
} // namespace hepcat::sm_loop
