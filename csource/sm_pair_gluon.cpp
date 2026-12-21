#include "sm_pair_gluon.hpp"
#include "sm_linked_spinas.hpp"
#include "sm_moment_evaluator.hpp"
#include "sm_pair_photon_algebra.hpp"
#include "sm_pair_vertex.hpp"
#include "sm_pair_virtual_spin.hpp"
#include "sm_triangle.hpp"

#include <cmath>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
using R=long double;
using C=std::complex<R>;
using spin=std::array<int,4>;
using S=photon_detail::scalar;
using parameters=validation::parameters;

unsigned spin_index(spin h) {
    unsigned key=0;
    for (int i:h) {
        if (i!=1 && i!=-1) throw std::invalid_argument("Expected twice-helicities +1 or -1");
        key=2*key+(i>0);
    }
    return key;
}

// No second color line can accept the other gluon end. Sew the common
// singlet vertex once to obtain the two couplings and color contraction.
amp_expression strong(const model& sm,const std::string& field) {
    if (sm.is_feynman() || sm.has_sewing_flags())
        throw std::invalid_argument("Expected an elementary constructive model");
    return sew_open_line(sm,field,"Z",fermion_sector::qcd).loop_factor;
}

template<class T,class Get>
two_mass_parameters<T> current(const model& sm,const std::string& beam,const std::string& field,
                               Algebra& a,T s,Get get) {
    const auto& f=sm.particle(beam);
    const auto& q=sm.particle(field);
    if (beam!=f.name || f.spin2!=1 || f.color!=1 || field!=q.name ||
        q.color!=3 || q.spin2!=1 || q.mass=="0")
        throw std::invalid_argument("Expected a lepton and a massive quark");
    if (f.mass!="0") return photon_detail::inputs(sm,beam,field,a,s,get);
    // Model 1 also has a massless neutral beam. Only the left-handed
    // projection is populated and no initial spin average is appropriate.
    for (const auto& v:sm.vertices()) if (v.legs.size()==3 && v.legs[0]==beam &&
        v.legs[1]==f.antiname && v.legs[2]!="Z")
        throw std::invalid_argument("Unexpected additional neutral coupling");
    symbolic::inputs d(sm,a);
    const auto u=d.coupling(f,f,"Z"),v=d.coupling(q,q,"Z");
    if (u.second!=a.integer(0) || u.first==a.integer(0))
        throw std::invalid_argument("Expected a left-handed neutral beam");
    const auto z=get(d.mass("Z")),h=get(d.mass("h"));
    return {{s,get(d.mass(field)),z*z,T{},T{},get(u.first),T{},get(v.first),
             get(v.second),T(q.color)},T{},h*h,T{},T{}};
}

void region(R s,R cosine) {
    if (!(s>0 && std::isfinite(s) && std::abs(cosine)<1))
        throw std::invalid_argument("Expected positive timelike s and an interior cosine");
}

parameters bindings(const model& sm,ew_inputs in,R alpha_s) {
    parameters p;
    for (const auto& [name,x]:symbolic::bindings(sm,in,alpha_s)) p[name]=x;
    p["Pi"]=std::acos(-1.L);
    return p;
}

// Attach the final mass to the angular moments before combining the
// vertex with the Born projection. UV and double poles cancel separately.
S attach(Algebra& a,const pair_vertex_formula& form,const std::array<S,5>& weights,S m,S s) {
    std::map<Id,Id> memo{{a.atom("LoopM"),m.get(a)}};
    for (std::string name:{"J0","JLog","Log","MassLog"})
        memo[a.atom("Loop"+name)]=a.call("LoopPair"+name,{m.get(a),s.get(a)});
    auto bind=[&](auto& self,Id id)->Id {
        const auto i=memo.find(id);
        if (i!=memo.end()) return i->second;
        auto n=a.node(id);
        if (n.args.empty() || n.head=="ModelParameter") return id;
        for (auto& x:n.args) x=self(self,x);
        return memo[id]=a.call(n.head,n.args);
    };
    auto read=[&](const amp_expression& x){
        return S(a,bind(bind,validation_detail::import_expression(a,x)));
    };
    S result;
    unsigned j=0;
    const S eps(a,a.atom("LoopEpsilon"));
    for (const auto* v:{&form.vector,&form.axial,&form.momentum,&form.scalar,&form.pseudoscalar}) {
        if (!(read(v->uv)==0) || !(read(v->double_pole)==0))
            throw std::logic_error("Unexpected UV or double pole on the massive line");
        result=result+weights[j++]*(read(v->finite)+read(v->single_pole)/eps);
    }
    return result;
}
} // namespace

pair_gluon_expression sew_pair_gluon(const model& sm,const std::string& beam,
                                      const std::string& field,spin h) {
    spin_index(h);
    const auto norm=strong(sm,field);
    Algebra a(&sm.algebra());
    const S s(a,a.atom("LoopS")),z(a,a.atom("LoopCosTheta"));
    const auto k=current(sm,beam,field,a,s,[&](Id i){return S(a,i);});
    const auto p=pair_detail::virtual_spin<S>(k,z,h).vertices();
    // The neutral model field has no right-handed external spin state.
    // Return exact zero on the unused slots of a padded helicity grid.
    if (sm.particle(beam).mass=="0" && (h[0]!=-1 || h[1]!=1)) {
        const auto& m=sm.particle(field).mass;
        const amp_expression zero(a,a.integer(0),{"0","0",m,m});
        return {zero,zero};
    }
    const S factor(a,validation_detail::import_expression(a,norm));
    const auto loop=factor*attach(a,sew_pair_vertex(),p.second,k.m,s);
    const auto& m=sm.particle(field).mass;
    const auto& n=sm.particle(beam).mass;
    auto expr=[&](S x){return amp_expression(a,x.get(a),{n,n,m,m});};
    return {expr(p.tree),expr(loop)};
}

ct_value evaluate_pair_gluon_expression(const amp_expression& expr,const model& sm,
                                          ew_inputs in,R alpha_s,R s,R z) {
    region(s,z);
    Algebra a;
    const auto root=validation_detail::import_expression(a,expr);
    auto pars=bindings(sm,in,alpha_s);
    pars["LoopS"]=s;
    pars["LoopCosTheta"]=z;
    moment_detail::evaluate reader{a,pars,s,in.scale*in.scale,{},{}};
    std::map<R,std::array<C,2>> triangles;
    reader.tensor=[&](const std::string& name,const std::vector<R>& x) {
        if (x.size()!=2 || x[1]!=s || !(x[0]>0 && s>4*x[0]*x[0]))
            throw std::invalid_argument("Expected timelike open massive quark pair");
        const R m=x[0],log=2*std::log(in.scale/m);
        auto [it,fresh]=triangles.try_emplace(m);
        if (fresh) it->second=soft_current_triangle(m*m,m*m,s,in.scale);
        const auto& t=it->second;
        if (name=="LoopPairJ0") return moment_detail::term{2.L*t[0]};
        if (name=="LoopPairJLog") return moment_detail::term{2.L*t[1]};
        if (name=="LoopPairLog") return moment_detail::term{log+2+(s-4*m*m)*t[0]};
        if (name=="LoopPairMassLog") return moment_detail::term{log};
        throw std::invalid_argument("Unknown massive quark moment");
    };
    const auto r=reader.get(root);
    if (!std::isfinite(std::abs(r.finite)+std::abs(r.uv)+std::abs(r.ir)))
        throw std::domain_error("Nonfinite quark-pair expression");
    return {{},r.uv,r.ir,r.finite};
}

pair_gluon_result::spin pair_gluon_result::helicity(std::array<int,4> h) const {
    return amplitudes[spin_index(h)];
}

pair_gluon::pair_gluon(const model& sm,const std::string& beam,const std::string& field,
                       ew_inputs in,R alpha_s):scale(in.scale) {
    const auto norm=strong(sm,field);
    Algebra a(&sm.algebra());
    const auto pars=bindings(sm,in,alpha_s);
    auto get=[&](Id id){
        const auto value=validation::evaluate_scalar(a,id,pars);
        if (value.imag()!=0 || !std::isfinite(value.real()))
            throw std::invalid_argument("Expected finite real couplings");
        return value.real();
    };
    k=current(sm,beam,field,a,0.L,get);
    chiral=sm.particle(beam).mass=="0";
    factor=get(validation_detail::import_expression(a,norm));
    if (!(k.m>0)) throw std::invalid_argument("A massive final quark is required");
}

pair_gluon_result pair_gluon::evaluate(R s,R cosine) const {
    region(s,cosine);
    if (!(s>4*k.m*k.m && s>4*k.beam_mass*k.beam_mass && s!=k.mz2 && s!=k.mh2))
        throw std::invalid_argument("Require open pairs away from zero-width neutral poles");
    auto point=k;
    point.s=s;
    const auto v=evaluate_pair_vertex(k.m,s,scale);
    pair_gluon_result result{};
    for (unsigned key=0;key<16;++key) {
        spin h;
        for (int i=0;i<4;++i) h[i]=key&(8>>i)?1:-1;
        if (chiral && (h[0]!=-1 || h[1]!=1)) continue;
        const auto p=pair_detail::virtual_spin<R>(point,cosine,h).vertices();
        auto& out=result.amplitudes[key];
        out.born=p.tree;
        unsigned j=0;
        for (const auto* f:{&v.vector,&v.axial,&v.momentum,&v.scalar,&v.pseudoscalar}) {
            const auto x=factor*p.second[j++];
            out.loop.uv+=x*f->uv;
            out.loop.double_pole+=x*f->double_pole;
            out.loop.single_pole+=x*f->single_pole;
            out.loop.finite+=x*f->finite;
        }
        const R weight=k.weight*out.born;
        result.born+=weight*out.born;
        result.virt.double_pole+=2*weight*out.loop.double_pole.real();
        result.virt.single_pole+=2*weight*out.loop.single_pole.real();
        result.virt.finite+=2*weight*out.loop.finite.real();
    }
    return result;
}

pair_gluon_result evaluate_pair_gluon(const model& sm,const std::string& beam,
                                        const std::string& field,ew_inputs in,R alpha_s,R s,R z) {
    return pair_gluon(sm,beam,field,in,alpha_s).evaluate(s,z);
}

namespace {
constexpr auto client=R"cpp(#pragma once
#include "sm_gluon_cut.hpp"
#include "sm_pair_gluon.hpp"
#include "model.hpp"
#include <spinas.h>
#include <optional>
#include <stdexcept>

namespace pair_gluon_project {
// The helicities refer to the pair center-of-mass frame. Use the
// scattering plane phase for both the Born and loop amplitudes.
class process final : public spinas::process {
    hepcat::sm_loop::pair_gluon kernel_;
    std::optional<hepcat::sm_loop::pair_gluon_result> point_;
public:
    process(const hepcat::model& sm,const std::string& beam,const std::string& field,
            hepcat::sm_loop::ew_inputs in,long double alpha_s)
        :kernel_(sm,beam,field,in,alpha_s) {}
    process(const hepcat::model& sm,const std::string& beam,const std::string& field)
        :process(sm,beam,field,hepcat::sm_loop::model_ew_inputs(sm),hepcat::sm_loop::model_alpha_s(sm)) {}
    ldouble beam_mass() const {return kernel_.beam_mass();}
    ldouble mass() const {return kernel_.mass();}
    void set_kinematics(ldouble s,ldouble z) {
        point_.reset();
        point_=kernel_.evaluate(s,z);
    }
    void set_momenta(const ldouble a[],const ldouble b[],const ldouble q[],const ldouble r[]) override {
        point_.reset();
        for (auto p:{a,b,q,r}) if (!(p[0]>0))
            throw std::invalid_argument("Require future directed momenta");
        for (unsigned i=0;i<4;++i) if (!(std::abs((a[i]+b[i])-(q[i]+r[i]))<=1.e-10L*(a[0]+b[0])))
            throw std::invalid_argument("Pair momentum mismatch");
        const auto m=mass(),n=beam_mass();
        const spinas::particle p1(a,n),p2(b,n),p3(q,m),p4(r,m);
        const auto s=2*(p1.dot(p2)+n*n);
        if (!(s>4*m*m && s>4*n*n))
            throw std::invalid_argument("Closed pair or threshold");
        const auto z=2*(p1.dot(p4)-p1.dot(p3))/std::sqrt((s-4*n*n)*(s-4*m*m));
        set_kinematics(s,z);
    }
    const hepcat::sm_loop::pair_gluon_result& result() const {
        if (!point_) throw std::logic_error("Set a physical event first");
        return *point_;
    }
    auto amp(std::array<int,4> h) const {return result().helicity(h);}
    ldouble amp2() const {return result().born;}
};
} // namespace pair_gluon_project
)cpp";

constexpr auto example=R"cpp(#include "pair_gluon.hpp"
#include <iomanip>
#include <iostream>

int main(int argc,char** argv) try {
    if (argc!=2 && argc!=6)
        throw std::invalid_argument("Usage: pair_gluon-run models [beam quark energy_GeV cosine]");
    const hepcat::model sm(argv[1],1,"SM",4);
    const std::string beam=argc==2?"ne":argv[2],q=argc==2?"t":argv[3];
    const ldouble E=argc==2?500:std::stold(argv[4]),z=argc==2?.4L:std::stold(argv[5]);
    if (!(E>0)) throw std::invalid_argument("Require positive energy");
    pair_gluon_project::process pair(sm,beam,q);
    pair.set_kinematics(E*E,z);
    const auto v=pair.result().virt;
    const auto spin=pair.amp({-1,1,-1,1});
    std::cout<<std::setprecision(16)<<beam<<" "<<sm.antiparticle(beam)<<" -> "
             <<q<<" "<<sm.antiparticle(q)<<" at "<<E<<" GeV, cos(theta) "<<z<<'\n'
             <<"Born square               "<<pair.amp2()<<'\n'
             <<"Virtual QCD interference\n"
             <<"  Single infrared pole    "<<v.single_pole<<'\n'
             <<"  Finite part              "<<v.finite<<'\n'
             <<"Single color, helicities -+-+, finite amplitude "<<spin.loop.finite<<'\n'
             <<"A cross section also requires real gluon emission.\n";
} catch (const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
)cpp";
} // namespace

void write_pair_gluon_spinas(const model& sm,const std::filesystem::path& output) {
    const auto dir=output/"formulas";
    std::filesystem::create_directories(dir);
    auto index=linked::file(output/"helicities.tsv");
    index<<"beam\tquark\th1\th2\th3\th4\tfile_prefix\n";
    for (const auto& f:sm.particles()) if (f.spin2==1 && f.color==1)
        for (const auto& q:sm.particles()) if (q.spin2==1 && q.color==3)
            for (unsigned i=0;i<16;++i) {
                if (f.mass=="0" && i/4!=1) continue;
                spin h;
                std::string key=f.name+"."+q.name+".";
                for (unsigned j=0;j<4;++j) {
                    h[j]=i&(8>>j)?1:-1;
                    key+=h[j]>0?'p':'m';
                }
                const auto x=sew_pair_gluon(sm,f.name,q.name,h);
                linked::formula(dir,key+".born",x.born);
                linked::formula(dir,key+".loop",x.loop);
                index<<f.name<<'\t'<<q.name;
                for (auto sign:h) index<<'\t'<<sign;
                index<<'\t'<<key<<'\n';
            }
    linked::project(output,"pair_gluon",client,example);
}
} // namespace hepcat::sm_loop
