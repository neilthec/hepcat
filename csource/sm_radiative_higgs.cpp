#include "sm_radiative_higgs.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_symbolic_inputs.hpp"
#include "higgs_vector.hpp"
#include "higgs_triangle.hpp"
#include "higgs_zgamma_moments.hpp"

namespace hepcat::sm_loop {
using R=long double;

higgs_inputs model_higgs_inputs(const model& sm) {
    const auto p=model_ew_inputs(sm);
    const R cw=p.mw/p.mz;
    const auto& m=p.masses;
    return {p.mh,p.mw,p.mz,2*p.mw*std::sqrt((1-cw)*(1+cw)/(4*std::acos(-1.L)*p.alpha)),
            p.alpha,model_alpha_s(sm),m[0],m[1],m[2],m[3],m[4],m[5],m[6],m[7],m[8]};
}

struct radiative_higgs::data {
    struct term {
        std::string name;
        Id s,z,weight,c0,cxy;
    };
    Algebra a;
    std::vector<term> terms;
    bool gg,za;
    std::vector<std::string> masses;
    validation::parameters values;
    Id total,plus,minus,zero;
    higgs_inputs inputs;
    data(const model& sm,const std::string& key)
        :gg(key=="gg"),za(key=="za"),
         masses{sm.particle("h").mass,za?sm.particle("Z").mass:"0","0"},
         inputs(model_higgs_inputs(sm)) {
        const auto cycle=sew_higgs_cycles(sm,key);
        const symbolic::inputs d(sm,a);
        const auto half=a.exact(mpq_class(1,2)),one=a.integer(1);
        zero=a.integer(0);
        const auto x=a.call("LoopX",{one}),y=a.call("LoopX",{a.integer(2)});
        const auto xy=a.mul({x,y});
        std::vector<Id> sum;
        auto add=[&](const std::string& f,Id mass,Id weight,bool vector) {
            const auto s=a.mul({a.pow(d.mass("h"),2),a.pow(mass,-2)});
            const auto z=za?a.mul({a.pow(d.mass("Z"),2),a.pow(mass,-2)}):zero;
            const auto t=a.mul({half,a.add({s,a.mul({a.integer(-1),z})})});
            // The two orientations of a scalar Yukawa insertion cancel
            // the axial part. With x=(1-y)u the remaining term proportional
            // to y(1-2y) integrates to zero under y -> 1-y.
            const auto [c0,cxy]=vector ? vector_density(sm,a,za,t,z)
                                       : std::make_pair(a.integer(-4),a.integer(16));
            weight=normalize_parameter_powers(a,weight);
            terms.push_back({f,s,z,weight,c0,cxy});
            const auto delta=a.add({one,a.mul({a.integer(-2),t,xy}),
                a.mul({z,y,a.add({y,a.integer(-1)})})});
            const auto density=a.mul({a.add({c0,a.mul({cxy,xy})}),a.pow(delta,-1)});
            sum.push_back(a.mul({weight,a.call("LoopSimplex",{a.integer(3),density})}));
        };
        for (const auto& name:cycle.fermions) {
            const auto& f=sm.particle(name);
            const auto [g,g2]=d.coupling(f,f,gg?"G.+":"A.+");
            const auto [l,r]=d.coupling(f,f,za?"Z":gg?"G.+":"A.+");
            const auto [u,v]=d.coupling(f,f,"h");
            if (g!=g2 || u!=v || (gg && f.color!=3))
                throw std::invalid_argument("Expected vector radiation and a scalar Yukawa coupling");
            add(name,d.mass(name),a.mul({gg?half:a.integer(f.color),g,half,a.add({l,r}),
                                         u,a.pow(d.mass(name),-1)}),false);
        }
        if (cycle.vector) {
            const auto m=d.mass("W+");
            add("W",m,a.mul({half,d.vector_higgs("W+"),a.pow(m,-2),
                d.vector_triplet("A.+"),d.vector_triplet(za?"Z":"A.+")}),true);
        }
        total=a.mul({a.exact(mpq_class(1,16)),a.pow(a.atom("Pi"),-2),a.add(sum)});
        auto bracket=[&](const std::string& type) {
            auto end=[&](int i) {
                return a.call("Spinor",{a.atom(i==2 && za?"\"Spin\"":"\"Helicity\""),
                                         a.atom("\""+type+"\""),a.integer(i)});
            };
            return a.mul({total,a.pow(a.call("SpinorChain",{end(2),end(3)}),2)});
        };
        plus=bracket("Angle");
        minus=bracket("Square");
        for (const auto& [k,v]:symbolic::bindings(sm,model_ew_inputs(sm),inputs.alpha_s))
            values.emplace(k,v);
    }
    R scalar(Id n) const {
        const auto z=validation::evaluate_scalar(a,n,values);
        if (z.imag()!=0) throw std::runtime_error("Complex radiative coupling");
        return z.real();
    }
};

radiative_higgs::radiative_higgs(const model& sm,const std::string& channel)
    :d(std::make_shared<data>(sm,channel)) {}
amp_expression radiative_higgs::coefficient() const {return {d->a,d->total,d->masses};}
amp_expression radiative_higgs::amplitude(int i,int j) const {
    if ((i!=-2 && i!=2 && !(d->za && i==0)) || (j!=-2 && j!=2))
        throw std::invalid_argument("Use physical doubled helicities");
    return {d->a,i!=j ? d->zero : i>0 ? d->plus : d->minus,d->masses};
}
decay_result radiative_higgs::evaluate(unsigned order) const {
    decay_result out;
    const auto& p=d->inputs;
    const R pi=std::acos(-1.L),alpha=d->gg?p.alpha_s:p.alpha;
    for (const auto& k:d->terms) {
        const R s=d->scalar(k.s),z=d->scalar(k.z);
        auto moments=[&](const auto& j){return d->scalar(k.c0)*j.one+d->scalar(k.cxy)*j.xy;};
        const auto loop=d->za ? moments(integrate_zgamma(s,z,order))
                              : moments(integrate_triangle(s,order));
        const auto term=loop*(d->scalar(k.weight)*p.vev/(4*pi*alpha));
        out.terms.emplace_back(k.name,term);
        out.form_factor+=term;
    }
    const R k2=d->za?(p.mh-p.mz)*(p.mh+p.mz):p.mh*p.mh;
    out.equal_helicity=out.form_factor*(alpha*k2/(4*pi*p.vev));
    out.squared=(d->gg?16:2)*std::norm(out.equal_helicity);
    out.width=k2*out.squared/((d->za?16:32)*pi*p.mh*p.mh*p.mh);
    if (!(out.width>=0 && std::isfinite(out.width)))
        throw std::runtime_error("Invalid loop-induced width");
    return out;
}
} // namespace hepcat::sm_loop
