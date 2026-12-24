#include <algorithm>
#include "sm_neutrino_boson.hpp"
#include "sm_neutrino_boson_links.hpp"
#include "sm_gluon_cut.hpp"
#include "sm_tensor_event.hpp"

namespace hepcat::sm_loop {
struct neutrino_boson::data {
    const model& sm;
    ew_inputs in;
    std::string pair;
    neutrino_channel channel;
    std::map<std::pair<char,char>,neutrino_boson_expression> waves;
    data(const model& m,const std::string& key,const std::string& field,ew_inputs params,neutrino_channel mode)
      :sm(m),in(params),pair(key),channel(mode) {
        auto ordered=key;
        if (mode!=neutrino_channel::pair) std::sort(ordered.begin(),ordered.end());
        neutrino_detail::check(sm,ordered,field);
        for (char x:neutrino_detail::polarizations(pair[0])) for (char y:neutrino_detail::polarizations(pair[1]))
            waves.emplace(std::make_pair(x,y),sew_neutrino_boson(sm,pair,field,x,y,mode));
    }
};

neutrino_boson::neutrino_boson(const model& sm,const std::string& pair,
        const std::string& field,ew_inputs in,neutrino_channel mode):p(std::make_shared<data>(sm,pair,field,in,mode)) {}

neutrino_boson_result neutrino_boson::evaluate(long double s,long double z) const {
    return evaluate(s,z,p->in.scale);
}

neutrino_boson_result neutrino_boson::evaluate(long double s,long double z,long double scale) const {
    auto in=p->in;
    if (!(scale>0 && std::isfinite(scale))) throw std::invalid_argument("Expected a positive scale");
    in.scale=scale;
    auto mass=[&](char x){return x=='h'?in.mh:x=='Z'?in.mz:0.L;};
    const auto threshold=p->channel==neutrino_channel::pair?mass(p->pair[0])+mass(p->pair[1]):
        std::max(mass(p->pair[0]),mass(p->pair[1]));
    if (!(std::abs(z)<1 && s>threshold*threshold && std::isfinite(s)))
        throw std::invalid_argument("Expected interior kinematics above threshold");
    const electroweak ew(p->sm,in);
    const auto c=ew.on_shell();
    std::map<std::string,ew_term> shifts{{"DeltaWeak",c.weak},{"DeltaCosine",c.cosine},
        {"DeltaV",c.vev},{"DeltaMZ2",c.mz2},{"DeltaZA",c.za},{"DeltaZZ",c.zz},{"DeltaZh",c.hh}};
    moment_detail::tensor_event event(p->sm,in,s,z,model_alpha_s(p->sm));
    neutrino_boson_result result;
    result.channel=p->channel;
    for (const auto& [key,w]:p->waves) {
        auto v=event.evaluate(w.loop,shifts);
        v.tree=event.evaluate(w.tree).finite;
        result.linear.emplace(key,v);
    }
    return result;
}

ct_value neutrino_boson_result::helicity(int h1,int h2,int h3,int h4) const {
    if (channel!=neutrino_channel::pair)
        throw std::logic_error("Use linear polarizations in the crossed frame");
    using C=ct_value::number;
    if (std::abs(h3)!=1 || std::abs(h4)!=1) throw std::invalid_argument("Invalid neutrino helicity");
    auto pol=[](char x,int h,int dir)->C {
        if (x=='h' || x=='L') return h==0?1:0;
        if (std::abs(h)!=2) return {};
        return (x=='x'?C(-h/2):C(0,-dir))/std::sqrt(2.L);
    };
    bool valid=false;
    ct_value out;
    for (auto& [key,v]:linear) {
        auto w=pol(key.first,h1,1)*pol(key.second,h2,-1);
        if (w==C{}) continue;
        valid=true;
        out=out+w*v;
    }
    if (!valid) throw std::invalid_argument("Invalid incident boson helicity");
    return h3==-1 && h4==1?out:ct_value{};
}
} // namespace hepcat::sm_loop
