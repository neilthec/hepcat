#include "sm_four_fermion.hpp"
#include "loop_sewing.hpp"
#include "loop_integral.hpp"
#include "sm_symbolic_inputs.hpp"

#include <algorithm>
#include <stdexcept>

namespace hepcat::sm_loop {
namespace {
void check(bool ok,const char* why) {
    if (!ok) throw std::invalid_argument(why);
}

// Cyclic shifts 0, p, p-q, -P. In the crossed product reverse the
// second line first. s and d separate opposite links. The external
// legs are null, as is the first internal fermion. b is the other
// fermion's squared mass. It can differ even with light external legs.
struct box {
    Algebra& a;
    Id s,d,u,v,b;
    Id zero=a.integer(0),one=a.integer(1),half=a.exact(mpq_class(1,2));
    Id plus(std::initializer_list<Id> x) {return a.add(x);}
    Id times(std::initializer_list<Id> x) {return a.mul(x);}
    Id neg(Id x) {return times({a.integer(-1),x});}
    Id inv(Id x) {return a.pow(x,-1);}
    Id twice(Id x) {return times({a.integer(2),x});}
    Id sub(Id x,Id y) {return plus({x,neg(y)});}
    Id B(Id z,Id x,Id y) {return a.call("LoopB0",{z,x,y});}
    Id A(Id x) {return a.call("LoopTadpole",{x});}
    Id C(Id z,Id x,Id y,Id w) {return a.call("LoopC0",{zero,z,zero,x,y,w});}

    // One longitudinal dyad at either vector cancels both adjacent
    // determinants. Two leave the transverse second moment of k.
    // For a massive partner the unpinched remainder is proportional
    // to b. Contract it orthogonally to P and Q before integration.
    Id longitudinal() {
        if (u==zero && v==zero) return zero;
        const auto z=B(s,u,v);
        const auto metric=a.call("LoopB00",{s,u,v});
        auto single=z,both=metric;
        if (b!=zero) {
            const auto c=C(s,b,u,v);
            const auto moment=plus({A(b),neg(times({half,plus({A(u),A(v)})})),
                times({sub(b,times({half,plus({u,v,s})})),z}),
                times({sub(u,b),B(zero,u,b)}),times({sub(v,b),B(zero,v,b)}),
                times({sub(u,b),sub(v,b),c})});
            single=plus({z,times({b,c})});
            const auto transverse=times({inv(sub(a.atom("D"),a.integer(2))),
                                          plus({single,times({inv(s),moment})})});
            both=plus({metric,times({b,transverse})});
        }
        if (u==zero || v==zero) return times({inv(plus({u,v})),single});
        return times({inv(u),inv(v),sub(times({plus({u,v}),single}),both)});
    }

    // Coefficients of (1,D0,D1,D2,D3). Dot products are affine in
    // the inverse denominators. Their products require at most two
    // cancellations in the metric part of the spin sum.
    using row=std::array<Id,5>;
    row diff(row x,const row& y) {
        for (int i=0;i<5;++i) x[i]=sub(x[i],y[i]);
        return x;
    }
    row scale(Id c,row x) {
        for (auto& entry:x) entry=times({c,entry});
        return x;
    }
    Id metric(bool equal) {
        const auto d0=a.call("LoopD0",{zero,zero,zero,zero,s,d,u,zero,v,b});
        const std::array<Id,4> masses{u,zero,v,b};
        // 4 (p-k,P+k) from the two antisymmetric spinor pairs.
        if (equal) return twice(plus({times({sub(d,b),d0}),neg(C(s,b,u,v)),neg(C(s,zero,u,v))}));
        const std::array<Id,4> gap{s,d,s,d};
        std::array<row,5> moment{};
        moment[0][0]=d0;
        for (int i=0;i<4;++i) {
            const int j=i^2,l=i^1,r=l^2;
            moment[0][1+i]=moment[1+i][0]=C(gap[l],masses[j],masses[l],masses[r]);
            for (int k=i+1;k<4;++k) {
                const int h=k==j?l:j,t=k==r?l:r;
                moment[1+i][1+k]=moment[1+k][1+i]=B(k==j?gap[l]:zero,masses[h],masses[t]);
            }
        }
        // If the same denominator occurs twice, the remaining
        // triangle has a linear numerator. Project it along the
        // two remaining null differences. Its perpendicular part
        // integrates to zero.
        for (int i=0;i<4;++i) {
            const int j=i^2,l=i^1,r=l^2;
            const auto& f=moment[1+i];
            const auto t=plus({twice(f[j+1]),neg(f[l+1]),neg(f[r+1]),
                    times({plus({twice(masses[j]),neg(masses[l]),neg(masses[r])}),f[0]})});
            moment[i+1][i+1]=plus({f[j+1],times({plus({masses[j],gap[i],neg(masses[i])}),f[0]}),
                                     times({gap[i],inv(gap[l]),t})});
        }
        auto contract=[&](const row& x,const row& y) {
            std::vector<Id> terms;
            for (int i=0;i<5;++i) for (int j=0;j<5;++j)
                if (x[i]!=zero && y[j]!=zero)
                    terms.push_back(times({x[i],y[j],moment[i][j]}));
            return a.add(terms);
        };

        // k = alpha p + beta P + gamma (p-q) + k_perp.
        // x,y,z denote twice its three scalar products. The mixed
        // chiral product contracts to 2d(1-alpha)(1+beta) in this
        // plane. Its trace is 4, fixing the perpendicular piece.
        const row x{u,one,neg(one),zero,zero},y{sub(b,u),neg(one),zero,zero,one},
                  z{plus({s,u,neg(v)}),one,zero,neg(one),zero},unit{one,zero,zero,zero,zero};
        const auto w=plus({s,d}),scale0=times({half,inv(w)});
        const auto gamma=scale(scale0,diff(diff(x,y),scale(neg(times({d,inv(s)})),z)));
        const auto alpha=scale(inv(d),diff(y,scale(neg(s),gamma)));
        const auto beta=scale(inv(d),diff(x,scale(s,gamma)));
        const auto radial=plus({times({u,d0}),moment[0][1],
                    neg(times({half,plus({contract(x,alpha),contract(y,beta),contract(z,gamma)})}))});
        return twice(sub(times({d,contract(diff(unit,alpha),diff(unit,scale(neg(one),beta)))}),
                         times({s,inv(w),radial})));
    }
    Id coefficient(bool crossed,bool right) {
        const auto value=plus({metric(crossed==right),longitudinal()});
        return crossed?neg(value):value;
    }
};

struct sum {
    Id tree,ends,middle,cycles,dbl,single,finite;
};
struct products {
    Algebra ar;
    symbolic::inputs inputs;
    Id zero,s,t,u;
    std::array<sum,6> rows;
    const model_particle &f,&g,&out1,&out2;
    std::vector<std::string> light;
    unsigned count=0;

    products(const model& sm,const model_particle& first,const model_particle& second,
             const model_particle& q,const model_particle& Q)
        :ar(&sm.algebra()),inputs(sm,ar),zero(ar.integer(0)),s(ar.atom("LoopS")),
         t(ar.atom("LoopT")),u(ar.mul({ar.integer(-1),ar.add({s,t})})),f(first),g(second),out1(q),out2(Q),
         light{first.name,second.name,q.name,Q.name} {
        rows.fill({zero,zero,zero,zero,zero,zero,zero});
    }

    Id import(const amp_expression& e,bool partner=false,bool exchange=false,bool charged=false) {
        auto root=validation_detail::import_expression(ar,e);
        if (!exchange && !partner && !charged) return root;
        std::map<Id,Id> memo;
        auto bind=[&](auto& self,Id id)->Id {
            if (memo.count(id)) return memo.at(id);
            auto n=ar.node(id);
            if (exchange && id==s) return t;
            if (exchange && n.head=="LoopTimelikeLog") return ar.atom("LoopCrossedLog");
            if (charged && (n.head=="DeltaLeft" || n.head=="DeltaPartnerLeft"))
                return ar.atom(std::string(partner?"Second":"First")+n.head);
            if (partner && (n.head=="DeltaLeft" || n.head=="DeltaRight"))
                return ar.atom("DeltaPartner"+n.head.substr(5));
            if (n.args.empty() || n.head=="ModelParameter") return id;
            for (auto& x:n.args) x=self(self,x);
            return memo[id]=ar.call(n.head,n.args);
        };
        return bind(bind,root);
    }

    // Antisymmetry under exchange of the antifermions cancels the
    // sign from interchanging the two spinors in the same bracket.
    // Opposite chiralities in the second pairing have distinct spins.
    sum& channel(int i,int j,bool exchange) {
        return rows[exchange && i!=j?4+i:2*i+j];
    }
    void add(Id& x,Id y) {x=ar.add({x,y});}
    Id propagation(Id x,Id mass) {
        return ar.pow(ar.add({x,ar.mul({ar.integer(-1),ar.pow(mass,2)})}),-1);
    }
    void neutral(const model& sm,bool exchange) {
        const auto k=exchange?t:s;
        const std::array<Id,2> denominators{ar.pow(k,-1),propagation(k,inputs.mass("Z"))};
        std::array<std::array<Id,2>,2> first,second;
        for (int z=0;z<2;++z) {
            const auto label=z?"Z":"A.+";
            const auto a=sew_neutral_exchange(sm,f.name,label);
            const auto b=sew_neutral_exchange(sm,g.name,label);
            const auto den=denominators[z];
            for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
                auto& row=channel(i,j,exchange);
                const auto& l=i?a.right:a.left;
                const auto& r=j?b.right:b.left;
                const Id x=first[z][i]=import(l.tree),y=second[z][j]=import(r.tree);
                auto pair=[&](auto item) {
                    return ar.mul({den,ar.add({ar.mul({x,import(r.*item,true,exchange)}),
                                              ar.mul({y,import(l.*item,false,exchange)})})});
                };
                add(row.tree,ar.mul({x,y,den}));
                add(row.ends,pair(&neutral_end::vertex));
                add(row.ends,pair(&neutral_end::counterterm));
                add(row.dbl,pair(&neutral_end::photon_double));
                add(row.single,pair(&neutral_end::photon_single));
                add(row.finite,pair(&neutral_end::photon_finite));
            }
        }
        for (int i=0;i<2;++i) for (int j=0;j<2;++j)
            for (int l=0;l<2;++l) for (int r=0;r<2;++r) {
                auto& row=channel(i,j,exchange);
                const auto self=ar.call(l==r?(l?"LoopRenZZ":"LoopRenAA"):"LoopRenAZ",{k});
                add(row.middle,ar.mul({ar.integer(-1),first[l][i],second[r][j],
                                       denominators[l],denominators[r],self}));
            }
    }

    void charged(const model& sm,const std::string& boson,bool crossed) {
        const auto a=sew_charged_exchange(sm,f.name,(crossed?out2:out1).name,boson);
        const auto& vector=sm.particle(boson);
        const auto b=sew_charged_exchange(sm,g.name,(crossed?out1:out2).name,
                                        vector.antiname==boson?vector.name:vector.antiname);
        const auto k=crossed?t:s;
        const auto h=import(a.tree),j=import(b.tree),den=propagation(k,inputs.mass(boson));
        auto end=[&](const auto& current,bool other){
            return ar.add({import(current.vertex,other,crossed,true),
                           import(current.counterterm,other,crossed,true)});
        };
        auto& row=rows[0];
        add(row.tree,ar.mul({h,j,den}));
        add(row.ends,ar.mul({ar.add({ar.mul({end(a,false),j}),ar.mul({end(b,true),h})}),den}));
        add(row.middle,ar.mul({ar.integer(-1),h,j,den,den,ar.call("LoopRenWW",{k})}));
    }

    void sew(const model& sm) {
        loop_sewing::planner plan(sm);
        loop_sewing::options opt;
        opt.proper_only=true;
        const auto prefactor=ar.mul({ar.exact(mpq_class(1,16)),ar.pow(ar.atom("Pi"),-2)});
        const auto anti=[&](const std::string& x)->const std::string& {return plan.conjugate(x);};
        plan.for_each_configuration({f.name,out1.antiname,g.name,out2.antiname},[&](const auto& config) {
            const auto& c=config.loop.corners;
            check(c.size()==4 && !config.loop.closed_fermion,"Expected four open fermion ends");
            // Orient the cycle along the first fermion link.
            const int step=sm.particle(c[0].next).spin2==1?1:3;
            auto link=[&](unsigned i) {
                return step==1?c[i].next:anti(c[3-i].next);
            };
            const bool exchange=c[step].leaves==8,crossed=c[2].leaves==4;
            check(c[step].leaves==2 || exchange,"Unexpected fermion pairing");
            const auto& q=exchange?out2:out1;
            const auto& Q=exchange?out1:out2;
            const auto& x=sm.particle(link(0));
            const auto& y=sm.particle(link(2));
            const auto k=link(3),l=link(1);
            const auto& v0=sm.particle(k);
            const auto& v2=sm.particle(l);
            if (!v0.spin2 || !v2.spin2) return true; // zero external Yukawa
            check(v0.spin2==2 && v2.spin2==2 && v0.color==1 && v2.color==1,
                  "Only electroweak open lines are supported");
            auto weights=[&](const model_particle& a,const model_particle& r,const std::string& w){
                auto z=inputs.coupling(a,r,w);
                return std::array<Id,2>{z.first,z.second};
            };
            if (std::find(light.begin(),light.end(),x.name)==light.end()) light.push_back(x.name);
            const auto a=weights(f,x,k),b=weights(q,x,l);
            const auto d=weights(g,y,crossed?l:anti(k)),e=weights(Q,y,crossed?k:anti(l));
            auto square=[&](const model_particle& particle){return ar.pow(inputs.mass(particle.name),2);};
            const auto inv=exchange?t:s,other=crossed?(exchange?s:t):u;
            box product{ar,inv,other,square(v0),square(v2),
                        y.name==g.name || y.name==Q.name?zero:square(y)};
            for (int i=0;i<2;++i) for (int j=0;j<2;++j) {
                const Id weight=ar.mul({a[i],b[i],d[j],e[j],prefactor});
                if (weight!=zero) add(channel(i,j,exchange).cycles,
                                      ar.mul({weight,product.coefficient(crossed,i!=j)}));
            }
            ++count;
            return true;
        },opt);
    }
    four_fermion_end finish(unsigned i) {
        auto expr=[&](Id id){return amp_expression(ar,id,{"0","0","0","0"});};
        auto bracket=[&](bool angle,int left,int right) {
            auto spin=[&](int leg) {
                return ar.call("Spinor",{ar.atom("\"Helicity\""),
                     ar.atom(angle?"\"Angle\"":"\"Square\""),ar.integer(leg)});
            };
            return ar.call("SpinorChain",{spin(left),spin(right)});
        };
        // Reversing a chiral end swaps the two spinors on that line.
        // The last two channels exchange the outgoing fermions.
        const auto& x=rows.at(i);
        const bool crossed=i>=4,flip1=i==2 || i==3 || i==5,flip2=i==1 || i==3 || i==4;
        const int q=crossed?3:2,Q=crossed?2:3;
        const auto product=ar.mul({ar.integer(crossed?-2:2),bracket(true,flip1?1:q,flip2?4:Q),
                                   bracket(false,flip1?q:1,flip2?Q:4)});
        return {expr(product),expr(x.tree),expr(x.ends),expr(x.middle),expr(x.cycles),
                expr(x.dbl),expr(x.single),expr(x.finite)};
    }
};
} // namespace

// Leg order follows the physical annihilation labels. Within each row
// the same bracket phase multiplies the Born and loop coefficients.
amp_expression four_fermion_end::tree_amplitude() const {
    Algebra ar;
    auto get=[&](const amp_expression& x){return validation_detail::import_expression(ar,x);};
    return amp_expression(ar,ar.mul({get(spinor),get(tree)}),{"0","0","0","0"});
}
amp_expression four_fermion_end::loop_amplitude() const {
    Algebra ar;
    auto get=[&](const amp_expression& x){return validation_detail::import_expression(ar,x);};
    const auto eps=ar.atom("LoopEpsilon");
    const auto c=ar.add({get(vertices),get(exchange),get(boxes),get(photon_finite),
        ar.mul({get(photon_single),ar.pow(eps,-1)}),ar.mul({get(photon_double),ar.pow(eps,-2)})});
    return amp_expression(ar,ar.mul({get(spinor),c}),{"0","0","0","0"});
}

four_fermion_result::end four_fermion_result::helicity(std::array<int,4> h,bool scattering) const {
    for (int j:h) check(j==1 || j==-1,"Fermion helicities must be +1 or -1");
    // Annihilation is p,-q -> Q,-P. Scatter p,P -> q,Q by
    // crossing both conjugate legs and reversing their helicities.
    if (scattering) h={h[0],-h[2],h[3],-h[1]};
    if (h[0]==-h[1] && h[2]==-h[3])
        return channels[(h[0]>0?2:0)+(h[2]>0?1:0)];
    if (h[0]==h[1] && h[0]==h[2] && h[0]==h[3]) return channels[h[0]<0?4:5];
    return {};
}

four_fermion_formula sew_four_fermion(const model& sm,const std::string& first,const std::string& second) {
    return sew_four_fermion(sm,{first,first,second,second});
}

four_fermion_formula sew_four_fermion(const model& sm,const std::array<std::string,4>& names) {
    const auto& f=sm.particle(names[0]);
    const auto& q=sm.particle(names[1]);
    const auto& Q=sm.particle(names[2]);
    const auto& g=sm.particle(names[3]);
    for (const auto& name:names) {
        const auto& field=sm.particle(name);
        check(field.name==name && field.spin2==1,"Supply the four fermion fields without conjugation");
    }
    check(f.color==1 && q.color==1 && g.color==Q.color,
          "Supply a lepton pair first and a lepton or quark pair second");
    products p(sm,f,g,q,Q);
    const bool neutral=f.name==q.name && g.name==Q.name;
    bool crossed_charged=false;
    if (neutral) p.neutral(sm,false);
    if (f.name==Q.name && g.name==q.name) {
        check(neutral,"Order the flavor diagonal exchange first");
        p.neutral(sm,true);
    } else {
        const auto& target=neutral?Q:q;
        bool found=false;
        for (const auto& row:sm.vertices())
            if (row.legs.size()==3 && row.legs[0]==f.name && row.legs[1]==target.antiname &&
                (row.legs[2]=="W-" || row.legs[2]=="W+")) {
                p.charged(sm,row.legs[2],neutral);
                crossed_charged=neutral;
                found=true;
                break;
            }
        check(neutral || found,"Missing charged pairing");
    }
    p.sew(sm);
    check(p.count>0,"Missing four-end products");
    return {f.name,g.name,q.name,Q.name,p.light,{p.finish(0),p.finish(1),p.finish(2),
                          p.finish(3),p.finish(4),p.finish(5)},p.count,crossed_charged};
}
// After integrating the direction of the entire final state, its spin
// sum is isotropic in the parent rest frame. Divide the radiative product
// by the two-body spin average at the same transfer. This requires that
// neither incoming end radiates and there is only neutral s exchange.
four_fermion_radiation sew_final_photon(const four_fermion_formula& f,const model& sm) {
    check(f.first==f.first_out && f.second==f.second_out && f.first!=f.second,
          "Final radiation requires a distinct neutral pairing");
    for (const auto& row:sm.vertices())
        if (row.legs.size()==3 && row.legs[0]==f.first) {
            check(row.legs[2]!="A.+","Charged beams require initial radiation");
            check(row.legs[1]!=sm.particle(f.second).antiname || (row.legs[2]!="W+" && row.legs[2]!="W-"),
                  "Charged exchange also radiates");
        }
    Algebra ar(&sm.algebra());
    symbolic::inputs inputs(sm,ar);
    const auto& g=sm.particle(f.second);
    const auto [l,r]=inputs.coupling(g,g,"Z");
    const auto s=ar.atom("LoopS");
    const auto colors=std::abs(g.color);
    const auto norm=ar.mul({s,ar.exact(mpq_class(2*colors,3)),ar.add({ar.pow(l,2),ar.pow(r,2)})});
    const auto real=sew_radiative_current(sm,g.name,g.name,"Z");
    std::vector<Id> squares;
    for (const auto& row:f.channels)
        squares.push_back(ar.pow(validation_detail::import_expression(ar,row.tree),2));
    const auto born=ar.mul({s,ar.exact(mpq_class(colors,12)),ar.pow(ar.atom("Pi"),-1),ar.add(squares)});
    const std::vector<std::string> masses(4,"0");
    auto rate=[&](const amp_expression& x){
        return amp_expression(ar,ar.mul({born,ar.pow(norm,-1),validation_detail::import_expression(ar,x)}),masses);
    };
    return {amp_expression(ar,born,masses),rate(real.double_pole),rate(real.single_pole),rate(real.finite)};
}

four_fermion_rate integrate_four_fermion(const four_fermion_formula& f,const model& sm,
                                        long double s,ew_inputs in,unsigned order) {
    check(s>0 && order>=4,"Positive invariant and at least four quadrature nodes required");
    const auto real=sew_final_photon(f,sm);
    const auto pi=std::acos(-1.L);
    Algebra ar;
    validation::parameters values;
    for (const auto& [name,x]:symbolic::bindings(sm,in)) values[name]=x;
    values["LoopS"]=s;
    values["mu2"]=in.scale*in.scale;
    values["Pi"]=pi;
    auto scalar=[&](const amp_expression& x) {
        return validation::evaluate_scalar(ar,validation_detail::import_expression(ar,x),values).real();
    };
    four_fermion_rate out{};
    out.born=scalar(real.born);
    out.real={scalar(real.double_pole),scalar(real.single_pole),scalar(real.finite)};
    long double born=0;
    for (const auto& [u,w]:loop_sewing::integral::unit_rule(order)) {
        // cos(theta) is sampled symmetrically, with logarithmic
        // endpoints resolved by the angular Jacobian.
        const auto z=std::sin(pi*u/2);
        const auto result=evaluate_four_fermion(f,sm,s,-s*z*z,in);
        const auto weight=w*std::sin(pi*u)/(32*s);
        born+=weight*result.born;
        out.virt.double_pole+=weight*result.double_pole;
        out.virt.single_pole+=weight*result.single_pole;
        out.virt.finite+=weight*result.finite;
    }
    out.born_error=std::abs(born-out.born);
    out.inclusive=out.born+out.virt.finite+out.real.finite;
    return out;
}

} // namespace hepcat::sm_loop
