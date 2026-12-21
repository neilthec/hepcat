// An ordered color trace. Each end is a single on-shell dyad, the
// transverse sum of two, or the local closure of a neighboring pair.
// A trace in the adjoint representation and a trace in the fundamental
// representation use the same set of cuts.
struct gluon_end {
    ends current;
    scalar invariant;
    const ends *left=nullptr,*right=nullptr;
    bool joined() const {return left!=nullptr;}
};

gluon_end gluon_join(const ends& x,const ends& y,scalar s) {
    const auto& a=x.polarization;
    const auto& b=y.polarization;
    auto v=blend(x.p,inner(a,b),y.p,-inner(a,b));
    v=blend(v,1,blend(a,-2*inner(b,x.p),b,2*inner(a,y.p)),1);
    return {{"G.+",blend(x.p,1,y.p,1),blend(v,-1/s,{},0)},s,&x,&y};
}

// The two possible attachments of a polarization have opposite signs.
// Their difference acts on one undotted and one dotted spinor together.
// Keep exactly D-2 transported spin states in the identity part.
// On a dyad U the spin action is twice p (e.U) - e (p.U).
// Its trace is zero. The extra scalar coefficient of the identity
// is (D-2)-4, since the first four columns already acted on four entries.
poly gluon_transport(const std::vector<gluon_end>& path) {
    using word=transfer::word;
    poly trace;
    for (unsigned j=0;j<=4;++j) {
        word u;
        u.x[j]=poly(1);
        auto l=word::moving({});
        for (auto& v:path) {
            const word p(v.current.p),e(v.current.polarization);
            auto next=l+p;
            auto orbital=transfer::dot(l+next,e);
            auto spin=[&](const word& x,const word& y) {
                return transfer::dot(y,u)*x-transfer::dot(x,u)*y;
            };
            word rotation=spin(p,e);
            if (v.joined()) {
                const word x(v.left->polarization),y(v.right->polarization);
                orbital-=transfer::dot(x,y);
                rotation=rotation+spin(x,y);
            }
            u=orbital*u+poly(2)*rotation;
            l=next;
        }
        if (j==4) trace+=(poly(-2)-scalar(2)*poly::variable(5))*u.x[j];
        else trace+=u.x[j];
    }
    return trace;
}
struct ordered_gluons {scalar born,adjoint,quarks,local;};

std::vector<std::string> colored_fermions(const model& sm) {
    std::vector<std::string> names;
    for (const auto& f:sm.particles()) if (f.spin2==1 && f.color==3) {
        if (f.mass=="0") throw std::invalid_argument("A massless quark needs its own collinear subtraction");
        names.push_back(f.name);
    }
    return names;
}

void add_gluon_path(ordered_gluons& out,symbolic_input& d,const std::vector<gluon_end>& path,
                    scalar g,const std::vector<std::string>& flavors,bool contact_only=false,
                    std::array<scalar,2> crossed={}) {
    auto& a=*arena;
    const auto pi=scalar::get(a.atom("Pi"));
    const auto unit=1/(16*pi*pi);
    const auto n=path.size();
    symmetric_product moment{a,{},{},{}};
    mat q{};
    auto before=transfer::word::moving({});
    std::vector<transfer::position> arrows;
    for (unsigned i=0;i<n;++i) {
        const auto& v=path[i];
        if (i+1==n) q={};
        else {
            q=blend(q,1,v.current.p,1);
            moment.shifts.push_back({q[0].id,q[1].id,q[2].id,q[3].id});
        }
        const auto after=transfer::word::moving(q);
        arrows.push_back({"","",before,after,{&v.current}});
        before=after;
        if (n>2 || !i) moment.args.push_back(v.invariant.id);
    }
    if (n==4) for (const auto& r:crossed) moment.args.push_back(r.id);
    auto integrate=[&](scalar m,const poly& p) {
        moment.cache.clear();
        moment.args.insert(moment.args.end(),n,(m*m).id);
        const auto r=scalar::get(moment.reduce(p));
        moment.args.resize(moment.args.size()-n);
        return r;
    };
    scalar weight=unit;
    for (const auto& v:path) weight*=v.joined()?g*g:g;
    out.adjoint+=weight*integrate(0,gluon_transport(path));
    if (contact_only) return;
    for (const auto& field:flavors) {
        for (auto& arrow:arrows) arrow.in=arrow.out=field;
        auto part=integrate(d.mass(field),transfer::matter(d,arrows,true));
        for (auto& v:path) if (v.joined()) part*=g;
        out.quarks+=-unit*part;
    }
}

ordered_gluons gluon_primitive(symbolic_input& d,const fusion_kinematics& k,
                              const std::array<unsigned,4>& order,scalar g) {
    auto& a=*arena;
    auto square=[&](unsigned i) {
        const auto mask=(1u<<order[i])|(1u<<order[(i+1)%4]);
        return mask==3 || mask==12?k.s:mask==5 || mask==10?k.t:k.u;
    };
    std::array<gluon_end,4> pair;
    auto leg=[&](unsigned j)->const ends& {return k.legs.at(order[j%4]);};
    for (unsigned i=0;i<4;++i) pair[i]=gluon_join(leg(i),leg(i+1),square(i));
    auto dot=[&](unsigned i,unsigned j){return inner(leg(i).polarization,leg(j).polarization);};
    auto channel=[&](unsigned j) {
        return square(j)*inner(pair[j].current.polarization,pair[j+2].current.polarization);
    };
    ordered_gluons out{};
    out.born=2*g*g*(channel(0)+channel(1)+2*dot(0,2)*dot(1,3)-dot(0,1)*dot(2,3)-dot(0,3)*dot(1,2));
    const auto pi=scalar::get(a.atom("Pi"));
    const auto unit=1/(16*pi*pi);
    const auto flavors=colored_fermions(d.sm);
    // A bit marks a consecutive pair. Disjoint pairs have a unique
    // cyclic cut, so simultaneous joins occur only once.
    for (unsigned mask=0;mask<16;++mask) {
        if (mask & ((mask<<1)|(mask>>3))) continue;
        std::vector<gluon_end> path;
        for (unsigned i=0;i<4;++i) {
            if (mask & (1<<((i+3)%4))) continue;
            if (mask & (1<<i)) path.push_back(pair[i]);
            else path.push_back({leg(i),0});
        }
        add_gluon_path(out,d,path,g,flavors,false,{square(0),square(1)});
    }
    auto bubble=[&](scalar m){
        const auto z=a.integer(0);
        return scalar::get(a.call("LoopPairB",{z,z,z,(m*m).id,(m*m).id}));
    };
    // A two-end local spin contraction may itself contain a joined
    // end. This leaves the opposite momentum lightlike. Its scalar
    // integral vanishes in the sum, but its UV and IR parts do not.
    for (unsigned i=0;i<4;++i) {
        const auto& a1=leg(i);
        const auto& a2=leg(i+1);
        const auto& a4=leg(i+3);
        const auto& b=pair[(i+1)%4].current;
        const auto& c=pair[(i+2)%4].current;
        auto close=[&](const ends& x,const ends& y){
            const auto& e=a1.polarization;
            const auto& p=a1.p;
            const auto& r=x.polarization;
            const auto& w=y.polarization;
            return 8*(inner(p,w)*inner(e,r)-inner(p,r)*inner(e,w));
        };
        out.adjoint+=unit*g*g*g*g*bubble(0)*(close(b,a4)+close(a2,c));
    }
    auto field_shift=11*bubble(0);
    const auto tf=scalar::get(a.exact(mpq_class(2,3)));
    for (const auto& name:flavors) field_shift+=-tf*bubble(d.mass(name));
    out.local=out.born*unit*g*g*(2*field_shift-(11-tf*scalar(flavors.size()))*scalar::get(a.atom("DeltaUV")));
    return out;
}
