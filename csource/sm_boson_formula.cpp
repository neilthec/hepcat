#include "sm_neutrino_boson_links.hpp"
#include "sm_boson_formula.hpp"
#include "sm_gluon_fusion.hpp"
#include "sm_neutral_boson.hpp"
#include "sm_neutral_elastic.hpp"
#include "sm_massive_exchange.hpp"
#include "sm_charged_boson.hpp"
#include "sm_charged_boson_order.hpp"
#include <type_traits>
#include "sm_gluon_current.hpp"
#include "sm_four_gluon.hpp"
#include "sm_gluon_coupling.hpp"
#include "higgs_decay.hpp"
#include "sm_scalar_vectors.hpp"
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
    hepcat::sm_loop::scalar e,gz,v;
    bool mirror=false;
    symbolic_input(const model& m,Algebra& a):sm(m),input(m,a),
        e(scalar::get(input.e)),gz(scalar::get(input.gz)),v(scalar::get(input.v)) {}
    auto mass(const std::string& f) const {return scalar::get(input.mass(f));}
    auto scalar(unsigned n) const -> hepcat::sm_loop::scalar {return hepcat::sm_loop::scalar::get(input.scalar(n));}
    auto imaginary() const {return hepcat::sm_loop::scalar::get(arena->atom("I"));}
    auto coupling(const model_particle& x,const model_particle& y,const std::string& f) const {
        const auto [l,r]=input.coupling(x,y,f);
        return std::make_pair(hepcat::sm_loop::scalar::get(mirror?r:l),
                              hepcat::sm_loop::scalar::get(mirror?l:r));
    }
};
using transfer=spin_products<symbolic_input,ends,scalar,poly>;
struct expression {
    std::vector<vec> shifts;
    std::vector<Id> masses;
    std::map<integral::powers,Id> numerator;
    integral::symbolic_result radial;
};
// Integrate a polynomial in the four entries of a momentum dyad, the
// orthogonal length t and epsilon. Either attach the first free entry
// to a chord, or close it with its complementary entry using
// 2 (d00 d11 - d01 d10). Each contraction consumes one metric pair.
struct symmetric_product {
    Algebra& a;
    std::vector<vec> shifts;
    std::vector<Id> args;
    using counts=std::array<unsigned,4>;
    std::map<std::pair<counts,counts>,Id> cache;
    bool chiral_triangle=false;
    Id contract(counts powers,counts index) {
        const auto key=std::make_pair(powers,index);
        if (auto it=cache.find(key);it!=cache.end()) return it->second;
        unsigned j=0;
        while (j<4 && !powers[j]) ++j;
        if (j==4) {
            std::vector<Id> values(2*index[0],a.integer(-1));
            for (unsigned i=1;i<=shifts.size();++i)
                values.insert(values.end(),index[i],a.integer(i));
            if (values.size()>8) throw std::domain_error("Tensor rank exceeds eight");
            if (values.size()<2) values.resize(2,a.integer(0));
            values.insert(values.end(),args.begin(),args.end());
            Id product=a.call(shifts.size()==1?"LoopPairB":shifts.size()==2?"LoopPairC":"LoopPairD",values);
            // In a closed chiral vector triangle two loop entries always
            // enclose one vector insertion along the shorter arc. Close
            // that pair before cutting the cyclic trace. Its two-component
            // metric trace is -2 in four dimensions and 2-D after continuation.
            if (chiral_triangle && index[0])
                product=a.mul({product,a.exact(mpq_class(1,2)),a.add({a.atom("D"),a.integer(-2)})});
            return cache[key]=product;
        }
        --powers[j];
        std::vector<Id> sum;
        for (unsigned i=0;i<shifts.size();++i) {
            if (shifts[i][j]==a.integer(0)) continue;
            auto ix=index;
            ++ix[i+1];
            sum.push_back(a.mul({shifts[i][j],contract(powers,ix)}));
        }
        if (const int n=powers[3-j]) {
            --powers[3-j];
            ++index[0];
            sum.push_back(a.mul({a.integer((j==0 || j==3?2:-2)*n),contract(powers,index)}));
        }
        return cache[key]=a.add(sum);
    }

    Id reduce(const poly& numerator) {
        std::vector<Id> sum;
        if (shifts.empty() || shifts.size()>3) throw std::domain_error("Expected bubble, triangle or box");
        const auto eps=a.mul({a.exact(mpq_class(1,2)),a.add({a.integer(4),a.mul({a.integer(-1),a.atom("D")})})});
        for (auto& [p,v]:numerator.terms) {
            // Up to a simple pole, t^(2q) contributes
            // (-1)^q (-2 epsilon)(2-2 epsilon)...(2q-2-2 epsilon).
            const unsigned q=p[4]/2;
            if (p[4]%2 || (q && (p[5] || chiral_triangle))) continue;
            long factor=1;
            if (q) {
                factor=2;
                for (unsigned i=1;i<q;++i) factor*=-2*long(i);
            }
            const auto t=contract({p[0],p[1],p[2],p[3]},{q,0,0,0});
            sum.push_back(a.mul({v.id,t,a.integer(factor),q||p[5]?eps:a.integer(1)}));
        }
        return a.add(sum);
    }
};

Id cubic_product(symbolic_input& d,const std::array<ends,3>& legs,
                 const std::array<Id,3>& squared,ew_sector sector) {
    auto& a=*arena;
    loop_sewing::planner plan(d.sm);
    loop_sewing::options opt;
    opt.proper_only=true;
    std::vector<Id> total;
    plan.for_each_configuration({legs[0].field,legs[1].field,legs[2].field},
      [&](const configuration& t) {
        if (sector!=ew_sector::full && t.loop.closed_fermion!=(sector==ew_sector::fermions)) return true;
        const auto& corners=t.loop.corners;
        std::vector<transfer::position> path;
        auto before=transfer::word::moving({});
        auto previous=&corners.back();
        symmetric_product moment{a,{},{},{}};
        std::vector<Id> masses;
        masses.push_back(a.pow(d.mass(previous->next).id,2));
        for (auto& c:corners) {
            std::array<scalar,4> q{};
            for (auto b=c.shift;b;b&=b-1)
                for (int j=0;j<4;++j) q[j]+=legs.at(__builtin_ctzll(b)).p[j];
            transfer::position pos{previous->next,c.next,before,transfer::word::moving(q),{}};
            for (auto* arm:c.attachment.children) {
                if (!arm->terms.empty()) throw std::logic_error("Expected a proper vertex");
                pos.ends.push_back(&legs.at(__builtin_ctzll(arm->leaves)));
            }
            if (&c!=&corners.back()) {
                moment.shifts.push_back({q[0].id,q[1].id,q[2].id,q[3].id});
                masses.push_back(a.pow(d.mass(c.next).id,2));
            }
            if (corners.size()==3 || path.empty()) {
                const auto cut=__builtin_popcountll(c.leaves)==1?c.leaves:7^c.leaves;
                moment.args.push_back(squared.at(__builtin_ctzll(cut)));
            }
            before=pos.after;
            previous=&c;
            path.push_back(std::move(pos));
        }
        moment.args.insert(moment.args.end(),masses.begin(),masses.end());
        moment.chiral_triangle=t.loop.closed_fermion && corners.size()==3 &&
            std::none_of(legs.begin(),legs.end(),[](const ends& leg){return leg.field=="h";});
        const auto p=t.loop.closed_fermion?transfer::matter(d,path):transfer::bosons(d,path);
        const auto weight=a.exact(mpq_class(t.sign(),16*t.loop.symmetry_divisor));
        total.push_back(a.mul({weight,a.pow(a.atom("Pi"),-2),moment.reduce(p)}));
        return true;
      },opt);
    return a.add(total);
}
} // namespace


Id ew_detail::proper_triplet(const model& sm,Algebra& a,const std::array<triplet_leg,3>& u) {
    scope context(a);
    symbolic_input d(sm,a);
    std::array<ends,3> legs;
    std::array<Id,3> squared;
    for (unsigned i=0;i<3;++i) {
        legs[i].field=u[i].field;
        squared[i]=u[i].square;
        for (unsigned j=0;j<4;++j) {
            legs[i].p[j]=scalar::get(u[i].momentum[j]);
            legs[i].polarization[j]=scalar::get(u[i].polarization[j]);
        }
    }
    return cubic_product(d,legs,squared,ew_sector::full);
}

// The same chord recursion closes a fourth massive matter link. Keep the
// external invariants exact, especially zero determinants. Reconstructing
// small external masses from almost equal numerical quantities spoils the
// scalar integral at high energy.
namespace {
using mat=std::array<scalar,4>;
scalar root_of(scalar x) {
    return scalar::get(arena->call("Power",{x.id,arena->exact(mpq_class(1,2))}));
}
mat dyad(scalar t,scalar x,scalar y,scalar z) {
    const auto iy=scalar::get(arena->atom("I"))*y;
    // End zero enters the adjugate in spin_products::act. Use the
    // raised dyad here so that a left-handed end sees the lower one.
    return {t-z,-x+iy,-x-iy,t+z};
}
scalar inner(const mat&,const mat&);
std::array<std::string,2> daughters_of(const std::string& key) {
    // The outgoing charges must be crossed into the all-incoming data.
    if (key=="W+W-") return {"W-","W+"};
    if (key=="gA" || key=="gZ" || key=="gh")
        return {"G.+",key[1]=='A'?"A.+":key.substr(1)};
    if (key.size()!=2 || key.find_first_not_of("AZh")!=key.npos ||
        key[0]>key[1]) throw std::invalid_argument("Expected AA, AZ, Ah, ZZ, Zh, W+W- or hh");
    auto label=[](char c){return c=='A'?"A.+":std::string(1,c);};
    return {label(key[0]),label(key[1])};
}
struct four_link_terms {
    scalar symmetric,antisymmetric;
    bool admits_join;
};
four_link_terms four_link_product(symbolic_input& d,const std::array<ends,4>& legs,
                         const std::array<scalar,4>& squares,
                         scalar s,scalar t,scalar u) {
    auto& a=*arena;
    auto inv=[&](mask cut) {
        if (__builtin_popcountll(cut)==1) return squares.at(__builtin_ctzll(cut));
        if (!(cut&1)) cut^=15;
        return cut==3?s:cut==5?t:u;
    };
    loop_sewing::planner plan(d.sm);
    loop_sewing::options opt;
    opt.proper_only=true;
    const bool triple=legs[2].field=="G.+";
    std::vector<Id> total,odd;
    bool admits_join=false;
    plan.for_each_configuration({legs[0].field,legs[1].field,legs[2].field,legs[3].field},
      [&](const configuration& c) {
        if (!c.loop.closed_fermion) return true;
        const auto& corners=c.loop.corners;
        if (corners.size()!=4) throw std::logic_error("Expected four elementary ends");
        symmetric_product moment{a,{},{},{}};
        auto before=transfer::word::moving({});
        auto prev=&corners.back();
        std::vector<transfer::position> path;
        std::vector<Id> masses;
        for (auto& k:corners) {
            mat q{};
            for (auto b=k.shift;b;b&=b-1)
                for (int j=0;j<4;++j) q[j]+=legs.at(__builtin_ctzll(b)).p[j];
            const auto& end=legs.at(__builtin_ctzll(k.leaves));
            transfer::position pos{prev->next,k.next,before,transfer::word::moving(q),{&end}};
            if (&k!=&corners.back())
                moment.shifts.push_back({q[0].id,q[1].id,q[2].id,q[3].id});
            moment.args.push_back(inv(k.leaves).id);
            masses.push_back(a.pow(d.mass(prev->next).id,2));
            before=pos.after;
            prev=&k;
            path.push_back(std::move(pos));
        }
        for (unsigned i:{0u,1u})
            moment.args.push_back(inv(corners[i].leaves|corners[i+1].leaves).id);
        moment.args.insert(moment.args.end(),masses.begin(),masses.end());
        auto p=transfer::matter(d,path,triple);
        // Only the logarithmic rank-four part can combine an orthogonal
        // spin contraction with a pole. A parity-odd local scalar on
        // four vector ends is completely antisymmetric. It vanishes
        // after interchanging the two identical commuting insertions.
        // Project this local part before the arbitrary cyclic cut can
        // bias it. Keep the full parity-odd nonlocal terms.
        if (!triple && std::any_of(path.begin(),path.end(),[](const auto& pos) {
                return pos.ends[0]->field=="W+" || pos.ends[0]->field=="W-" ||
                       pos.ends[0]->field=="Z"; })) {
            auto opposite=d;
            opposite.mirror=true;
            const auto reflected=transfer::matter(opposite,path);
            for (auto& [k,x]:p.terms) if (k[4]) x*=scalar(.5L);
            for (const auto& [k,x]:reflected.terms) if (k[4]) p.push(k,scalar(.5L)*x);
        }
        const auto w=a.exact(mpq_class(c.sign(),16*c.loop.symmetry_divisor));
        const auto single=a.mul({w,a.pow(a.atom("Pi"),-2),moment.reduce(p)});
        if (!triple) total.push_back(single);
        else {
            // The entry of the first generator acts first on the column.
            // Tr(Tc Tb Ta)=(dabc-i fabc)/4. A reversal of the circulating
            // arrow also reverses the generator order.
            int parity=d.sm.particle(path.front().in).name==path.front().in?1:-1;
            for (unsigned i=0;i<4;++i) for (unsigned j=i+1;j<4;++j)
                if (corners[i].leaves<8 && corners[i].leaves>corners[j].leaves)
                    parity=-parity;
            const auto term=a.mul({single,a.exact(mpq_class(1,4))});
            // Reverse the closed spinor chain before including a color
            // coefficient. The three gluon ends each change sign. A
            // fourth vector changes sign too, an axial or scalar end
            // does not. Classify each circulating flavor separately.
            const auto& neutral=legs[3].field;
            const auto& q=d.sm.particle(path.front().in);
            const auto [l,r]=d.coupling(q,q,neutral);
            const bool vector=d.sm.particle(neutral).spin2==2;
            if (vector && (l+r)) total.push_back(term);
            if (!vector || (l-r)) {
                admits_join=true;
                odd.push_back(a.mul({a.integer(-parity),a.atom("I"),term}));
            }
        }
        return true;
      },opt);
    return {scalar::get(a.add(total)),scalar::get(a.add(odd)),admits_join};
}
// Physical G X -> G Y. W and w denote the two charges after crossing
// the outgoing boson into the all-incoming sewing data.
std::string gluon_transfer_code(const std::string& key) {
    if (key=="GW+GW+") return "GWGw";
    if (key=="GW-GW-") return "GwGW";
    if (key.size()!=4 || key[0]!='G' || key[2]!='G' ||
        std::string{key[1],key[3]}.find_first_not_of("AZh")!=std::string::npos)
        throw std::invalid_argument("Expected GXGY with two neutral bosons or equal W charges");
    return key;
}
} // namespace

std::array<std::string,4> fusion_axes(const std::string& key) {
    if (!key.empty() && key[0]=='G') {
        const auto code=gluon_transfer_code(key);
        auto axes=[](char f,bool initial) {
            return f=='h'?std::string("h"):std::string(initial?"xy":"ty")+(f=='A'?"":"L");
        };
        return {"xy",axes(code[1],true),"ty",axes(code[3],false)};
    }
    auto pair=daughters_of(key);
    auto basis=[](const std::string& f){return f=="h"?"h":(f=="A.+" || f=="G.+")?"ty":"tyL";};
    return {"xy","xy",basis(pair[0]),basis(pair[1])};
}

namespace {
struct fusion_kinematics {
    std::array<ends,4> legs;
    std::array<std::string,2> pair;
    scalar s,t,u,e,m,n;
    bool ward;
};
fusion_kinematics fusion_ends(symbolic_input& d,const std::string& key,const std::string& spin) {
    auto& a=*arena;
    const bool pure=key=="gg";
    const auto axes=pure?std::array<std::string,4>{"xy","xy","ty","ty"}:fusion_axes(key);
    const auto pair=pure?std::array<std::string,2>{"G.+","G.+"}:daughters_of(key);
    if (spin.size()!=4) throw std::invalid_argument("Specify four polarization labels");
    const auto s=scalar::get(a.atom("LoopS")),z=scalar::get(a.atom("LoopCosTheta"));
    const auto e=root_of(s),b=e/2,x=root_of(1-z*z),m=d.mass(pair[0]),n=d.mass(pair[1]);
    const auto e3=(s+m*m-n*n)/(2*e),e4=e-e3;
    // An open channel with a massless daughter has |p|=E. Keep
    // the exact zeros of the transfer at the collinear endpoints.
    const bool null_first=!pure && pair[0]=="G.+" && !m;
    const auto p=null_first?e3:root_of((s-(m+n)*(m+n))*(s-(m-n)*(m-n)))/(2*e);
    const auto t=null_first?(n*n-s)*(1-z)/2:m*m-e*(e3-p*z);
    const auto u=null_first?(n*n-s)*(1+z)/2:n*n-e*(e4+p*z);
    std::array<ends,4> legs{{{"G.+",dyad(b,0,0,b),{}},{"G.+",dyad(b,0,0,-b),{}},
        {pair[0],dyad(-e3,-p*x,0,-p*z),{}},{pair[1],dyad(-e4,p*x,0,p*z),{}}}};
    const std::array<scalar,4> energy{b,b,e3,e4};
    bool ward=false;
    for (int j=0;j<4;++j) {
        const scalar w=j==2?1:-1;
        auto& pol=legs[j].polarization;
        if (spin[j]=='q' && axes[j].size()==2) {
            for (int i=0;i<4;++i) pol[i]=legs[j].p[i]/energy[j];
            ward=true;
            continue;
        }
        if (axes[j].find(spin[j])==std::string::npos)
            throw std::invalid_argument("Invalid polarization for "+legs[j].field);
        if (spin[j]=='x') pol=dyad(0,1,0,0);
        if (spin[j]=='y') pol=dyad(0,0,1,0);
        if (spin[j]=='t') pol=dyad(0,z,0,-x);
        if (spin[j]=='L') {
            const auto mass=d.mass(legs[j].field),r=w*energy[j]/mass;
            pol=dyad(p/mass,r*x,0,r*z);
        }
    }
    return {legs,pair,s,t,u,e,m,n,ward};
}
} // namespace


const std::vector<std::string>& neutral_channels() {
    // A tree of neutral ends must contain no photons and an even
    // number of Z ends. Enumerate the complementary multisets.
    static const auto keys=[] {
        std::vector<std::string> v;
        for(char a:std::string("AZh")) for(char b:std::string("AZh"))
        for(char c:std::string("AZh")) for(char e:std::string("AZh")) {
            const std::string k{a,b,c,e};
            if (std::is_sorted(k.begin(),k.end()) &&
                (a=='A' || std::count(k.begin(),k.end(),'Z')%2)) v.push_back(k);
        }
        return v;
    }();
    return keys;
}

std::array<std::string,4> neutral_axes(const std::string& k) {
    const auto& keys=neutral_channels();
    // Validate the multiset while keeping the physical beams in slots 1 and 2.
    auto family=k;
    std::sort(family.begin(),family.end());
    if (std::find(keys.begin(),keys.end(),family)==keys.end())
        throw std::invalid_argument("Expected a loop-induced neutral channel");
    std::array<std::string,4> v;
    for (int j=0;j<4;++j)
        v[j]=k[j]=='h'?"h":std::string(j<2?"xy":"ty")+(k[j]=='Z'?"L":"");
    return v;
}
namespace {
struct neutral_frame {
    std::array<ends,4> legs;
    std::array<scalar,4> squares;
    scalar s,t,u;
    scalar invariant(mask cut) const {
        if (__builtin_popcountll(cut)>2) cut^=15;
        if (__builtin_popcountll(cut)==1) return squares.at(__builtin_ctzll(cut));
        if (!(cut&1)) cut^=15;
        return cut==3?s:cut==5?t:u;
    }
};

neutral_frame make_neutral_frame(symbolic_input& d,const std::string& key,const std::string& spin,
                                 const std::array<std::string,4>& axes) {
    if (spin.size()!=4) throw std::invalid_argument("Expected four polarizations");
    neutral_frame k;
    k.s=scalar::get(arena->atom("LoopS"));
    const auto e=root_of(k.s),z=scalar::get(arena->atom("LoopCosTheta")),x=root_of(1-z*z);
    std::array<scalar,4> m,energy;
    for (int j=0;j<4;++j) {
        k.legs[j].field=key[j]=='W'?"W+":key[j]=='w'?"W-":key[j]=='A'?"A.+":
                         key[j]=='G'?"G.+":key.substr(j,1);
        m[j]=d.mass(k.legs[j].field);
        k.squares[j]=m[j]*m[j];
    }
    std::array<scalar,2> p;
    for (int j:{0,2}) {
        const auto a=m[j],b=m[j+1];
        energy[j]=(k.s+a*a-b*b)/(2*e);
        energy[j+1]=e-energy[j];
        p[j/2]=root_of((k.s-(a+b)*(a+b))*(k.s-(a-b)*(a-b)))/(2*e);
    }
    k.t=k.squares[0]+k.squares[2]-2*(energy[0]*energy[2]-p[0]*p[1]*z);
    k.u=k.squares[0]+k.squares[3]-2*(energy[0]*energy[3]+p[0]*p[1]*z);
    for (int j=0;j<4;++j) {
        auto& leg=k.legs[j];
        const scalar f=j<2?1:-1,w=(j&1)?-1:1;
        const auto b=p[j/2],nx=j<2?scalar(0):x,nz=j<2?scalar(1):z;
        leg.p=dyad(f*energy[j],f*w*b*nx,0,f*w*b*nz);
        auto& y=leg.polarization;
        if (spin[j]=='q' && (key[j]=='A' || key[j]=='G')) {
            for (int l=0;l<4;++l) y[l]=leg.p[l]/energy[j];
        } else if (axes[j].find(spin[j])==std::string::npos)
            throw std::invalid_argument("Invalid polarization for "+leg.field);
        else if (spin[j]=='L') y=dyad(b/m[j],w*energy[j]*nx/m[j],0,w*energy[j]*nz/m[j]);
        else if (spin[j]=='x') y=dyad(0,1,0,0);
        else if (spin[j]=='t') y=dyad(0,z,0,-x);
        else if (spin[j]=='y') y=dyad(0,0,1,0);
    }
    return k;
}

// Delay multiplication in the six polynomial variables until the model
// and the kinematic point are known. The full numerator and every shift
// are still present in the expression exported by the formula printer.
struct held_product {
    struct coefficient {
        scalar x;
        bool empty() const {return !x;}
    } terms;
    held_product()=default;
    held_product(scalar v):terms{v} {}
    held_product(long double v):held_product(scalar(v)) {}
    static held_product variable(unsigned j) {
        return scalar::get(arena->atom("LoopEntry"+std::to_string(j)));
    }
    held_product& operator+=(held_product q) {terms.x+=q.terms.x;return *this;}
    held_product& operator-=(held_product q) {terms.x+=-q.terms.x;return *this;}
    friend held_product operator+(held_product x,held_product y) {return x+=y;}
    friend held_product operator-(held_product x,held_product y) {return x-=y;}
    friend held_product operator-(held_product x) {return -x.terms.x;}
    friend held_product operator*(held_product x,held_product y) {return x.terms.x*y.terms.x;}
    friend held_product operator*(scalar x,held_product y) {return x*y.terms.x;}
};

template<bool Expand,std::size_t N>
scalar neutral_cycle(symbolic_input& d,const std::array<ends,N>& legs,
                     const std::array<scalar,N>& squares,const neutral_frame& frame) {
    static_assert(N==3 || N==4);
    auto& a=*arena;
    using product=spin_products<symbolic_input,ends,scalar,std::conditional_t<Expand,poly,held_product>>;
    std::vector<std::string> fields;
    int vectors=0,zcount=0;
    for (const auto& leg:legs) {
        fields.push_back(leg.field);
        vectors+=leg.field!="h";
        zcount+=leg.field=="Z";
    }
    // Charge reversal of a closed line changes the sign of every
    // neutral vector end. An axial coupling can evade the cancellation.
    const bool hasw=std::any_of(fields.begin(),fields.end(),[](const auto& k){return k=="W+" || k=="W-";});
    if (!hasw && vectors%2 && !zcount) return 0;
    loop_sewing::planner plan(d.sm);
    loop_sewing::options opt;
    opt.proper_only=true;
    std::vector<Id> total;
    plan.for_each_configuration(fields,[&](const configuration& c) {
        const bool matter=c.loop.closed_fermion;
        if (!hasw && !matter && vectors%2) return true;
        const auto& corners=c.loop.corners;
        const auto count=corners.size();
        if (count<2 || count>N) throw std::logic_error("Invalid neutral cycle");
        auto before=product::word::moving({});
        auto prev=&corners.back();
        std::vector<typename product::position> path;
        std::vector<Id> shifts,invariants,masses;
        for (auto& k:corners) {
            mat q{};
            for (auto b=k.shift;b;b&=b-1)
                for (int j=0;j<4;++j) q[j]+=legs.at(__builtin_ctzll(b)).p[j];
            typename product::position pos{prev->next,k.next,before,product::word::moving(q),{}};
            for (auto* child:k.attachment.children) {
                if (!child->terms.empty()) throw std::logic_error("Nonlocal cycle end");
                pos.ends.push_back(&legs.at(__builtin_ctzll(child->leaves)));
            }
            if (&k!=&corners.back()) for (const auto& x:q) shifts.push_back(x.id);
            if (count>2 || path.empty()) {
                if constexpr (N==4) invariants.push_back(frame.invariant(k.leaves).id);
                else {
                    const auto m=__builtin_popcountll(k.leaves)==1?k.leaves:k.leaves^7;
                    invariants.push_back(squares.at(__builtin_ctzll(m)).id);
                }
            }
            masses.push_back(a.pow(d.mass(prev->next).id,2));
            before=pos.after;
            prev=&k;
            path.push_back(std::move(pos));
        }
        if (count==4) for(unsigned j:{0u,1u})
            invariants.push_back(frame.invariant(corners[j].leaves|corners[j+1].leaves).id);
        // Start a mixed scalar and vector product with a scalar insertion.
        // This keeps adjacent momentum-dependent contractions together
        // along the open chain. Cutting between them can leave powers above
        // rank eight that only cancel when the trace is finally closed.
        if (hasw && !matter && vectors<static_cast<int>(N)) {
            auto first=std::find_if(path.begin(),path.end(),[](const auto& p) {
                return p.ends[0]->field=="h";
            });
            if(first!=path.end()) std::rotate(path.begin(),first,path.end());
        }
        auto numerator=matter?product::matter(d,path):product::bosons(d,path);
        if (numerator.terms.empty()) return true;
        const bool triangle=matter && N==3 && vectors==3;
        const bool mirror=matter && N==4 && vectors==4 && (zcount || hasw);
        const auto w=a.exact(mpq_class(c.sign(),16*c.loop.symmetry_divisor));
        Id integrated;
        auto opposite=d;
        opposite.mirror=true;
        if constexpr (Expand) {
            symmetric_product moment{a,{},{},{}};
            moment.chiral_triangle=triangle;
            for (std::size_t i=0;i<shifts.size();i+=4)
                moment.shifts.push_back({shifts[i],shifts[i+1],shifts[i+2],shifts[i+3]});
            moment.args=invariants;
            moment.args.insert(moment.args.end(),masses.begin(),masses.end());
            if (mirror) {
                const auto ref=product::matter(opposite,path);
                for (auto& [k,x]:numerator.terms) if (k[4]) x*=scalar(.5L);
                for (const auto& [k,x]:ref.terms) if (k[4]) numerator.push(k,scalar(.5L)*x);
            }
            integrated=moment.reduce(numerator);
        } else {
            std::vector<Id> args{a.integer(count),a.integer(triangle?1:mirror?2:0),numerator.terms.x.id};
            if (mirror) args.push_back(product::matter(opposite,path).terms.x.id);
            args.insert(args.end(),shifts.begin(),shifts.end());
            args.insert(args.end(),invariants.begin(),invariants.end());
            args.insert(args.end(),masses.begin(),masses.end());
            integrated=a.call("LoopSpinIntegral",args);
        }
        total.push_back(a.mul({w,a.pow(a.atom("Pi"),-2),integrated}));
        return true;
    },opt);
    return scalar::get(a.add(total));
}

scalar attached_neutral(symbolic_input& d,const neutral_frame& k,bool expand) {
    const auto h=d.mass("h"),m=d.mass("Z");
    scalar total;
    for(int i=0;i<4;++i) for(int j=i+1;j<4;++j) {
        const auto& a=k.legs[i];
        const auto& b=k.legs[j];
        if(a.field=="A.+" || b.field=="A.+") continue;
        ends combined{a.field==b.field?"h":"Z",{},{}};
        for(int l=0;l<4;++l) combined.p[l]=a.p[l]+b.p[l];
        const auto r=k.invariant((1u<<i)|(1u<<j));
        scalar weight;
        if(combined.field=="h") {
            weight=(a.field=="h"?d.scalar(3):-scalar::get(d.input.vector_higgs("Z"))*
                inner(a.polarization,b.polarization))/(r-h*h);
        } else {
            const auto& y=(a.field=="Z"?a:b).polarization;
            const auto longitudinal=inner(combined.p,y)/(m*m);
            for(int l=0;l<4;++l) combined.polarization[l]=y[l]-combined.p[l]*longitudinal;
            weight=scalar::get(d.input.vector_higgs("Z"))/(r-m*m);
        }
        int l=0,n=3;
        while(l==i || l==j) ++l;
        while(n==i || n==j) --n;
        const std::array<ends,3> cycle{k.legs[l],k.legs[n],combined};
        const std::array<scalar,3> q2{k.squares[l],k.squares[n],r};
        total+=weight*(expand?neutral_cycle<true>(d,cycle,q2,k):neutral_cycle<false>(d,cycle,q2,k));
    }
    return total;
}
} // namespace

neutral_boson_formula sew_neutral_bosons(const model& sm,const std::string& key,
                                    const std::string& spin,bool expand) {
    Algebra a;
    scope active(a);
    symbolic_input d(sm,a);
    const auto k=make_neutral_frame(d,key,spin,neutral_axes(key));
    const auto proper=expand?neutral_cycle<true>(d,k.legs,k.squares,k):
                             neutral_cycle<false>(d,k.legs,k.squares,k);
    const auto joined=attached_neutral(d,k,expand);
    auto term=[&](scalar v) {
        std::vector<std::string> masses;
        for (auto& e:k.legs) masses.push_back(sm.particle(e.field).mass);
        return amp_expression(a,v.id,masses);
    };
    return {term(proper),term(joined),term(proper+joined)};
}


std::array<std::string,4> neutral_elastic_axes(const std::string& key) {
    const auto n=std::count(key.begin(),key.end(),'Z');
    if (key.size()!=4 || key.find_first_not_of("Zh")!=std::string::npos || (n!=2 && n!=4))
        throw std::invalid_argument("Expected four Z or two Z and two h in physical order");
    std::array<std::string,4> axes;
    for (int i=0;i<4;++i) axes[i]=key[i]=='h'?"h":(i<2?"xyL":"tyL");
    return axes;
}

neutral_elastic_formula sew_neutral_elastic(const model& sm,const std::string& key,
                                            const std::string& spin,bool expand) {
    Algebra a;
    scope active(a);
    symbolic_input d(sm,a);
    const auto k=make_neutral_frame(d,key,spin,neutral_elastic_axes(key));
    const auto proper=expand?neutral_cycle<true>(d,k.legs,k.squares,k):
                             neutral_cycle<false>(d,k.legs,k.squares,k);
    const auto joined=attached_neutral(d,k,expand);
    const auto m=d.mass("Z"),z=m*m,b=d.mass("h"),h=b*b;
    const auto g=scalar::get(d.input.vector_higgs("Z"));
    auto shift=[&](const char* n){return scalar::get(a.atom(n));};
    const auto dv=shift("DeltaV"),dz=shift("DeltaMZ2")/z;
    const auto dc=(shift("DeltaMh2")+shift("DeltaTadpole")/d.v)/h-dv;
    auto spin_dot=[&](int i,int j) {
        return inner(k.legs[i].polarization,k.legs[j].polarization);
    };
    scalar born,insertion,local;
    // Anchor each partition at a vector without changing the physical frame.
    std::array<int,4> idx{};
    int count=0;
    for (char type:{'Z','h'}) for (int i=0;i<4;++i)
        if (key[i]==type) idx[count++]=i;
    const int first=idx[0],second=idx[1];
    const bool mixed=key[idx[2]]=='h';
    if (mixed) {
        born=g*spin_dot(first,second)/d.v;
        local=born*(dz-2*dv);
    }
    // Each partition has two corrected three-point ends (included in
    // joined) and a single two-point insertion. Only vary the couplings
    // here. The internal mass variation accompanies the two-point part.
    for (int slot=1;slot<4;++slot) {
        const int j=idx[slot],l=idx[slot==1?2:1],n=idx[slot==3?2:3];
        const auto x=k.invariant((1u<<first)|(1u<<j));
        const auto f=exchange_detail::closed_fermions(a,sm,x.id);
        const auto w=exchange_detail::closed_bosons(a,sm,x.id);
        if (key[j]=='Z') {
            const bool scalar_end=key[l]=='h';
            const auto right=scalar_end?-d.scalar(3):g*spin_dot(l,n);
            const auto t=-g*spin_dot(first,j)*right/(x-h);
            born+=t;
            insertion+=-t*(scalar::get(f.higgs)+scalar::get(w.higgs))/(x-h);
            local+=t*((dz-dv)+(scalar_end?dc:dz-dv));
        } else {
            mat q{};
            for (int r=0;r<4;++r) q[r]=k.legs[first].p[r]+k.legs[j].p[r];
            const auto p=inner(q,k.legs[first].polarization)*inner(q,k.legs[l].polarization);
            const exchange_detail::massive_link<scalar> link{x,z,g*g*spin_dot(first,l),g*g*p};
            born+=link.born();
            insertion+=link.insertion(scalar::get(f.zt)+scalar::get(w.zt),
                                      scalar::get(f.zh)+scalar::get(w.zh));
            local+=2*(dz-dv)*link.born();
        }
    }
    local+=born*(shift("DeltaZZ")+(mixed?shift("DeltaZh"):shift("DeltaZZ")));
    auto term=[&](scalar v) {
        std::vector<std::string> masses;
        for (auto& e:k.legs) masses.push_back(sm.particle(e.field).mass);
        return amp_expression(a,v.id,masses);
    };
    return {term(born),term(proper),term(joined),term(insertion),term(local),
            term(proper+joined+insertion+local)};
}


namespace {
mat blend(const mat& x,scalar a,const mat& y,scalar b) {
    mat v{};
    for(int j=0;j<4;++j) v[j]=a*x[j]+b*y[j];
    return v;
}
struct branch {
    ends end;
    scalar strength,relative;
};
scalar shift(const char* n) {return scalar::get(arena->atom(n));}
const std::string photon="A.+";
bool charged(const std::string& n){return n=="W-" || n=="W+";}
scalar vector_shift(const std::string& n) {
    return n==photon?shift("DeltaEOverE"):shift("DeltaWeak")+shift("DeltaCosine");
}
scalar mass_shift(const std::string& n) {
    return shift(charged(n)?"DeltaMW2":"DeltaMZ2");
}
std::vector<branch> branches(symbolic_input& d,const ends& a,const ends& b) {
    const auto q=blend(a.p,1,b.p,1);
    const auto& u=a.field;
    const auto& v=b.field;
    const auto dot=inner(a.polarization,b.polarization);
    const auto dv=shift("DeltaV");
    std::vector<branch> result;
    if (u=="h" && v=="h") {
        const auto h=d.mass("h");
        const auto dc=(shift("DeltaMh2")+shift("DeltaTadpole")/d.v)/(h*h)-dv;
        result.push_back({{"h",q,{}},-d.scalar(3),dc});
    } else if (u=="h" || v=="h") {
        const auto& x=u=="h"?b:a;
        if (x.field==photon) return result;
        const auto m=d.mass(x.field);
        result.push_back({{x.field,q,x.polarization},scalar::get(d.input.vector_higgs(x.field)),
                          mass_shift(x.field)/(m*m)-dv});
    } else {
        const bool opposite=charged(u) && charged(v) && u!=v;
        if (opposite || (u=="Z" && v=="Z")) {
            const auto m=d.mass(u);
            result.push_back({{"h",q,{}},scalar::get(d.input.vector_higgs(u))*dot,
                              mass_shift(u)/(m*m)-dv});
        }
        if (opposite || charged(u)!=charged(v)) {
            // Orient the open product cyclically as (W-,W+,neutral).
            // The momentum entering the remaining end at this junction is -q.
            auto order=[](const std::string& name) {return name=="W-"?0:name=="W+"?1:2;};
            const bool direct=(order(u)+1)%3==order(v);
            auto pol=blend(b.p,1,a.p,-1);
            const auto y=inner(blend(b.p,-1,q,-1),a.polarization);
            const auto x=inner(blend(a.p,1,q,1),b.polarization);
            pol=blend(pol,dot,blend(a.polarization,x,b.polarization,y),1);
            auto append=[&](const std::string& out,const std::string& neutral) {
                const auto g=scalar::get(d.input.vector_triplet(neutral));
                result.push_back({{out,q,pol},direct?g:-g,vector_shift(neutral)});
            };
            if (opposite) {append(photon,photon);append("Z","Z");}
            else append(charged(u)?u:v,charged(u)?v:u);
        }
    }
    return result;
}
bool paired(const ends& a,const ends& b) {
    return charged(a.field)?charged(b.field) && b.field!=a.field:a.field==b.field;
}
struct tree_sum {scalar born,local,joined,insertion,derivative;};
tree_sum combine_vector_pairs(symbolic_input& d,const neutral_frame& k,bool variation_only=false,bool expand=false) {
    tree_sum sum;
    auto& a=*arena;
    const auto& legs=k.legs;
    const auto w=d.mass("W+"),h=d.mass("h");
    auto product=[&](int i,int j) {return inner(legs[i].polarization,legs[j].polarization);};
    const auto& u=legs[0].field;
    const auto& v=legs[1].field;
    if (u=="h" && v=="h") {
        sum.born=scalar::get(d.input.vector_higgs("W+"))*product(2,3)/d.v;
        sum.local=sum.born*(mass_shift("W+")/(w*w)-2*shift("DeltaV"));
    } else if (u!="h" && v!="h") {
        if (charged(u)) {
            const auto g2=d.e*d.e+d.gz*d.gz;
            sum.born=g2*(2*product(0,3)*product(1,2)-product(0,1)*product(2,3)-product(0,2)*product(1,3));
            sum.local=sum.born*2*shift("DeltaWeak");
        } else {
            const auto g=scalar::get(d.input.vector_triplet(u))*scalar::get(d.input.vector_triplet(v));
            sum.born=g*(product(0,3)*product(1,2)+product(0,2)*product(1,3)-2*product(0,1)*product(2,3));
            sum.local=sum.born*(vector_shift(u)+vector_shift(v));
        }
    }
    for (int j=1;j<4;++j) {
        const int l=j==1?2:1,n=j==3?2:3;
        const auto x=k.invariant(1u|(1u<<j));
        const auto left=branches(d,legs[0],legs[j]),right=branches(d,legs[l],legs[n]);
        if (left.empty() && right.empty()) continue;
        if (!variation_only) {
            auto join=[&](const branch& b,int i,int r) {
                auto t=b.end;
                const auto m=d.mass(t.field);
                auto weight=b.strength/(x-m*m);
                if(t.field=="h") weight=-weight;
                else if (t.field!=photon)
                    t.polarization=blend(t.polarization,1,t.p,-inner(t.p,t.polarization)/(m*m));
                const std::array<ends,3> cycle{legs[i],legs[r],t};
                const std::array<scalar,3> q2{k.squares[i],k.squares[r],x};
                sum.joined+=weight*(expand?neutral_cycle<true>(d,cycle,q2,k):neutral_cycle<false>(d,cycle,q2,k));
            };
            for(const auto& b:left) join(b,l,n);
            for(const auto& b:right) join(b,0,j);
        }
        if (left.empty() || right.empty()) continue;
        exchange_detail::projection f{},b{};
        if (!variation_only) {
            f=exchange_detail::closed_fermions(a,d.sm,x.id);
            b=exchange_detail::closed_bosons(a,d.sm,x.id);
        }
        auto full=[](Id u,Id v){return scalar::get(u)+scalar::get(v);};
        for (const auto& x1:left) for(const auto& x2:right) {
            const auto& q=x1.end.p;
            const auto& p=x1.end.polarization;
            const auto& r=x2.end.polarization;
            const auto& field=x1.end.field;
            const auto g=x1.strength*x2.strength;
            const auto m=d.mass(field);
            if (!paired(x1.end,x2.end)) {
                if (!variation_only && ((field==photon && x2.end.field=="Z") ||
                        (field=="Z" && x2.end.field==photon))) {
                    const auto z=d.mass("Z");
                    // A photon branch here joins an equal-mass pair
                    // with transverse external ends, so its contraction
                    // with the transfer vanishes before dividing by x.
                    sum.insertion+=-g*inner(p,r)*full(f.mixed_h,b.mixed_h)/(x-z*z);
                }
                continue;
            }
            scalar term;
            if(field=="h") {
                term=-g/(x-h*h);
                if(!variation_only) sum.insertion+=-term*full(f.higgs,b.higgs)/(x-h*h);
            } else if (field==photon) {
                term=g*inner(p,r)/x;
                if (!variation_only) sum.insertion+=-term*full(f.photon_h,b.photon_h);
            } else {
                const exchange_detail::massive_link<scalar> link{x,m*m,g*inner(p,r),
                                                                 g*inner(p,q)*inner(r,q)};
                term=link.born();
                if (!variation_only) {
                    const bool wline=charged(field);
                    if (wline) sum.derivative+=link.mass_variation();
                    const auto st=wline?full(f.wt,b.wt):full(f.zt,b.zt);
                    const auto sh=wline?full(f.wh,b.wh):full(f.zh,b.zh);
                    sum.insertion+=link.insertion(st,sh);
                }
            }
            sum.born+=term;
            sum.local+=term*(x1.relative+x2.relative);
        }
    }
    if (!variation_only) for (unsigned i=0;i<4;++i) {
        const auto& v=legs[i].field;
        sum.local+=sum.born*scalar(.5L)*shift(charged(v)?"DeltaWW":v=="h"?"DeltaZh":v=="Z"?"DeltaZZ":"DeltaAA");
        if (v==photon || v=="Z") {
            auto mixed=k;
            mixed.legs[i].field=v==photon?"Z":photon;
            sum.local+=scalar(.5L)*shift(v==photon?"DeltaZA":"DeltaAZ")*combine_vector_pairs(d,mixed,true).born;
        }
    }
    return sum;
}
} // namespace

std::vector<ew_detail::tree_branch> ew_detail::tree_branches(
        const model& sm,Algebra& a,const std::array<triplet_leg,2>& u) {
    scope context(a);
    symbolic_input d(sm,a);
    std::array<ends,2> legs;
    for (unsigned i=0;i<2;++i) {
        legs[i].field=u[i].field;
        for (unsigned j=0;j<4;++j) {
            legs[i].p[j]=scalar::get(u[i].momentum[j]);
            legs[i].polarization[j]=scalar::get(u[i].polarization[j]);
        }
    }
    std::vector<tree_branch> result;
    for (const auto& b:branches(d,legs[0],legs[1])) {
        tree_branch row{b.end.field,{},b.strength.id,b.relative.id};
        for (unsigned i=0;i<4;++i) row.polarization[i]=b.end.polarization[i].id;
        result.push_back(row);
    }
    return result;
}

const std::vector<std::string>& charged_boson_channels() {
    static const std::vector<std::string> channels{
        "AAW+W-","AZW+W-","AhW+W-","ZZW+W-","ZhW+W-","hhW+W-","W+W-W+W-"};
    return channels;
}

std::array<std::string,4> charged_boson_axes(const std::string& key) {
    return charged_detail::order(key).axes();
}

#include "sm_charged_boson_basis.inc"

charged_boson_formula sew_charged_bosons(const model& sm,const std::string& key,
                                        const std::string& spin,bool expand) {
    Algebra a;
    scope active(a);
    symbolic_input d(sm,a);
    const charged_detail::order order(key);
    const auto axes=order.axes();
    const auto frame=spin=="****"?charged_basis_frame(d,order.code,axes):
                                  make_neutral_frame(d,order.code,spin,axes);
    const auto& slots=order.slots;
    // Reorder whole external dyads after setting the physical kinematics.
    // Carry the pair invariants into the same order, including spacelike
    // transfers. Never analytically continue a precomputed spin average.
    neutral_frame k;
    for (unsigned i=0;i<4;++i) {
        k.legs[i]=frame.legs[slots[i]];
        k.squares[i]=frame.squares[slots[i]];
    }
    const auto pair=[&](unsigned j) {return frame.invariant((1u<<slots[0])|(1u<<slots[j]));};
    k.s=pair(1);
    k.t=pair(2);
    k.u=pair(3);
    const auto p=expand?neutral_cycle<true>(d,k.legs,k.squares,k):
                        neutral_cycle<false>(d,k.legs,k.squares,k);
    const auto t=combine_vector_pairs(d,k,false,expand);
    std::vector<std::string> masses;
    for (const auto& x:frame.legs) masses.push_back(sm.particle(x.field).mass);
    auto term=[&](scalar x){return amp_expression(a,x.id,masses);};
    return {term(t.born),term(p),term(t.joined),term(t.insertion),term(t.local),
            term(p+t.joined+t.insertion+t.local),term(t.derivative)};
}

namespace {
#include "sm_ordered_gluons.inc"
} // namespace

Id ew_detail::gluon_transverse(const model& sm,Algebra& a,Id square) {
    scope active(a);
    symbolic_input d(sm,a);
    const auto g=scalar::get(gluon_detail::strong_coupling(sm,a));
    const auto s=scalar::get(square),e=root_of(s);
    const auto x=dyad(0,1,0,0);
    ordered_gluons t{};
    add_gluon_path(t,d,{{{"G.+",dyad(e,0,0,0),x},s},
                         {{"G.+",dyad(-e,0,0,0),x},s}},g,colored_fermions(sm));
    return (-(3*t.adjoint+t.quarks)/(2*s)).id;
}

Id ew_detail::gluon_triplet(const model& sm,Algebra& a,const std::array<triplet_leg,3>& u) {
    scope active(a);
    symbolic_input d(sm,a);
    const auto g=scalar::get(gluon_detail::strong_coupling(sm,a));
    const auto flavors=colored_fermions(sm);
    std::array<gluon_end,3> v{};
    for (unsigned i=0;i<3;++i) {
        if (u[i].field!="G.+" && u[i].field!="G.-")
            throw std::invalid_argument("Expected three gluon ends");
        v[i].invariant=scalar::get(u[i].square);
        auto& out=v[i].current;
        out.field="G.+";
        for (unsigned j=0;j<4;++j) {
            out.p[j]=scalar::get(u[i].momentum[j]);
            out.polarization[j]=scalar::get(u[i].polarization[j]);
        }
    }
    ordered_gluons t{};
    add_gluon_path(t,d,{v.begin(),v.end()},g,flavors);
    for (unsigned i=0;i<3;++i) {
        const auto& x=v[(i+1)%3].current;
        const auto& y=v[(i+2)%3].current;
        gluon_end contact{{"G.+",blend(x.p,1,y.p,1),{}},v[i].invariant,&x,&y};
        add_gluon_path(t,d,{v[i],contact},g,flavors,true);
    }
    // The arrow acts first with the leftmost end. Undo the commutator
    // and take the coefficient relative to +g_s J(1,2).e_3.
    return (-(3*t.adjoint+t.quarks)/2).id;
}

std::array<four_gluon_term,3> sew_four_gluons(const model& sm,const std::string& spin) {
    Algebra a;
    scope active(a);
    symbolic_input d(sm,a);
    const auto g=scalar::get(gluon_detail::strong_coupling(sm,a));
    const auto k=fusion_ends(d,"gg",spin);
    std::array<ordered_gluons,3> ordered;
    scalar mixed;
    for (unsigned i=0;i<3;++i) {
        std::array<unsigned,4> word{};
        for (unsigned j=0;j<4;++j) word[j]=four_gluon_order[i][j]-'1';
        ordered[i]=gluon_primitive(d,k,word,g);
        mixed+=2*ordered[i].adjoint;
    }
    // Tr_adj(ijkl) = 3 D_ijkl + 2 sum Tr(ij)Tr(kl).
    // Polarizing the SU(3) trace identity Tr(X^4)=Tr(X^2)^2/2
    // makes this sum of double traces exactly the sum of the three D's.
    auto pack=[&](const ordered_gluons& x)->four_gluon_term {
        auto save=[&](scalar v){return amp_expression(a,v.id,{"0","0","0","0"});};
        const auto pure=3*x.adjoint+mixed;
        return {save(x.born),save(pure),save(x.quarks),save(x.local),save(pure+x.quarks+x.local)};
    };
    return {pack(ordered[0]),pack(ordered[1]),pack(ordered[2])};
}

namespace {
// Alternating product of four two-component matrices, in entry order
// 11,12,21,22. Group opposite minors to avoid 24 expanded products.
scalar alternating(const mat& z,const mat& x,const mat& y,const mat& q) {
    auto minor=[](const mat& a,const mat& b,int i,int j) {
        return a[i]*b[j]-a[j]*b[i];
    };
    scalar sum=0;
    for (int j=1;j<=3;++j) {
        const int k=j%3+1,l=k%3+1;
        sum+=minor(z,x,0,j)*minor(y,q,k,l)+minor(z,x,k,l)*minor(y,q,0,j);
    }
    return sum;
}

// Two transverse gluon ends, the second lightlike, and a transverse
// massive neutral end. After both vector Ward identities, Schouten
// leaves w det(z,x,y,q) times the sum of the two cubic coefficients.
// The spin products give ac and a(a-1) for a+b+c=1. Their sum is
// -ab, with the minus sign removed by fermion closure. Cancel w
// against the sewn link before evaluation. C12 weights the two
// adjacent parameters a,b; their chord difference has square w.
scalar axial_join(symbolic_input& d,scalar w,scalar n2,const mat& x,const ends& y,const ends& z) {
    auto& a=*arena;
    scalar result=0;
    for (const auto& name:colored_fermions(d.sm)) {
        const auto& f=d.sm.particle(name);
        const auto [l,r]=d.coupling(f,f,z.field);
        if (!(l-r)) continue;
        const auto g=d.coupling(f,f,y.field).first;
        const auto m=d.mass(name)*d.mass(name);
        const auto moment=scalar::get(a.call("LoopPairC",{a.integer(1),a.integer(2),
            n2.id,w.id,a.integer(0),m.id,m.id,m.id}));
        result+=g*g*(l-r)*moment;
    }
    return result*alternating(z.polarization,x,y.polarization,y.p)/
           (16*scalar::get(a.pow(a.atom("Pi"),2)));
}
} // namespace

gluon_current_formula sew_gluon_current(const model& sm,const std::string& key,const std::string& spin) {
    Algebra a;
    scope active(a);
    symbolic_input d(sm,a);
    if (key=="gg") throw std::invalid_argument("Use sew_four_gluons for four adjoint ends");
    const auto kin=fusion_ends(d,key,spin);
    const auto& legs=kin.legs;
    if (legs[2].field!="G.+") throw std::invalid_argument("Expected gA, gZ or gh");
    const auto g=scalar::get(gluon_detail::strong_coupling(sm,a));
    const auto boxes=four_link_product(d,legs,{0,0,0,kin.n*kin.n},kin.s,kin.t,kin.u);
    scalar joined=0;
    // The two-gluon triangle with a purely vector neutral end
    // vanishes by reversal. Never construct its three inverse links.
    for (unsigned i=0;boxes.admits_join && i<3;++i) {
        const unsigned j=(i+1)%3,k=(i+2)%3;
        const auto& x=legs[i].polarization;
        const auto& y=legs[j].polarization;
        const auto& p=legs[i].p;
        const auto& q=legs[j].p;
        // Sew two cubic ends into their common transverse dyad. The
        // three terms are the cyclic contractions of the gluon seed.
        const auto a1=inner(x,y),a2=2*inner(x,q),a3=2*inner(y,p);
        const auto w=i==0?kin.s:i==1?kin.u:kin.t;
        ends composite{"G.+",{},{}};
        for (unsigned n=0;n<4;++n) {
            composite.p[n]=p[n]+q[n];
            composite.polarization[n]=a1*(p[n]-q[n])+a2*y[n]-a3*x[n];
        }
        if (sm.particle(legs[3].field).spin2==2) {
            joined+=d.imaginary()*g*axial_join(d,w,kin.n*kin.n,composite.polarization,legs[k],legs[3]);
            continue;
        }
        for (auto& v:composite.polarization) v=v/w;
        const auto tri=cubic_product(d,{composite,legs[k],legs[3]},
                          {w.id,a.integer(0),(kin.n*kin.n).id},ew_sector::fermions);
        joined+=d.imaginary()*g*scalar::get(tri);
    }
    auto formula=[&](scalar x){return amp_expression(a,x.id,{"0","0","0",
                                                             sm.particle(legs[3].field).mass});};
    return {formula(boxes.symmetric),formula(boxes.antisymmetric+joined),
            formula(boxes.antisymmetric),formula(joined)};
}

namespace {
fusion_kinematics transfer_ends(symbolic_input& d,const std::string& key,const std::string& spin) {
    const auto code=gluon_transfer_code(key);
    const auto k=make_neutral_frame(d,code,spin,fusion_axes(key));
    const auto& p=k.legs;
    const auto m=d.mass(p[1].field),n=d.mass(p[3].field);
    const auto e=root_of(k.s),z=scalar::get(arena->atom("LoopCosTheta"));
    // Group the gluons for the color trace and triangle. With both
    // gluons null, these exact products avoid a subtraction at t=0.
    const auto ab=(k.s-m*m)*(k.s-n*n)/(4*k.s);
    const auto t=-2*ab*(1-z),u=m*m*n*n/k.s-2*ab*(1+z);
    return {{p[0],p[2],p[1],p[3]}, {p[1].field,p[3].field},t,k.s,u,e,m,n,
            spin.find('q')!=std::string::npos};
}
} // namespace

fusion_formula sew_gluon_fusion(const model& sm,const std::string& key,const std::string& spin) {
    Algebra a;
    scope active(a);
    symbolic_input d(sm,a);
    const bool crossed=!key.empty() && key.front()=='G';
    const auto [legs,pair,s,t,u,e,m,n,ward]=crossed?transfer_ends(d,key,spin):fusion_ends(d,key,spin);
    if (legs[2].field=="G.+") throw std::invalid_argument("Use sew_gluon_current for three gluons");
    const auto box=four_link_product(d,legs,{0,0,m*m,n*n},s,t,u).symmetric;
    // The two transverse gluon dyads select the scalar or the axial
    // divergence. For scattering the scalar contraction on (x,t) and
    // (y,y) is -1 and +1. The antisymmetric contraction has the same
    // sign on (x,y) and (y,t) after crossing the second gluon. Reversing
    // the charged loop removes the vector current. In the axial product
    // the mass-independent term sums to zero over complete doublets.
    scalar higgs=0,axial=0;
    const bool hh=pair[1]=="h" && pair[0]=="h";
    const bool vv=pair[0]!="h" && pair[1]!="h" && pair[0]!="A.+" && pair[1]!="A.+";
    const bool equal=(spin[0]=='y')==(spin[crossed?2:1]=='y');
    if (!ward && equal && (hh || vv)) {
        const auto mh=d.mass("h");
        const auto tail=hh?d.scalar(3):-scalar::get(d.input.vector_higgs(pair[0]))*
                                      inner(legs[2].polarization,legs[3].polarization);
        for (const auto& name:sew_higgs_cycles(sm,"gg").fermions) {
            const auto& q=sm.particle(name);
            const auto g=d.coupling(q,q,"G.+").first,y=d.coupling(q,q,"h").first;
            const auto mq=d.mass(name),r=mq*mq;
            // Multiply the open spin product into its coefficient
            // before forming the sum. Both s and mq cancel exactly.
            const auto triangle=scalar::get(a.call("LoopPairC",{a.integer(0),a.integer(0),
                a.integer(0),a.integer(0),s.id,r.id,r.id,r.id}));
            higgs+=2*g*g*y*mq*(2-(s-4*r)*triangle);
        }
        higgs=higgs*tail/((s-mh*mh)*16*scalar::get(a.pow(a.atom("Pi"),2)));
        if (crossed && spin[0]=='x') higgs=-higgs;
    }
    if (!ward && !equal && ((pair[0]=="Z" && pair[1]=="h") ||
                            (pair[1]=="Z" && pair[0]=="h"))) {
        const auto& pol=legs[pair[0]=="Z"?2:3].polarization;
        const auto mz=d.mass("Z");
        const auto projection=crossed?inner(legs[0].p,pol)+inner(legs[1].p,pol):
                                        e*(pol[0]+pol[3])/2;
        const auto tail=-scalar::get(d.input.vector_higgs("Z"))*projection/(mz*mz);
        for (const auto& name:sew_higgs_cycles(sm,"gg").fermions) {
            const auto& q=sm.particle(name);
            const auto g=d.coupling(q,q,"G.+").first;
            const auto [l,r]=d.coupling(q,q,"Z");
            const auto q2=d.mass(name)*d.mass(name);
            const auto j=-q2*scalar::get(a.call("LoopPairC",{a.integer(0),a.integer(0),
                a.integer(0),a.integer(0),s.id,q2.id,q2.id,q2.id}));
            axial+=2*g*g*(l-r)*j;
        }
        axial=axial*tail*d.imaginary()*scalar(crossed || spin[0]=='x'?1:-1)/
              (16*scalar::get(a.pow(a.atom("Pi"),2)));
    }
    std::vector<std::string> masses{"0","0",sm.particle(pair[0]).mass,sm.particle(pair[1]).mass};
    if (crossed) std::swap(masses[1],masses[2]);
    auto formula=[&](scalar x){return amp_expression(a,x.id,masses);};
    return {formula(box),formula(higgs),formula(axial),formula(box+higgs+axial)};
}

static scalar_vector_formula scalar_pair(const model& sm,const std::string& vector,
                                         bool longitudinal,bool momentum,ew_sector sector) {
    if ((vector!="W+" && vector!="Z") || sector<ew_sector::bosons || sector>ew_sector::full)
        throw std::invalid_argument("Expected a massive SM vector and a valid sector");
    Algebra a(&sm.algebra());
    scope context(a);
    symbolic_input d(sm,a);
    const auto m=d.mass(vector),h=d.mass("h"),E=h*scalar(.5L);
    const auto k=d.imaginary()*scalar::get(a.call("Power",{(m*m-E*E).id,a.exact(mpq_class(1,2))}));
    std::array<ends,3> legs{};
    legs[0].field="h"; legs[1].field=vector; legs[2].field=sm.antiparticle(vector);
    const auto c=scalar(2)*E*E/(m*m)-scalar(1);
    if (momentum) {
        // Complex on-shell dyads. With outgoing p and q choose
        // X.p=Y.q=X.Y=0 and X.q=Y.p=m. The product of the two
        // crossed sandwiches isolates the momentum coefficient even
        // when c=+1 or -1. No inversion of an LL/TT basis is needed.
        legs[1].p={-m,0,0,-m};
        legs[2].p={-m*c,-m,m*(scalar(1)-c*c),-m*c};
        for (int i=0;i<4;++i) legs[0].p[i]=-legs[1].p[i]-legs[2].p[i];
        legs[1].polarization={0,0,-2,0};
        legs[2].polarization={1,0,scalar(2)*c,1};
    } else {
        legs[0].p={h,0,0,h};
        legs[1].p={-E-k,0,0,-E+k};
        legs[2].p={-E+k,0,0,-E-k};
        if (longitudinal) {
            legs[1].polarization={(k+E)/m,0,0,(k-E)/m};
            legs[2].polarization={(k-E)/m,0,0,(k+E)/m};
        } else legs[1].polarization=legs[2].polarization={0,1,1,0};
    }
    const auto proper=cubic_product(d,legs,{(h*h).id,(m*m).id,(m*m).id},sector);
    const auto dot=momentum?scalar(0):longitudinal?c:scalar(-1);
    const auto tree=scalar::get(d.input.vector_higgs(vector))*dot;
    auto shift=[&](const char* key){return scalar::get(a.atom(key));};
    const bool charged=vector=="W+";
    const auto local=tree*(shift(charged?"DeltaMW2":"DeltaMZ2")/(m*m)-shift("DeltaV")+
                           scalar(.5L)*shift("DeltaZh")+shift(charged?"DeltaWW":"DeltaZZ"));
    auto expr=[&](Id id) {
        return amp_expression(a,id,{sm.particle("h").mass,sm.particle(vector).mass,sm.particle(vector).mass});
    };
    return {vector,sector,expr(tree.id),expr(proper),expr(local.id),expr(a.add({proper,local.id}))};
}


scalar_vector_formula sew_scalar_vectors(const model& sm,const std::string& vector,bool longitudinal,
                                         ew_sector sector) {
    return scalar_pair(sm,vector,longitudinal,false,sector);
}
scalar_vector_formula sew_scalar_vector_momentum(const model& sm,const std::string& vector,
                                                 ew_sector sector) {
    return scalar_pair(sm,vector,false,true,sector);
}

namespace {
using dyad_entries=std::array<scalar,4>;
scalar inner(const dyad_entries& x,const dyad_entries& y) {
    return scalar(.5L)*(x[0]*y[3]+x[3]*y[0]-x[1]*y[2]-x[2]*y[1]);
}
} // namespace

vector_triplet_formula sew_vector_triplet(const model& sm,const std::string& spin,ew_sector sector) {
    if (spin.size()!=3 || spin[0]=='L' || spin[1]=='z' || spin[2]=='z' ||
        spin.find_first_not_of("xyzL")!=spin.npos || sector<ew_sector::bosons || sector>ew_sector::full)
        throw std::invalid_argument("Use a neutral axis x,y,z and two charged axes x,y,L");
    Algebra a(&sm.algebra());
    scope context(a);
    symbolic_input d(sm,a);
    const auto m=d.mass("W+"),h=d.mass("Z"),E=h*scalar(.5L);
    const auto k=d.imaginary()*scalar::get(a.call("Power",{(m*m-E*E).id,a.exact(mpq_class(1,2))}));
    const dyad_entries q{E+k,0,0,E-k},r{E-k,0,0,E+k};
    auto axis=[&](unsigned i)->dyad_entries {
        switch (spin[i]) {
        case 'x': return {0,1,1,0};
        case 'y': return {0,-d.imaginary(),d.imaginary(),0};
        case 'z': return {1,0,0,-1};
        default: return i==1?dyad_entries{(k+E)/m,0,0,(k-E)/m}:
                             dyad_entries{(k-E)/m,0,0,(k+E)/m};
        }
    };
    const auto u=axis(0),x=axis(1),y=axis(2);
    const std::array<ends,3> legs{{
        {"Z",{h,0,0,h},u},{"W-",{-q[0],0,0,-q[3]},x},{"W+",{-r[0],0,0,-r[3]},y}}};
    const auto proper=cubic_product(d,legs,{(h*h).id,(m*m).id,(m*m).id},sector);
    const auto shape=inner(x,y)*(inner(q,u)-inner(r,u))+
        scalar(2)*(inner(x,r)*inner(y,u)-inner(y,q)*inner(x,u));
    const auto gz=scalar::get(d.input.vector_triplet("Z"));
    const auto tree=gz*shape;
    auto shift=[&](const char* key){return scalar::get(a.atom(key));};
    const auto local=tree*(shift("DeltaWeak")+shift("DeltaCosine")+shift("DeltaWW")+
                           scalar(.5L)*shift("DeltaZZ"))+scalar(.5L)*d.e*shape*shift("DeltaAZ");
    auto expr=[&](Id id) {
        return amp_expression(a,id,{sm.particle("Z").mass,sm.particle("W+").mass,sm.particle("W-").mass});
    };
    return {spin,sector,expr(tree.id),expr(proper),expr(local.id),expr(a.add({proper,local.id}))};
}


// A null momentum can remain nonzero at equal masses on the complex
// shell. K=(0,k,ik,0), k=m/2. Let q=p+K, r=-p and p=m 1.
// X is the spin dyad obtained by a rotation-free boost from rest.
vector_triplet_formula sew_photon_triplet(const model& sm,const std::string& spin,ew_sector sector) {
    if (spin.size()!=3 || std::string("tzk").find(spin[0])==spin.npos ||
        spin.find_first_not_of("xyz",1)!=spin.npos || sector<ew_sector::bosons || sector>ew_sector::full)
        throw std::invalid_argument("Use photon axes t,z or k (Ward test) and two spin axes x,y,z");
    Algebra a(&sm.algebra());
    scope context(a);
    symbolic_input d(sm,a);
    const auto m=d.mass("W+"),i=d.imaginary(),half=scalar(.5L);
    const dyad_entries q{m,m,0,m},r{-m,0,0,-m};
    auto axis=[&](unsigned j)->dyad_entries {
        switch (spin[j]) {
        case 'x': return {0,1,1,0};
        case 'y': return {0,-i,i,0};
        case 't': return {1,0,0,1};
        case 'k': return {0,1,0,0};
        default: return {1,0,0,-1};
        }
    };
    const auto u=axis(0),y=axis(2);
    auto x=axis(1);
    x[0]+=half*x[2];x[3]+=half*x[2];x[1]+=half*half*x[2];
    const std::array<ends,3> legs{{
        {"A.+",{0,m,0,0},u},{"W-",{-q[0],-m,0,-q[3]},x},{"W+",{m,0,0,m},y}}};
    const auto proper=cubic_product(d,legs,{a.integer(0),(m*m).id,(m*m).id},sector);
    const auto shape=inner(x,y)*(inner(q,u)-inner(r,u))+
        scalar(2)*(inner(x,r)*inner(y,u)-inner(y,q)*inner(x,u));
    const auto photon=scalar::get(d.input.vector_triplet("A.+"));
    const auto tree=photon*shape;
    auto shift=[&](const char* key){return scalar::get(a.atom(key));};
    const auto local=tree*(shift("DeltaEOverE")+shift("DeltaWW")+half*shift("DeltaAA"))+
                     half*d.gz*shape*shift("DeltaZA");
    auto expr=[&](Id id) {
        return amp_expression(a,id,{"0",sm.particle("W-").mass,sm.particle("W+").mass});
    };
    return {spin,sector,expr(tree.id),expr(proper),expr(local.id),expr(a.add({proper,local.id}))};
}


// Divide out e M once and use three linearly independent projections
// at k=M/2. Charge normalization of the moments is expanded to first order.
static_vector_formula sew_static_vector(const model& sm,ew_sector sector) {
    const auto t=sew_photon_triplet(sm,"tzz",sector);
    const auto z=sew_photon_triplet(sm,"zxz",sector);
    const auto x=sew_photon_triplet(sm,"txx",sector);
    Algebra a(&sm.algebra());
    scope context(a);
    symbolic_input d(sm,a);
    const auto unit=scalar::get(d.input.vector_triplet("A.+"))*d.mass("W+");
    auto read=[&](const vector_triplet_formula& f) {
        return scalar::get(validation_detail::import_expression(a,f.loop))/unit;
    };
    const auto f1=scalar(-.5L)*read(t),f2=scalar(2)*read(z);
    const auto f3=f2-scalar(9)*f1-scalar(4)*read(x);
    const auto dm=f2-scalar(2)*f1;
    auto expr=[&](scalar x) {
        return amp_expression(a,x.id,{"0",sm.particle("W-").mass,sm.particle("W+").mass});
    };
    return {sector,expr(f1),expr(f2),expr(f3),expr(dm),expr(f3-dm)};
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

product_result boson_formula::evaluate(const std::vector<boson_end>& external) const {
    return evaluate(external,model_ew_inputs(storage->sm));
}

product_result boson_formula::evaluate(const std::vector<boson_end>& external,ew_inputs in,
                                       integral::settings opt) const {
    return evaluate(external,in,opt,model_alpha_s(storage->sm));
}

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
