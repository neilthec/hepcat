#include "qed_nlo_matrix.hpp"
#include "qed_nlo_matrix_internal.hpp"

#include <mutex>

namespace hepcat::qed_nlo {
namespace {

using scalar = std::complex<double>;
using spinor = std::array<scalar,2>;
using wave = std::array<spinor,2>;
using p4 = event::value_type;

// Convert physical labels to ordered row and column ends. The convention
// continues to work when crossing a charged pair from final to initial.
struct ordering {
    unsigned rows[2]{}, cols[2]{}, photons[4]{};
    unsigned pairs=0;
    ordering(const std::string& legs, unsigned n) {
        if (legs.size()!=n) throw std::invalid_argument("Wrong QED multiplicity");
        unsigned nr=0, nc=0, np=0;
        for (unsigned i=0;i<n;i++) {
            if (legs[i]=='a' && np<4) photons[np++]=i;
            else if (legs[i]=='e'||legs[i]=='E') {
                if ((i>=2)!=(legs[i]=='E')) {
                    if (nr==2) break;
                    rows[nr++]=i;
                } else {
                    if (nc==2) break;
                    cols[nc++]=i;
                }
            } else break;
        }
        if (nr!=nc || nr+nc+np!=n)
            throw std::invalid_argument("Expected charge-conserving e, E, a labels");
        pairs=nr;
    }
};

inline double dot(const p4& a,const p4& b) {
    return a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3];
}
// The Monte Carlo supplies ordinary real, physical momenta. A loose
// relative tolerance permits rounding after the event generator's boosts.
void check_event(const std::string& legs,const event& p) {
    p4 imbalance{};
    const double E=p[0][0]+p[1][0];
    for(unsigned i=0;i<legs.size();i++) {
        const auto& q=p[i];
        const double m2=legs[i]=='a'?0:1;
        if(!(q[0]>0 && std::isfinite(q[0])
             && std::abs(dot(q,q)-m2)<=1e-8*E*E))
            throw std::invalid_argument("Expected physical momenta in units of the electron mass");
        for(int j=0;j<4;j++) imbalance[j]+=(i<2?1:-1)*q[j];
    }
    for(double x:imbalance) if(std::abs(x)>1e-8*E)
        throw std::invalid_argument("Expected momentum conservation in QED event");
}
inline p4 incoming(const event& p,unsigned i) {
    auto v=p[i];
    if (i>=2) for(auto& x:v) x=-x;
    return v;
}
inline spinor act(const p4& q,int i,const spinor& u,bool dual) {
    double s=i?1:-1;
    scalar xy(s*q[1],(dual?-s:s)*q[2]);
    return {(q[0]+s*q[3])*u[0]+std::conj(xy)*u[1],
            xy*u[0]+(q[0]-s*q[3])*u[1]};
}
inline wave insert(const p4& q,const wave& u,bool dual=false) {
    return {act(q,dual,u[1],dual),act(q,!dual,u[0],dual)};
}
inline wave end_state(const p4& p,int spin,bool row,bool anti) {
    // An orthonormal rest-spin basis is enough for unpolarized rates.
    spinor e{}; e[spin]=1;
    const double norm=1/std::sqrt(2*(1+p[0]));
    wave w;
    for (int i=0;i<2;i++) {
        w[i]=act(p,row?1-i:i,e,row);
        w[i][spin]+=1;
        for(auto& x:w[i]) x*=(anti&&i)?-norm:norm;
    }
    return w;
}
inline scalar pair(const wave& x,const wave& y) {
    return x[0][0]*y[0][0]+x[0][1]*y[0][1]+x[1][0]*y[1][0]+x[1][1]*y[1][1];
}
inline std::array<p4,2> transverse(const p4& p) {
    const double r=std::hypot(p[1],p[2]);
    const double c=r?p[1]/r:1,s=r?p[2]/r:0;
    return {p4{0,c*p[3]/p[0],s*p[3]/p[0],-r/p[0]},p4{0,-s,c,0}};
}

struct end {
    p4 p;
    wave w[2];
    bool dual;
    end(const event& mom,unsigned i,bool row) : p(incoming(mom,i)), dual(row) {
        for (int j=0;j<2;j++) w[j]=end_state(mom[i],j,row,row!=(i>=2));
    }

    wave attach(int spin,const p4& k,const p4& pol) const {
        p4 q;
        for(int i=0;i<4;i++) q[i]=(dual?-1:1)*(p[i]+k[i]);
        const auto x=insert(pol,w[spin],dual);
        auto y=insert(q,x,dual);
        // Use 2p.k, preserving precision for a soft photon.
        const double inv=.5/dot(p,k);
        for(int i=0;i<2;i++) for(int j=0;j<2;j++) y[i][j]=(x[i][j]+y[i][j])*inv;
        return y;
    }
};

template<int N>
double one_pair(const ordering& order,const event& p) {
    end row(p,order.rows[0],true), col(p,order.cols[0],false);
    std::array<p4,2> pol[N];
    wave left[N][2][2],right[N][2][2];
    for(int i=0;i<N;i++) {
        unsigned photon=order.photons[i];
        auto k=incoming(p,photon);
        pol[i]=transverse(p[photon]);
        for(int h=0;h<2;h++) for(int s=0;s<2;s++) {
            left[i][h][s]=row.attach(s,k,pol[i][h]);
            if constexpr(N==3) right[i][h][s]=col.attach(s,k,pol[i][h]);
        }
    }
    double total=0;
    for(int h=0;h<(1<<N);h++) {
        int v[3]={h&1,(h>>1)&1,h>>2};
        scalar sum[2][2]{};
        for(int l=0;l<N;l++) for(int r=0;r<N;r++) if(l!=r) {
            // Two photons need a single attachment. With three the
            // two ends leave exactly one photon in the middle.
            int j=N==2 ? r : 3-l-r;
            for(int b=0;b<2;b++) {
                const auto& source=N==2 ? col.w[b] : right[r][v[r]][b];
                auto y=insert(pol[j][v[j]],source);
                for(int a=0;a<2;a++) sum[a][b]+=pair(left[l][v[l]][a],y);
            }
        }
        for(auto& xs:sum) for(auto x:xs) total+=std::norm(x);
    }
    return total;
}

// Open a pair into its four coefficients in the two-spinor insertion
// basis, then sew to the other pair. Keep the external spin labels until
// after antisymmetrizing. Cache each end once across the two pairings.
using current=std::array<scalar,4>;
inline current join(const wave& r,const wave& c) {
    current a{};
    for(int i=0;i<2;i++) {
        const auto& x=r[i];
        const auto& y=c[1-i];
        const double s=i?1:-1;
        a[0]+=x[0]*y[0]+x[1]*y[1];
        a[1]+=s*(x[0]*y[1]+x[1]*y[0]);
        a[2]+=scalar(0,s)*(x[1]*y[0]-x[0]*y[1]);
        a[3]+=s*(x[0]*y[0]-x[1]*y[1]);
    }
    return a;
}
inline scalar join(const current& x,const current& y) {
    return x[0]*y[0]-x[1]*y[1]-x[2]*y[2]-x[3]*y[3];
}

template<bool radiate>
double two_pairs(const ordering& order,const event& p) {
    const end row[2]={{p,order.rows[0],true},{p,order.rows[1],true}};
    const end col[2]={{p,order.cols[0],false},{p,order.cols[1],false}};
    current bare[2][2][2][2],dressed[2][2][2][2];
    for(int i=0;i<2;i++) for(int j=0;j<2;j++) {
        p4 q;
        for(int k=0;k<4;k++) q[k]=row[i].p[k]+col[j].p[k];
        // Use the momentum of the pair without radiation. For the
        // Born term the two choices coincide, so divide exactly once.
        const double inv=(radiate || !i) ? 1/dot(q,q) : 1;
        for(int a=0;a<2;a++) for(int b=0;b<2;b++) {
            auto x=join(row[i].w[a],col[j].w[b]);
            for(auto& u:x) u*=inv;
            bare[i][j][a][b]=x;
        }
    }
    double total=0;
    for(int h=0;h<(radiate?2:1);h++) {
        if constexpr(radiate) {
            const auto photon=order.photons[0];
            const auto pol=transverse(p[photon])[h];
            const auto k=incoming(p,photon);
            wave left[2][2],right[2][2];
            for(int i=0;i<2;i++) for(int s=0;s<2;s++) {
                left[i][s]=row[i].attach(s,k,pol);
                right[i][s]=col[i].attach(s,k,pol);
            }
            for(int i=0;i<2;i++) for(int j=0;j<2;j++)
                for(int a=0;a<2;a++) for(int b=0;b<2;b++) {
                    auto x=join(left[i][a],col[j].w[b]);
                    auto y=join(row[i].w[a],right[j][b]);
                    for(int u=0;u<4;u++) x[u]+=y[u];
                    dressed[i][j][a][b]=x;
                }
        }
        for(int s=0;s<16;s++) {
            int a=s&1,b=(s>>1)&1;
            int v[2]={(s>>2)&1,s>>3};
            scalar sum{};
            for(int j=0;j<2;j++) {
                int k=1-j;
                auto& x=bare[0][j][a][v[j]];
                auto& y=bare[1][k][b][v[k]];
                const double sign=j?-1:1;
                if constexpr(radiate)
                    sum+=sign*(join(x,dressed[1][k][b][v[k]])+join(dressed[0][j][a][v[j]],y));
                else sum+=sign*join(x,y);
            }
            total+=std::norm(sum);
        }
    }
    return total;
}

double checked(double x) {
    if (!std::isfinite(x)) throw std::domain_error("Nonfinite QED weight");
    return x;
}

} // namespace

double matrix::born(const std::string& legs,const event& p) const {
    const ordering order(legs,4);
    check_event(legs,p);
    if (!order.pairs) return 0;
    return checked((order.pairs==1 ? one_pair<2>(order,p) : two_pairs<false>(order,p))*e2_*e2_/4);
}
double matrix::real(const std::string& legs,const event& p) const {
    const ordering order(legs,5);
    check_event(legs,p);
    return checked((order.pairs==1 ? one_pair<3>(order,p) : two_pairs<true>(order,p))*e2_*e2_*e2_/4);
}

} // namespace hepcat::qed_nlo


namespace hepcat::qed_loop {
namespace {

using tensor_value=std::complex<double>;
extern "C" void hepcat_collier_init();
extern "C" int hepcat_collier_tensors(int,int,tensor_value*,tensor_value*,tensor_value*,tensor_value*,int);

// The offsets after each insertion are k+q_i. COLLIER labels its first
// denominator with q=0 and wants neighboring invariants before diagonals.
struct tensor {
    unsigned d;
    std::vector<tensor_value> data[2];

    tensor(const kernel& k,int rank) : d(rank+1) {
        const unsigned n=k.n;
        std::vector<momentum> p(n);
        std::vector<tensor_value> q,m,s;
        for(unsigned i=0;i<n;i++) {
            m.emplace_back(k.mass2[(i+n-1)%n]);
            if(!i) continue;
            p[i]=k.offset[i-1];
            for(auto v:p[i]) q.emplace_back(v.real());
        }
        for(unsigned w=1;2*w<=n;w++) for(unsigned i=0;i<(2*w==n?w:n);i++) {
            auto a=difference(p[i],p[(i+w)%n]);
            double x=dot(a,a).real();
            // Preserve exact external shells for the IR projection.
            for(double v:{0.,1.}) if(std::abs(x-v)<1e-12) x=v;
            s.emplace_back(x);
        }
        // Massive charges have soft but no collinear poles. With the
        // single-pole marker set to 1 the difference isolates its coefficient.
        for(int b=0;b<2;b++) {
            data[b].resize(d*d*d*d);
            const int status=hepcat_collier_tensors(
                n,rank,q.data(),s.data(),m.data(),data[b].data(),b);
            if(status<0) throw std::runtime_error("COLLIER tensor error "+std::to_string(status));
        }
        for(size_t i=0;i<data[1].size();i++) data[1][i]-=data[0][i];
    }
    value operator()(powers a,int b) const {
        return value(data[b][a[0]+d*(a[1]+d*(a[2]+d*a[3]))]);
    }
};

// Amputate the last source in the same ordered current recursion as for
// the loop. Retain the fermion permutation parity and the common tree phase.
value tree_amplitude(const std::vector<external>& states, real charge) {
    mask all=0,src=0,snk=0,root=0;
    unsigned root_id=0;
    for(unsigned i=0;i<states.size();++i) {
        const auto x=bit(i);
        all|=x;
        if(states[i].type==leg::electron){src|=x;root=x;root_id=i;}
        if(states[i].type==leg::positron) snk|=x;
    }
    if(!root) return 0;
    const mask other=all^root;
    currents rec(states,1);
    value sum=0;
    for(mask row=(other-1)&other;row;row=(row-1)&other) {
        if(count(snk&row)!=count(src&row)+1) continue;
        const mask ph=other^row;
        if(!(ph&(src|snk)) && (ph&(ph-1))) continue;
        const unsigned parity=inversions(row&src,ph&src)
                             +inversions(row&snk,ph&snk)+count(ph&src);
        auto x=insert(rec.get(ph).current.photon,states[root_id].wave);
        const auto v=pair(rec.get(row).current.charged,x);
        sum+=(parity%2?-1.L:1.L)*v;
    }
    return sum*(count(src)%2 ? -1.L:1.L)*charge*charge;
}

struct loop_integrals {
    parameters params;
    std::map<real,coefficients> bubbles;
    std::vector<tensor> integrals;

    explicit loop_integrals(real charge) : params{1,charge,0,32,1} {}

    // All tensors and two-point coefficients depend only on momenta and
    // routing. Compute them once and reuse them across the 16 spin states.
    std::array<value,2> calc(const std::vector<external>& legs) {
        std::vector<leg> types;
        unsigned pairs=0;
        for(auto& l:legs){types.push_back(l.type);pairs+=l.type==leg::electron;}
        currents trees(legs,1);
        std::array<value,2> out{};
        unsigned id=0;
        for_each_cycle(types,[&](const cycle& c){
            const int sign=fermion_sign(c,types);
            std::vector<const tree*> blocks;
            for(auto group:c.blocks) blocks.push_back(&trees.get(group));
            if(blocks.size()==2) {
                if(blocks[0]->type==leg::positron) std::swap(blocks[0],blocks[1]);
                auto p=blocks[0]->p;
                auto s=dot(p,p);
                auto& a=blocks[0]->current;
                auto& b=blocks[1]->current;
                auto [it,fresh]=bubbles.try_emplace(s.real());
                if(fresh) it->second=detail::massless_photon_insertion(s.real());
                const auto& f=it->second;
                if(blocks[0]->type==leg::photon) {
                    out[0]+=real(sign)*(dot(p,a.photon)*dot(p,b.photon)-s*dot(a.photon,b.photon))*f.Pi;
                } else {
                    auto ab=pair(b.charged,insert(p,a.charged));
                    auto bb=pair(b.charged,a.charged);
                    out[0]+=real(sign)*(f.A*ab+f.B*bb);
                    out[1]+=real(sign)*2.L*(ab-bb);
                }
                return;
            }
            // In units e²/(16 pi²), delta Z_2 = -5 - 2 Delta_IR after
            // ultraviolet subtraction at mu=m. The Ward identity supplies
            // the same local term at an open three-point insertion.
            kernel k(c,blocks,params,-5,sign);
            if(id==integrals.size()) {
                const int rank=k.n-std::count(c.links.begin(),c.links.end(),edge::photon);
                integrals.emplace_back(k,rank);
            }
            const auto& t=integrals.at(id++);
            // kernel::terms[0] has already multiplied the numerator by
            // (-1)^n Gamma(n-2). Undo this before tensor contraction.
            const real factor=(k.n%2?-1.L:1.L)/std::tgamma(real(k.n-2));
            std::array<value,2> part{k.local/std::tgamma(real(k.n)),{}};
            if(k.n==3) part[1]=-eval(k.terms[1],{});
            for(int j=0;j<2;j++) {
                for(const auto& term:k.terms[0])
                    part[j]+=factor*term.coefficient*t(term.exponent,j);
                out[j]+=real(k.sign)*part[j];
            }
        });
        for(auto& x:out) x*=std::pow(params.charge,4)*(pairs%2?-1.L:1.L)/(16*pi*pi);
        return out;
    }
};

} // namespace
} // namespace hepcat::qed_loop

namespace hepcat::qed_nlo {

matrix::matrix(const std::string& path,double alpha)
    : e2_(4*double(qed_loop::pi)*alpha) {
    if(!(e2_>0) || !std::isfinite(e2_)) throw std::invalid_argument("Expected a finite positive alpha");
    // The ordinary two-point constructor checks that the minimal emission
    // model and the four-fermion catalogue agree. Only the coupling is
    // required later. No regulator mass from this check enters an event.
    qed_loop::two_point check(model(path,3,"QED",3),model(path,4,"QED",4),
                              {1,std::sqrt(e2_),0.5L,32,1});
}

weight matrix::evaluate(const std::string& legs,const event& p) const {
    namespace q=qed_loop;
    const ordering order(legs,4);
    check_event(legs,p);
    q::external states[4][2];
    for(unsigned i=0;i<4;i++) {
        const auto k=incoming(p,i);
        const bool row=(i>=2)!=(legs[i]=='E');
        for(unsigned h=0;h<2;h++) {
            auto& st=states[i][h];
            for(int j=0;j<4;j++) st.p[j]=k[j];
            if(legs[i]=='a') {
                st.type=q::leg::photon;
                auto pol=transverse(p[i])[h];
                for(int j=0;j<4;j++) st.polarization[j]=pol[j];
            } else {
                st.type=row?q::leg::positron:q::leg::electron;
                const auto x=end_state(p[i],h,row,legs[i]=='E');
                for(int a=0;a<2;a++) for(int b=0;b<2;b++) st.wave[a][b]=x[a][b];
            }
        }
    }
    static std::mutex library;
    const std::lock_guard<std::mutex> guard(library);
    static std::once_flag ready;
    std::call_once(ready,q::hepcat_collier_init);

    const q::real charge=std::sqrt(e2_);
    q::loop_integrals integrals(charge);
    q::real b=0,f=0,r=0;
    std::vector<q::external> external(4);
    for(int h=0;h<16;h++) {
        for(int i=0;i<4;i++) external[i]=states[i][(h>>i)&1];
        const auto tree=q::tree_amplitude(external,charge);
        const auto [loop,ir]=integrals.calc(external);
        b+=std::norm(tree);
        f+=order.pairs ? 2*std::real(std::conj(tree)*loop) : std::norm(loop);
        r+=2*std::real(std::conj(tree)*ir);
    }
    return {checked(b/4),checked(f/4),checked(r/4)};
}

} // namespace hepcat::qed_nlo
