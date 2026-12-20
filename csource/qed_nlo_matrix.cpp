#include "qed_nlo_matrix.hpp"
#include "qed_nlo_matrix_internal.hpp"
#include "sm_scalar_master.hpp"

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
    unsigned rows[max_real_legs/2]{}, cols[max_real_legs/2]{}, photons[max_real_legs]{};
    unsigned pairs=0;
    ordering(const std::string& legs, unsigned n) {
        if (legs.size()!=n || n<4 || n>max_real_legs) throw std::invalid_argument("Wrong QED multiplicity");
        unsigned nr=0, nc=0, np=0;
        for (unsigned i=0;i<n;i++) {
            if (legs[i]=='a') photons[np++]=i;
            else if (legs[i]=='e'||legs[i]=='E') {
                if ((i>=2)!=(legs[i]=='E')) {
                    if (nr==max_real_legs/2) break;
                    rows[nr++]=i;
                } else {
                    if (nc==max_real_legs/2) break;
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
void check_event(const std::string& legs,const event& p,unsigned massive=0,double mass=0) {
    p4 imbalance{};
    const double E=p[0][0]+p[1][0];
    for(unsigned i=0;i<legs.size();i++) {
        const auto& q=p[i];
        const double m2=(massive&(1u<<i))?mass*mass:(legs[i]=='a'?0:1);
        if(!(q[0]>0 && std::isfinite(q[0])
             && std::abs(dot(q,q)-m2)<=1e-8*E*E))
            throw std::invalid_argument("Expected on-shell momenta in the declared mass units");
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

// Sew all charged and neutral subsets once, retaining only their own
// external spin indices. Every leaf can be absent or in one of two states,
// giving at most 3^(n-1) entries after amputating one external electron.
inline wave couple(const current& a,const wave& w,bool dual) {
    wave out;
    for(unsigned i=0;i<2;i++) {
        const double sign=(i!=dual)?1:-1;
        // join() stores the covariant coefficients of the insertion.
        const scalar z=-sign*a[3], x=-sign*a[1], y=scalar(0,dual?sign:-sign)*a[2];
        auto& u=w[1-i];
        out[i]={(a[0]+z)*u[0]+(x-y)*u[1],(x+y)*u[0]+(a[0]-z)*u[1]};
    }
    return out;
}
struct tree_entry {
    wave w;
    current a;
};
struct tree_plan {
    struct split { unsigned a,b; double sign; };
    struct node {
        unsigned subset;
        int charge;
        std::vector<split> terms;
    };
    std::vector<node> nodes;
    std::string labels;
    unsigned base[1u<<max_real_legs]{}, src=0, snk=0, root=0, other=0;
    bool done[1u<<max_real_legs]{};

    explicit tree_plan(const std::string& legs) : labels(legs) {
        unsigned n=legs.size();
        for(unsigned i=0;i<n;i++) if(legs[i]!='a') {
            if((i>=2)!=(legs[i]=='E')) snk|=1u<<i;
            else { src|=1u<<i; root=i; }
        }
        other=((1u<<n)-1)^(1u<<root);
        unsigned stride=1;
        for(unsigned i=0;i<n;i++) if(i!=root) {
            for(unsigned b=0;b<(1u<<i);b++) base[b|(1u<<i)]=base[b]+stride;
            stride*=3;
        }
        build(other);
    }
    int net(unsigned s) const {
        return int(qed_loop::count(src&s))-int(qed_loop::count(snk&s));
    }
    void build(unsigned s) {
        if(done[s]) return;
        done[s]=true;
        node u{s,net(s),{}};
        if((s&(src|snk))==0 && (s&(s-1))) return;
        for(unsigned a=(s-1)&s;a;a=(a-1)&s) {
            unsigned b=s^a;
            if(net(a)!=(u.charge<0?-1:1) ||
               (!(b&(src|snk)) && (b&(b-1)))) continue;
            build(a);
            build(b);
            unsigned swaps=qed_loop::inversions(a&src,b&src)+
                qed_loop::inversions(a&snk,b&snk)+qed_loop::count(b&src);
            u.terms.push_back({a,b,swaps%2?-1.:1.});
        }
        nodes.push_back(std::move(u));
    }

    double evaluate(const event& p,int mask) const {
        // Nonroot legs are absent or in one of two spin states.
        static constexpr unsigned capacity=[]{
            unsigned n=1;
            for(unsigned i=1;i<max_real_legs;++i) n*=3;
            return n;
        }();
        thread_local tree_entry cache[capacity];
        const bool all=mask<0;
        auto entry=[&](unsigned group,unsigned h) -> tree_entry& {
            return cache[base[group]+base[h&group]];
        };
        auto state=[&](unsigned j,unsigned h) {
            return end_state(p[j],h,(snk>>j)&1,labels[j]=='E');
        };
        double total=0;
        const wave source[2]={state(root,0),state(root,1)};
        for(const auto& u:nodes) {
            auto s=u.subset;
            if(!(s&(s-1))) {
                unsigned j=__builtin_ctz(s);
                if(!u.charge) {
                    auto pol=transverse(p[j]);
                    for(unsigned h=0;h<2;h++) for(int i=0;i<4;i++)
                        entry(s,h*s).a[i]=pol[h][i];
                } else for(unsigned h=0;h<2;h++) entry(s,h*s).w=state(j,h);
                continue;
            }
            const bool dual=u.charge<0;
            p4 k{};
            for(unsigned b=s;b;b&=b-1) {
                auto q=incoming(p,__builtin_ctz(b));
                for(int j=0;j<4;j++) k[j]+=(dual?-1:1)*q[j];
            }
            double d=dot(k,k)-(u.charge?1:0);
            if(u.charge && s!=other) {
                // Either side of a two-body cut can contain a soft photon.
                unsigned complement=(other^s)|(1u<<root);
                auto cut=qed_loop::count(s)==2?s:complement;
                if(qed_loop::count(cut)==2) {
                    unsigned i=__builtin_ctz(cut),j=__builtin_ctz(cut&(cut-1));
                    d=2*dot(incoming(p,i),incoming(p,j));
                }
            }
            const double inv=s==other?1:1/d;
            for(unsigned h=mask&s;;h=(h-1)&s) {
                if(!u.charge) {
                    current sum{};
                    for(auto [a,b,sign]:u.terms) {
                        auto v=join(entry(b,h).w,entry(a,h).w);
                        for(unsigned i=0;i<4;i++) sum[i]+=sign*v[i];
                    }
                    for(auto& x:sum) x*=inv;
                    entry(s,h).a=sum;
                } else {
                    wave sum{};
                    for(auto [a,b,sign]:u.terms) {
                        auto v=couple(entry(b,h).a,entry(a,h).w,dual);
                        for(int i=0;i<2;i++) for(int j=0;j<2;j++) sum[i][j]+=sign*v[i][j];
                    }
                    if(s==other) {
                        if(all) for(auto& x:source) total+=std::norm(pair(sum,x));
                        else total=std::norm(pair(sum,source[(mask>>root)&1]));
                    } else {
                        auto v=insert(k,sum,dual);
                        for(int i=0;i<2;i++) for(int j=0;j<2;j++) v[i][j]=(sum[i][j]+v[i][j])*inv;
                        entry(s,h).w=v;
                    }
                }
                if(!all || !h) break;
            }
        }
        return all?total:total*(1u<<labels.size());
    }
};

double tree_weight(const std::string& legs,const event& p,double e2,int mask) {
    const ordering order(legs,legs.size());
    check_event(legs,p);
    if (!order.pairs) return 0;
    double w;
    if (mask<0 && legs.size()==4) w=order.pairs==1 ? one_pair<2>(order,p) : two_pairs<false>(order,p);
    else if (mask<0 && legs.size()==5) w=order.pairs==1 ? one_pair<3>(order,p) : two_pairs<true>(order,p);
    else {
        // A Monte Carlo alternates between Born and real kinematics.
        thread_local std::map<std::string,tree_plan> plans;
        w=plans.try_emplace(legs,legs).first->second.evaluate(p,mask);
    }
    return checked(w*std::pow(e2,int(legs.size())-2)/4);
}

} // namespace

double matrix::born(const std::string& legs,const event& p) const {
    if(legs.size()>max_born_legs) throw std::invalid_argument("Expected 4 to 7 Born legs");
    return tree_weight(legs,p,e2_,-1);
}
double matrix::real(const std::string& legs,const event& p) const {
    if(legs.size()<5) throw std::invalid_argument("Expected 5 to 8 real legs");
    return tree_weight(legs,p,e2_,-1);
}
double matrix::sample_tree(const std::string& legs,const event& p,unsigned mask) const {
    return tree_weight(legs,p,e2_,int(mask&((1u<<max_real_legs)-1)));
}

} // namespace hepcat::qed_nlo


namespace hepcat::qed_loop {
namespace {

using tensor_value=std::complex<double>;
extern "C" void hepcat_collier_init();
extern "C" void hepcat_collier_mode(int);
extern "C" int hepcat_collier_scalar(int,const long double*,long double,long double*);
extern "C" int hepcat_collier_tensors(int,int,tensor_value*,tensor_value*,tensor_value*,tensor_value*,int);

// Symmetric tensor indices ordered by total rank. Multiplying a monomial
// by k_j increments just one component, so no polynomial maps, sorting
// or factorial weights are needed inside the spin sum.
struct monomials {
    powers exponent[210]{};
    unsigned raise[126][4]{};
    unsigned size[7]{};
    unsigned diagonal[4]{};
    monomials() {
        unsigned slot[7][7][7][7]{},n=0;
        for(unsigned r=0;r<=6;r++) {
            for(int i=0;i<=int(r);i++) for(int j=0;i+j<=int(r);j++)
                for(int k=0;i+j+k<=int(r);k++) {
                    int l=r-i-j-k;
                    unsigned p=slot[i][j][k][l]=n++;
                    exponent[p]={static_cast<unsigned char>(i),static_cast<unsigned char>(j),
                                 static_cast<unsigned char>(k),static_cast<unsigned char>(l)};
                }
            size[r]=n;
        }
        for(unsigned i=0;i<size[5];i++) for(unsigned j=0;j<4;j++) {
            auto a=exponent[i];
            a[j]++;
            raise[i][j]=slot[a[0]][a[1]][a[2]][a[3]];
        }
        for(unsigned j=0;j<4;j++) diagonal[j]=raise[raise[0][j]][j];
    }
};
const monomials index;

// Pack a charged pair of two-component spinors or a neutral insertion
// into four coefficients. Charged external processes use m=1. The physical part
// of the loop momentum is four dimensional, as in the parameter method.
namespace fast=qed_nlo;
using word=fast::wave;
inline word pack(const fast::current& a) {
    return {{fast::spinor{a[0],a[1]},fast::spinor{a[2],a[3]}}};
}
inline fast::current unpack(const word& w) {
    return {w[0][0],w[0][1],w[1][0],w[1][1]};
}
struct insertion {
    edge from,to;
    fast::p4 shift;
    word w;
    fast::current a;
    bool row;
    insertion(edge in,edge out,const tree& t,const momentum& p)
        : from(in),to(out),row(t.type==leg::positron) {
        for(unsigned j=0;j<4;j++) {
            shift[j]=(out==edge::backward?-1:1)*p[j].real();
            w[j/2][j%2]=tensor_value(t.current.charged[j/2][j%2]);
            a[j]=tensor_value(t.current.photon[j])*double(metric(j));
        }
    }
    inline word attach(const word& v) const {
        if(from==edge::photon) return fast::couple(unpack(v),w,row);
        if(to!=edge::photon) return fast::couple(a,v,from==edge::backward);
        return pack(from==edge::forward?fast::join(w,v):fast::join(v,w));
    }
};

// Collect the four powers raised by one spinor insertion in place.
// Swapping the two chiral ends and changing the sign of the shift for
// a reversed line is already included in these components.
inline void raise_link(word* out,unsigned i,const word& u,bool dual) {
    auto r=index.raise[i];
    for(int a=0;a<2;a++) {
        auto x=u[1-a][0],y=u[1-a][1];
        double sign=a?1:-1;
        auto& t=out[r[0]][a];
        auto& z=out[r[3]][a];
        auto& l=out[r[1]][a];
        auto& k=out[r[2]][a];
        t[0]+=dual?-x:x;
        t[1]+=dual?-y:y;
        z[0]+=sign*x;
        z[1]-=sign*y;
        l[0]+=sign*y;
        l[1]+=sign*x;
        auto f=tensor_value(0,dual?-sign:sign);
        k[0]-=f*y;
        k[1]+=f*x;
    }
}

struct polynomial_trace {
    tensor_value coeff[210];
    unsigned count;
    polynomial_trace(const cycle& plan,const std::vector<const tree*>& blocks,
                     const std::vector<momentum>& p,unsigned rank,double mass=1,
                     fast::cycle_ports ports={},const std::vector<double>* masses=nullptr)
        : count(index.size[rank]) {
        std::fill_n(coeff,count,tensor_value{});
        std::vector<insertion> ops;
        ops.reserve(blocks.size());
        edge from=plan.links.back();
        for(unsigned i=0;i<blocks.size();i++) {
            ops.emplace_back(from,plan.links[i],*blocks[i],p[i]);
            from=plan.links[i];
        }
        thread_local word work[2][210];
        for(unsigned seed=0;seed<4;seed++) {
            auto in=work[0],out=work[1];
            in[0]={};
            // Both ends of the photon cut are stored covariantly.
            in[0][seed/2][seed%2]=1;
            unsigned degree=0;
            for(unsigned step=0;step<ops.size();++step) {
                const auto& op=ops[step];
                const unsigned n=index.size[degree];
                if (ports.left & plan.blocks[step]) {
                    for (unsigned j=0;j<n;++j) in[j][1]={};
                } else if (ports.axial & plan.blocks[step]) {
                    // Weight the two spinor ends before the neutral insertion.
                    for (unsigned j=0;j<n;++j) for (auto& w:in[j][1]) w=-w;
                }
                if(op.to==edge::photon) {
                    for(unsigned j=0;j<n;j++) out[j]=op.attach(in[j]);
                } else {
                    const bool scalar=ports.scalar & plan.blocks[step];
                    const double m=masses ? (*masses)[step] : mass;
                    const bool dual=op.to==edge::backward;
                    const unsigned add=degree<rank?n:index.size[rank-1];
                    if(degree<rank) ++degree;
                    std::fill_n(out,index.size[degree],word{});
                    for(unsigned j=0;j<n;j++) {
                        const auto x=scalar ? in[j] : op.attach(in[j]);
                        const auto y=fast::insert(op.shift,x,dual);
                        for(int a=0;a<2;a++) for(int b=0;b<2;b++)
                            out[j][a][b]+=m*x[a][b]+y[a][b];
                        if(j<add) raise_link(out,j,x,dual);
                    }
                }
                std::swap(in,out);
            }
            for(unsigned j=0;j<count;j++) coeff[j]+=in[j][seed/2][seed%2];
        }
    }
    // The d-dimensional local terms require only Box(N)(0)/4.
    tensor_value trace() const {
        tensor_value t{};
        for(unsigned j=0;j<4;j++) t+=double(metric(j))*coeff[index.diagonal[j]];
        return t*.5;
    }
};

// The offsets after each insertion are k+q_i. COLLIER labels its first
// denominator with q=0 and wants neighboring invariants before diagonals.
// Below threshold the massive six-point integral has a smooth parameter
// representation even for a coplanar event. Integrating its tensor moments
// directly avoids inverse Gram determinants. Share these moments among all
// external spins. The simplex rule of index r is exact through degree 2r+1.
struct simplex_rule {
    struct node {double x[6], weight;};
    std::vector<node> nodes;
    explicit simplex_rule(int r){
        for(int j=0;j<=r;++j){
            node z{};
            z.weight=std::pow(6.+2*j,2*r+1) /
                (std::pow(4.,r)*std::tgamma(r-j+1.)*std::tgamma(r+j+7.));
            if((r-j)%2)z.weight=-z.weight;
            auto visit=[&](auto&& recur,int i,int left)->void{
                if(i==5){
                    z.x[5]=(2*left+1.)/(6+2*j);
                    nodes.push_back(z);
                    return;
                }
                for(int k=0;k<=left;++k){
                    z.x[i]=(2*k+1.)/(6+2*j);
                    recur(recur,i+1,left-k);
                }
            };
            visit(visit,0,j);
        }
    }
};

struct tensor_moments {
    unsigned prev[210]{},axis[210]{};
    struct pairings {unsigned dst,src,j; int factor;};
    std::vector<pairings> gather;
    tensor_moments() {
        for(unsigned i=0;i<index.size[5];++i)for(unsigned j=0;j<4;++j){
            unsigned k=index.raise[i][j];
            prev[k]=i;axis[k]=j;
        }
        // Choose disjoint pairs of equal indices. Each spatial metric
        // contributes a minus sign. The unpaired factors give (-Q)^a.
        for(unsigned i=0;i<index.size[6];++i){
            auto a=index.exponent[i];
            auto visit=[&](auto&& recur,unsigned d,unsigned src,unsigned pairs,int c)->void{
                if(d==4){gather.push_back({i,src,pairs,c});return;}
                for(unsigned k=0;2*k<=a[d];++k){
                    unsigned t=src;
                    for(unsigned l=0;l<a[d]-2*k;++l)t=index.raise[t][d];
                    recur(recur,d+1,t,pairs+k,c);
                    c=c*(int(a[d])-2*int(k))*(int(a[d])-2*int(k)-1)/(2*int(k)+2);
                    if(d)c=-c;
                }
            };
            visit(visit,0,0,0,1);
        }
    }
};
std::vector<tensor_value> subthreshold_hexagon(const std::vector<momentum>& p){
    static const simplex_rule rule(10);
    static const tensor_moments layout;
    double shift[6][4],s[6];
    for(int i=0;i<6;++i){
        for(int j=0;j<4;++j)shift[i][j]=double(p[i][j].real());
        s[i]=double(dot(p[i],p[i]).real());
    }
    // The integrated loop gives Gamma(4-j) / [(-2)^j D^(4-j)]
    // for each contraction of j disjoint pairs. Sum shells before taking
    // their alternating combination to reduce cancellation.
    long double total[4][210]{};
    double shell[4][210]{},last=0;
    auto flush=[&](){
        for(int j=0;j<=3;++j)for(unsigned k=0;k<index.size[6-2*j];++k){
            total[j][k]+=static_cast<long double>(last)*shell[j][k];
            shell[j][k]=0;
        }
    };
    for(auto& z:rule.nodes){
        if(z.weight!=last){flush();last=z.weight;}
        double x[4]{},D=1;
        for(int i=1;i<6;++i){
            D-=z.x[i]*s[i];
            for(int j=0;j<4;++j)x[j]-=z.x[i]*shift[i][j];
        }
        D+=x[0]*x[0]-x[1]*x[1]-x[2]*x[2]-x[3]*x[3];
        const double u=1/D,v=u*u,w[4]={6*v*v,-u*v,.25*v,-.125*u};
        double powers[210];
        powers[0]=1;
        for(unsigned i=1;i<210;++i)powers[i]=x[layout.axis[i]]*powers[layout.prev[i]];
        for(int j=0;j<=3;++j)for(unsigned k=0;k<index.size[6-2*j];++k)
            shell[j][k]+=w[j]*powers[k];
    }
    flush();
    std::vector<tensor_value> result(210);
    for(auto& g:layout.gather)result[g.dst]+=double(g.factor*total[g.j][g.src]);
    return result;
}


struct tensor {
    unsigned d;
    std::vector<tensor_value> data[2];

    bool infrared=false;
    std::vector<momentum> offset;
    tensor(const cycle& plan,const std::vector<const tree*>& blocks,int rank,double mass=1,
           const std::vector<double>* masses=nullptr) : d(rank+1) {
        const unsigned n=blocks.size();
        momentum shift{};
        for(auto b:blocks) {
            add(shift,b->p);
            offset.push_back(shift);
        }
        std::vector<momentum> p(n);
        std::vector<tensor_value> q,m,s;
        for(unsigned i=0;i<n;i++) {
            const auto previous=(i+n-1)%n;
            const auto m0=masses ? (*masses)[previous] : mass;
            m.emplace_back(plan.links[previous]==edge::photon?0:m0*m0);
            if(!i) continue;
            p[i]=offset[i-1];
            for(auto v:p[i]) q.emplace_back(v.real());
        }
        for(unsigned w=1;2*w<=n;w++) for(unsigned i=0;i<(2*w==n?w:n);i++) {
            auto a=difference(p[i],p[(i+w)%n]);
            double x=dot(a,a).real();
            // Preserve exact external shells for the IR projection.
            for(double v:{0.,1.}) if(std::abs(x-v)<1e-12) x=v;
            s.emplace_back(x);
        }
        // For center-of-mass energy up to one electron mass,
        // D >= 3/4. This is the low-energy region where cancellation
        // in six-photon scattering makes tensor reduction delicate.
        if(mass==1 && n==6 && rank==6 && std::all_of(s.begin(),s.end(),
                [](tensor_value x){return std::abs(x)<=1.00000001;})){
            data[0]=subthreshold_hexagon(p);
            return;
        }
        // With a massive charge only an exchanged photon touching
        // two on-shell external charges can support a soft singularity.
        for(unsigned i=0;i<n;i++) {
            if(plan.links[i]==edge::photon && count(plan.blocks[i])==1 &&
               count(plan.blocks[(i+1)%n])==1) infrared=true;
        }
        const int marker=4096;
        std::vector<tensor_value> dense(d*d*d*d);
        for(int b=0;b<=(infrared?1:0);b++) {
            const int status=hepcat_collier_tensors(
                n,rank,q.data(),s.data(),m.data(),dense.data(),b*marker);
            if(status<0) throw std::runtime_error("COLLIER tensor error "+std::to_string(status));
            data[b].resize(index.size[rank]);
            for(unsigned i=0;i<data[b].size();i++) {
                auto a=index.exponent[i];
                auto v=dense[a[0]+d*(a[1]+d*(a[2]+d*a[3]))];
                data[b][i]=b?(v-data[0][i])/double(marker):v;
            }
        }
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
    return sum*(count(src)%2 ? -1.L:1.L)*std::pow(charge,int(states.size())-2);
}

struct loop_integrals {
    parameters params;
    std::map<real,coefficients> bubbles;
    std::vector<tensor> integrals;

    const bool reroute;
    const double mass;
    fast::cycle_ports ports{};
    std::vector<unsigned> origins;

    loop_integrals(real charge,bool alternate,double m=1)
        : params{m,charge,0,32,1},reroute(alternate),mass(m) {}

    // A cyclic rotation only translates the integration variable. Prefer
    // an origin on an exchanged soft photon, then minimize the product
    // of 1+|shift|^2 on the charged links (in units of the lepton mass).
    // Long shifts otherwise enter high powers in the tensor contraction.
    static unsigned origin(const cycle& c,currents& trees) {
        unsigned n=c.blocks.size(),best=0;
        bool soft=false;
        real best_cost=std::numeric_limits<real>::infinity();
        for(unsigned i=0;i<n;i++) {
            const auto previous=(i+n-1)%n;
            const bool at_soft=c.links[previous]==edge::photon &&
                count(c.blocks[previous])==1 && count(c.blocks[i])==1;
            if(soft && !at_soft)continue;
            momentum k{};
            real cost=1;
            for(unsigned j=0;j<n-1;++j) {
                const auto link=(i+j)%n;
                add(k,trees.get(c.blocks[link]).p);
                if(c.links[link]==edge::photon)continue;
                real t=0;
                for(auto v:k)t+=std::norm(v);
                cost*=1+t;
            }
            if(at_soft!=soft || cost<best_cost) {
                best=i;
                soft=at_soft;
                best_cost=cost;
            }
        }
        return best;
    }

    // All tensors and two-point coefficients depend only on momenta and
    // routing. Compute them once and reuse them across all spin states.
    std::array<value,2> calc(const std::vector<external>& legs) {
        std::vector<leg> types;
        unsigned pairs=0;
        for(auto& l:legs){types.push_back(l.type);pairs+=l.type==leg::electron;}
        currents trees(legs,1);
        std::array<value,2> out{};
        unsigned id=0;
        unsigned route=0;
        for_each_cycle(types,[&](const cycle& original){
            const int sign=fermion_sign(original,types);
            cycle rotated;
            unsigned shift=0;
            if(reroute && original.blocks.size()>=4) {
                if(route==origins.size())origins.push_back(origin(original,trees));
                shift=origins[route++];
                if(shift) {
                    rotated=original;
                    std::rotate(rotated.blocks.begin(),rotated.blocks.begin()+shift,rotated.blocks.end());
                    std::rotate(rotated.links.begin(),rotated.links.begin()+shift,rotated.links.end());
                }
            }
            const auto& c=shift?rotated:original;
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
            // Closed odd cycles never enter. Retain both orientations of an
            // even loop for the cancellation-sensitive light-by-light sum.
            const unsigned n=blocks.size();
            const unsigned rank=n-std::count(c.links.begin(),c.links.end(),edge::photon);
            // Through seven external legs a surviving charged cycle has
            // rank at most six. Closed odd cycles cancel in the planner.
            if(rank>6) throw std::logic_error("Unsupported QED tensor rank");
            const bool closed=rank==n;
            std::vector<double> masses;
            if (ports.change) {
                // Follow the directed line cyclically starting just
                // after the first flavor transition, independent of routing.
                masses.assign(n,mass);
                unsigned i=0;
                while (i<n && !(c.blocks[i]&ports.change)) ++i;
                if (i==n) throw std::logic_error("Missing flavor transition");
                do {
                    masses[i]=ports.partner_mass;
                    i=(i+1)%n;
                } while (!(c.blocks[i]&ports.left));
            }
            const auto* links=masses.empty()?nullptr:&masses;
            if(id==integrals.size()) integrals.emplace_back(c,blocks,rank,mass,links);
            const auto& t=integrals.at(id++);
            polynomial_trace poly(c,blocks,t.offset,rank,mass,ports,links);
            tensor_value finite{},pole{};
            for(unsigned j=0;j<poly.count;j++) {
                finite+=poly.coeff[j]*t.data[0][j];
                if(t.infrared) pole+=poly.coeff[j]*t.data[1][j];
            }
            // The local terms match the d-dimensional subtraction in
            // kernel. The on-shell vertex counterterm is -5 - 2 Delta_IR
            // at mu=m; its remaining finite conversion is -1. The box
            // needs the same probes at zero shifts through rank two.
            if(n==3) {
                auto x=poly.trace();
                finite-=3.*x;
                pole-=x;
            } else if(closed && n==4) {
                // This is the universal local UV term. Its auxiliary
                // vacuum trace has unit mass, including for massless loops.
                fast::cycle_ports vacuum{};
                vacuum.scalar=ports.scalar;
                polynomial_trace zero(c,blocks,std::vector<momentum>(4),2,1,vacuum);
                // At leading rank the left pair selects one of the two
                // ends. Its odd trace cancels against the reversed order.
                finite+=(zero.trace()-zero.coeff[0])/(ports.left ? 12. : 6.);
            }
            const real factor=sign*(closed?-1.:1.);
            out[0]+=factor*value(finite);
            out[1]+=factor*value(pole);
        });
        for(auto& x:out) x*=std::pow(params.charge,int(legs.size()))*(pairs%2?-1.L:1.L)/(16*pi*pi);
        return out;
    }
};

} // namespace
} // namespace hepcat::qed_loop

namespace hepcat::qed_nlo {

namespace {
std::unique_lock<std::mutex> lock_integrals() {
    static std::mutex library;
    std::unique_lock<std::mutex> lock(library);
    static std::once_flag ready;
    std::call_once(ready,qed_loop::hepcat_collier_init);
    return lock;
}
} // namespace

void check_pair_event(const event& p,unsigned massive,double mass) {
    if (massive>=16 || qed_loop::count(massive)!=2 || !std::isfinite(mass) || mass<0)
        throw std::invalid_argument("Expected two valid equal-mass slots");
    check_event("aaaa",p,massive,mass);
}

// A closed loop has no tree against which to interfere. Expose the
// complex coefficients so different species can interfere with each
// other, using the same transverse axes and helicity order for all.
std::vector<std::complex<double>> vector_cycle(const event& p,unsigned n,
        double mass,bool alternate,cycle_ports ports,std::vector<std::complex<double>>* scalar_products) {
    namespace q=qed_loop;
    const auto massive=ports.massive;
    const auto axial=ports.axial;
    const auto mz=ports.external_mass;
    if ((n!=4 && n!=6) || !std::isfinite(mass) || mass<0 || (mass==0 && n!=4))
        throw std::invalid_argument("Unsupported vector cycle multiplicity or mass");
    const auto nz=q::count(massive);
    if ((ports.scalar && (ports.scalar!=massive || nz!=2 || axial || ports.left)) ||
        (ports.left && (ports.left!=massive || nz!=2 || axial || q::count(ports.change)!=1 ||
                        !(ports.change&ports.left) || !std::isfinite(ports.partner_mass) ||
                        ports.partner_mass<0)) || (ports.change && !ports.left) ||
        (massive>>n) || nz>2 || (axial && (axial!=massive || nz!=2)) ||
        (scalar_products && (nz!=2 || n!=4)) ||
        (massive && (n!=4 || !(mz>0 && std::isfinite(mz)))))
        throw std::invalid_argument("Invalid neutral mass or slot");
    check_event(std::string(n,'a'),p,massive,mz);
    auto guard=lock_integrals();
    q::hepcat_collier_mode(alternate ? 2 : 1);
    q::loop_integrals integrals(1,alternate,mass);
    std::vector<q::external> states(n);
    integrals.ports=ports;
    std::vector<std::complex<double>> out((1u<<(n-nz))*(ports.scalar?1:nz==2?9:nz==1?3:1));
    if (scalar_products) scalar_products->resize(out.size());
    for (unsigned h=0;h<out.size();++h) {
        unsigned code=h;
        for (unsigned i=n;i-->0;) {
            const auto k=incoming(p,i);
            const bool z=massive&(1u<<i);
            auto& st=states[i];
            st.type=q::leg::photon;
            for (unsigned j=0;j<4;++j) st.p[j]=k[j];
            if (ports.scalar&(1u<<i)) continue;
            const unsigned count=z ? 3 : 2;
            const int sign=int(2*(code%count)/(count-1))-1;
            code/=count;
            auto dir=p[i];
            const double length=std::hypot(dir[1],dir[2],dir[3]);
            if (z) {
                if (length==0) dir[3]=1;
                dir[0]=length==0 ? 1 : length;
            }
            const auto pol=transverse(dir);
            for (unsigned j=0;j<4;++j) {
                if (sign) st.polarization[j]=q::value(pol[0][j],(i<2?sign:-sign)*pol[1][j])/std::sqrt(2.L);
                else st.polarization[j]=(j ? dir[j]*p[i][0]/dir[0] : length)/mz;
            }
        }
        if (scalar_products) {
            unsigned g[2]{},z[2]{},gi=0,zi=0;
            for (unsigned i=0;i<n;++i) {
                if (massive&(1u<<i)) z[zi++]=i;
                else g[gi++]=i;
            }
            const auto& a=states[g[0]];
            const auto& b=states[g[1]];
            const auto tensor=q::dot(a.p,b.p)*q::dot(a.polarization,b.polarization)
                            - q::dot(a.p,b.polarization)*q::dot(b.p,a.polarization);
            (*scalar_products)[h]=ports.scalar ? tensor :
                tensor*q::dot(states[z[0]].polarization,states[z[1]].polarization);
        }
        const auto result=integrals.calc(states);
        if (!q::finite(result[0]) || result[1]!=q::value{})
            throw std::runtime_error("Unresolved closed fermion cycle");
        out[h]=result[0];
    }
    return out;
}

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
    return evaluate_spins(legs,p,-1);
}
weight matrix::sample(const std::string& legs,const event& p,unsigned mask) const {
    return evaluate_spins(legs,p,int(mask&((1u<<max_born_legs)-1)));
}
std::vector<weight> matrix::helicities(const std::string& legs,const event& p) const {
    std::vector<weight> result;
    evaluate_spins(legs,p,-1,&result);
    return result;
}

weight matrix::evaluate_spins(const std::string& legs,const event& p,int spin_mask,
                              std::vector<weight>* hel,reduction method) const {
    namespace q=qed_loop;
    const unsigned n=legs.size();
    if (n>max_born_legs) throw std::invalid_argument("Expected 4 to 7 virtual legs");
    const ordering order(legs,n);
    check_event(legs,p);
    if (hel) hel->resize(1u<<n);
    if (!order.pairs && n%2) return {}; // charge conjugation
    q::external states[max_born_legs][2];
    for(unsigned i=0;i<n;i++) {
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
        if (!hel) continue;
        // Rotate the two external states once per leg. Outgoing
        // polarization vectors are conjugated. A positron of helicity h
        // uses the opposite two-spinor eigenspace from an electron of h.
        const auto a=states[i][0],b=states[i][1];
        for(unsigned h=0;h<2;++h) {
            auto& st=states[i][h];
            if (legs[i]=='a') {
                const q::value ih(0,(i>=2?-1:1)*(h?1:-1));
                for(unsigned j=0;j<4;++j)
                    st.polarization[j]=(a.polarization[j]+ih*b.polarization[j])/std::sqrt(2.L);
            } else {
                const q::real x=p[i][1],y=p[i][2],z=p[i][3];
                const auto xy=std::hypot(x,y),t=std::atan2(xy,z)/2;
                const q::value phase=xy ? q::value{x,y}/xy : q::value{1};
                const auto c=std::cos(t),s=std::sin(t);
                q::spinor u=(bool(h)!=(legs[i]=='E')) ? q::spinor{c,s*phase}
                                                     : q::spinor{-s*std::conj(phase),c};
                if(row) for(auto& v:u) v=std::conj(v);
                for(unsigned j=0;j<2;++j) for(unsigned l=0;l<2;++l)
                    st.wave[j][l]=u[0]*a.wave[j][l]+u[1]*b.wave[j][l];
            }
        }
    }
    auto guard=lock_integrals();
    // COLLIER stores the selected backend globally. Set it for every
    // event under the same lock as the integrals, including after errors.
    q::hepcat_collier_mode(method==reduction::standard ? 1 : 2);

    const q::real charge=std::sqrt(e2_);
    q::loop_integrals integrals(charge,method==reduction::translated);
    q::real b=0,f=0,r=0;
    std::vector<q::external> external(n);
    const unsigned spins=spin_mask<0?(1u<<n):1;
    for(unsigned state=0;state<spins;state++) {
        const unsigned h=spin_mask<0?state:unsigned(spin_mask);
        for(unsigned i=0;i<n;i++) external[i]=states[i][(h>>(hel?n-1-i:i))&1];
        const auto tree=q::tree_amplitude(external,charge);
        const auto [loop,ir]=integrals.calc(external);
        const auto born=std::norm(tree);
        const auto finite=order.pairs ? 2*std::real(std::conj(tree)*loop) : std::norm(loop);
        const auto pole=2*std::real(std::conj(tree)*ir);
        if(hel) (*hel)[h]={checked(born),checked(finite),checked(pole)};
        b+=born;
        f+=finite;
        r+=pole;
    }
    const auto norm=q::real(1u<<n)/(4*spins);
    return {checked(b*norm),checked(f*norm),checked(r*norm)};
}

} // namespace hepcat::qed_nlo

namespace hepcat::sm_loop {

std::complex<long double> collier_scalar_master(
    const std::vector<long double>& invariants, long double m2) {
    if (invariants.size()!=3 && invariants.size()!=6)
        throw std::invalid_argument("Supply three C0 or six D0 invariants");
    if (!std::isfinite(m2) || m2<=0)
        throw std::invalid_argument("The equal internal squared mass must be positive and finite");
    unsigned nonzero=0;
    long double last=0;
    for (auto s : invariants) {
        if (!std::isfinite(s)) throw std::invalid_argument("Nonfinite scalar integral invariant");
        if (s!=0) { ++nonzero; last=s; }
    }

    // COLLIER excludes these degenerate kinematics. With no invariant the
    // simplex contributes its volume. With only one nonzero invariant s,
    // D0 = integral_0^1 t^2 dt / (2 m^4 (1 - x + x t^2)), x = (s+i0)/(4 m^2).
    if (!nonzero) return invariants.size()==3 ? -0.5L/m2 : 1.L/(6*m2*m2);
    if (invariants.size()==6 && nonzero==1) {
        const long double x=last/(4*m2);
        if (std::abs(x)<0.1L) {
            long double sum=1.L/6, term=sum;
            for (unsigned k=0;k<40;++k) {
                term*=2*(k+1)*x/(2*k+5);
                if (sum+term==sum) break;
                sum+=term;
            }
            return sum/(m2*m2);
        }
        using z=std::complex<long double>;
        const auto root=std::sqrt(z(x,0.L));
        return (1.L-std::sqrt(z(1-x,-0.L))*std::asin(root)/root)/(2*x*m2*m2);
    }

    // Scalar and tensor routines share COLLIER's global state, including
    // the mode selected by the previous event.
    auto guard=qed_nlo::lock_integrals();
    qed_loop::hepcat_collier_mode(1);
    long double out[2];
    const int status=qed_loop::hepcat_collier_scalar(
        int(invariants.size()),invariants.data(),m2,out);
    if (status<0 || !std::isfinite(out[0]) || !std::isfinite(out[1]))
        throw std::runtime_error("COLLIER scalar integral failed, status "+std::to_string(status));
    return {out[0],out[1]};
}

} // namespace hepcat::sm_loop
