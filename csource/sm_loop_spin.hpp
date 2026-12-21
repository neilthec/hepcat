#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace hepcat::sm_loop {

// The numerical and symbolic paths close the same spin products. Input
// supplies the model, coefficients and imaginary unit. P is a polynomial
// in loop entries. V holds the four entries of each external dyad.
template<class Input, class End, class R, class P, class V=std::array<R,4>>
struct spin_products {
    static R sq(const R& x) { return x*x; }
    static void require(bool ok,const char* why) {
        if (!ok) throw std::invalid_argument(why);
    }

    // Four dyad entries and the length t of the orthogonal part of the loop
    // momentum. The latter is only an integration variable, never an external end.
    struct word {
        std::array<P,5> x;
        word()=default;
        explicit word(const V& p) { for (unsigned j=0;j<4;++j) x[j]=P(p[j]); }
        static word moving(const V& shift) {
            word a(shift);
            for (unsigned j=0;j<5;++j) a.x[j]+=P::variable(j);
            return a;
        }
        friend word operator+(word a,const word& b) {
            for (unsigned j=0;j<5;++j) a.x[j]+=b.x[j];
            return a;
        }
        friend word operator-(word a,const word& b) {
            for (unsigned j=0;j<5;++j) a.x[j]-=b.x[j];
            return a;
        }
        friend word operator*(const P& w,word a) {
            for (auto& b:a.x) b=w*b;
            return a;
        }
    };
    static P dot(const word& a,const word& b) {
        return R(.5L)*(a.x[0]*b.x[3]+a.x[3]*b.x[0]-a.x[1]*b.x[2]-a.x[2]*b.x[1])-a.x[4]*b.x[4];
    }

    // Act on a two-component column with the momentum or its adjugate.
    using column=std::array<P,2>;
    static column act(const word& m,unsigned i,const column& c) {
        const auto& x=m.x;
        if (i) return {x[3]*c[0]-x[1]*c[1],x[0]*c[1]-x[2]*c[0]};
        return {x[0]*c[0]+x[1]*c[1],x[2]*c[0]+x[3]*c[1]};
    }
    struct position {
        std::string in,out; // species along the circuit
        word before,after;
        std::vector<const End*> ends;
    };

    // A scalar preserves a spinor end. A vector flips it. Between two
    // insertions a like-end spin sum gives m and an unlike-end sum gives L.
    // Two unpaired orthogonal momenta give -t^2. Between them the angle and
    // square couplings interchange, with opposite signs on the two columns.
    // The even trace is evaluated with anticommuting chiral labels. Do not
    // assign a scheme-independent value to an anomalous odd chiral trace.
    static P matter(const Input& d,const std::vector<position>& path,bool trace_outside=false) {
        require(!path.empty(),"Expected a closed matter loop");
        const auto& first=d.sm.particle(path.front().in);
        const bool reverse=first.name!=path.front().in;
        unsigned gluons=0;
        struct insertion { word q,a; R mass,g[2]; bool scalar; };
        std::vector<insertion> sequence;
        sequence.reserve(path.size());
        for (std::size_t j=0;j<path.size();++j) {
            const auto& p=path[reverse?path.size()-1-j:j];
            const auto& external=*p.ends.at(0);
            const auto& from=d.sm.particle(reverse?p.out:p.in);
            const auto& to=d.sm.particle(reverse?p.in:p.out);
            const auto [left,right]=d.coupling(from,to,external.field);
            sequence.push_back({reverse?P(R(-1))*p.before:p.after,word(external.polarization),
                                d.mass(to.name),{left,right},external.field=="h"});
            gluons+=d.sm.particle(external.field).name=="G.+";
        }
        require(trace_outside || gluons<=2,"Supply an ordered color trace for more than two gluons");
        if (gluons==1) return {}; // trace of one generator
        const auto imaginary=d.imaginary();
        P sum;
        using spin=std::array<std::array<column,2>,2>; // orthogonal parity, spinor end
        for (unsigned start:{0u,1u}) for (unsigned i:{0u,1u}) {
            spin w{};
            w[0][start][i]=P(R(1));
            for (const auto& a:sequence) {
                spin next{};
                for (unsigned parity:{0u,1u}) for (unsigned end:{0u,1u}) {
                    const auto& col=w[parity][end];
                    if (col[0].terms.empty() && col[1].terms.empty()) continue;
                    const unsigned k=a.scalar?end:1-end;
                    auto u=a.scalar?col:act(a.a,k,col);
                    for (auto& val:u) val=a.g[end^parity]*std::move(val);
                    const auto v=act(a.q,1-k,u);
                    for (unsigned b:{0u,1u}) {
                        next[parity][1-k][b]+=v[b];
                        next[parity][k][b]+=a.mass*u[b];
                        next[1-parity][k][b]+=(k?imaginary:-imaginary)*(a.q.x[4]*u[b]);
                    }
                }
                w=std::move(next);
            }
            sum+=w[0][start][i];
        }
        return trace_outside?sum:(gluons?R(.5L):R(first.color))*sum;
    }

    static bool charged(const std::string& field) { return field=="W+" || field=="W-"; }
    static R neutral_coupling(const Input& d,const std::string& field) {
        if (field=="Z") return d.gz;
        require(d.sm.particle(field).name=="A.+","Unsupported gauge product");
        return d.e;
    }
    static std::string opposite(const Input& d,const std::string& x) {
        return charged(x)?d.sm.antiparticle(x):x;
    }

    // After opening the charged spin sums, the cyclic product acts linearly
    // on the incoming dyad. The second coefficient multiplies an orthogonal
    // direction transverse to the loop as well as all the external dyads.
    // Store the longitudinal part separately until the next contraction.
    // This avoids forming powers of loop momentum which cancel identically.
    struct state { word u; P scalar,transverse,longitudinal; };
    static state step(const Input& d,const position& p,const state& src) {
        const auto& a=*p.ends.at(0);
        const bool sa=a.field=="h",si=p.in=="h",so=p.out=="h";
        const auto u=src.longitudinal.terms.empty()?src.u:src.u+src.longitudinal*p.before;
        const word x(a.polarization);
        state v;
        bool projected=false;
        if (p.ends.size()==1 && !sa && !si && !so) {
            const auto neutral=charged(a.field)?(charged(p.in)?p.out:p.in):a.field;
            const auto positive=charged(a.field) ? a.field=="W+" : p.in=="W+";
            const R g=neutral_coupling(d,neutral)*R(positive==charged(p.in)?1:-1);
            const word k(a.p);
            const auto common=g*dot(x,p.before+p.after);
            v.u=common*u+(g*dot(x,u))*(k-p.before)-(g*dot(p.after+k,u))*x;
            v.transverse=common*src.transverse;
            if (d.sm.particle(p.out).mass!="0" && !src.longitudinal.terms.empty()) {
                // Q=P+k and V is the minimal cubic spin product above.
                // Q.V(P) = g (k^2 X.Q - (X.k)(Q.k)). Both P and Q carry
                // the same loop momentum. This identity needs no shell.
                const auto base=common*src.u+(g*dot(x,src.u))*(k-p.before)
                                      -(g*dot(p.after+k,src.u))*x;
                const auto joined=g*(dot(k,k)*dot(x,p.after)-dot(x,k)*dot(p.after,k));
                v.longitudinal=(R(-1)/sq(d.mass(p.out)))*
                               (dot(p.after,base)+src.longitudinal*joined);
                projected=true;
            }
        } else if (p.ends.size()==2 && !sa && !si && !so && p.ends[1]->field!="h") {
            const auto& b=*p.ends[1];
            const word y(b.polarization);
            const std::string names[]{a.field,b.field,p.in,opposite(d,p.out)};
            // Pair the two charged ports (or the two like charges). The local
            // term uses the same two crossed dyads as the tree sewing product.
            unsigned partner=0;
            R g=R(1);
            const bool four=std::all_of(names,names+4,charged);
            if (four) g=-(sq(d.e)+sq(d.gz));
            else for (const auto& name:names) if (!charged(name)) g=g*neutral_coupling(d,name);
            for (unsigned i=1;i<=3;++i)
                if (four ? names[i]==names[0] : charged(names[i])==charged(names[0])) partner=i;
            require(partner!=0,"Incompatible four-vector product");
            const auto k=g*dot(x,y);
            v.u=(R(partner==1?-2:1)*k)*u+
                (R(partner==2?-2:1)*g*dot(x,u))*y+(R(partner==3?-2:1)*g*dot(y,u))*x;
            v.transverse=(R(partner==1?-2:1)*k)*src.transverse;
        } else {
            const unsigned n=unsigned(p.ends.size()+2);
            const bool sb=n==3 || p.ends[1]->field=="h";
            if (si && so && sa && sb) v.scalar=d.scalar(n)*src.scalar;
            else {
                const R mass=d.mass(!si?p.in:!so?p.out:!sa?a.field:p.ends[1]->field);
                const R k=R(2)*sq(mass)/(n==3?d.v:sq(d.v));
                const word ext=sa && !sb?word(p.ends[1]->polarization):x;
                if (!si && !so) {
                    v.u=P(k)*u;
                    v.transverse=k*src.transverse;
                } else if (si && so) v.scalar=-k*dot(x,word(p.ends[1]->polarization))*src.scalar;
                else if (si) v.u=(k*src.scalar)*ext;
                else v.scalar=-k*dot(ext,u);
            }
        }
        // The two symmetric spin sums give u - P(P,u)/m^2 on a massive link.
        if (!so && !projected && d.sm.particle(p.out).mass!="0")
            v.longitudinal=(R(-1)/sq(d.mass(p.out)))*dot(p.after,v.u);
        return v;
    }

    static P bosons(const Input& d,const std::vector<position>& path) {
        require(!path.empty(),"Expected a closed boson loop");
        P trace;
        const bool scalar=path.front().in=="h";
        for (unsigned i=0;i<(scalar?1u:6u);++i) {
            state u;
            if (scalar) u.scalar=P(R(1));
            else if (i==5) u.transverse=P(R(1));
            else u.u.x[i]=P(R(1));
            for (const auto& p:path) u=step(d,p,u);
            if (scalar) trace+=u.scalar;
            else if (i==5) trace+=(P(R(-1))-R(2)*P::variable(5))*u.transverse;
            else trace+=u.u.x[i]+u.longitudinal*path.back().after.x[i];
        }
        return trace;
    }
};

} // namespace hepcat::sm_loop
