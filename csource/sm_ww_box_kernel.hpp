#pragma once
#include "sm_ww_current_kernel.hpp"
#include "sm_open_cycle.hpp"

namespace hepcat::sm_loop::ww_detail {
using namespace dyad_moments;

template<class T,class Get>
auto box_paths(const model& sm,const std::string& beam,Algebra& a,Get get) {
    symbolic::inputs d(sm,a);
    loop_sewing::planner plan(sm);
    loop_sewing::options opt;
    opt.proper_only=true;
    std::vector<open_cycle::path<T>> out;
    // Basis p, q, Q. The fourth momentum R=p+q-Q.
    const auto p=basis(1),q=basis(2),Q=basis(3);
    const std::vector<boson_cycle::leg> external{
        {beam,10,p},{sm.antiparticle(beam),11,q},{"W+",8,(-1)*Q},{"W-",9,Q-p-q}};
    plan.for_each_cycle({beam,sm.antiparticle(beam),"W+","W-"},[&](const auto& c) {
        out.emplace_back(sm,d,get,plan,c,external);
        return true;
    },opt);
    return out;
}

// Express every difference of shifts in {p,q,Q}, where p^2=q^2=m^2,
// Q^2=R^2=w. Supplying exact external squares is essential in the
// infrared integrals with a light charged beam.
template<class T> struct box_invariants {
    T s,t,u,m,w;
    box_invariants(const input<T>& k,T s,T z):s(s),t(transfer(s,z,k.mass,k.mw)),
        u(transfer(s,-z,k.mass,k.mw)),m(k.mass*k.mass),w(k.mw*k.mw) {}
    T square(const pencil& x) const {
        auto get=[&](label l){return x.count(l)?x.at(l):0;};
        const int a=get(1),b=get(2),c=get(3);
        if (a==b && a==-c) return (c*c)*w;
        const int i=a*b,j=-a*c,k=-b*c;
        return i*s+j*t+k*u+(a*a+b*b-2*i-j-k)*m+(c*c-j-k)*w;
    }
    std::vector<T> operator()(const std::vector<pencil>& r) const {
        if (r.size()==2) return {square(r[0]),square(r[1]-r[0]),square(r[1])};
        return {square(r[0]),square(r[1]-r[0]),square(r[2]-r[1]),
                square(r[2]),square(r[1]),square(r[2]-r[0])};
    }
};

template<class T> struct box_spin {
    using mat=dyad<T>;
    pair_detail::external_line<T> line;
    std::array<mat,10> ends{};
    std::array<std::array<T,10>,10> dots{};
    box_spin(const input<T>& k,T s,T z,ww_spins h,const point<T>& v) {
        two_mass_parameters<T> params{};
        params.s=s;params.beam_mass=k.mass;params.m=k.mw;
        const pair_detail::virtual_spin<T> spin(params,z,{h[0],h[1],1,-1});
        line=spin.initial;
        ends[1]=spin.p; ends[2]=v.K-spin.p; ends[3]=v.Q;
        ends[8]=v.X; ends[9]=v.Y;
    }
    void set(const std::vector<pencil>& shifts,const box_invariants<T>& inv) {
        std::array<pencil,10> p{};
        for (int i=1;i<=3;++i) p[i]=basis(i);
        for (unsigned i=0;i<shifts.size();++i) {
            mat x{};
            for (auto [a,n]:shifts[i]) x=x+n*ends[a];
            ends[4+i]=x;
            p[4+i]=shifts[i];
        }
        for (unsigned i=1;i<10;++i) for (unsigned j=i;j<10;++j) {
            if (j<8) dots[i][j]=(inv.square(p[i])+inv.square(p[j])-inv.square(p[i]-p[j]))/2;
            else if (i<8) {
                auto get=[&](int l){return p[i].count(l)?p[i].at(l):0;};
                const auto c=j==9?get(3):0;
                dots[i][j]=(get(1)+c)*point<T>::dot(ends[1],ends[j])
                           +(get(2)+c)*point<T>::dot(ends[2],ends[j]);
            } else dots[i][j]=point<T>::dot(ends[i],ends[j]);
        }
    }
    T spin(const open_cycle::chain& s,unsigned row,unsigned col) const {
        int i=row;
        mat a{1,0,0,1};
        for (auto b:s) {a=a*ends[b].at(i);i^=1;}
        return line.sandwich(row,col,a);
    }
};


// A chain with one k defines the linear form U.k. Use its values
// directly on the chords and on other open slots. No free spin index
// remains in a coefficient passed to the integral library.
template<class T,class V,class Moment,class Add>
std::array<V,8> box_products(const std::vector<open_cycle::path<T>>& paths,
        const input<T>& k,T s,T z,ww_spins h,const point<T>& v,T norm,
        Moment moment,Add add) {
    box_invariants<T> inv(k,s,z);
    box_spin<T> spin(k,s,z,h,v);
    std::array<V,8> parts{};
    for (const auto& path:paths) {
        const auto invariants=inv(path.shifts);
        spin.set(path.shifts,inv);
        unsigned group=path.masses.size()==3?3:path.fermions-1;
        for (const auto& piece:path.pieces) {
            if (piece.coefficient==0) continue;
            for (const auto& [entry,poly]:piece.terms) {
                auto sequence=entry.first;
                const auto free=std::find(sequence.begin(),sequence.end(),label(0));
                const bool open=free!=sequence.end();
                const T fixed=open?T(1):spin.spin(sequence,piece.row,piece.col);
                if (fixed==0) continue;
                auto dot=[&](label i,label j) {
                    if (!i) {
                        *free=j;
                        return spin.spin(sequence,piece.row,piece.col);
                    }
                    return spin.dots[std::min(i,j)][std::max(i,j)];
                };
                for (const auto& [word,n]:poly.monomials) {
                    T a=fixed*piece.coefficient*norm*int(n);
                    unsigned traces=0;
                    std::vector<label> slots;
                    for (auto [x,y]:word) {
                        if (!y) ++traces;
                        else if (!x) slots.push_back(y);
                        else a=a*dot(x,y);
                    }
                    if (a==0) continue;
                    if (open) slots.push_back(0);
                    std::vector<T> products;
                    bool zero=false;
                    for (unsigned i=0;i<slots.size();++i) {
                        bool coupled=false;
                        for (unsigned j=0;j<path.shifts.size()+i;++j) {
                            label next=j<path.shifts.size()?4+j:slots[j-path.shifts.size()];
                            const T factor=dot(slots[i],next);
                            coupled|=!(factor==0);
                            products.push_back(factor);
                        }
                        if (i+1==slots.size() && !coupled) zero=true;
                    }
                    if (zero) continue;
                    for (int dual=0;dual<=int(piece.dual);++dual) {
                        auto& total=parts[2*group+1-dual];
                        add(total,a*moment(invariants,path.masses,path.rank,
                                           dual,entry.second,traces,slots.size(),products));
                    }
                }
            }
        }
    }
    return parts;
}
} // namespace hepcat::sm_loop::ww_detail
