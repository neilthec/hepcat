#pragma once
#include "sm_pair_photon_algebra.hpp"
#include "sm_open_cycle.hpp"

namespace hepcat::sm_loop::boson_fermion {
using S=photon_detail::scalar;
using mat=pair_detail::dyad<S>;
using namespace dyad_moments;

// Triangle or four-leg projection of an ordered open spin sum.
// Columns are incoming and rows outgoing. The first two momenta point
// into the cut. A third basis momentum is required only for four legs.
template<class Spin> struct open_projection {
    Algebra& a;
    const model& sm;
    const std::string& field;
    const Spin& spin;
    mat left,right;
    std::array<mat,10> ends{};
    S column2,row2,total2,first2,t,u;
    std::array<std::array<S,10>,10> dots{};
    bool left_only=true,gluon=false;
    // Keep all external shells exact in a four-leg moment. Even tiny
    // arithmetic differences can turn a soft endpoint into a finite one.
    S last_square{};
    S square(const pencil& x) const {
        auto get=[&](label l){return x.count(l)?x.at(l):0;};
        const int i=get(1),j=get(2),k=get(3);
        if (k && i==j && j==k) return (k*k)*last_square;
        return (i*i-i*j-i*k)*column2+(j*j-i*j-j*k)*row2+
               (k*k-i*k-j*k)*first2+(i*j)*total2+(i*k)*u+(j*k)*t;
    }
    void set(const std::vector<pencil>& shifts) {
        std::array<pencil,10> p{};
        for (int i=1;i<=3;++i) p[i]=basis(i);
        for (unsigned i=0;i<shifts.size();++i) {
            mat x{};
            for (auto [l,n]:shifts[i]) x=x+n*ends[l];
            ends[4+i]=x;
            p[4+i]=shifts[i];
        }
        S half(a,a.exact(mpq_class(1,2)));
        for (unsigned i=1;i<10;++i) for (unsigned j=i;j<10;++j) {
            if (j<8) dots[i][j]=half*(square(p[i])+square(p[j])-square(p[i]-p[j]));
            else {
                auto v=ends[i]*ends[j].adj();
                dots[i][j]=half*(v.a+v.d);
            }
        }
    }
    S line(const open_cycle::chain& chain,unsigned row,unsigned col) const {
        mat x=left;
        unsigned i=row;
        for (auto b:chain) {x=x*ends[b].at(i);i^=1;}
        return spin(row,col,x*right);
    }
    S integrate(const std::string& x,const std::string& y={},const std::string& row={},unsigned color=1) {
        symbolic::inputs d(sm,a);
        loop_sewing::planner plan(sm);
        loop_sewing::options opt;
        opt.proper_only=true;
        const auto p=basis(1),q=basis(2),k=basis(3);
        const auto anti=sm.antiparticle(row.empty()?field:row);
        if (!y.empty()) {
            const auto mass=S(a,d.mass(y));
            last_square=mass*mass;
        }
        std::vector<boson_cycle::leg> legs{{field,10,p},{anti,11,q}};
        if (y.empty()) legs.push_back({x,8,(-1)*p-q});
        else {legs.push_back({x,8,k});legs.push_back({y,9,(-1)*p-q-k});}
        std::vector<std::string> names;
        for (auto& leg:legs) names.push_back(leg.field);
        std::vector<Id> total;
        auto get=[&](Id id){return S(a,id);};
        plan.for_each_cycle(names,[&](const auto& c) {
            const bool octet=std::any_of(c.corners.begin(),c.corners.end(),
                [&](const auto& corner){return sm.particle(corner.next).color==8;});
            if (octet!=gluon) return true;
            auto project_cycle=[&](const auto& path) {
                const auto weight=get(path.octets.project(a,sm.particle(field).color,gluon,color));
                if (weight==0) return;
                const auto& r=path.shifts;
                set(r);
                std::vector<S> inv{square(r[0]),square(r[1]-r[0])};
                if (r.size()==3) inv.insert(inv.end(),{square(r[2]-r[1]),square(r[2])});
                inv.push_back(square(r[1]));
                if (r.size()==3) inv.push_back(square(r[2]-r[0]));
                for (const auto& piece:path.pieces) {
                    if ((left_only && (piece.row || piece.col)) || piece.coefficient==0) continue;
                    for (const auto& [entry,poly]:piece.terms) {
                        auto sequence=entry.first;
                        const auto free=std::find(sequence.begin(),sequence.end(),label(0));
                        const bool open=free!=sequence.end();
                        S fixed=open?S(1):line(sequence,piece.row,piece.col);
                        if (fixed==0) continue;
                        auto dot=[&](label i,label j) {
                            if (!i) {*free=j;return line(sequence,piece.row,piece.col);}
                            return dots[std::min(i,j)][std::max(i,j)];
                        };
                        for (const auto& [word,n]:poly.monomials) {
                            S factor=weight*fixed*piece.coefficient*int(n);
                            unsigned traces=0;
                            std::vector<label> slots;
                            for (auto [l,h]:word) {
                                if (!h) ++traces;
                                else if (!l) slots.push_back(h);
                                else factor=factor*dot(l,h);
                            }
                            if (factor==0) continue;
                            if (open) slots.push_back(0);
                            std::vector<Id> args{a.integer(path.masses.size()),a.integer(1),
                                                 a.integer(traces),a.integer(slots.size())};
                            for (auto v:inv) args.push_back(v.get(a));
                            for (auto v:path.masses) args.push_back(v.get(a));
                            bool last=true;
                            for (unsigned i=0;i<slots.size();++i) {
                                last=false;
                                for (unsigned j=0;j<r.size()+i;++j) {
                                    const S product=dot(slots[i],j<r.size()?4+j:slots[j-r.size()]);
                                    last|=!(product==0);
                                    args.push_back(product.get(a));
                                }
                            }
                            if (!last) continue;
                            total.push_back(a.mul({factor.get(a),a.pow(a.atom("D"),entry.second),
                                                   a.call("LoopPairMoment",args)}));
                        }
                    }
                }
            };
            open_cycle::path<S> path(sm,d,get,plan,c,legs);
            project_cycle(path);
            if (path.octets.contact) project_cycle(open_cycle::path<S>(sm,d,get,plan,c,legs,true));
            return true;
        },opt);
        // The ordered spin transfer uses a minus at each scalar end.
        // Internal scalar links occur twice. Restore the normalization
        // of each open scalar once when joining it to the physical state.
        int sign=1;
        for (const auto& l:legs) if (sm.particle(l.field).spin2==0) sign=-sign;
        return get(a.mul({a.exact(mpq_class(sign,16)),a.pow(a.atom("Pi"),-2),a.add(total)}));
    }
};
} // namespace hepcat::sm_loop::boson_fermion
