#pragma once
#include "sm_pair_weak_box.hpp"
#include "sm_pair_integrals.hpp"
#include "sm_pair_weak_kernel.hpp"
#include "model.hpp"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <set>
#include <sstream>
#include <tuple>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
using C=std::complex<R>;
using spins=std::array<int,4>;

void require(bool ok,const std::string& msg) {
    if (!ok) throw std::runtime_error(msg);
}

struct error {
    R worst{};
    void add(C x,C ref,R scale,R tol,const std::string& where) {
        const auto d=std::abs(x-ref)/scale;
        if (!(scale>0 && d<=tol)) {
            std::ostringstream why;
            why<<std::setprecision(15)<<where<<" got "<<x<<" expected "<<ref<<", scaled error "<<d;
            throw std::runtime_error(why.str());
        }
        worst=std::max(worst,d);
    }
};

template<class F> void rows(const std::string& file,F read) {
    std::ifstream in(file);
    std::string line;
    require(bool(std::getline(in,line)),"Missing reference "+file);
    while (std::getline(in,line)) {
        std::replace(line.begin(),line.end(),',',' ');
        std::istringstream row(line);
        read(row,line);
        require(!row.fail() && (row>>std::ws).eof(),"Malformed row "+line);
    }
}

template<class Result,class Process=weak_box_pair> struct weak_samples {
    const model& sm;
    ew_inputs in;
    std::map<std::pair<std::string,R>,Process> processes;
    std::map<std::tuple<std::string,R,R,R>,Result> seen;
    explicit weak_samples(const model& table):sm(table),in(model_ew_inputs(sm)) {}
    const Result& get(const std::string& field,R m,R E,R z) {
        const auto key=std::make_tuple(field,m,E,z);
        if (auto it=seen.find(key);it!=seen.end()) return it->second;
        auto inputs=in;
        inputs.masses[6]=m;
        const auto& proc=processes.try_emplace(std::make_pair(field,m),sm,"e",field,inputs).first->second;
        if constexpr (!std::is_same_v<Result,weak_product_result>)
            return seen.emplace(key,proc.evaluate(E*E,z)).first->second;
        else
            return seen.emplace(key,proc.products(E*E,z)).first->second;
    }
};

// Replay the expression with its own tensor indices and invariant arguments.
template<class Check>
void replay_moments(const model& sm,const ew_inputs& in,const std::string& field,
                    R E,R z,bool uv,error& worst,Check tests) {
    Algebra a;
    validation::parameters values;
    for (auto [key,v]:symbolic::bindings(sm,in)) values[key]=v;
    values["LoopS"]=E*E;
    values["LoopCosTheta"]=z;
    values["Pi"]=std::acos(-1.L);
    auto eval=[&](Id id){return validation::evaluate_scalar(a,id,values);};
    std::map<Id,Id> memo;
    std::map<std::vector<Id>,pair_tensor> cache;
    auto bind=[&](auto& self,Id id)->Id {
        if (memo.count(id)) return memo.at(id);
        auto n=a.node(id);
        if (n.head=="LoopTadpole") {
            require(n.args.size()==1,"Wrong tadpole argument count");
            const auto w=eval(n.args.front()).real();
            const auto name="weak"+std::to_string(id);
            values[name]=uv?w:w*(1+std::log(in.scale*in.scale/w));
            return memo[id]=a.atom(name);
        }
        if (n.head=="LoopPairD" || n.head=="LoopPairC" || n.head=="LoopPairB") {
            const unsigned size=n.head=="LoopPairD"?4:n.head=="LoopPairC"?3:2;
            const unsigned start=2+size*(size-1)/2;
            require(n.args.size()==start+size,"Wrong moment argument count");
            auto arg=[&](unsigned i){return eval(n.args.at(i)).real();};
            const int i=int(arg(0)),k=int(arg(1));
            const std::vector<Id> key(n.args.begin()+2,n.args.end());
            if (!cache.count(key)) {
                std::vector<R> q,masses;
                for (unsigned j=2;j<start;++j) q.push_back(arg(j));
                for (unsigned j=start;j<n.args.size();++j) masses.push_back(arg(j));
                cache[key]=pair_integrals(q,masses,in.scale);
            }
            const auto& t=cache.at(key);
            const auto& c=i<0?t.metric:i==0?t.scalar:k==0?t.vector.at(i-1):
                          t.tensor.at(i-1).at(k-1);
            const auto name="weak"+std::to_string(id);
            values[name]=uv?c.uv:c.finite;
            return memo[id]=a.atom(name);
        }
        if (n.args.empty() || n.head=="ModelParameter") return id;
        for (auto& child:n.args) child=self(self,child);
        return memo[id]=a.call(n.head,n.args);
    };
    auto check=[&](const amp_expression& e,C ref) {
        const auto value=eval(bind(bind,validation_detail::import_expression(a,e)));
        worst.add(value,ref,std::max(1.e-8L,std::abs(ref)),2.e-10L,"Replay "+field);
    };
    tests(check);
}
} // namespace
