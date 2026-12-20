// Compare the closed symbolic contraction sum with a different numerical
// recurrence, quadrature and simplex parametrization. No model is required.
#include "loop_symbolic_integral.hpp"
#include "amp_expression.hpp"
#include "validation_numeric.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace hepcat;
using namespace hepcat::loop_sewing::integral;
using R=real;
using C=complex;
unsigned checks=0;
R worst=0;

void require(bool ok,const char* reason) {
    if (!ok) throw std::runtime_error(reason);
}

void close(C v,C expected) {
    const R error=std::abs(v-expected)/std::max({1.L,std::abs(v),std::abs(expected)});
    if (!(error<2.e-11L)) {
        std::cerr<<"Symbolic "<<v<<" reference "<<expected<<" error "<<error<<'\n';
        throw std::runtime_error("Symbolic radial moment mismatch");
    }
    worst=std::max(worst,error);
    ++checks;
}

// Turn bound LoopX arguments into sample parameters in the test only.
Id bind(Algebra& a,Id expr,unsigned n) {
    if (expr==a.integer(0)) return expr;
    const auto& simplex=a.node(expr);
    require(simplex.head=="LoopSimplex" && simplex.args.size()==2 &&
            simplex.args[0]==a.integer(n),"Expected a simplex of the declared dimension");
    auto replace=[&](auto&& self,Id i)->Id {
        const auto& node=a.node(i);
        if (!node.compound) return i;
        if (node.head=="LoopX") return a.atom("x"+a.format(node.args.at(0)));
        auto args=node.args;
        for (auto& child:args) child=self(self,child);
        return a.raw(node.head,std::move(args));
    };
    return replace(replace,simplex.args[1]);
}

struct point {
    Algebra a;
    validation::parameters params;
    std::vector<std::array<Id,4>> shifts;
    std::vector<Id> masses;
    std::map<powers,Id> coefficients;
    Id scale;
    unsigned n;
    point(const std::vector<link>& links,const polynomial& numerator,R mu):n(links.size()) {
        auto parameter=[&](C z) {
            auto name="p"+std::to_string(params.size());
            params.emplace(name,z);
            return a.atom(name);
        };
        for (const auto& line:links) {
            std::array<Id,4> q;
            for (unsigned k=0;k<4;++k) q[k]=parameter(line.shift[k]);
            shifts.push_back(q);
            masses.push_back(parameter(line.mass*line.mass));
        }
        for (auto [e,k]:numerator.terms) coefficients[e]=parameter(k);
        scale=parameter(mu*mu);
    }
    result integrate(unsigned order) {
        auto exact=symbolic_moment(a,coefficients,shifts,masses,scale);
        Id uv=bind(a,exact.uv,n),finite=bind(a,exact.finite,n);
        // Fejer's first rule, allocating the last weight first.
        std::vector<std::pair<R,R>> nodes;
        for (unsigned i=0;i<order;++i) {
            const R theta=std::acos(-1.L)*(i+.5L)/order;
            R w=1;
            for (unsigned j=1;j<=order/2;++j) w-=2*std::cos(2*j*theta)/(4*j*j-1);
            nodes.emplace_back((1-std::cos(theta))/2,w/order);
        }
        result total{};
        auto sum=[&](auto&& self,unsigned k,R left,R weight)->void {
            if (k==1) {
                params["x1"]=left;
                total.uv+=weight*validation::evaluate_scalar(a,uv,params);
                total.finite+=weight*validation::evaluate_scalar(a,finite,params);
                return;
            }
            for (auto [x,w]:nodes) {
                params["x"+std::to_string(k)]=x*left;
                self(self,k-1,(1-x)*left,weight*w*left);
            }
        };
        sum(sum,n,1,1);
        return total;
    }
};

void at_rest(unsigned n,powers e,R uv,R finite) {
    polynomial p;
    p.terms[e]=1;
    const auto r=point(std::vector<link>(n,link{{},2}),p,2).integrate(6);
    close(r.uv,uv);
    close(r.finite,finite);
}

void mixed() {
    const auto v=polynomial::variable;
    const auto det=v(0)*v(3)-v(1)*v(2);
    const auto ell=det-v(4)*v(4);
    const auto numerator=(C(.75L,.25L)*det*det+1.L+v(4)*v(4)*ell+v(1)*v(2)*v(0)+
                          v(5)*(3.L-ell+det*det)+v(4)*v(3)*v(1));
    std::vector<link> lines{
        {momentum(.1L,.2L,.1L,-.3L),2},
        {momentum(-.25L,-.1L,.05L,.1L),2.2L},
        {momentum(.1L,-.2L,.5L,.2L),1.9L},
        {momentum(.4L,.1L,.2L,-.3L),2.05L}};
    while (!lines.empty()) {
        const settings opt{1.3L,13};
        const auto ref=moment_integral(lines,numerator,opt).evaluate();
        const auto r=point(lines,numerator,opt.scale).integrate(14);
        close(r.uv,ref.uv);
        close(r.finite,ref.finite);
        lines.pop_back();
    }
}

void guards() {
    Algebra a;
    const auto one=a.integer(1),zero=a.integer(0);
    const std::map<powers,Id> unit{{{},one}};
    const std::array<Id,4> q{zero,zero,zero,zero};
    auto reject=[&](auto test) {
        try {test();} catch (const std::logic_error&) {++checks; return;}
        throw std::runtime_error("Invalid moment accepted");
    };
    reject([&]{ symbolic_moment(a,unit,{q},{},one); });
    reject([&]{ symbolic_moment(a,unit,{q},{one},zero); });
    reject([&]{ symbolic_moment(a,unit,{q},{a.integer(-1)},one); });
    reject([&]{ symbolic_moment(a,unit,{q,q},{zero,zero},one); });
    reject([&]{ symbolic_moment(a,unit,{q,q,q},{zero,zero,one},one); });
    reject([&]{ symbolic_moment(a,unit,{q},{a.call("LoopX",{one})},one); });
    reject([&]{ symbolic_moment(a,unit,{q},{Id(-1)},one); });
    const auto tad=symbolic_moment(a,unit,{q},{zero},one);
    require(tad.uv==zero && tad.finite==zero,"Massless tadpole must vanish");
    const auto f=symbolic_moment(a,unit,{q,q},{a.atom("m2"),a.atom("m2")},one);
    const amp_expression text(a,f.finite,{"0","0"});
    require(text.mathematica(false).find("LoopSimplex")!=std::string::npos &&
            text.latex().find("\\int")!=std::string::npos,"Missing printable simplex");
}
} // namespace

int main() try {
    at_rest(1,{},4,4);
    at_rest(2,{},1,0);
    at_rest(3,{},0,-1.L/8);
    at_rest(4,{},0,1.L/96);
    at_rest(2,{1,0,0,1,0,0},4,4);
    at_rest(2,{0,1,1,0,0,0},-4,-4);
    at_rest(2,{0,0,0,0,0,1},0,1);
    at_rest(2,{0,0,0,0,2,0},0,4);
    at_rest(3,{0,0,0,0,4,0},0,-2);
    at_rest(2,{0,0,0,0,2,1},0,0);
    at_rest(3,{0,0,0,0,1,0},0,0);
    mixed();
    guards();
    std::cout<<checks<<" symbolic radial checks passed, maximum scaled error "<<worst<<'\n';
    return 0;
} catch (const std::exception& error) {
    std::cerr<<error.what()<<'\n';
    return 1;
}
