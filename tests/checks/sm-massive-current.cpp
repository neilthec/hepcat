// CTest passes the models and massive-ew-madloop directories.
#include "model.hpp"
#include "reduce.hpp"
#include "sm_massive_current.hpp"
#include "sm_triangle.hpp"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>

using namespace hepcat;
using namespace hepcat::sm_loop;
namespace {
using R=long double;
using result=massive_current_result;
using values=std::array<R,4>;
using key=std::pair<std::string,std::array<R,8>>;
R worst_uv{},worst_ir{},worst_total{},worst_spin{},worst_scale{};
void require(bool ok,const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}
void close(R x,R y,R tol,const std::string& what) {
    if (std::isfinite(x) && std::isfinite(y) && std::abs(x-y)<=tol) return;
    std::cerr<<std::setprecision(15)<<what<<" got "<<x<<" expected "<<y<<" tol "<<tol<<'\n';
    throw std::runtime_error("Massive current mismatch");
}
values project(const result::spin& row) {
    const auto& a=row.amplitude;
    return {row.weight*std::norm(a.tree),0,2*row.weight*std::real(std::conj(a.tree)*a.ir),
            2*row.weight*std::real(std::conj(a.tree)*a.finite)};
}
values total(const result& x) {
    return {x.born,x.double_pole,x.single_pole,x.finite};
}

void check(const result& x,const std::string& name) {
    require(x.born>0 && std::isfinite(x.inclusive_width),name+" invalid rate");
    for (const auto& end:{x.left,x.right}) {
        for (const auto& v:{end.primary,end.momentum}) {
            close(std::abs(v.uv),0,1.e-13L,name+" UV pole");
            worst_uv=std::max(worst_uv,std::abs(v.uv));
        }
        close(std::abs(end.momentum.tree),0,1.e-20L,name+" spurious tree");
    }
    close(x.double_pole+x.real.double_pole,0,0,name+" double IR");
    close(x.single_pole+x.real.single_pole,0,2.e-11L*x.born,name+" single IR");
    worst_ir=std::max(worst_ir,std::abs(x.single_pole+x.real.single_pole));
    values sum{};
    for (const auto& spin:x.helicities) {
        const auto row=project(spin);
        for (unsigned i=0;i<4;++i) sum[i]+=row[i];
    }
    for (unsigned i=0;i<4;++i)
        close(sum[i],total(x)[i],5.e-11L*x.born,name+" spinor sum "+std::to_string(i));
}

// A kinematic projector can fail only at an endpoint, long before
// generic sample points notice it. Inspect the expression itself and
// keep independent small-transfer tests for its integral coefficients.
void check_current_basis(const massive_current_formula& f) {
    Algebra a;
    bool moments=false;
    std::set<Id> visited;
    auto walk=[&](auto& self,Id id)->void {
        if (!visited.insert(id).second) return;
        const auto& n=a.node(id);
        if (n.head=="LoopPairC") moments=true;
        mpq_class power;
        if (n.head=="Power" && a.number(n.args[1],power) && power<0) {
            const auto& base=a.node(n.args.front());
            require(base.head!="Plus","Inverse polynomial in a massive vertex");
        }
        for (const auto j:n.args) self(self,j);
    };
    for (const auto* end:{&f.left,&f.right})
        for (const auto* x:{&end->vertex,&end->momentum})
            walk(walk,validation_detail::import_expression(a,*x));
    require(moments,"Missing direct triangle moments");
}

void soft_limit() {
    // At zero transfer and equal adjacent squared masses of one,
    // Delta=r^2. The linear parameter integrals are -1/2, and
    // the quadratic ones -1/6 and -1/12. A different soft corner
    // permutes the weights but keeps the same physical IR residue.
    for (R t:{0.L,1.e-15L,-1.e-15L}) {
        const auto x=soft_triangle_moments(1,t,1,0,1,1,1);
        const auto y=soft_triangle_moments(1,1,t,1,0,1,1);
        const R expected[]={0,-.5L,-.5L,-1.L/6,-1.L/12,-1.L/6};
        for (unsigned j=0;j<6;++j) {
            close(std::abs(x[0][j]-(j==0?.5L:0.L)),0,1.e-13L,"Soft residue");
            close(std::abs(x[1][j]-expected[j]),0,1.e-13L,"Soft moment");
            close(std::abs(y[0][j]-((j==0 || j==1 || j==3)?.5L:0.L)),0,
                  1.e-13L,"Permuted soft residue");
        }
        close(std::abs(y[1][4]+.25L),0,1.e-13L,"Permuted mixed moment");
    }
}

void reference(const model& sm,const std::string& root) {
    std::map<std::string,massive_current_formula> formulas;
    formulas.emplace("Zb",sew_massive_current(sm,"b","Z"));
    formulas.emplace("hb",sew_massive_current(sm,"b","h"));
    formulas.emplace("tbW",sew_massive_current(sm,"b","t","W+"));
    formulas.emplace("Wtb",sew_massive_current(sm,"t","b","W-"));
    for (const auto& entry:formulas) check_current_basis(entry.second);
    std::map<key,result> evaluated;
    std::set<std::pair<key,std::pair<int,int>>> seen;
    size_t expected=0;
    for (const std::string file:{"virtual.csv","Wtb.csv","helicity.csv"}) {
        const bool polarized=file=="helicity.csv";
        std::ifstream input(root+"/"+file);
        std::string line;
        require(bool(std::getline(input,line)),"Missing MadLoop file "+file);
        int count=0;
        while (std::getline(input,line)) {
            std::replace(line.begin(),line.end(),',',' ');
            std::istringstream row(line);
            key sample;
            auto& name=sample.first;
            row>>name;
            for (auto& v:sample.second) row>>v;
            int h=0,j=0;
            if (polarized) row>>h>>j;
            values ref{};
            for (auto& v:ref) row>>v;
            require(bool(row) && (row>>std::ws).eof(),"Invalid MadLoop row "+line);
            ++count;
            if (!polarized) {
                const auto& a=sample.second;
                ew_inputs in;
                in.mz=a[0]; in.mw=a[1]; in.mh=a[2]; in.masses.fill(0);
                in.masses[0]=a[3]; in.masses[1]=a[4]; in.masses[8]=a[5];
                in.scale=a[6]; in.alpha=a[7];
                const auto& f=formulas.at(name);
                auto x=evaluate_massive_current(f,sm,in,{{"b"}});
                check(x,name);
                require(x.crossed==(name=="tbW"),"Incorrect crossing");
                expected+=x.helicities.size();
                require(evaluated.emplace(sample,std::move(x)).second,"Duplicate input");
            }
            const auto& x=evaluated.at(sample);
            values value=total(x);
            if (polarized) {
                const auto& rows=x.helicities;
                auto it=std::find_if(rows.begin(),rows.end(),[&](const auto& r){
                    return r.first==h && r.second==j;
                });
                require(it!=rows.end() && seen.emplace(sample,std::pair{h,j}).second,
                        "Missing or duplicate helicity");
                value=project(*it);
            }
            for (unsigned i=0;i<4;++i) {
                const auto scale=std::abs(ref[i]);
                close(value[i],ref[i],2.e-9L*scale+2.e-11L,name+" MadLoop "+std::to_string(h)
                      +" "+std::to_string(j)+" coefficient "+std::to_string(i));
                auto& worst=polarized?worst_spin:worst_total;
                if (value[i]!=0) worst=std::max(worst,std::abs(value[i]-ref[i])/scale);
            }
        }
        require(count==(polarized?108:file=="virtual.csv"?18:6),"Incomplete inputs");
    }
    require(seen.size()==expected,"Incomplete MadLoop helicities");
}

// Independently evaluate the finite bottom subtraction. The tree
// has one power of e. This changes the interference by twice the
// fractional change of the charge times the Born square.
void scheme(const model& sm) {
    ew_inputs in;
    in.masses.fill(0); in.masses[0]=173; in.masses[1]=4.7L;
    const R r=std::pow(in.masses[1]/in.mz,2),beta=std::sqrt(1-4*r);
    const R delta=in.alpha/(18*std::acos(-1.L))*(5.L/3+4*r-
                  (1+2*r)*beta*std::log((1+beta)/(1-beta)));
    for (const auto& f:{sew_massive_current(sm,"b","Z"),
                        sew_massive_current(sm,"b","h"),
                        sew_massive_current(sm,"b","t","W+")}) {
        const auto x=evaluate_massive_current(f,sm,in);
        const auto y=evaluate_massive_current(f,sm,in,{{"b"}});
        close(x.born,y.born,0,"Charge prescription tree");
        close(x.single_pole,y.single_pole,0,"Charge prescription pole");
        close(x.real.finite,y.real.finite,0,"Charge prescription real");
        close((y.finite-x.finite)/x.born,2*delta,1.e-13L,"Charge prescription finite");
    }
}

// Change from a single soft pole to the two massless poles. Compare
// only the inclusive answer, with the same charge subtraction.
void small_mass(const model& sm) {
    ew_inputs in;
    in.masses.fill(0);
    in.masses[0]=173;
    for (bool quarks:{false,true}) {
        const std::string f=quarks?"u":"ne",g=quarks?"d":"e";
        const auto z0=evaluate_neutral_current(sew_neutral_current(sm,g),sm,in);
        const auto w0=evaluate_charged_current(sew_charged_current(sm,f,g,"W-"),sm,in);
        auto light=in;
        massive_current_options options{{g}};
        if (quarks) {
            light.masses[4]=.0005L;
            light.masses[5]=.001L;
            options.charge_at_mz.push_back(f);
        } else light.masses[6]=.0005L;
        const auto z=evaluate_massive_current(sew_massive_current(sm,g,"Z"),sm,light,options);
        const auto w=evaluate_massive_current(sew_massive_current(sm,f,g,"W-"),sm,light,options);
        close(z.inclusive_width/z0.inclusive_width,1,1.e-9L,"Light Z decay limit");
        close(w.inclusive_width/w0.inclusive_width,1,1.e-9L,"Light W decay limit");
    }
}

void scan(const model& sm) {
    ew_inputs in;
    auto test=[&](const massive_current_formula& f) {
        const auto label=f.field+" "+f.partner+" "+f.boson;
        auto x=evaluate_massive_current(f,sm,in);
        check(x,label);
        auto different=in;
        different.scale*=2;
        auto y=evaluate_massive_current(f,sm,different,{{},.03125L});
        check(y,label);
        const auto err=std::abs((y.inclusive_width-x.inclusive_width)/x.born_width);
        close(err,0,1.e-9L,label+" scale and subtraction");
        worst_scale=std::max(worst_scale,err);
        return x;
    };
    for (const auto* a:{"e","m","l","c","s","u","d","b"})
        for (const auto* v:{"h","Z"}) test(sew_massive_current(sm,a,v));
    for (const auto& [a,b]:std::map<std::string,std::string>{
            {"ne","e"},{"nm","m"},{"nl","l"},{"u","d"},{"c","s"}}) {
        const auto x=test(sew_massive_current(sm,a,b,"W-"));
        const auto y=test(sew_massive_current(sm,b,a,"W+"));
        close(x.inclusive_width,y.inclusive_width,2.e-9L*x.born_width,"Charge conjugation");
    }
    test(sew_massive_current(sm,"b","t","W+"));
    auto reject=[&](auto function){
        try {function();} catch (const std::invalid_argument&) {return;}
        throw std::runtime_error("Invalid input accepted");
    };
    reject([&]{evaluate_massive_current(sew_massive_current(sm,"t","Z"),sm,in);});
    reject([&]{evaluate_massive_current(sew_massive_current(sm,"b","Z"),sm,in,{{"b","b"}});});
    in.masses[1]=0;
    reject([&]{evaluate_massive_current(sew_massive_current(sm,"b","Z"),sm,in);});
}
} // namespace
int main(int argc,char** argv) try {
    require(argc==3,"Supply models and massive-ew-madloop directories");
    model sm(argv[1],1,"SM",4);
    soft_limit();
    reference(sm,argv[2]);
    std::cout<<"24 MadLoop totals and 108 helicities, max relative errors "
             <<worst_total<<" and "<<worst_spin<<std::endl;
    scheme(sm);
    small_mass(sm);
    scan(sm);
    std::cout<<"27 massive currents, max UV "<<worst_uv<<", IR "<<worst_ir
             <<", scale and partition variation / Born "<<worst_scale<<'\n';
} catch(const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
