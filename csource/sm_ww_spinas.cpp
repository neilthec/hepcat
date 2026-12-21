#include "sm_ww_spinas.hpp"
#include "sm_symbolic_inputs.hpp"
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <limits>

namespace hepcat::sm_loop {

ww_spinas_detail::weights ww_spinas_detail::tree_weights(
        const model& sm,const std::string& beam,ew_inputs in) {
    const auto& f=sm.particle(beam);
    if (f.name!=beam || f.spin2!=1 || f.color!=1 || f.mass=="0")
        throw std::invalid_argument("Expected a charged lepton beam");
    const model_particle* partner=nullptr;
    for (const auto& v:sm.vertices()) {
        if (v.legs.size()!=3 || v.legs[0]!=beam || v.legs[2]!="W+") continue;
        const auto& n=sm.particle(v.legs[1]);
        if (n.mass!="0" || n.spin2!=1 || n.color!=1 || partner)
            throw std::invalid_argument("Expected a unique massless lepton partner");
        partner=&n;
    }
    if (!partner) throw std::invalid_argument("Missing charged-current partner");

    Algebra a(&sm.algebra());
    symbolic::inputs e(sm,a);
    validation::parameters values;
    for (const auto& [name,v]:symbolic::bindings(sm,in)) values[name]=v;
    auto get=[&](Id id) {
        const auto c=validation::evaluate_scalar(a,id,values);
        if (!std::isfinite(c.real()) || c.imag()!=0)
            throw std::invalid_argument("Expected real finite masses and couplings");
        return c.real();
    };
    const auto m=get(e.mass(beam));
    const auto g=e.coupling(f,f,"A.+"),z=e.coupling(f,f,"Z"),y=e.coupling(f,f,"h");
    const auto u=e.coupling(f,*partner,"W+"),v=e.coupling(*partner,f,"W-");
    if (!(m>0) || g.first!=g.second || y.first!=y.second || get(u.second)!=0 || get(v.second)!=0)
        throw std::invalid_argument("Expected a massive lepton with left-handed charged current");
    const auto wwz=get(e.vector_triplet("Z"));
    return {m,get(g.first)*get(e.vector_triplet("A.+")),get(z.first)*wwz,get(z.second)*wwz,
            get(u.first)*get(v.first),get(y.first)*get(e.vector_higgs("W+"))};
}

namespace {
std::ofstream output(const std::filesystem::path& file) {
    std::ofstream out;
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out.open(file);
    out.imbue(std::locale::classic());
    out<<std::scientific<<std::setprecision(std::numeric_limits<long double>::max_digits10);
    return out;
}

void emit(std::ostream& out,const std::string& beam,ew_inputs in,ww_spinas_detail::weights w) {
    out<<R"cpp(#pragma once
#include "sm_ww_spinas.hpp"
#include "sm_ww_closed.hpp"
#include "sm_ww_neutral.hpp"
#include "sm_ww_outgoing.hpp"
#include "sm_ww_virtual.hpp"
#include "model.hpp"
#include <spinas.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>

namespace ww_project {
using namespace hepcat::sm_loop;
using spin=std::array<int,4>;
using matrix=spinas::cmatrix;
using particle=spinas::particle;

)cpp";
    out<<"inline constexpr char beam[]="<<std::quoted(beam)<<";\n"
       <<"inline ew_inputs inputs() {\n    ew_inputs in;\n"
       <<"    in.mz="<<in.mz<<"L;\n    in.mw="<<in.mw<<"L;\n"
       <<"    in.mh="<<in.mh<<"L;\n    in.alpha="<<in.alpha<<"L;\n"
       <<"    in.scale="<<in.scale<<"L;\n    in.masses={\n";
    for (auto m:in.masses) out<<"        "<<m<<"L,\n";
    out<<"    };\n    return in;\n}\n\n"
       <<"inline constexpr ww_spinas_detail::weights w{\n"
       <<"    "<<w.mass<<"L, // beam mass\n"
       <<"    "<<w.photon<<"L, // photon\n"
       <<"    "<<w.left<<"L, // left Z\n"
       <<"    "<<w.right<<"L, // right Z\n"
       <<"    "<<w.charged<<"L, // charged current\n"
       <<"    "<<w.higgs<<"L  // Higgs\n};\n";
    out<<R"cpp(
class pair : public spinas::process {
    static ew_inputs check(const hepcat::model& sm) {
        const auto saved=inputs(),now=model_ew_inputs(sm);
        auto same=[](long double x,long double y) {
            constexpr auto tol=64*std::numeric_limits<double>::epsilon();
            if (!std::isfinite(y) || std::abs(x-y)>tol*std::max(std::abs(x),std::abs(y)))
                throw std::invalid_argument("Model inputs differ. Regenerate the W-pair project.");
        };
        same(saved.mw,now.mw);
        same(saved.mz,now.mz);
        same(saved.mh,now.mh);
        same(saved.alpha,now.alpha);
        for (unsigned i=0;i<saved.masses.size();++i) same(saved.masses[i],now.masses[i]);
        const auto c=ww_spinas_detail::tree_weights(sm,beam,now);
        same(w.mass,c.mass);
        same(w.photon,c.photon);
        same(w.left,c.left);
        same(w.right,c.right);
        same(w.charged,c.charged);
        same(w.higgs,c.higgs);
        return saved;
    }

    hepcat::model sm_;
    ew_inputs in_;
    closed_ww correction_;
    std::optional<closed_ww_result> loop_;
    std::optional<ww_current> current_;
    std::optional<ww_current_result> event_;
    std::optional<ww_neutral> neutral_;
    std::optional<ww_outgoing> outgoing_;
    std::optional<ww_virtual> full_;
    std::optional<ww_neutral_result> neutral_event_;
    std::optional<ww_outgoing_result> outgoing_event_;
    std::optional<ww_virtual_result> full_event_;
    std::array<cdouble,36> born_{};
    long double s_{},z_{};

    static matrix adj(const matrix& a) {
        return {a.get(1,1),-a.get(0,1),-a.get(1,0),a.get(0,0)};
    }
    static cdouble dot(const matrix& a,const matrix& b) {
        return (a.get(0,0)*b.get(1,1)+a.get(1,1)*b.get(0,0)
               -a.get(1,0)*b.get(0,1)-a.get(0,1)*b.get(1,0))/2.L;
    }
    // Symmetric product of the two external spinors. The W+ has
    // azimuth pi, which fixes its transverse phase in the same formula.
    static matrix polarization(particle& p,int h) {
        auto product=[&](int a,int b){return outer(p.rangle(a),p.lsquare(b));};
        if (!h) return (1.L/p.mass())*(product(-1,1)+product(1,-1));
        return ((h/2)*std::sqrt(2.L)/p.mass())*product(h/2,h/2);
    }

    static unsigned index(spin h) {
        auto valid=[](int v){return v==-2 || v==0 || v==2;};
        if ((h[0]!=-1 && h[0]!=1) || (h[1]!=-1 && h[1]!=1) || !valid(h[2]) || !valid(h[3]))
            throw std::invalid_argument("Use lepton spins +/-1 and W spins -2,0,+2");
        return 18*(h[0]>0)+9*(h[1]>0)+3*(1+h[2]/2)+1+h[3]/2;
    }
    void require_point() const {
        if (!s_) throw std::logic_error("Set W-pair kinematics first");
    }

  public:
    explicit pair(const hepcat::model& sm)
        :sm_(sm),in_(check(sm_)),correction_(sm_,beam,in_) {}

    void set_kinematics(long double s,long double z) {
        s_=0;
        loop_.reset();
        event_.reset();
        neutral_event_.reset();
        outgoing_event_.reset();
        full_event_.reset();
        const auto m=in_.mw;
        if (!(std::isfinite(s) && s>4*m*m && s>4*w.mass*w.mass && std::abs(z)<1
              && s!=in_.mz*in_.mz && s!=in_.mh*in_.mh))
            throw std::invalid_argument("Expected open W pair away from poles and an interior angle");

        // Use the center of mass with W- in the xz plane, along +x.
        const long double E=std::sqrt(s)/2;
        const auto k=std::sqrt(E*E-w.mass*w.mass),q=std::sqrt(E*E-m*m);
        const auto x=q*std::sqrt((1-z)*(1+z));
        const long double a[]{E,0,0,k},b[]{E,0,0,-k},c[]{E,x,0,q*z},d[]{E,-x,0,-q*z};
        particle p1(a,w.mass),p2(b,w.mass),p3(c,m),p4(d,m);
        const auto Q=p3.lmat(),R=p4.lmat();
        const auto link=p1.umat()-p3.umat();
        // The link is spacelike. Rationalizing k-q retains its forward limit.
        const auto delta=(m*m-w.mass*w.mass)/(k+q);
        const auto t=-(delta*delta+2*k*q*(1-z));
        const auto left=w.photon/s+w.left/(s-in_.mz*in_.mz);
        const auto right=w.photon/s+w.right/(s-in_.mz*in_.mz);
        const auto scalar=w.higgs/(s-in_.mh*in_.mh);
        for (int l:{-2,0,2}) for (int r:{-2,0,2}) {
            const auto X=polarization(p3,l),Y=polarization(p4,r);
            const auto xy=dot(X,Y);
            const auto J=xy*(Q-R)+2.L*dot(R,X)*Y-2.L*dot(Q,Y)*X;
            for (int i:{-1,1}) for (int j:{-1,1}) {
                const auto uL=-p1.rsquare(-i),uR=p1.rangle(-i);
                const auto vL=j*p2.rsquare(j),vR=j*p2.rangle(j);
                born_[index({i,j,l,r})]=left*(vL*J*uL)+right*(vR*adj(J)*uR)
                    -(w.charged/t)*(vL*Y*link*X*uL)+scalar*xy*(vL*uR+vR*uL);
            }
        }
        s_=s;
        z_=z;
    }

    void set_momenta(const ldouble a[],const ldouble b[],const ldouble q[],
                     const ldouble r[]) override {
        s_=0;
        loop_.reset();
        event_.reset();
        neutral_event_.reset();
        outgoing_event_.reset();
        full_event_.reset();
        for (auto p:{a,b,q,r}) if (!(p[0]>0))
            throw std::invalid_argument("Require future-directed external momenta");
        for (int j=0;j<4;++j)
            if (!(std::abs((a[j]+b[j])-(q[j]+r[j]))<=1.e-10L*(a[0]+b[0])))
                throw std::invalid_argument("Momentum imbalance in W-pair production");
        const particle p1(a,w.mass),p2(b,w.mass),p3(q,in_.mw),p4(r,in_.mw);
        const auto s=2*(p1.dot(p2)+w.mass*w.mass);
        const auto z=2*(p1.dot(p4)-p1.dot(p3))/std::sqrt((s-4*w.mass*w.mass)*(s-4*in_.mw*in_.mw));
        set_kinematics(s,z);
    }

    cdouble amp(spin h) const {
        require_point();
        return born_[index(h)];
    }
    long double amp2() const {
        require_point();
        long double sum=0;
        for (auto a:born_) sum+=std::norm(a);
        return sum/4;
    }
    const closed_ww_result& virtual_result() {
        require_point();
        if (!loop_) loop_=correction_.evaluate(s_,z_);
        return *loop_;
    }
    ct_value virtual_amp(spin h) {return virtual_result().helicity(h).loop;}
    cdouble interference() {
        // Interfere each helicity with its own SPINAS tree before summing.
        cdouble sum{};
        for (int i:{-1,1}) for (int j:{-1,1}) for (int l:{-2,0,2}) for (int r:{-2,0,2}) {
            const spin h{i,j,l,r};
            sum+=2.L*std::conj(amp(h))*virtual_amp(h).finite;
        }
        return sum/4.L;
    }
    long double virtual_amp2() {return interference().real();}

    // This partial virtual correction has poles. Keep them separate.
    const ww_current_result& current_result() {
        require_point();
        if (!current_) current_.emplace(sm_,beam,in_);
        if (!event_) event_=current_->evaluate(s_,z_);
        return *event_;
    }
    ct_value current_amp(spin h) {return current_result().helicity(h).loop;}
    const ww_neutral_result& neutral_result() {
        require_point();
        if (!neutral_) neutral_.emplace(sm_,beam,in_);
        if (!neutral_event_) neutral_event_=neutral_->evaluate(s_,z_);
        return *neutral_event_;
    }
    ct_value neutral_amp(spin h) {return neutral_result().helicity(h).loop;}
    const ww_outgoing_result& outgoing_result() {
        require_point();
        if (!outgoing_) outgoing_.emplace(sm_,beam,in_);
        if (!outgoing_event_) outgoing_event_=outgoing_->evaluate(s_,z_);
        return *outgoing_event_;
    }
    ct_value outgoing_amp(spin h) {return outgoing_result().helicity(h).loop;}
    const ww_virtual_result& full_result() {
        require_point();
        if (!full_) full_.emplace(sm_,beam,in_);
        if (!full_event_) full_event_=full_->evaluate(s_,z_);
        return *full_event_;
    }
    ct_value full_amp(spin h) {return full_result().helicity(h).loop;}

    ct_value current_interference() {return interfere(current_result());}
    ct_value neutral_interference() {return interfere(neutral_result());}
    ct_value outgoing_interference() {return interfere(outgoing_result());}
    ct_value full_interference() {return interfere(full_result());}

  private:
    template<class Event> ct_value interfere(const Event& event) {
        ct_value sum;
        for (int i:{-1,1}) for (int j:{-1,1}) for (int l:{-2,0,2}) for (int r:{-2,0,2}) {
            const spin h{i,j,l,r};
            sum=sum+ct_value(std::conj(amp(h))/2.L)*event.helicity(h).loop;
        }
        return sum;
    }

  public:
    // Linked HEPCAT angular integral, in GeV^-2. The closed-fermion
    // interference is a correction only. The saved event does not change.
    auto integrate(long double s,unsigned order=32) const {
        return correction_.integrate(s,order);
    }
};
} // namespace ww_project
)cpp";
}

constexpr auto example=R"cpp(#include "ww.hpp"
#include <iostream>
#include <iomanip>
int main(int argc,char** argv) try {
    const bool rate=argc>1 && std::string(argv[1])=="--rate";
    const bool current=argc>1 && std::string(argv[1])=="--current";
    const bool neutral=argc>1 && std::string(argv[1])=="--neutral";
    const bool outgoing=argc>1 && std::string(argv[1])=="--outgoing";
    const bool full=argc>1 && std::string(argv[1])=="--full";
    const int first=rate || current || neutral || outgoing || full?2:1;
    if (argc<=first || argc>first+3)
        throw std::invalid_argument("Usage: ww-run [--current|--neutral|--outgoing|--full] models [energy_GeV [cosine]]\n"
                                    "       ww-run --rate models [energy_GeV [order]]");
    auto number=[](const char* arg) {
        std::size_t used=0;
        const auto x=std::stold(arg,&used);
        if (arg[used] || !std::isfinite(x)) throw std::invalid_argument("Expected a finite number");
        return x;
    };
    const auto E=argc>first+1?number(argv[first+1]):500.L;
    if (E<=0) throw std::invalid_argument("Expected positive energy");
    ww_project::pair m(hepcat::model(argv[first],1,"SM",4));
    if (rate) {
        const auto order=argc>first+2?number(argv[first+2]):32.L;
        if (!(order>=1 && order<=std::numeric_limits<unsigned>::max() && std::floor(order)==order))
            throw std::invalid_argument("Expected a positive integer quadrature order");
        constexpr auto pb=389379338.L;
        const auto result=m.integrate(E*E,static_cast<unsigned>(order));
        std::cout<<std::setprecision(16)
          <<"Beam "<<ww_project::beam<<", W- W+, energy "<<E<<" GeV, order "<<order<<"\n"
          <<"Linked HEPCAT angular integral in pb. Closed fermions only.\n"
          <<"Born cross section          "<<pb*result.born<<"\n"
          <<"Virtual interference        "<<pb*result.interference<<"\n";
        return 0;
    }
    const auto z=argc>first+2?number(argv[first+2]):.3L;
    m.set_kinematics(E*E,z);
    const ww_project::spin h{-1,1,0,0};
    if (current || neutral || outgoing || full) {
        const auto a=current?m.current_amp(h):neutral?m.neutral_amp(h):outgoing?m.outgoing_amp(h):m.full_amp(h);
        const auto b=current?m.current_interference():neutral?m.neutral_interference():outgoing?m.outgoing_interference():m.full_interference();
        std::cout<<std::setprecision(16)
           <<(full?"Renormalized electroweak virtual amplitude":outgoing?"Proper bosonic W vertices":current?"Open charged current with shifts":"Incoming neutral end with shifts")<<(full?". Soft pole retained.\n":". Partial virtual result.\n")
           <<"Beam "<<ww_project::beam<<", W- W+, energy "<<E<<" GeV, cos(theta) "<<z<<"\n"
           <<"Born amplitude (-,+,0,0)          "<<m.amp(h)<<"\n"
           <<"UV pole                           "<<a.uv<<"\n"
           <<"IR pole                           "<<a.ir<<"\n"
           <<"Finite part                       "<<a.finite<<"\n"
           <<"2 B*V, spin-averaged UV pole      "<<b.uv<<"\n"
           <<"2 B*V, spin-averaged IR pole      "<<b.ir<<"\n"
           <<"2 B*V, spin-averaged finite part  "<<b.finite<<"\n";
        return 0;
    }
    const auto v=m.virtual_amp(h);
    std::cout<<std::setprecision(16)
      <<"Beam "<<ww_project::beam<<", W- W+, energy "<<E<<" GeV, cos(theta) "<<z<<"\n"
      <<"Closed fermions only. Zero widths. No real photon emission.\n"
      <<"Born square, spin averaged             "<<m.amp2()<<"\n"
      <<"Virtual interference, spin averaged    "<<m.virtual_amp2()<<"\n"
      <<"Born amplitude (-,+,0,0)               "<<m.amp(h)<<"\n"
      <<"Loop amplitude (-,+,0,0)               "<<v.finite<<"\n"
      <<"Residual UV pole (-,+,0,0)             "<<v.uv<<"\n";
} catch(const std::exception& e) {
    std::cerr<<e.what()<<"\n";
    return 1;
}
)cpp";

constexpr auto build=R"cmake(cmake_minimum_required(VERSION 3.18)
project(ww_spinas LANGUAGES CXX)
set(SPINAS_ROOT "" CACHE PATH "SPINAS source directory")
set(HEPCAT_BUILD "" CACHE PATH "HEPCAT build with the pair integral library")
if(NOT EXISTS "${SPINAS_ROOT}/include/spinas.h" OR NOT EXISTS "${HEPCAT_BUILD}/CMakeCache.txt")
    message(FATAL_ERROR "Set SPINAS_ROOT and HEPCAT_BUILD")
endif()
load_cache("${HEPCAT_BUILD}" READ_WITH_PREFIX hc_
    CMAKE_HOME_DIRECTORY CMAKE_Fortran_COMPILER HEPCAT_SM_PAIR
    GMP_INCLUDE_DIR GMPXX_LIBRARY GMP_LIBRARY COLLIER_LIBRARY)
if(NOT hc_HEPCAT_SM_PAIR)
    message(FATAL_ERROR "First build HEPCAT with HEPCAT_SM_PAIR=ON")
endif()
set(CMAKE_Fortran_COMPILER "${hc_CMAKE_Fortran_COMPILER}")
enable_language(Fortran)
find_package(Threads REQUIRED)
file(GLOB sources CONFIGURE_DEPENDS "${SPINAS_ROOT}/source/*.cpp")
add_library(ww-core STATIC ${sources})
target_include_directories(ww-core PUBLIC "${SPINAS_ROOT}/include" "${hc_CMAKE_HOME_DIRECTORY}"
    "${CMAKE_CURRENT_SOURCE_DIR}")
target_include_directories(ww-core SYSTEM PUBLIC "${hc_GMP_INCLUDE_DIR}")
target_compile_definitions(ww-core PUBLIC WITH_LONG_DOUBLE)
target_compile_features(ww-core PUBLIC cxx_std_17)
foreach(name sm_pair sm_loop loop_sewing reduce)
    find_library(lib_${name} NAMES hepcat_${name} HINTS "${HEPCAT_BUILD}" NO_DEFAULT_PATH REQUIRED)
    target_link_libraries(ww-core PUBLIC "${lib_${name}}")
endforeach()
add_library(collier UNKNOWN IMPORTED)
set_target_properties(collier PROPERTIES IMPORTED_LOCATION "${hc_COLLIER_LIBRARY}")
target_link_libraries(ww-core PUBLIC collier "${hc_GMPXX_LIBRARY}" "${hc_GMP_LIBRARY}"
    Threads::Threads ${CMAKE_Fortran_IMPLICIT_LINK_LIBRARIES})
target_link_directories(ww-core PUBLIC ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES})
add_executable(ww-run run.cpp)
target_link_libraries(ww-run PRIVATE ww-core)
)cmake";
} // namespace

void write_ww_spinas(const model& sm,const std::string& beam,
                     const std::filesystem::path& directory,ew_inputs in) {
    const auto now=model_ew_inputs(sm);
    if (in.mw!=now.mw || in.mz!=now.mz || in.mh!=now.mh ||
        in.alpha!=now.alpha || in.masses!=now.masses)
        throw std::invalid_argument("Use the masses and charge of the supplied model");
    const auto w=ww_spinas_detail::tree_weights(sm,beam,in);
    std::filesystem::create_directories(directory);
    auto header=output(directory/"ww.hpp");
    emit(header,beam,in,w);
    header.close();
    auto program=output(directory/"run.cpp");
    program<<example;
    program.close();
    auto config=output(directory/"CMakeLists.txt");
    config<<build;
    config.close();
}
} // namespace hepcat::sm_loop
