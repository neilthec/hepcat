#include "sm_pair_nlo.hpp"
#include "sm-pair-weak-check.hpp"

namespace {
void replay(const model& sm) {
    auto in=model_ew_inputs(sm);
    auto high=in;
    high.scale*=2;
    high.masses[6]=35;
    unsigned count=0;
    error tree,pole,finite,real,ir;
    for (std::string f:{"t","b","m"}) {
        const weak_pair p(sm,"e",f,in),q(sm,"e",f,high);
        const auto x=evaluate_pair_nlo(p,250000,.3L);
        const auto y=evaluate_pair_nlo(q,160000,-.64L);
        const auto radiation=sew_two_mass_photon(sm,"e",f);
        for (unsigned i=0;i<16;++i) {
            spins h;
            for (unsigned j=0;j<4;++j) h[j]=i&(8>>j)?1:-1;
            const auto form=sew_pair_nlo(sm,"e",f,h);
            for (bool heavy:{false,true}) {
                const auto& v=heavy?y:x;
                const auto& param=heavy?high:in;
                const auto ref=v.helicity(h);
                const auto m=evaluate_pair_nlo_expression(form.loop,sm,param,
                                                          heavy?160000:250000,heavy?-.64L:.3L);
                const auto name=f+" "+std::to_string(i);
                finite.add(m.finite,ref.loop.finite,1,3.e-12L,name+" virtual finite");
                pole.add(m.ir,ref.loop.single_pole,1,3.e-12L,name+" soft pole");
                pole.add(m.uv,0,1,1.e-12L,name+" ultraviolet cancellation");
                pole.add(ref.loop.double_pole,0,1,1.e-12L,name+" double pole");
                ++count;
            }
        }

        // The real term is a different observable on a different phase
        // space. Replay its square and compare its soft limit separately.
        const auto k=p.kinematics(250000);
        Algebra a;
        validation::parameters parameters;
        for (const auto& [name,v]:symbolic::bindings(sm,in)) parameters[name]=v;
        parameters["LoopS"]=k.s;
        parameters["Pi"]=std::acos(-1.L);
        const auto square=validation_detail::import_expression(a,radiation.real.total);
        const auto soft=validation_detail::import_expression(a,radiation.soft_pole);
        for (R z:{-.64L,.3L,.79L}) {
            const auto v=evaluate_pair_nlo(p,k.s,z);
            parameters["LoopCosTheta"]=z;
            const auto factor=validation::evaluate_scalar(a,soft,parameters);
            ir.add(v.virt.single_pole+factor,0,v.born,2.e-11L,f+" real plus virtual");
            C sum{};
            for (int a:{-1,1}) for (int b:{-1,1}) for (int c:{-1,1}) for (int d:{-1,1}) {
                const auto h=v.helicity({a,b,c,d});
                sum+=2*k.weight*h.born*h.loop.finite;
            }
            tree.add(v.born,k.born(z),v.born,1.e-12L,f);
            finite.add(sum.real(),v.virt.finite,v.born,1.e-12L,f+" spin sum");
            for (R phi:{-.72L,1.32L}) {
                parameters["LoopX"]=45000;
                parameters["LoopY"]=20000;
                parameters["LoopPhi"]=phi;
                const auto ref=k(45000,20000,z,phi).total;
                real.add(validation::evaluate_scalar(a,square,parameters),ref,ref,2.e-10L,f+" real");
            }
        }
    }
    require(count==96,"Incomplete EW formula replay");
    std::cout<<"96 signed virtual replays, max finite and pole discrepancies "
             <<finite.worst<<" "<<pole.worst<<". 18 real squares, max relative error "
             <<real.worst<<". Nine soft cancellations, max / Born "<<ir.worst<<"\n";
}

void signed_reference(const model& sm,const std::string& dir) {
    const auto in=model_ew_inputs(sm);
    std::map<std::pair<std::string,R>,weak_pair> procs;
    std::map<std::tuple<std::string,R,R,R>,pair_nlo_result> points;
    std::set<std::tuple<std::string,R,R,R,spins>> seen;
    error born,pole,photo,total;
    rows(dir+"/reference.csv",[&](auto& row,const auto& line){
        std::string f;
        R mass,E,z,b,u,v,i,j,q,r,x,y;
        spins h;
        row>>f>>mass>>E>>z>>h[0]>>h[1]>>h[2]>>h[3]>>b>>u>>v>>i>>j>>q>>r>>x>>y;
        require(bool(row) && (f=="t" || f=="b" || f=="m") &&
                (mass==in.masses[6] || mass==35) &&
                ((E==400 && z==-.64L) || (E==500 && z==.3L) || (E==750 && z==.79L)) &&
                seen.emplace(f,mass,E,z,h).second,line);
        auto inputs=in;
        inputs.masses[6]=mass;
        const auto& p=procs.try_emplace({f,mass},sm,"e",f,inputs).first->second;
        const auto key=std::make_tuple(f,mass,E,z);
        if (!points.count(key)) points.emplace(key,evaluate_pair_nlo(p,E*E,z));
        const auto& point=points.at(key);
        const auto a=point.helicity(h);
        const auto w=point.weak.helicity(h);
        born.add(a.born,b,1,1.e-13L,line);
        pole.add(w.loop.uv,{u,v},1,2.e-11L,line);
        pole.add(a.loop.single_pole,{i,j},1,2.e-11L,line);
        photo.add(a.loop.finite-w.loop.finite,{q,r},1,2.e-11L,line);
        total.add(a.loop.finite,{x,y},1,2.e-11L,line);
    });
    require(seen.size()==288 && points.size()==18,"Incomplete Feynman comparison");
    std::cout<<seen.size()<<" signed Feynman amplitudes, max absolute Born, pole, photonic, total "
             <<born.worst<<" "<<pole.worst<<" "<<photo.worst<<" "<<total.worst<<"\n";
}
}
int main(int argc,char** argv) try {
    require(argc==3,"Supply models and reference directory, or --symbolic");
    const model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(10);
    if (std::string(argv[2])=="--symbolic") replay(sm);
    else signed_reference(sm,argv[2]);
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<"\n";
    return 1;
}
