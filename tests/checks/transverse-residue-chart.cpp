#include "high_energy_chart.hpp"
#include "regularity_field.hpp"

#include <iostream>

using namespace hepcat;

int main() try {
    // A two-channel scalar amplitude has no boundary on this shift. Copies of
    // the constant in the individual lifts must disappear from the residues.
    Algebra a;
    a.setKinematics(std::vector<Id>(6, a.integer(3)), {});
    const Id left = a.parse("PropDen[Mom[Multiparticle[1,2,4]],3]");
    const Id right = a.parse("PropDen[Mom[Multiparticle[1,3,4]],3]");
    const Id first = a.pow(left,-1);
    const Id second = a.mul({a.integer(2), a.pow(right,-1)});
    const Id amplitude = a.add({first,second});
    const std::vector<std::pair<Id,Id>> cuts{{left,a.add({first,a.integer(5)})},
                                             {right,a.add({second,a.integer(-7)})}};
    for(std::size_t field=0;field<4;++field) {
        unsigned checked=0;
        for(std::size_t seed=995;seed<1050 && checked<4;++seed) try {
            const auto a1=transverse_residue_chart(a,cuts,{amplitude},seed,581,{},field);
            const auto a2=transverse_residue_chart(a,cuts,{},seed,877,{},field);
            if(a1.at(0)!=a1.at(1) || a1.at(0)!=a2.at(0))
                throw std::logic_error("failed signed two-channel interpolation");
            ++checked;
        }catch(const residue_singular&) {}
        if(checked!=4)throw std::runtime_error("insufficient regular chart samples");

        chart_detail::polynomial_field f(field);
        const auto minus_one=f.modulus()-1;
        const auto divisor=f.reduced({minus_one,0,1},{1});
        const auto single_root=f.reduced({1},{minus_one,1});
        if(f.quadratic_residue(single_root,divisor)!=minus_one)
            throw std::logic_error("single-root cancellation in a quadratic residue");
        if(f.quadratic_residue(f.reduced({4,3,2},{1}),divisor)!=0)
            throw std::logic_error("regular contact contributed to a residue");
        bool rejected=false;
        try { (void)f.quadratic_residue(f.pow(single_root,2),divisor); }
        catch(const residue_singular&) { rejected=true; }
        if(!rejected)throw std::logic_error("multiple pole accepted");
    }
    std::cout << "Signed two-root interpolation and independent transverse directions pass in four fields\n";
    return 0;
} catch(const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
}
