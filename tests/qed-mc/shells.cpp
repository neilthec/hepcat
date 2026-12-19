// Regression for the six-fermion CalcHEP VEGAS point that previously stopped
// integration partway through an iteration. See README.md for the build.
#include "spinas-runtime.hpp"
#include "calchep-spinas-runtime.hpp"
#include <cassert>
#include <iostream>

int main() {
    using namespace hepcat_spinas;
    const std::array<std::size_t,2> beams{{0,1}};
    std::array<ldouble,6> masses;
    masses.fill(.0005L);
    const Momenta<6> event{{
        {500.00000000025,0,0,500},
        {500.00000000025,0,0,-500},
        {473.94412706332133,-8.6584086008932832,-92.154908232463086,-464.81774968984348},
        {104.71849771987625,28.160598586608831,58.855249583735549,81.908510230242911},
        {56.108779656037171,-18.292059052808408,-46.008403237082206,26.397396854473982},
        {365.22859556126548,-1.2101309329071341,79.308061885809749,356.51184260512662}
    }};
    using hepcat_calchep::restore_final_shells;
    auto point=event;
    const auto before=validate_momenta(event,masses,beams);
    assert(!before.valid && before.maximum_conservation_error<1e-10);
    assert(restore_final_shells(point,masses,beams));
    assert(point[0]==event[0] && point[1]==event[1]);
    const auto after=validate_momenta(point,masses,beams);
    assert(after.valid && after.maximum_scaled_error<1e-13);
    assert(!restore_final_shells(point,masses,beams));
    std::cout << "six-fermion scaled residual " << before.maximum_scaled_error
              << " -> " << after.maximum_scaled_error << '\n';
    for (const auto defect : {1.e-4, .1}) {
        auto bad=event;
        bad[2][1]+=defect;
        bad[3][1]-=defect;
        assert(!restore_final_shells(bad,masses,beams));
        bad=event;
        bad[0][0]+=defect;
        assert(!restore_final_shells(bad,masses,beams));
        bad=event;
        bad[4][1]+=defect;
        assert(!restore_final_shells(bad,masses,beams));
    }
    // The tighter SPINAS particle-level check also rejected this warmup
    // point despite passing the event-level validator.
    point={{
        {500.00000000025,0,0,500}, {500.00000000025,0,0,-500},
        {284.76469839418246,-43.635734197351326,158.59827674464177,-232.45094701026252},
        {164.48664325106003,-133.52732375262511,-18.966481772688546,-94.162530702926318},
        {331.56543911454185,287.09001739020511,-71.748343597036367,149.55646933913309},
        {219.18321924071552,-109.92695944022869,-67.883451374916845,177.05700837405575}
    }};
    assert(validate_momenta(point,masses,beams).valid);
    assert(restore_final_shells(point,masses,beams));
    assert(validate_momenta(point,masses,beams).maximum_scaled_error<1.e-13);
    // Permute the momenta so the two beams are no longer first.
    point=event;
    std::swap(point[1],point[4]);
    const std::array<std::size_t,2> other_beams{{0,4}};
    assert(restore_final_shells(point,masses,other_beams));
    assert(validate_momenta(point,masses,other_beams).valid);
}
