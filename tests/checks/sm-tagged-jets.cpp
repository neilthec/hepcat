// A change of separator may move events between the two pieces, never
// between physical observables. Use a toy real weight with an exactly
// integrable veto change, independent of either external generator.
#include "sm_loop_hosts/particle/tagged_jets.hpp"
#include <iostream>
using namespace hepcat::sm_loop::massive_ir;

int main() {
    tagged::cuts jets{.8L,.4L,40,true,0,false,false};
    channel x{500,91,10,{0,0,90,90},{0,0,-1,1},.0078L,.1L};
    const R p=momentum(500,90,90);
    auto weight=[&](const R lab[5][4]) {
        const auto e=lab[4][0],q=std::sqrt(500*(500-2*e));
        return (p/500)/(momentum(q,90,90)/q)/square(e);
    };
    const auto low=tagged::sample(x,jets,131072,3864,weight);
    x.cut=25;
    const auto high=tagged::sample(x,jets,131072,8043,weight);
    const auto ref=389379338.L*p/(16*pi*500*500*250)*jets.cosine*std::log(2.5L)/(4*pi*pi);
    const auto err=std::hypot(low.error,high.error);
    std::cout<<"Change at the separator "<<low.pb-high.pb<<" +/- "<<err<<" expected "<<ref<<"\n";
    if (!(err>0 && err<.025L*ref && std::abs(low.pb-high.pb-ref)<4*err)) return 1;
    R lab[5][4]{};
    for (R z:{-.95L,-.72L,.3L,.81L}) {
        const born_point b(x,z);
        b.recoil(.00001L,{0,1,0},lab);
        if (tagged::accepts(jets,lab)!=(std::abs(z)<jets.cosine)) return 2;
    }
    const born_point b(x,0);
    auto dressed=jets;
    dressed.inclusive=false;
    auto resolved=dressed;
    resolved.resolved=true;
    b.recoil(65,{0,1,0},lab);
    if (!tagged::accepts(jets,lab) || tagged::accepts(dressed,lab) || !tagged::accepts(resolved,lab)) return 3;
    b.recoil(65,{1,0,0},lab);
    if (!tagged::accepts(jets,lab) || !tagged::accepts(dressed,lab)) return 4;
    resolved.color_beam=true;
    b.recoil(65,{0,0,1},lab);
    if (tagged::accepts(resolved,lab)) return 5;
    // Just below the pair threshold in radiated energy the two massive
    // tags recoil in nearly the same direction and occupy a single jet.
    b.recoil(217.31L,{0,1,0},lab);
    if (tagged::accepts(jets,lab) || tagged::accepts(resolved,lab)) return 6;
    try {
        jets.pt=200;
        tagged::sample(x,jets,16,512,weight);
        return 7;
    } catch (const std::invalid_argument&) {}
    return 0;
}
