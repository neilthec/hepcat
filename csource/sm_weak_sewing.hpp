#pragma once
#include "sm_vacuum.hpp"
#include "sm_ew.hpp"
namespace hepcat {
struct model_particle;
namespace sm_loop::sewing_detail {
// B0,B1,B2 and the integrated one-pole moment. The squared masses
// enter in the combination (1-x) a + x b - x(1-x) s.
std::array<ew_function,4> bubble_moments(long double a,long double b,long double s,long double mu2);
// Internal spin contractions shared by both scalar integration routes.
long double left_vertex(const model&,const model_particle&,const model_particle&,
                        const std::string&,const vacuum_parameters&);
long double weak_trace(long double left,long double right,bool mass_links);
}
}
