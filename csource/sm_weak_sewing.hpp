#pragma once
#include "sm_vacuum.hpp"
namespace hepcat {
struct model_particle;
namespace sm_loop::sewing_detail {
// Internal spin contractions shared by both scalar integration routes.
long double left_vertex(const model&,const model_particle&,const model_particle&,
                        const std::string&,const vacuum_parameters&);
long double weak_trace(long double left,long double right,bool mass_links);
}
}
