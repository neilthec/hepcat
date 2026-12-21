#pragma once
#include <spinas.h>
#include <cmath>
#include <stdexcept>

namespace color_project {
// Zero-based color labels, Tr(T^a T^b) = delta_ab/2.
inline cdouble generator(unsigned row,unsigned col,unsigned a) {
    if (row>=3 || col>=3 || a>=8) throw std::invalid_argument("Expected an SU(3) color");
    if (a==2) return row==col?(row==0?.5L:row==1?-.5L:0.L):0;
    if (a==7) return row==col?(row==2?-1.L:.5L)/std::sqrt(3.L):0;
    const unsigned i=a>4?1:0,j=a<2?1:2;
    if (row==i && col==j) return (a==1 || a==4 || a==6)?cdouble(0,-.5L):cdouble(.5L);
    if (row==j && col==i) return std::conj(generator(col,row,a));
    return 0;
}
} // namespace color_project
