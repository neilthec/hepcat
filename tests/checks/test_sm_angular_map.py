"""Check the same change of variable used by both exported integration hosts."""
import os
from pathlib import Path
import shlex
import subprocess
import tempfile
import unittest


class AngularSampling(unittest.TestCase):
    def test_signed_interval_density_and_moments(self):
        include = Path(__file__).resolve().parents[2]/'csource/sm_loop_hosts/particle'
        source = r"""
#include "angular_map.hpp"
#include <cassert>
#include <limits>
using hepcat::sm_loop::pole_sample;

int main() {
    for (long double c : {1.e-12L, .2L, .8L, .99L, 1.L-1.e-12L}) {
        const auto zero = pole_sample(0,c);
        assert(zero.cosine == 0 && std::isfinite(zero.jacobian) && zero.jacobian > 0);
        for (auto u : {1.L,1.0000000000001L}) {
            const auto end = pole_sample(u,c);
            assert(std::abs(end.cosine-c) < 1.e-14L*c);
            assert(std::isfinite(end.jacobian) && end.jacobian > 0);
        }
    }
    for (long double c : {.2L,.8L,.99L}) {
        constexpr int n=16384;
        long double m0=0, m2=0;
        for (int i=0; i<=n; ++i) {
            const auto u=2.L*i/n-1;
            const auto [z,j]=pole_sample(u,c);
            const auto back=pole_sample(-u,c);
            assert(back.cosine == -z && back.jacobian == j && j>0);
            const auto flat=j*(1/((1-z)*(1-z))+1/((1+z)*(1+z)));
            assert(std::abs(flat*(1-c*c)/(2*c)-1)<1.e-12L);
            const auto w=(i==0 || i==n ? 1 : i%2 ? 4 : 2)*2.L/(3*n);
            m0+=w*j;
            m2+=w*j*z*z;
        }
        assert(std::abs(m0-2*c)<1.e-11L);
        assert(std::abs(m2-2*c*c*c/3)<1.e-11L);
    }
}
"""
        with tempfile.TemporaryDirectory() as tmp:
            test = Path(tmp)/'check-map'
            subprocess.run([*shlex.split(os.environ.get('CXX','c++')),'-std=c++17',
                            '-I',include,'-x','c++','-','-o',test],input=source,
                           text=True,check=True)
            subprocess.run([test],check=True,cwd=tmp)
