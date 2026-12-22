#!/usr/bin/env python3
"""Check four-fermion host weights against the independent model-1 MadLoop tables.

Run from the checkout with e.g.
python3 tests/checks/sm-four-fermion-host.py --build tests/results/sm-ir --spinas ../spinas

All 57 channels use their generated SPINAS project. Only the SPINAS core
library is shared at link time. There is no radiation or integration in
this check. The sampled coefficients precede subtraction and flux factors.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile

CHECKS = Path(__file__).resolve().parent
ROOT = CHECKS.parents[1]
PROVIDERS = {'quarkpair':'quark_pair', 'quarkcurrent':'quark_pair',
             'leptonic':'leptonic_current', 'semileptonic':'semileptonic_current',
             'elastic':'elastic_pair', 'exchangepair':'exchange_pair'}
PROBE = r'''
#include "inputs.hpp"
#include "sm_loop_hosts/particle/fermion_virtual.hpp"
#include <iostream>
#include <iomanip>

int main(int argc,char** argv) {
    if (argc!=2) return 1;
    const hepcat::model sm(argv[1],1,"SM",4);
    std::cout<<std::setprecision(17);
    long double energy,z;
    while (std::cin>>energy>>z) {
        const auto v=hepcat::sm_loop::fermion_virtual(sm,energy,z);
        std::cout<<"Event "<<v.born<<" "<<v.ew_single+v.qcd_single
                 <<" "<<v.ew_finite+v.qcd_finite<<" "<<v.ew_double+v.qcd_double;
        for (auto c:v.color) std::cout<<" "<<c;
        std::cout<<"\n";
    }
}
'''


def run(cmd, cwd, stdin=None):
    proc = subprocess.run(cmd, cwd=cwd, text=True, input=stdin,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError(f"{cmd} failed in {cwd}\n{proc.stdout[-3000:]}")
    return proc.stdout


def projects(build, work):
    cmake = ['cmake_minimum_required(VERSION 3.18)', 'project(four_fermion LANGUAGES CXX)']
    (work/'probe.cpp').write_text(PROBE)
    with (CHECKS.parent/'SM-1-loop-inventory/four-point.tsv').open() as stream:
        for idx,row in enumerate(csv.DictReader(stream, delimiter='\t')):
            kind,beam,field,*_ = (row['sample_selector']+'..').split('.')
            if kind not in PROVIDERS or (kind=='exchangepair' and beam==field):
                continue
            key = kind+'_'+beam+'_'+(beam if kind=='elastic' else field)
            target = f'case{idx}'
            project = work/target
            run([build/'hepcat-loop','models',*row['family'].split(),'--spinas',project], ROOT)
            data = json.loads((project/'integration.json').read_text())
            if data.get('provider')!=PROVIDERS[kind] or data.get('channel')!=beam:
                raise ValueError(f'Wrong integration metadata for {key}: {data}')
            (project/'inputs.hpp').write_text(
                '#define HC_'+data['provider'].upper()+'\n'
                + ''.join(f'constexpr char hc_{k}[]="{v}";\n' for k,v in
                          zip(['key','field','last'],[beam,*data['legs'][2:]])))
            if len(cmake)==2:
                cmake.append(f'add_subdirectory({target} spinas EXCLUDE_FROM_ALL)')
            cmake += [f'add_executable(check_{target} probe.cpp)',
                      f'target_include_directories(check_{target} BEFORE PRIVATE {target})',
                      f'target_link_libraries(check_{target} PRIVATE pair-core)']
            yield key, (target,data)
    (work/'CMakeLists.txt').write_text('\n'.join(cmake)+'\n')


def tables(kind):
    return {'elastic':['elastic-pair/averaged'],
            'leptonic':['leptonic-current/averaged'],
            'semileptonic':['semileptonic-current/ew-averaged','semileptonic-current/qcd-averaged'],
            'quarkcurrent':['quark-pair/charged-averaged'],
            'quarkpair':['quark-pair/averaged','quark-pair/elastic-averaged',
                         'quark-pair/partners-averaged'],
            'exchangepair':['exchange-pair/charged-averaged']}[kind]


def references(key, scale):
    kind,beam,field = key.split('_')
    expected = {}
    for group in tables(kind):
        with (CHECKS/(group.replace('/','-madloop/')+'.csv')).open() as f:
            for r in csv.DictReader(f):
                if (r['beam'],r['field'])!=(beam,field) or not math.isclose(
                        float(r['mu']), scale, rel_tol=1e-12):
                    continue
                point = float(r['energy']),float(r['cosine'])
                if kind.startswith('quark'):
                    born = sum(float(r['born_'+k]) for k in ('ew','mixed','gg'))
                    pole,finite = [sum(float(r[k+suffix]) for k in ('EW6','EW4GG2','EW2GG4','GG6'))
                                   for suffix in ('_ir_re','_re')]
                else:
                    born,pole,finite = [float(r[k]) for k in ('born','ir_re','re')]
                if group.endswith('/qcd-averaged'):
                    b,p,v=expected[point]
                    if not math.isclose(b,born,rel_tol=1e-10):
                        raise ValueError(f'Inconsistent Born normalization in {key} {point}')
                    pole,finite=p+pole,v+finite
                elif point in expected:
                    raise ValueError(f'Duplicate reference in {key} {point}')
                expected[point]=(born,pole,finite)
    if len(expected)!=2:
        raise ValueError(f'Missing references in {key}')
    return expected


def charges():
    result={}
    for line in (ROOT/'models/prtcls1.mdl').read_text().splitlines():
        cells=[x.strip() for x in line.split('|')]
        if len(cells)<6 or cells[4]!='1':
            continue
        a,b=cells[1:3]
        pdg=int(cells[3])
        q=(2/3 if pdg%2==0 else -1/3) if pdg<=6 else (-1 if pdg%2 else 0)
        result[a],result[b]=(q,pdg<=6),(-q,pdg<=6)
    return result


def soft(data, point, born, color):
    # All charges are outgoing. Fold the diagonal contributions into
    # chi coth(chi)-1 using charge and color conservation. The factor
    # multiplying this expression includes the interference factor 2.
    energy,z=point
    m=data['masses']
    model=data['model']
    q,triplet=zip(*(charges()[name] for name in data['legs']))
    q=[-q[0],-q[1],q[2],q[3]]
    if abs(sum(q))>1e-12 or len(color)!=6:
        raise ValueError('Charge or color basis mismatch')
    e=[(energy**2+m[i]**2-m[i^1]**2)/(2*energy) for i in range(4)]
    k=[math.sqrt((ei-mi)*(ei+mi)) for ei,mi in zip(e,m)]
    rows=[0.0]*4
    total=0.0
    it=iter(color)
    for i in range(4):
        for j in range(i+1,4):
            c=next(it)
            rows[i]+=c
            rows[j]+=c
            factor=model['alpha']*q[i]*q[j]*born+model['alpha_s']*c
            if factor==0:
                continue
            cosine=-1 if (i^j)==1 else (-z if (i^j)==3 else z)
            chi=math.acosh((e[i]*e[j]-k[i]*k[j]*cosine)/(m[i]*m[j]))
            total-=factor*(chi/math.tanh(chi)-1)/math.pi
    for i in range(4):
        if abs(rows[i]+triplet[i]*(4/3)*born)>2e-13*born:
            raise ValueError(f'Color charge mismatch on leg {i+1} of {data["legs"]}')
    return total


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--build',type=Path,required=True)
    p.add_argument('--spinas',type=Path,required=True)
    p.add_argument('--jobs',type=int,default=1)
    args=p.parse_args()
    build=args.build.resolve()
    work=Path(tempfile.mkdtemp(prefix='fermion-host-',dir=build))
    print('Compiling exported projects in',work,flush=True)
    exports=dict(projects(build,work))
    if len(exports)!=57:
        raise ValueError(f'Expected 57 projects, got {len(exports)}')
    deployment=['-DCMAKE_OSX_DEPLOYMENT_TARGET='+k.partition('=')[2]
                for k in (build/'CMakeCache.txt').read_text().splitlines()
                if k.startswith('CMAKE_OSX_DEPLOYMENT_TARGET:') and k.partition('=')[2]]
    run(['cmake','-S','.','-B','build','-DCMAKE_BUILD_TYPE=Release',*deployment,
         '-DHEPCAT_BUILD='+str(build),'-DSPINAS_ROOT='+str(args.spinas.resolve())],work)
    run(['cmake','--build','build','--parallel',str(args.jobs)],work)
    def check(item):
        key,(target,data)=item
        worst=[0.]*4
        ref=references(key,data['model']['scale'])
        output=run([work/'build'/('check_'+target),ROOT/'models'],work,
                   ''.join(f'{e} {z}\n' for e,z in ref))
        rows=[list(map(float,line.split()[1:])) for line in output.splitlines()
              if line.startswith('Event ')]
        if len(rows)!=len(ref):
            raise ValueError(f'Missing points for {key}')
        for (point,(b,pole,v)),(born,p1,finite,p2,*color) in zip(ref.items(),rows):
            predicted=soft(data,point,born,color)
            deltas=[abs(x-y)/b for x,y in [(born,b),(p1,pole),(finite,v),(p1,predicted)]]
            if not (p2==0 and b>0 and all(x<5e-9 for x in deltas) and deltas[-1]<1e-10):
                raise ValueError(f'{key} {point} discrepancies {deltas} double {p2}')
            print(key,*point,*deltas,flush=True)
            worst=list(map(max,zip(worst,deltas)))
        return worst

    with ThreadPoolExecutor(max_workers=args.jobs) as workers:
        worst=list(map(max,zip(*workers.map(check,exports.items()))))
    print('114 points. Maximum differences / Born for Born, pole, finite and cusp',*worst)
    shutil.rmtree(work)


if __name__=='__main__':
    main()
