"""Run a finite SM loop rate from its particle-list SPINAS project."""
import argparse
from copy import copy
import csv
import ctypes
import json
import math
import os
from pathlib import Path

import run
import currents
import scatter
import compare
import native_mg
from sm_measurement import check_jet_resolution, check_transfers

SOURCE = run.HERE/'particle'
ROOT = run.ROOT


def numbers(values):
    return ','.join(str(v) for v in values)


def build(args, project, data):
    """Link the emitted SPINAS project itself."""
    target = {'weak_transfer':'quark_pair','boson_transfer':'boson_pair'}.get(data['provider'],data['provider'])
    if target not in {'four_gluon', 'boson_pair', 'charged_boson', 'leptonic_current', 'semileptonic_current',
                      'elastic_pair', 'quark_pair', 'gluon_quark', 'gluon_lepton', 'radiative', 'four_higgs', 'neutral_elastic',
                      'gluon_fusion', 'neutral_boson', 'neutrino_boson', 'gluon_current',
                      'neutral', 'charged', 'pair_closed', 'neutral_pair', 'neutral_transfer', 'quark_leptons', 'exchange_pair'}:
        raise ValueError('No host for this SPINAS project')
    core = target if target in {'gluon_lepton', 'radiative', 'four_higgs', 'neutral', 'charged'} else 'pair'
    dst = args.output/'provider'
    dst.mkdir()
    mapping = data.get('finite_order', data.get('boson_inverse', {}))
    source = mapping.get('source', data['legs'])
    if data['provider']=='boson_transfer' or (target=='gluon_quark' and '_' in data['channel']):
        source = [source[0],source[2],source[1],source[3]]
    params = data['model']
    inputs = [params[k] for k in ('mz', 'mw', 'mh', 'alpha', 'alpha_s', 'scale')]
    (dst/'inputs.hpp').write_text(f"""
#pragma once
#define HC_HEADER "{target}.hpp"
#define HC_{target.upper()}
constexpr char hc_models[]={json.dumps(str(args.models))};
constexpr char hc_key[]={json.dumps(data["channel"])};
constexpr char hc_field[]={json.dumps(source[-2])};
constexpr char hc_last[]={json.dumps(source[-1])};
constexpr double hc_min_pair={data.get("minimum_pair_mass_GeV", 0.)};
constexpr double hc_parameters[]={{{numbers(inputs)}}};
constexpr double hc_fermions[]={{{numbers(params['fermions'])}}};
constexpr double hc_m[]={{{numbers(data['masses'])}}};
constexpr double hc_energy={args.roots},hc_cut={args.cut};
constexpr int hc_symmetry={2 if data['legs'][-1]==data['legs'][-2] else 1};
constexpr bool hc_born={int(data['weight'].startswith('Born'))};
""")
    if data.get("inclusive_qcd"):
        with (dst/'inputs.hpp').open('a') as f:
            f.write("#define HC_INCLUSIVE_QCD\n")
    if data['provider']=='boson_transfer':
        with (dst/'inputs.hpp').open('a') as f:
            f.write('#define HC_BOSON_TRANSFER\n')
    if "nu_pair_sign" in mapping:
        with (dst/'inputs.hpp').open('a') as f:
            f.write(f"#define HC_NU_PAIR_TRANSFER {mapping['nu_pair_sign']}\n")
            f.write(f"constexpr bool hc_like={int(mapping['like'])};\n")
    if data.get('angular_map')=='poles':
        with (dst/'inputs.hpp').open('a') as f:
            f.write('#define HC_POLE_MAP\n')
    if "virtual_cosine_sign" in mapping:
        with (dst/'inputs.hpp').open('a') as f:
            f.write(f"#define HC_BOSON_INVERSE {mapping['virtual_cosine_sign']}\n")
            f.write(f"constexpr long double hc_virtual_ratio={mapping['source_states']}.L/{mapping['beam_states']};\n")
    if "fusion_cosine_sign" in mapping:
        with (dst/'inputs.hpp').open('a') as f:
            f.write(f"#define HC_FUSION_TRANSFER {mapping['fusion_cosine_sign']}\n")
    if "gluon_cosine_sign" in mapping:
        with (dst/'inputs.hpp').open('a') as f:
            f.write(f"#define HC_GLUON_TRANSFER {mapping['gluon_cosine_sign']}\n")
    if "transfer_cosine_sign" in mapping:
        with (dst/'inputs.hpp').open('a') as f:
            f.write(f"#define HC_NEUTRINO_TRANSFER {mapping['transfer_cosine_sign']}\n")
            f.write(f"constexpr char hc_bosons[]={json.dumps(mapping['bosons'])};\n")
            f.write(f"constexpr bool hc_anti={int(mapping['anti'])};\n")
    if "cosine_sign" in mapping:
        with (dst/'inputs.hpp').open('a') as f:
            f.write(f"""
#define HC_FINITE_ORDER
constexpr int hc_cosine_sign={mapping['cosine_sign']};
constexpr long double hc_beam_ratio={mapping['source_states']}.L/{mapping['beam_states']};
""")
    (dst/'CMakeLists.txt').write_text("""cmake_minimum_required(VERSION 3.18)
project(hepcat_host LANGUAGES CXX)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
add_subdirectory("${HC_PROJECT}" spinas EXCLUDE_FROM_ALL)
add_library(hc_event SHARED "${HC_SOURCE}/provider.cpp")
target_include_directories(hc_event PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
target_link_libraries(hc_event PRIVATE %s-core)
file(GENERATE OUTPUT "${CMAKE_BINARY_DIR}/location" CONTENT "$<TARGET_FILE:hc_event>")
""" % core)
    if data.get('yukawa_scale_GeV'):
        mu = data['yukawa_scale_GeV']
        run.run([str(args.build/'hepcat-loop'),str(args.models),'--yukawa-formulas',
                 data['channel'],source[-2],str(mu),str(dst/'yukawa')],dst,'yukawa.log')
        with (dst/'yukawa'/'yukawa.tsv').open() as src:
            entries = list(csv.DictReader(src,delimiter='\t'))
        if not entries:
            raise ValueError('Missing running mass inputs')
        with (dst/'inputs.hpp').open('a') as f:
            f.write('#define HC_RUNNING_YUKAWA\n')
            f.write(f'constexpr long double hc_yukawa_scale={mu}L;\n')
            f.write('constexpr struct { const char* field; long double ratio; } hc_yukawa_ratios[]={\n')
            for row in entries:
                f.write('    {'+json.dumps(row['field'])+', '+row['ratio']+'L},\n')
            f.write('};\n')
    if data.get('radiation') == 'massive subtraction':
        with (dst/'inputs.hpp').open('a') as f:
            f.write(f"""
#define HC_MASSIVE_IR
constexpr unsigned hc_seed={args.seed},hc_samples={args.radiation_samples};
constexpr double hc_fraction={args.radiation_fraction};
constexpr unsigned hc_spin_workers={data.get('spin_workers',1)};
constexpr int hc_thirds[]={{{numbers(data['outgoing_charge_thirds'])}}};
""")
            if data.get('final_gluon'):
                legs=data['legs']
                f.write(f"""
#define HC_FINAL_GLUON
constexpr double hc_radius={args.jet_radius},hc_pt={args.tag_pt};
constexpr double hc_ds={args.soft_slicing},hc_dc={args.collinear_slicing};
constexpr bool hc_is_g[]={{{numbers([int(x=='G') for x in legs])}}};
constexpr bool hc_is_q[]={{{numbers([int(x.lower() in tuple('udcstb')) for x in legs])}}};
constexpr bool hc_is_tag_photon[]={{{numbers([int(x=='A') for x in legs])}}};
constexpr unsigned hc_order[]={{{numbers(mapping.get("indices",range(4)))}}};
""")
            if data['real_gluon']:
                f.write('#define HC_REAL_GLUON\n')
            if data.get('dressed_veto') or data.get('tagged_jets') or data.get('resolved_jets'):
                f.write(f"""
#define HC_TAGGED
constexpr double hc_radius={data['jet_radius']},hc_pt={data['tag_pt_GeV']};
constexpr unsigned hc_draws={data['jet_draws']},hc_jet_seed={data['jet_seed']};
constexpr double hc_min_recoil={data['minimum_recoil_GeV']};
constexpr bool hc_exchange={int(data['transfer_guard'])};
constexpr bool hc_color_beam={int('G' in data['legs'][:2])};
constexpr bool hc_inclusive_jets={int(data['tagged_jets'])};
constexpr bool hc_resolved_jets={int(data.get('resolved_jets',False))};
constexpr bool hc_quark_beams={int(data['provider']=='quark_pair')};
constexpr bool hc_central_tags={int(data.get('central_tags',False))};
""")
                if data['qcd_only']:
                    f.write('#define HC_QCD_ONLY\n')
        for boson in (['A', 'G'] if data['real_gluon'] else ['A']):
            sub = 'photon' if boson == 'A' else 'gluon'
            yukawa = data.get('yukawa_scale_GeV') if boson == 'G' else None
            options = ['--yukawa-scale', str(yukawa)] if yukawa else []
            run.run([str(args.build/'hepcat-loop'), str(args.models), '--real-emission',
                     *data['legs'], boson, str(dst/sub), *options], dst, sub+'.log')
            # Compile with exactly the same spinor library and precision
            # as the loop. Isolate the two process.hpp files by directory.
            with (dst/'CMakeLists.txt').open('a') as f:
                f.write(f"""
add_library(hc_{sub} OBJECT {sub}/weight.cpp {sub}/process.cpp)
target_link_libraries(hc_{sub} PRIVATE pair-core)
target_sources(hc_event PRIVATE $<TARGET_OBJECTS:hc_{sub}>)
""")
    if target == 'four_gluon':
        with (dst/'inputs.hpp').open('a') as f:
            f.write(f"""
constexpr double hc_soft={data['soft_slicing']},hc_collinear={data['collinear_slicing']};
constexpr double hc_radius={data['jet_radius']};
constexpr double hc_second_jet_fraction={data.get('second_jet_fraction',1.)};
constexpr bool hc_count_jets={int(data.get('count_jets',False))};
constexpr unsigned hc_jet_draws={data['jet_draws']},hc_jet_seed={args.seed};
""")
    deployment = []
    for entry in (args.build/'CMakeCache.txt').read_text().splitlines():
        if entry.startswith('CMAKE_OSX_DEPLOYMENT_TARGET:') and entry.partition('=')[2]:
            deployment.append('-DCMAKE_OSX_DEPLOYMENT_TARGET='+entry.partition('=')[2])
    run.run(['cmake', '-S', '.', '-B', 'build', '-DCMAKE_BUILD_TYPE=Release', *deployment,
             f'-DHC_PROJECT={project}', f'-DHC_SOURCE={SOURCE}', f'-DSPINAS_ROOT={args.spinas}',
             f'-DHEPCAT_BUILD={args.build}'], dst, 'configure.log')
    run.run(['cmake', '--build', 'build', '--target', 'hc_event', '-j', '2'], dst, 'build.log')
    return Path((dst/'build/location').read_text()).resolve(strict=True)


def generate(args):
    """Four labeled phase-space slots in MadEvent. Only the callback supplies dynamics."""
    model = run.phase_model(args)
    currents.phase_legs(model, args.masses)
    (model/'vertices.py').write_text("""from object_library import all_vertices, Vertex
import particles as P
import couplings as C
import lorentz as L
V1=Vertex(name='V1',particles=[P.k1,P.k2,P.k3,P.k4],color=['1'],lorentz=[L.SSSS1],couplings={(0,0):C.GC_1})
""")
    (args.output/'host.mg5').write_text(f"""set group_subprocesses False
import model HCscalar-full
generate k1 k2 > k3 k4
output madevent me-{args.process}
quit
""")
    run.run(['MG/bin/mg5_aMC', 'host.mg5'], args.output, 'generate.log')
    folder = args.output/('me-'+args.process)
    if not (folder/'bin/madevent').is_file():
        raise RuntimeError('MadEvent generation failed. See generate.log')
    run.set_masses(folder, **currents.mass_settings(args.masses))


def configure(args, folder):
    part = f'#define HC_COMPONENT {args.component}\n' if hasattr(args, 'component') else ''
    if getattr(args,'map_cut',False):
        part += '#define HC_MAP_CUT\n'
    (folder/'inputs.h').write_text(part + 'static const double hc_m[]={' + numbers(args.masses) + '};\n')


def decay_weight(args, data):
    # Unpolarized two-body decays are isotropic. Evaluate the complete
    # spin sum once. Only a signed NLO decay may be negative.
    event = ctypes.CDLL(str(args.provider)).hc_event
    event.argtypes = [ctypes.c_void_p]
    event.restype = ctypes.c_double
    value = event(None)
    if not math.isfinite(value) or value == 0:
        raise ValueError('Cannot integrate a zero or nonfinite weight')
    if value < 0:
        if data['provider'] != 'charged' or not data['weight'].startswith('NLO'):
            raise ValueError('Only a signed inclusive NLO correction may be negative')
        warning = ('Negative fixed-order sum. The expansion is unreliable at this mass point. '
                   'Both workers integrate the magnitude. Apply the saved sign only to the '
                   'fixed-order check. Do not use this number as a decay width.')
        print(warning, flush=True)
        (args.output/'signed_check.json').write_text(json.dumps({
            'warning': warning, 'sign': -1, 'signed_weight_GeV2': value}, indent=2)+'\n')
    return value


def integrate(args, data):
    a, b = args.masses[:2]
    if data['incoming_count'] == 1:
        weight = abs(args.signed_weight)
        channel = data['channel']
        symmetry = 2 if data['legs'][1]==data['legs'][2] else 1
        m = args.masses[2]
        phase = math.sqrt((1-((b+m)/a)**2)*(1-((b-m)/a)**2))
        expected = weight*phase/(16*math.pi*a*symmetry)
        args.point, args.process = data['model'], [channel]
        if data['provider'] in ('neutral', 'charged'):
            if args.calchep:
                folder = args.output/'ch-decay'
                for name in ('models', 'tmp', 'so_generated', 'results'):
                    (folder/'aux'/name).mkdir(parents=True)
                configure(args, folder)
                with (folder/'inputs.h').open('a') as f:
                    f.write(f'#define HC_DECAY\nstatic const double hc_squared={weight};\n')
                run.compile_calchep(args, folder, SOURCE)
                yield 'n_calchep', run.integrate_calchep(folder), expected
            if args.madgraph:
                currents.generate(args, {'decay':a}, args.masses[1:])
                grid = currents.prepare(args, 'decay', a, args.masses[1:])/'G1'
                grid.mkdir()
                (grid/'weight.dat').write_text(f'{weight:.17e}\n')
                yield 'MadEvent', run.integrate_madevent(grid), expected
            return
        if args.calchep:
            yield 'n_calchep', run.calchep(args, channel, weight), expected
        if args.madgraph:
            run.generate(args)
            yield 'MadEvent', run.madevent(args, channel, weight), expected
        return
    args.process = 'scattering'
    energy = (args.roots**2+a*a-b*b)/(2*args.roots)
    beams = (energy, args.roots-energy)
    momentum = math.sqrt((energy-a)*(energy+a))
    if args.calchep:
        yield 'n_calchep', scatter.calchep(args, configure=configure, source=SOURCE,
                                         momentum=momentum), None
    if args.madgraph:
        generate(args)
        yield 'MadEvent', scatter.madevent(args, configure=configure, source=SOURCE,
                                         beams=beams), None


def survey_labels(data):
    if data.get('sampling') == 'signed smooth':
        return ('positive','negative')
    if data.get('sampling') == 'coherent-minus-loop':
        return ('born_plus_virtual','virtual')
    return ()


def survey_seed(seed, part):
    return seed if part==1 else (seed+15039)%30080+1


def saved_components(args, data):
    """Recover only completed host surveys from an explicitly named previous run."""
    path = getattr(args,'resume_from',None)
    if path is None:
        return {}
    labels = survey_labels(data)
    if not labels or args.build_only or data['incoming_count']!=2:
        raise ValueError('Resume requires a two-component scattering integration')
    prior = json.loads((path/'inputs.json').read_text())
    if prior != data:
        raise ValueError('Resume requires identical inputs, including the beams, cuts, seed and sampling')
    requested = {name for name,location in (('n_calchep',args.calchep),('MadEvent',args.madgraph))
                 if location}
    saved = {}
    record = path/'components.tsv'
    if not record.read_bytes().endswith(b'\n'):
        raise ValueError('Truncated saved survey')
    with record.open() as stream:
        rows = csv.DictReader(stream,delimiter='\t')
        if rows.fieldnames != ['host','square','seed','pb','error_pb','calls']:
            raise ValueError('Unexpected saved component format')
        for row in rows:
            name,label = row['host'],row['square']
            if (None in row or None in row.values() or name not in ('n_calchep','MadEvent')
                    or label not in labels or (name,label) in saved):
                raise ValueError('Unknown, duplicate or truncated component')
            if int(row['seed'])!=survey_seed(args.seed,1+labels.index(label)):
                raise ValueError('Saved component has a different random stream')
            value,error,calls = float(row['pb']),float(row['error_pb']),int(row['calls'])
            if not (0<=value<math.inf and 0<=error<math.inf and calls>0):
                raise ValueError('Invalid saved survey')
            saved[name,label] = (value,error,calls)
    saved = {k:v for k,v in saved.items() if k[0] in requested}
    if not saved:
        raise ValueError('No completed components for the requested host programs')
    return saved


def survey_tasks(args, labels):
    """Preserve the ordinary host paths, even when both run concurrently."""
    tasks = {}
    for part, label in enumerate(labels or (None,), start=1):
        folder = args.output
        if label is not None:
            folder = folder / label
            folder.mkdir()
        for host, option in (('n_calchep','calchep'), ('MadEvent','madgraph')):
            if not getattr(args,option):
                continue
            sub = copy(args)
            if label is not None:
                sub.seed = survey_seed(args.seed,part)
                sub.component = part
            sub.output = folder
            # CalcHEP uses ch-scattering. MadEvent has its own MG and me-scattering.
            if option=='calchep':
                sub.madgraph = None
            else:
                sub.calchep = None
            tasks[host,label] = sub
    return tasks


def single_survey(host, sub, data):
    (name, result, _), = integrate(sub,data)
    value, error, calls = result
    if (name != host or not (0 <= value < math.inf and 0 <= error < math.inf and calls > 0)):
        raise ValueError(f'Invalid {host} component survey')
    return result


def checkpoint(folder, tasks, results):
    # A worker may finish either sign first. Publish complete rows in canonical
    # order, with no partially written table if Slurm interrupts the parent.
    path = folder/'components.tsv'
    temporary = path.with_suffix('.tmp')
    with temporary.open('w') as output:
        writer = csv.writer(output, delimiter='\t', lineterminator='\n')
        writer.writerow(['host','square','seed','pb','error_pb','calls'])
        for key,sub in tasks.items():
            if key in results:
                writer.writerow([*key,sub.seed,*results[key]])
    temporary.replace(path)


def survey_results(tasks, data, saved, workers):
    for key,result in saved.items():
        yield key,result
    missing = [key for key in tasks if key not in saved]
    if workers==1 or len(missing)<2:
        for key in missing:
            yield key, single_survey(key[0],tasks[key],data)
        return
    # The expensive work is in external executables. Only the calling thread
    # updates the result files. Keep successful siblings if one host fails.
    from concurrent.futures import ThreadPoolExecutor, as_completed
    with ThreadPoolExecutor(max_workers=min(workers,len(missing))) as pool:
        jobs = {pool.submit(single_survey,key[0],tasks[key],data):key for key in missing}
        failed = None
        for future in as_completed(jobs):
            if future.exception() is None:
                yield jobs[future],future.result()
            elif failed is None:
                failed = future.exception()
        if failed is not None:
            raise failed


def surveys(args, data, saved=None):
    """Combine each host's independent nonnegative surveys exactly once."""
    labels = survey_labels(data)
    workers = getattr(args,'survey_workers',1)
    if not labels and (workers==1 or data['incoming_count']!=2):
        yield from integrate(args,data)
        return
    # For the coherent subtraction, |B+V|^2 - |V|^2 = |B|^2 + 2 Re(B*V).
    # Both components are nonnegative. Independent seeds let us add the
    # integration errors in quadrature, as for the positive/negative split.
    tasks = survey_tasks(args,labels)
    saved = saved or {}
    results = {}
    parts = labels or (None,)
    hosts = [name for name,label in tasks if label==parts[0]]
    for key,result in survey_results(tasks,data,saved,workers):
        if key in saved:
            print(f'Reusing {key[0]} {key[1]} from {args.resume_from}',flush=True)
        results[key] = result
        if labels:
            checkpoint(args.output,tasks,results)
        # Flush each rate as soon as it is available in serial report order.
        while hosts and all((hosts[0],part) in results for part in parts):
            name = hosts.pop(0)
            if not labels:
                yield name,results[name,None],None
                continue
            a,b,n = results[name,labels[0]]
            c,d,m = results[name,labels[1]]
            yield name,(a-c,math.hypot(b,d),n+m),None
    if hosts:
        raise ValueError('Missing host survey')


def angular_options(parser):
    group = parser.add_argument_group('Deterministic finite two-body integration')
    group.add_argument('--angular', action='store_true',
                       help='Use Gauss-Legendre integration over the accepted CM cosine. '
                            'Specify --calchep or --madgraph to run those surveys too.')
    group.add_argument('--angular-order', type=int, help='First quadrature order (default 8)')
    group.add_argument('--angular-max-order', type=int, help='Final allowed order (default 128)')
    group.add_argument('--angular-rtol', type=float, help='Relative refinement tolerance (default 1e-6)')
    group.add_argument('--angular-atol-pb', type=float, help='Absolute refinement tolerance in pb (default 0)')


def angular_settings(parser, args):
    settings = {k: getattr(args, 'angular_'+k) for k in ('order', 'max_order', 'rtol', 'atol_pb')}
    settings = {k: v for k, v in settings.items() if v is not None}
    if not args.angular and settings:
        parser.error('Quadrature settings require --angular')
    if args.angular and args.build_only:
        parser.error('Choose --angular or --build-only')
    if args.angular and not (args.calchep or args.madgraph or args.native_ufo):
        if args.survey_workers != 1 or args.resume_from:
            parser.error('Survey workers and restart files require a Monte Carlo host')
    return settings


def write_angular(args, data, settings):
    import angular
    result = angular.integrate(args.provider, data, **settings)
    result.update(method='Gauss-Legendre', legs=data['legs'], weight=data['weight'],
                  energy_GeV=args.roots, abs_cos_max=args.cut)
    path = args.output/'angular.json'
    path.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(f"Gauss-Legendre   {result['value_pb']:.12g} pb   order {result['order']}   "
          f"{result['calls']} calls   last change {result['difference_pb']:.4g} pb", flush=True)
    if not result['converged']:
        raise SystemExit(f'Angular quadrature did not converge. See {path} before increasing '
                         '--angular-max-order or changing the tolerance.')


def main(project):
    data = json.loads((project/'integration.json').read_text())
    if data['status'] != 'available':
        raise SystemExit(data['reason'])
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--build', type=Path, required=True, help='Matching HEPCAT CMake build directory')
    p.add_argument('--build-only', action='store_true', help='Build only the SPINAS event callback')
    p.add_argument('--spinas', type=Path, default=ROOT.parent/'spinas')
    p.add_argument('--models', type=Path, default=ROOT/'models')
    p.add_argument('--madgraph', type=Path)
    p.add_argument('--calchep', type=Path)
    if data.get('radiation') in ('massive subtraction','gluon jets'):
        compare.nlo_reference.add_options(p)
        p.add_argument('--angular-map', choices=('linear','poles'), default='linear',
                       help='For total rates sample the accepted cosine uniformly (linear) or '
                            'emphasize both ends of the interval (poles).')
        p.add_argument('--map-cut', action=argparse.BooleanOptionalAction,
                       default=data.get('sampling') == 'signed smooth' and data['incoming_count'] == 2,
                       help='Sample the accepted angular interval directly for total rates (default). '
                            'Use --no-map-cut for the original host coordinates and cut rejection.')
    p.add_argument('--native-ufo', type=Path,
                   help='Also generate and integrate independent MadLoop dynamics using loop_qcd_qed_sm')
    p.add_argument('--physical-order', nargs=4, metavar=('IN1','IN2','OUT1','OUT2'),
                   help='Choose a supported two-body order, including fermion beams for electroweak boson pairs')
    p.add_argument('--output', type=Path, default=project/'integration')
    p.add_argument('--survey-workers',type=int,choices=(1,2,3,4),default=1,
                   help='Number of concurrent scattering surveys. Use two for both hosts, '
                        'three to include a native loop square, or four for two signed hosts.')
    p.add_argument('--resume-from', type=Path, metavar='OLD_OUTPUT',
                   help='Reuse completed signed surveys from a matching run. Write to a new --output.')
    decay = data['incoming_count'] == 1
    if ((data['provider']=='boson_pair' and data.get('real_gluon')) or
        (decay and data['provider']=='charged' and data['channel']=='h' and
         ' + QCD' in data['weight'])):
        p.add_argument('--yukawa-scale',type=float,metavar='GEV',
                       help='Run quark Yukawas in the Born and NLO QCD terms at this MS-bar scale. Keep the EW correction on shell.')
    charged_beam = data['provider'] == 'pair_closed'
    inclusive = charged_beam or data.get('radiation') == 'inclusive final pair'
    if data.get('inclusive_qcd'):
        p.add_argument('--ew-only',action='store_true',
                       help='Omit the strong correction to the inclusive final quark pair')
    if not decay:
        p.add_argument('--points', type=int, default=200, help='Survey proposals per iteration')
        p.add_argument('--iterations', type=int, default=4)
        p.add_argument('--seed', type=int, default=8411)
        p.add_argument('--roots', type=float, default=data['energy_GeV'], help='CM energy in GeV')
        if data.get('radiation') == 'massive subtraction':
            p.add_argument('--radiation-samples', type=int, default=32,
                           help='Samples per emitter at each projected Born angle')
            p.add_argument('--radiation-fraction', type=float, default=data['maximum_radiated_fraction'],
                           help='Veto at 2 E_radiation / sqrt(s). For --tagged-jets this only separates the gluon integration regions.')
            # An incident quark pair can radiate while both final tags are leptons.
            outgoing_leptons = (data['provider']=='semileptonic_current' and
                                 data['masses'][2]==0.)
            if data['real_gluon'] and not outgoing_leptons:
                choice = p.add_mutually_exclusive_group()
                choice.add_argument('--dressed-veto', action='store_true',
                                    help='Allow hard gluons recombined with either tagged quark')
                choice.add_argument('--tagged-jets', action='store_true',
                                    help='Two central tagged jets, inclusive in extra gluons')
                choice.add_argument('--resolved-jets', action='store_true',
                                    help='Include hard gluons with two tagged jets, subject to recoil and beam cuts')
                p.add_argument('--central-tags', action='store_true',
                               help='Also cut both jet angles in the beam frame above the resolved threshold')
                p.add_argument('--qcd-only', action='store_true', help='Keep only the QCD correction to a colorless initial state')
                if data['provider']=='gluon_quark':
                    p.add_argument('--soft-slicing', type=float, default=.001)
                    p.add_argument('--collinear-slicing', type=float, default=.000001)
                p.add_argument('--tag-pt', type=float, help='Minimum tagged jet transverse momentum (GeV)')
                p.add_argument('--jet-radius', type=float, default=.4)
                p.add_argument('--jet-draws', type=int, default=131072)
                p.add_argument('--jet-seed', type=int, default=42513)
        if data['provider'] == 'four_gluon':
            p.add_argument('--soft-slicing', type=float, default=data['soft_slicing'])
            p.add_argument('--collinear-slicing', type=float, default=data['collinear_slicing'])
            p.add_argument('--jet-radius', type=float, default=data['jet_radius'])
            p.add_argument('--jet-draws', type=int, default=1048576)
            jets = p.add_mutually_exclusive_group()
            jets.add_argument('--second-jet-fraction', type=float, default=1.,
                              help='Ratio of subleading to leading jet pT cuts (0.5 to 1)')
            jets.add_argument('--count-jets', action='store_true',
                              help='Count each jet above the leading pT cut separately')
        if charged_beam:
            p.add_argument('--min-pair-mass', type=float, default=data['minimum_pair_mass_GeV'],
                           help='Minimum invariant mass of the final pair, in GeV')
        elif not inclusive:
            p.add_argument('--cut', type=float, default=data['abs_cos_max'], help='Upper bound on |cos(theta)|')
    if not decay and data.get("weight")=="loop squared":
        native_mg.add_worker_option(p)
        p.add_argument("--precision",choices=("auto","double","quadruple"),default="auto",
                       help="Native loop-induced MadLoop survey precision with --native-ufo")
    if data['provider'] == 'charged_boson':
        p.add_argument('--spin-workers', type=int, default=1,
                       help='Parallel spin projections for an outgoing W pair')
    angular_options(p)
    args = p.parse_args()
    refinement = angular_settings(p, args)
    if getattr(args, "ew_only", False):
        data.update(inclusive_qcd=False, weight="NLO EW inclusive, no QCD")
        data.pop("sampling",None)
    if getattr(args,"precision","auto")!="auto" and (not args.native_ufo or args.build_only):
        p.error("--precision requires a native comparison with --native-ufo")
    if getattr(args, 'native_workers', 1) != 1 and (
            args.native_workers < 1 or not args.native_ufo or args.build_only):
        p.error('--native-workers requires a positive count and a comparison with --native-ufo')
    if args.physical_order:
        if data["provider"] in ("boson_pair","gluon_quark"):
            from boson_inverse import reorder
        else:
            from finite_order import reorder
        try:
            data = reorder(data, args.physical_order)
        except ValueError as e:
            p.error(str(e))
    if getattr(args,'yukawa_scale',None) is not None:
        if not math.isfinite(args.yukawa_scale) or args.yukawa_scale<1:
            p.error('Expected a finite Yukawa scale of at least 1 GeV')
        if args.native_ufo:
            p.error('The native UFO veto reference uses on-shell Yukawas')
        data.update(yukawa_scale_GeV=args.yukawa_scale,
                    yukawa_scheme='MSbar QCD at one loop, OS electroweak correction')
    if hasattr(args,'tag_pt') and args.tag_pt is None:
        args.tag_pt=10. if data['provider']=='gluon_quark' and 'G' in data['legs'][2:] else 40.
    tagged = any(getattr(args,k,False) for k in ('dressed_veto','tagged_jets','resolved_jets'))
    if getattr(args,'central_tags',False) and not args.resolved_jets:
        p.error('--central-tags requires --resolved-jets')
    if getattr(args,'qcd_only',False) and not tagged:
        p.error('Select a quark jet measurement with --qcd-only')
    if data['provider']=='gluon_quark' and 'G' in data['legs'][2:]:
        if tagged:
            p.error('An observed gluon already requires the exclusive jet measurement')
        data.update(final_gluon=True, weight='NLO EW + QCD with exclusive gluon jets',
                    jet_radius=args.jet_radius, tag_pt_GeV=args.tag_pt,
                    minimum_transfer_GeV=args.tag_pt, soft_slicing=args.soft_slicing, collinear_slicing=args.collinear_slicing)
    elif data['provider']=='gluon_quark' and (args.soft_slicing!=.001 or args.collinear_slicing!=.000001):
        p.error('Slicing is only used for a final gluon')
    if tagged and "boson_inverse" in data:
        p.error("Fermion annihilation to bosons has no final-state quark tags")
    if tagged and args.native_ufo:
        p.error('The separate UFO veto calculation has different cuts. For tagged photon fusion use tests/SM-1-loop-inventory/native-top/compare-jets.py.')
    # Keep old linear-survey manifests byte-compatible. A change of map
    # invalidates a partial survey, even when the physical cuts agree.
    data.pop('angular_map', None)
    if getattr(args,'angular_map',None)=='poles':
        if not args.map_cut:
            p.error('--angular-map poles requires --map-cut')
        if decay or inclusive or not 0 < args.cut < 1:
            p.error('--angular-map poles requires two incoming particles and 0 < cut < 1')
        data['angular_map']='poles'
    if getattr(args,'map_cut',False):
        if data.get('sampling') != 'signed smooth':
            p.error('The angular map requires a signed radiation survey')
        data['map_cut'] = True
    else:
        data.pop('map_cut', None)
    if data['provider'] == 'charged_boson':
        if not 1 <= args.spin_workers <= 81:
            p.error('Use between 1 and 81 spin workers')
        data['spin_workers'] = args.spin_workers
    # Angular-only runs do not require either external generator.
    if not (args.build_only or args.calchep or args.madgraph) and (not args.angular or args.native_ufo):
        args.calchep = ROOT.parent/'CalcHEP/calchep_3.9.2'
        args.madgraph = ROOT.parent/'MadGraph'
    if args.native_ufo:
        if args.build_only or not args.madgraph:
            p.error('--native-ufo requires a MadGraph integration')
        try:
            compare.native_driver(data)
        except ValueError as e:
            p.error(str(e))
        if not (args.native_ufo/'restrict_with_b_mass_no_widths.dat').is_file():
            p.error('Supply the extracted loop_qcd_qed_sm directory with --native-ufo')
    for key in ('build', 'spinas', 'models', 'calchep', 'madgraph', 'native_ufo'):
        if getattr(args, key):
            setattr(args, key, getattr(args, key).resolve(strict=True))
    args.masses = data['masses']
    args.scale = data['model']['scale']
    if decay:
        args.roots, args.cut = data['energy_GeV'], 1.
        if args.roots <= sum(args.masses[1:]):
            p.error('The decay is kinematically closed')
    else:
        if not math.isfinite(args.roots) or args.roots <= max(sum(args.masses[:2]), sum(args.masses[2:])):
            p.error('Set --roots above both two-particle thresholds')
        if data.get('radiation') == 'massive subtraction':
            w = args.radiation_fraction
            if not 0 < w < 1-(sum(args.masses[2:])/args.roots)**2 or args.radiation_samples < 1:
                p.error('Use a positive sample count and a veto within the real phase space')
            if any(args.roots*math.sqrt(1-w) <= data['model'][key] <= args.roots
                   for key in ('mz','mw','mh')):
                p.error('The recoil interval overlaps a zero-width resonance. Tighten the veto.')
            for i,leg in enumerate(data['legs'][:2]):
                if leg=='G' and w>=1-(args.masses[1-i]/args.roots)**2:
                    p.error('Radiation veto must lie below the incident gluon energy')
            try:
                if ("boson_inverse" in data or data["provider"] in ("boson_transfer","charged_boson") or
                    (data["provider"]=="gluon_quark" and "_" in data["channel"])):
                    from boson_inverse import check_photon_cut
                    check_photon_cut(data,args.roots,w)
                check_transfers(args.roots, args.cut, w, args.masses)
            except ValueError as exc:
                p.error(str(exc))
            if data.get('final_gluon'):
                m,n=args.masses[2:]
                q=args.roots*math.sqrt(1-w)
                k=math.sqrt((q*q-(m+n)**2)*(q*q-(m-n)**2))/(2*q)
                if not (0<args.cut<1 and 0<args.jet_radius<=1 and
                        0<args.soft_slicing<.1 and 0<args.collinear_slicing<args.soft_slicing*.05
                        and args.roots*args.soft_slicing/2<args.tag_pt<k*math.sqrt(1-args.cut**2)-w*args.roots):
                    p.error('Choose jet and slicing cuts that leave the whole Born and photon recoil interval resolved')
                try:
                    from sm_measurement import check_jet_transfers
                    check_jet_transfers(data['legs'],args.masses,args.roots,args.cut,w,args.tag_pt)
                    check_jet_resolution(args.cut,args.soft_slicing,args.collinear_slicing,args.jet_radius)
                except ValueError as exc:
                    p.error(str(exc))
            data.update(maximum_radiated_fraction=w, radiation_samples=args.radiation_samples)
            if tagged:
                if not (0 < args.jet_radius <= 1 and 1 < args.jet_draws < 2**32 and 0 < args.jet_seed < 2**32):
                    p.error('Invalid tagged jet radius, sample count or seed')
                pair = data['provider'] in ('quark_pair','gluon_quark')
                if args.qcd_only and pair:
                    p.error('Cannot separate mixed Born orders for this initial state')
                if args.resolved_jets and not 0 < args.tag_pt < args.roots/2:
                    p.error('Invalid resolved jet threshold')
                if args.tagged_jets:
                    if not (data['provider']=='semileptonic_current' or data['legs'][:2]==['A','A']):
                        p.error('Inclusive gluon recoil requires a colorless s-channel current or two photon beams')
                    m,n = args.masses[2:]
                    k = math.sqrt((args.roots**2-(m+n)**2)*(args.roots**2-(m-n)**2))/(2*args.roots)
                    if not 0 < args.cut < 1 or not 0 < args.tag_pt < k*math.sqrt(1-args.cut**2):
                        p.error('Select a positive jet pT threshold below the smallest accepted Born pT')
                minimum=1.1*max(data['model'][key] for key in ('mz','mw','mh')) if data['provider']=='quark_pair' else 0.
                if minimum>=args.roots*math.sqrt(1-w):
                    p.error('The resolved recoil cut leaves no hard radiation interval')
                guard=data['provider']!='semileptonic_current' and max(args.masses[:2])>min(args.masses[2:])
                if args.resolved_jets:
                    guard=guard or data['provider']=='quark_pair'
                    data.update(resolved_jets=True)
                    if args.central_tags:
                        data.update(central_tags=True)
                data.update(tagged_jets=args.tagged_jets, dressed_veto=args.dressed_veto,
                            jet_radius=args.jet_radius, jet_draws=args.jet_draws, jet_seed=args.jet_seed,
                            tag_pt_GeV=0. if args.dressed_veto else args.tag_pt, qcd_only=args.qcd_only,
                            transfer_guard=guard, minimum_recoil_GeV=minimum,
                            weight=('NLO QCD' if args.qcd_only else 'NLO EW (photon veto) + QCD')+
                                   (' with two tagged jets' if args.tagged_jets else
                                    ' with resolved gluons' if args.resolved_jets else ' with dressed gluon veto'))
        if data['provider']=='four_gluon':
            if not .5 <= args.second_jet_fraction <= 1:
                p.error('Expected a subleading jet threshold between half and all of the leading cut')
            if args.count_jets or args.second_jet_fraction != 1:
                data.update(count_jets=args.count_jets, second_jet_fraction=args.second_jet_fraction)
            if not (0 < args.soft_slicing < min(.1,args.cut**2)
                    and 0 < args.collinear_slicing < args.soft_slicing*.05
                    and 0 < args.jet_radius <= 1 and args.jet_draws>=16 and args.jet_draws%16==0):
                p.error('Invalid slicing cutoffs, jet radius or number of jet samples')
            try:
                check_jet_resolution(args.cut, args.soft_slicing, args.collinear_slicing, args.jet_radius)
            except ValueError as exc:
                p.error(str(exc))
            data.update(soft_slicing=args.soft_slicing, collinear_slicing=args.collinear_slicing,
                        jet_radius=args.jet_radius, jet_draws=args.jet_draws)
        if inclusive:
            args.cut = 1.
            if math.isclose(args.roots, data['model']['mz'], rel_tol=1e-14):
                p.error('Choose a CM energy away from the zero-width Z pole')
        if charged_beam:
            if not 0 <= args.min_pair_mass < args.roots:
                p.error('The minimum pair mass must be nonnegative and below the CM energy')
            low = max(args.min_pair_mass, sum(args.masses[2:]))
            if any(low <= data['model'][pole] <= args.roots for pole in ('mz','mh')):
                p.error('Increase --min-pair-mass to exclude zero-width Z and Higgs resonances')
            data['minimum_pair_mass_GeV'] = args.min_pair_mass
        if not ((inclusive or 0 < args.cut < 1) and 1 <= args.seed < 30081 and args.points >= 10 and args.iterations >= 3):
            p.error('Expected 0 < cut < 1, seed 1 to 30080, at least 10 points and 3 iterations')
        data.update(energy_GeV=args.roots, abs_cos_max=args.cut, points=args.points,
                    iterations=args.iterations, seed=args.seed)
    if data.get('yukawa_scale_GeV'):
        data['weight'] += f", MSbar Yukawas at {args.yukawa_scale:g} GeV in Born and QCD"
    if args.survey_workers>1 and (args.build_only or decay):
        p.error('--survey-workers requires a scattering integration')
    if args.angular:
        import angular
        try:
            angular.validate(data, **refinement)
        except ValueError as exc:
            p.error(str(exc))
    saved = saved_components(args,data)
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=False)
    if saved:
        record = dict(previous=str(args.resume_from.resolve()),reused=[
            dict(host=h,square=s) for h,s in sorted(saved)])
        (args.output/'resume.json').write_text(json.dumps(record,indent=2)+'\n')
    (args.output/'inputs.json').write_text(json.dumps(data, indent=2)+'\n')
    os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    i = data['incoming_count']
    process = ' '.join(data['legs'][:i])+' -> '+' '.join(data['legs'][i:])
    print(f"{process}   {data['weight']}   {args.roots} GeV", flush=True)
    args.provider = build(args, project, data)
    if args.build_only:
        print(f'Event callback {args.provider}')
        return
    if args.angular:
        write_angular(args, data, refinement)
        if not (args.madgraph or args.calchep):
            return
    shared_error = 0.
    if data['provider']=='four_gluon' or tagged:
        hard=ctypes.CDLL(str(args.provider)).hc_jet_error_pb
        hard.restype=ctypes.c_double
        shared_error=hard()
        if not (math.isfinite(shared_error) and shared_error>=0):
            raise ValueError('Invalid error on the resolved jet integral')
        (args.output/'radiation.json').write_text(json.dumps(
            dict(shared_sampling_error_pb=shared_error),indent=2)+'\n')
    run_surveys(args,data,saved,shared_error,process)


def run_surveys(args,data,saved,shared_error,process):
    """Only compare after successful completion and closing both rates files."""
    if not args.native_ufo:
        write_rates(args,data,saved,shared_error,process)
        return
    expected = ['n_calchep','MadEvent'] if args.calchep else ['MadEvent']
    # The loop-induced native driver is an independent process with its
    # own MG project and cards. It needs only the finalized inputs.json.
    if (args.survey_workers>len(expected) and data['incoming_count']==2
            and not survey_labels(data) and compare.native_driver(data)=='native_mg.py'):
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=1) as pool:
            native = pool.submit(compare.native_survey,copy(args),data)
            write_rates(args,data,saved,shared_error,process)
            folder = native.result()
        compare.compare(args.output,folder,expected)
    else:
        write_rates(args,data,saved,shared_error,process)
        compare.run_native(args,data,expected)


def write_rates(args,data,saved,shared_error,process):
    decay = data['incoming_count']==1
    unit = 'GeV' if decay else 'pb'
    args.signed_weight = decay_weight(args, data) if decay else 1
    signed = args.signed_weight < 0
    report = 'signed_check.tsv' if signed else 'rates.tsv'
    label = 'fixed_order_sum_' if signed else 'value_'
    with (args.output/report).open('w') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(['process', 'host', label+unit, 'error_'+unit, 'calls'])
        for name, (value, error, calls), exact in surveys(args, data, saved):
            if not (math.isfinite(value) and math.isfinite(error) and (value>0 or data.get('sampling') in ('coherent-minus-loop','signed smooth')) and error>=0 and calls>0):
                raise ValueError(f'Invalid survey in {name}')
            error=math.hypot(error, shared_error)
            if exact is not None and not math.isclose(value, exact, rel_tol=1e-6):
                raise RuntimeError(f'{name} failed analytic phase-space check at {exact:.10g} GeV')
            if signed:
                value = -value
                print('Signed fixed-order check only', flush=True)
            if value <= 0 and not signed:
                print('Signed fixed-order coefficient only. Inspect components.tsv.', flush=True)
            writer.writerow([process, name, value, error, calls])
            f.flush()
            print(f'{name:12} {value:.10g} +/- {error:.4g} {unit} ({calls} calls)', flush=True)
