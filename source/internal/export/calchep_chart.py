"""Replay both independent squared amplitudes at the same binary128 phase-space point."""
import csv
from decimal import Decimal, localcontext
import hashlib
import math
import os
from pathlib import Path
import re
import shutil
import sys

COMPONENT_LIMIT = 16 * sys.float_info.epsilon


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def outgoing_momenta(old, masses, energy):
    # Keep the independent outgoing directions and momentum ratios. Spatial
    # closure fixes the last vector; total energy fixes a single radial scale.
    vectors = [old[i:i+3] for i in range(9, len(old)-3, 4)]
    vectors.append([-sum(v[j] for v in vectors) for j in range(3)])
    norms = [sum(x*x for x in vector) for vector in vectors]
    scale = Decimal(1)
    for _ in range(16):
        energies = [(mass*mass + scale*scale*p2).sqrt() for mass, p2 in zip(masses, norms)]
        if any(e == 0 for e in energies):
            raise ValueError('Degenerate outgoing momentum.')
        residual = sum(energies) - energy
        if abs(residual) <= energy * Decimal('1e-65'):
            return [x for e, v in zip(energies, vectors) for x in [e, *(scale*y for y in v)]]
        slope = sum(scale*p2/e for p2, e in zip(norms, energies))
        if slope == 0:
            break
        scale -= residual/slope
        if scale <= 0:
            break
    raise ValueError('Unable to recover the outgoing energies on shell.')


def chart_points(source, destination, masses):
    """Keep the sampled beam momentum and scattering direction, reconstruct the dependent components."""
    changes = {}
    with localcontext() as ctx, source.open(newline='') as inp, destination.open('w', newline='') as out:
        ctx.prec = 80
        m = [Decimal(x) for x in masses]
        keys = [f'p{i}_{j}' for i in range(1, len(m)+1) for j in range(4)]
        rows = csv.DictReader(inp)
        writer = csv.writer(out)
        writer.writerow(['point', *keys])
        for row in rows:
            old = [Decimal(float(row[k])) for k in keys]
            beam = old[3]
            e1, e2 = [(beam**2 + x**2).sqrt() for x in m[:2]]
            energy = e1 + e2
            if len(m) < 4 or beam <= 0 or energy <= sum(m[2:]):
                raise ValueError('Invalid incoming beam or final-state threshold.')
            if len(m) == 4:
                radius = ((energy-m[2]-m[3])*(energy+m[2]+m[3])*
                          (energy-m[2]+m[3])*(energy+m[2]-m[3])).sqrt() / (2*energy)
                direction = old[9:12]
                norm = sum(x*x for x in direction).sqrt()
                if not norm:
                    raise ValueError('Degenerate scattering direction.')
                vec = [radius*x/norm for x in direction]
                outgoing = [(radius**2+m[2]**2).sqrt(), *vec,
                            (radius**2+m[3]**2).sqrt(), *[-x for x in vec]]
            else:
                outgoing = outgoing_momenta(old, m[2:], energy)
            q = [e1, 0, 0, beam, e2, 0, 0, -beam, *outgoing]
            index = int(row['point'])
            shift = max(abs(x-y) for x, y in zip(old, q)) / energy
            if shift > COMPONENT_LIMIT or index in changes:
                raise ValueError('Chart adjustment exceeds input rounding or point ID is duplicated.')
            changes[index] = float(shift)
            writer.writerow([index, *[format(Decimal(x), '.48e') for x in q]])
    if not changes:
        raise ValueError('No saved outlier points.')
    return changes


def read_values(path, key):
    with path.open(newline='') as f:
        result = {}
        for row in csv.DictReader(f):
            index = int(row['point'])
            if index in result or not Decimal(row[key]).is_finite() or Decimal(row[key]) < 0:
                raise ValueError('Invalid or duplicate squared amplitude.')
            result[index] = row[key]
        return result


def prepare_spinas(chart, export, include):
    # Preserve the generated process algebra and all SPINAS algorithms. GCC's
    # binary128 elementary functions live in libquadmath on both macOS and Linux.
    target = chart / 'spinas'
    target.mkdir()
    header = Path(__file__).with_name('spinas-quad.hpp')
    shutil.copyfile(header, target / header.name)
    math = re.compile(r'\bstd::(abs|acos|arg|atan2|copysign|cos|exp|floor|fma|frexp|hypot|isfinite|isnormal|ldexp|log|polar|pow|sin|sqrt|tan|to_string)\b')
    sources = sorted(include.glob('*.h'))
    units = ['cmatrix', 'cvector', 'particle', 'sproduct', 'propagator']
    sources += [include.parent / 'source' / (name + '.cpp') for name in units]
    sources += [export / name for name in ('spinas-runtime.hpp', 'process.hpp', 'process.cpp')]
    if (export / "spinas-conditioning.hpp").is_file():
        sources.append(export / "spinas-conditioning.hpp")
    # Follow the graph headers actually included by this export. A compiled
    # process can share a directory with stale files from a previous export.
    graph_headers = set()
    graph_include = re.compile(r'^\s*#\s*include\s*"(numerical_\w+\.hpp)"', re.MULTILINE)
    hashes = {}
    for source in sources:
        if source.name in hashes:
            raise ValueError('Ambiguous SPINAS source name.')
        hashes[source.name] = digest(source)
        text = source.read_text()
        if source.name in ('process.hpp', 'process.cpp') or source.name in graph_headers:
            for name in graph_include.findall(text):
                if name not in graph_headers:
                    graph_headers.add(name)
                    sources.append(export / name)
        if source.name == 'types.h':
            text, n = re.subn(r'#if\s+defined\s+WITH_LONG_DOUBLE\s+typedef long double ldouble;'
                              r'\s+#else\s+typedef double ldouble;\s+#endif',
                              'using ldouble = hepcat_quad::real;', text)
            if n != 1:
                raise ValueError('Unrecognized SPINAS scalar type declaration.')
        text = text.replace('std::numeric_limits<ldouble>', 'hepcat_quad::real_limits')
        (target / source.name).write_text(math.sub(r'hepcat_quad::\1', text))
    if graph_headers:
        # Keep the packed instructions byte-for-byte identical. Stream even
        # very large graphs, hashing the same bytes the replay will read.
        checksum = hashlib.sha256()
        with (export / 'process.hcg').open('rb') as src, (target / 'process.hcg').open('wb') as dst:
            for chunk in iter(lambda: src.read(1024 * 1024), b''):
                checksum.update(chunk)
                dst.write(chunk)
        hashes['process.hcg'] = checksum.hexdigest()
    return target, units, hashes


def shared_input_code(parameters, config, manifest):
    """Match checked_calchep_parameter's binary64 interface before either wide evaluation."""
    with parameters.open(newline='') as stream:
        captured = {}
        for row in csv.DictReader(stream):
            name = row['name']
            value = float.fromhex(row['hex_value'])
            if name in captured or not math.isfinite(value):
                raise ValueError('Duplicate or nonfinite captured CalcHEP input.')
            captured[name] = value
    lines = []
    for name in config['ParameterNames']:
        slot = manifest['ParameterOrder'].index(name)
        key = config.get('ParameterMap', {}).get(name, name)
        # The exporter prints long double literals. Promoting these directly
        # changes the independent masses relative to the original CalcHEP
        # call. Keep derived functions and the kinematics at full precision.
        lines.append(f'auto& p{slot} = parameters.at({slot});')
        lines.append(f'const double v{slot} = static_cast<double>(p{slot}.real());')
        lines.append(f'if (!std::isfinite(v{slot}) || p{slot}.imag() != 0 || '
                     f'(v{slot} == 0 && p{slot}.real() != 0)) return 4;')
        # CalcHEP can omit unused parameters from this subprocess. Check
        # every available shared value independently before accepting it.
        if key in captured:
            lines.append(f'if (v{slot} != {captured[key].hex()}) return 5;')
        lines.append(f'p{slot} = v{slot};')
    return '\n    '.join(lines)


def build_spinas(chart, export, include, config, manifest, gxx, run):
    target, units, hashes = prepare_spinas(chart, export, include)
    order = ','.join(str(x-1) for x in config['LegOrder'])
    widths = ''.join(f'parameters.at({int(i)}) = 0; ' for i in manifest.get('WidthIndices', []))
    normalize = repr(float(config.get('SPINASNormalizationFactor', 1)))
    driver = '''#include "process.hpp"
#include <fstream>
#include <sstream>
using Process = hepcat_generated::@CLASS@;
int main(int argc, char** argv) {
    if (argc != 3) return 1;
    Process process;
    process.set_widths_enabled(false);
    auto parameters = process.get_parameters();
    @WIDTHS@
    @SHARED@
    process.set_parameters(parameters);
    const std::array<int,@LEGS@> order{@ORDER@};
    if (std::string(argv[1]) == "--masses") {
        std::ofstream out(argv[2]);
        for (int slot : order)
            out << hepcat_quad::to_string(process.masses()[slot]) << '\\n';
        return !out;
    }
    std::ifstream in(argv[1]);
    std::ofstream out(argv[2]);
    std::string line, value;
    std::getline(in,line);
    out << "point,spinas\\n";
    while (std::getline(in,line)) {
        std::stringstream row(line);
        std::getline(row,value,',');
        auto id = std::stoul(value);
        Process::Momenta p{};
        for (int slot : order) for (auto& x : p[slot]) {
            if (!std::getline(row,value,',')) return 2;
            x = strtoflt128(value.c_str(),nullptr);
        }
        process.set_momenta(p);
        const auto result = process.amp2() * @NORMALIZATION@;
        if (!finiteq(result) || result<0) return 3;
        out << id << ',' << hepcat_quad::to_string(result) << '\\n';
    }
    return !out || hepcat_quad::real_limits::digits != 113;
}
'''
    (target / 'main.cpp').write_text(driver.replace('@CLASS@', manifest['Class']).replace('@ORDER@', order)
                                      .replace('@LEGS@', str(len(config['LegOrder'])))
                                      .replace('@SHARED@', shared_input_code(chart.parent / 'parameters.csv', config, manifest))
                                      .replace('@WIDTHS@', widths).replace('@NORMALIZATION@', normalize))
    executable = target / 'evaluate'
    run([gxx, '-std=gnu++23', '-I'+str(target), '-include', 'spinas-quad.hpp',
         *[target/(n+'.cpp') for n in units], target / 'process.cpp', target / 'main.cpp',
         '-o', executable, '-lquadmath'], target, chart/'build-spinas.log')
    return executable, hashes


def build_calchep(chart, old, commands, run):
    # Record the wide accumulator just before CalcHEP's public double return.
    # The probe also checks that converting it back exactly reproduces that ABI.
    source = old / 'reference-GCC128'
    sqme = (source / 'sqme.c').read_text()
    include = (source / 'sqme.inc').read_text()
    if sqme.count('"sqme.inc"') != 1 or include.count('return (double)result;') != 1:
        raise ValueError('Unsupported CalcHEP return instrumentation.')
    (chart / 'sqme.c').write_text(sqme.replace('"sqme.inc"', '"chart-sqme.inc"'))
    (chart / 'chart-sqme.inc').write_text('REAL hepcat_last_squared;\n' +
        include.replace('return (double)result;', 'hepcat_last_squared=result; return (double)result;'))
    library = chart / 'chart.so'
    link = [str(x) for x in commands[-2]]
    link[link.index(str(source/'sqme.c'))] = str(chart/'sqme.c')
    link[link.index('-o')+1] = str(library)
    run(link, chart, chart/'build-calchep.log')
    original = (old/'replay.c').read_text()
    before, marker, after = original.partition(' FILE*input=fopen(argv[2]')
    if not marker:
        raise ValueError('Unsupported CalcHEP validation bridge.')
    match = re.search(r'interface->sqme\(1,([^,]+),momenta,NULL,&error\)', after)
    if not match:
        raise ValueError('Missing CalcHEP coupling.')
    probe = before + '''
 REAL* wide=dlsym(handle,"hepcat_last_squared");
 if(!wide || FLT128_MANT_DIG!=113) return 12;
 FILE* in=fopen(argv[2],"r");FILE* out=fopen(argv[4],"w");
 if(!in || !out) return 13;
 fgets(line,sizeof line,in); fputs("point,calchep\\n",out);
 while(fgets(line,sizeof line,in)){
   char* end=NULL; unsigned id=strtoul(line,&end,10); REAL physical[4*legs],momenta[4*legs];
   for(int i=0;i<4*legs;i++){if(*end!=',')return 14;physical[i]=strtoflt128(end+1,&end);}
   for(int i=0;i<legs;i++)for(int j=0;j<4;j++)momenta[4*i+j]=physical[4*order[i]+j];
   int error=0;*wide=nanq("");
   double result=interface->sqme(1,@GG@,momenta,NULL,&error);
   if(error || !finiteq(*wide) || *wide<0 || (double)*wide!=result) return 15;
   char number[128];quadmath_snprintf(number,sizeof number,"%.36Qg",*wide);
   fprintf(out,"%u,%s\\n",id,number);
 }
 return fclose(out)!=0;
}
'''
    (chart/'probe.c').write_text(probe.replace('@GG@', match.group(1)))
    command = [str(x) for x in commands[-1]]
    command[command.index(str(old/'replay.c'))] = str(chart/'probe.c')
    executable = chart/'evaluate'
    command[command.index('-o')+1] = str(executable)
    run(command, chart, chart/'build-probe.log')
    return executable, library


def replay(output, export, spinas_header, manifest, config, raw_outliers, gcc, commands, seed, tolerance, run):
    chart = output/'same-chart'
    chart.mkdir()
    order = config['LegOrder']
    masses = [manifest['Masses'][i-1] for i in order]
    cc = Path(gcc)
    driver = re.sub(r'gcc(?=(-[0-9.]+)?$)', 'g++', cc.name)
    if driver == cc.name:
        driver = 'c++' if cc.name == 'cc' else 'g++'
    gxx = os.environ.get('HEPCAT_QUADMATH_CXX') or shutil.which(str(cc.with_name(driver))) or driver
    spinas, hashes = build_spinas(chart, export, Path(spinas_header), config, manifest, gxx, run)
    # A derived mass can round differently when reevaluated at 113 bits.
    # Recover the actual shell of this process while keeping every captured
    # CalcHEP parameter, including the native controls, unchanged.
    mass_file = chart/'masses.txt'
    run([spinas, '--masses', mass_file], chart, chart/'read-masses.log')
    chart_masses = [Decimal(line) for line in mass_file.read_text().splitlines()]
    if len(chart_masses) != len(masses):
        raise ValueError('Incomplete external mass list from the binary128 process.')
    for wide, value in zip(chart_masses, masses):
        native = Decimal(value)
        if (not wide.is_finite() or wide < 0 or (native == 0) != (wide == 0)
                or abs(wide - native) > Decimal(COMPONENT_LIMIT) * native):
            raise ValueError('Binary128 and captured external masses differ beyond input rounding.')
    points = output/'calchep-chart.csv'
    shifts = chart_points(output/'points.csv', points, chart_masses)
    source_hash = digest(points)
    cpp_input = digest(points)
    run([spinas, points, chart/'spinas.csv'], chart, chart/'spinas.log', progress=chart/'spinas.csv')
    ch, library = build_calchep(chart, output, commands, run)
    ch_input = digest(points)
    run([ch,library,points,output/'parameters.csv',chart/'calchep.csv',str(tolerance),str(len(order))],
        chart, chart/'calchep.log', progress=chart/'calchep.csv')
    if cpp_input != ch_input or cpp_input != source_hash or digest(points) != source_hash:
        raise ValueError('The common chart input changed.')
    values = [read_values(file, key) for file,key in [
        (output/'points.csv','hepcat'),(output/'points.csv','calchep'),(output/'GCC128.csv','replayed_calchep'),
        (chart/'spinas.csv','spinas'),(chart/'calchep.csv','calchep')]]
    if any(v.keys() != shifts.keys() for v in values):
        raise ValueError('Incomplete precision replay.')
    rows=[]
    with localcontext() as ctx:
        ctx.prec=80
        for index,shift in shifts.items():
            native,reference,unprojected,left,right = [v[index] for v in values]
            a,b = Decimal(left),Decimal(right)
            scale=max(a,b)
            relative=abs(a-b)/scale if scale else Decimal(0)
            original=Decimal(native)
            scale=max(a,original)
            native_change=abs(a-original)/scale if scale else Decimal(0)
            rows.append(dict(Point=index,RawSPINAS=native,RawCalcHEP=reference,UnprojectedCalcHEP=unprojected,
                             SPINAS=left,CalcHEP=right,RelativeError=float(relative),ComponentChangeOverECM=shift,
                             RawToRefinedSPINASRelativeChange=float(native_change)))
    failures=sum(max(r['RelativeError'], r['RawToRefinedSPINASRelativeChange'])>tolerance for r in rows)
    return dict(Status='FAIL' if failures else 'PASS',Seed=seed,Masses=masses,RequestedPoints=len(rows),ComparedPoints=len(rows),
                Mismatches=failures, Errors=0, RelativeTolerance=tolerance, SPINASMantissaBits=113,
                CalcHEPMantissaBits=113, SharedInputMantissaBits=53, ParametersSHA256=digest(output/'parameters.csv'),
                SPINASChartMasses=[str(m) for m in chart_masses],
                MaximumComponentChangeOverECM=max(shifts.values()),
                ComponentChangeLimitOverECM=COMPONENT_LIMIT, MaximumRelativeError=max(r['RelativeError'] for r in rows),
                MaximumSPINASRelativeChange=max(r['RawToRefinedSPINASRelativeChange'] for r in rows),
                SourceOutliersSHA256=digest(raw_outliers), InputSHA256=source_hash, SPINASInputSHA256=cpp_input,
                CalcHEPInputSHA256=ch_input, SPINASInputSourcesSHA256=hashes, SPINASCompiler=gxx,
                Rows=rows)
