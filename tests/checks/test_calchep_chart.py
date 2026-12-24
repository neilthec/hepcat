"""Check the physical phase-space reconstruction used for sparse CalcHEP precision replays."""
import csv
from decimal import Decimal, localcontext
import importlib.util
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

MODULE = Path(__file__).resolve().parents[2] / 'source/internal/export/calchep_chart.py'
spec = importlib.util.spec_from_file_location('calchep_chart', MODULE)
chart = importlib.util.module_from_spec(spec)
spec.loader.exec_module(chart)


class GraphReplaySources(unittest.TestCase):
    def test_graph_headers_and_binary_are_copied_only_for_a_graph_export(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            export, include = root/'export', root/'spinas/include'
            for path in (export, include, include.parent/'source', root/'wide', root/'compiled'):
                path.mkdir(parents=True)
            (include/'types.h').write_text(
                '#if defined WITH_LONG_DOUBLE\ntypedef long double ldouble;\n'
                '#else\ntypedef double ldouble;\n#endif\n')
            for unit in ('cmatrix', 'cvector', 'particle', 'sproduct', 'propagator'):
                (include.parent/'source'/f'{unit}.cpp').touch()
            for name in ('spinas-runtime.hpp', 'process.hpp', 'numerical_archive.hpp',
                         'numerical_tape.hpp', 'numerical_unused.hpp'):
                (export/name).touch()
            (export/'process.cpp').write_text(
                '#include "numerical_runtime.hpp"\n#include "numerical_archive.hpp"\n')
            (export/'numerical_runtime.hpp').write_text(
                '#include "numerical_projection.hpp"\n#include "numerical_archive.hpp"\n'
                'auto y = std::tan(z) + std::exp(z);\n')
            (export/'numerical_projection.hpp').write_text('#include "numerical_tape.hpp"\n')
            # Deliberately invalid UTF-8 spanning more than one copy chunk.
            binary = b'\x00\xffstd::abs(z)\r\n' * 80000
            (export/'process.hcg').write_bytes(binary)
            target, _, hashes = chart.prepare_spinas(root/'wide', export, include)
            self.assertEqual((target/'process.hcg').read_bytes(), binary)
            for name in ('process.hcg', 'numerical_runtime.hpp', 'numerical_projection.hpp',
                         'numerical_tape.hpp', 'numerical_archive.hpp'):
                self.assertTrue((target/name).is_file())
                self.assertEqual(hashes[name], chart.digest(export/name))
            self.assertNotIn('numerical_unused.hpp', hashes)
            self.assertIn('hepcat_quad::tan(z) + hepcat_quad::exp(z)',
                          (target/'numerical_runtime.hpp').read_text())
            # Ignore a previous graph still present in a compiled export directory.
            (export/'process.cpp').write_text('#include "process.hpp"\n')
            target, _, hashes = chart.prepare_spinas(root/'compiled', export, include)
            self.assertFalse((target/'process.hcg').exists())
            self.assertNotIn('numerical_runtime.hpp', hashes)


class ReplayInputs(unittest.TestCase):
    def test_widths_are_not_reference_parameters_in_either_export_format(self):
        inputs = runpy.run_path(str(MODULE.with_name('calchep-precision.py')))['validation_inputs']
        names = ['mass', 'width', 'strong']
        manifest = {'ParameterOrder': names, 'ParameterDefaults': [{'Real': x} for x in (12, 2, 1.2)]}
        config = {'ParameterNames': names, 'ParameterMap': {'strong': 'GG'}}
        native = inputs(dict(manifest, WidthIndices=[1]), config)
        self.assertEqual(native, inputs(manifest, dict(config, WidthParameterIndices=[1])))
        widths, parameters, gg = native
        self.assertEqual(widths, [1])
        self.assertNotIn('width', parameters)
        self.assertIn('"GG",hepcat_spinas::checked_calchep_parameter(values[2],"strong")', parameters)
        self.assertEqual(gg, 1.2)
        self.assertIn('width', inputs(manifest, config)[1])
        with self.assertRaises(ValueError):
            inputs(dict(manifest, WidthIndices=[3]), config)


class Binary128Compiler(unittest.TestCase):
    def setUp(self):
        self.discover = runpy.run_path(str(MODULE.with_name('calchep-precision.py')))['binary128_compiler']

    def test_matrix_batches_preserve_inputs_and_keep_sqme_replaceable(self):
        plan = self.discover.__globals__['matrix_commands']
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            names = ['a.c', 'b.c', 'sqme.c', 'c.c', 'd.c', 'e.c', 'f.c']
            for name in names:
                (root / name).write_text('x' * (20 if name == 'd.c' else 4))
            args = ('gcc', ['-fPIC'], '-shared', root, names, 'aux.so', 'matrix.so', True)
            small, = plan(*args)
            self.assertEqual([s for s in small if s.endswith('.c')], [str(root / n) for n in names])
            *parts, link = plan(*args, max_files=2, max_bytes=12)
            self.assertEqual([[Path(s).name for s in cmd if s.endswith('.c')] for cmd in parts],
                             [['a.c', 'b.c'], ['c.c'], ['d.c'], ['e.c', 'f.c']])
            self.assertEqual([s for s in link if s.endswith(('.o', '.c'))],
                             [parts[0][-1], str(root/'sqme.c'), *(cmd[-1] for cmd in parts[1:])])
            self.assertIn('-lquadmath', link)
            self.assertEqual(len({cmd[-1] for cmd in parts}), len(parts))

    @unittest.skipUnless(sys.platform == 'linux' and shutil.which('gcc'), 'Requires Linux and GCC')
    def test_batched_matrix_relinks_with_one_changed_translation_unit(self):
        import ctypes
        plan = self.discover.__globals__['matrix_commands']
        with tempfile.TemporaryDirectory() as tmp, mock.patch.dict(os.environ, HEPCAT_CALCHEP_LARGE_MATRIX='1'):
            root = Path(tmp)
            (root/'before.c').write_text('int before(void){return 3;}')
            (root/'after.c').write_text('int after(void){return 5;}')
            decl = 'int before(void), after(void); int test(void){return before()'
            (root/'sqme.c').write_text(decl + '+after();}')
            (root/'chart.c').write_text(decl + '-after();}')
            (root/'aux.c').write_text('int aux(void){return 0;}')
            subprocess.run(['gcc', '-fPIC', '-shared', 'aux.c', '-o', 'aux.so'], cwd=root, check=True)
            *parts, link = plan('gcc', ['-fPIC'], '-shared', root, ['before.c', 'sqme.c', 'after.c'],
                                root/'aux.so', root/'test.so', False, max_files=1)
            for cmd in [*parts, link]:
                subprocess.run(cmd, cwd=root, check=True)
            self.assertEqual(ctypes.CDLL(str(root/'test.so')).test(), 8)
            link[link.index(str(root/'sqme.c'))] = str(root/'chart.c')
            link[link.index('-o')+1] = str(root/'chart.so')
            subprocess.run(link, check=True)
            self.assertEqual(ctypes.CDLL(str(root/'chart.so')).test(), -2)

    def test_large_matrix_flags_are_local_to_linux_x86_64(self):
        flags = self.discover.__globals__['large_matrix_flags']
        with mock.patch.dict(os.environ), mock.patch.object(sys, 'platform', 'linux'), \
                mock.patch.object(os, 'uname') as uname:
            uname.return_value.machine = 'x86_64'
            os.environ.pop('HEPCAT_CALCHEP_LARGE_MATRIX', None)
            self.assertEqual(flags(), [])
            os.environ['HEPCAT_CALCHEP_LARGE_MATRIX'] = '1'
            self.assertIn('-mcmodel=large', flags())
            self.assertIn('-nostartfiles', flags())
            self.assertNotIn('-ffast-math', flags())
            uname.return_value.machine = 'aarch64'
            self.assertEqual(flags(), [])

    @unittest.skipUnless(sys.platform == 'linux' and os.uname().machine == 'x86_64' and shutil.which('gcc'),
                         'Requires Linux x86-64 and GCC')
    def test_matrix_can_reach_data_beyond_two_gib(self):
        # Separate the virtual addresses without generating gigabytes of code or data.
        import resource
        def bound_file_size():
            resource.setrlimit(resource.RLIMIT_FSIZE, (16 * 1024**2, 16 * 1024**2))

        with tempfile.TemporaryDirectory() as tmp, mock.patch.dict(os.environ, HEPCAT_CALCHEP_LARGE_MATRIX='1'):
            flags = self.discover.__globals__['large_matrix_flags']()
            subprocess.run(['gcc', '-shared', '-fPIC', *flags, '-Wl,--section-start=.data=0x90000000',
                            '-x', 'c', '-', '-o', 'matrix.so'], cwd=tmp, check=True,
                           input='static volatile double x=2.; double matrix(void){return x;}',
                           text=True, preexec_fn=bound_file_size)

    def test_linux_uses_path_gcc_and_respects_explicit_choices(self):
        with mock.patch.dict(os.environ), mock.patch.object(sys, 'platform', 'linux'), \
                mock.patch.object(shutil, 'which', side_effect=lambda name: '/bin/' + name) as which, \
                mock.patch('subprocess.run') as compile_probe:
            os.environ.pop('HEPCAT_QUADMATH_CC', None)
            compile_probe.return_value.returncode = 0
            self.assertEqual(self.discover(), '/bin/gcc')
            os.environ['HEPCAT_QUADMATH_CC'] = 'module-gcc'
            self.assertEqual(self.discover(), '/bin/module-gcc')
            self.assertEqual(self.discover('chosen-gcc'), '/bin/chosen-gcc')
            compile_probe.return_value.returncode = 1
            compile_probe.return_value.stderr = 'libquadmath missing'
            which.reset_mock()
            with self.assertRaisesRegex(ValueError, 'libquadmath missing'):
                self.discover()
            which.assert_called_once_with('module-gcc')

    def test_private_scalar_preserves_sub_double_precision(self):
        try:
            cc = Path(self.discover())
        except ValueError as exc:
            self.skipTest(str(exc))
        cxx = os.environ.get('HEPCAT_QUADMATH_CXX') or shutil.which(str(cc.with_name(cc.name.replace('gcc', 'g++'))))
        if not cxx:
            self.skipTest('The matching C++ compiler is unavailable.')
        source = r'''
#include "spinas-quad.hpp"
int main() {
    using namespace hepcat_quad;
    const real delta = 0x1p-90Q;
    const real x = 1 + delta;
    const complex z{x, delta};
    if (hepcat_quad::abs(-x) - 1 != delta || hepcat_quad::sqrt(z*z).imag() != delta) return 1;
    if (real_limits::epsilon() != 0x1p-112Q || !hepcat_quad::isnormal(real_limits::min())) return 2;
    if (hepcat_quad::isnormal(real_limits::min()/2) || hepcat_quad::isfinite(real_limits::infinity())) return 3;
    static_assert(std::is_same_v<decltype(hepcat_quad::abs(-3)), int>);
    const complex small{delta, delta};
    if (hepcat_quad::sin(small) != small || hepcat_quad::tan(small) != small) return 4;
    if (hepcat_quad::exp(small).real() - 1 != delta || hepcat_quad::cos(small).real() != 1) return 5;
}
'''
        with tempfile.TemporaryDirectory() as directory:
            binary = Path(directory) / 'quad'
            subprocess.run([cxx, '-std=gnu++23', '-I'+str(MODULE.parent), '-x', 'c++',
                            '-', '-o', binary, '-lquadmath'], input=source, text=True, check=True)
            subprocess.run([binary], check=True)


class CapturedCalcHEPSources(unittest.TestCase):
    def test_reuse_requires_matching_sources_and_the_captured_library(self):
        collect = runpy.run_path(str(MODULE.with_name('calchep-precision.py')))['capture_symbolic_sources']
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            captured = root / 'original' / 'aux'
            compiled = captured / 'so_generated' / 'hepcat_validation_u.so'
            compiled.parent.mkdir(parents=True)
            sources = captured / 'results'
            sources.mkdir()
            output = root / 'reference'
            (output / 'results').mkdir(parents=True)
            (output / 'so_generated').mkdir()
            for name in ('sqme.c', 'num_out.h', 'nType.h', 'sqme.inc', 'f1.o'):
                (sources / name).write_text(name)
            self.assertFalse(collect(captured.parent, output))
            compiled.write_bytes(b'original native matrix')
            self.assertFalse(collect(captured.parent, output))
            self.assertFalse(any((output / 'results').iterdir()))
            (sources / 'f1.c').write_text('source for f1')
            self.assertTrue(collect(captured.parent, output))
            self.assertEqual((output / 'results' / 'f1.c').read_text(), 'source for f1')
            self.assertFalse((output / 'results' / 'f1.o').exists())
            self.assertEqual((output / 'so_generated' / 'hepcat_precision.so').read_bytes(),
                             compiled.read_bytes())


class ReplayTimeBudget(unittest.TestCase):
    def test_renew_only_while_the_result_table_grows(self):
        run = runpy.run_path(str(MODULE.with_name('calchep-precision.py')))['run']
        with tempfile.TemporaryDirectory() as directory, mock.patch('subprocess.Popen') as launch, \
                mock.patch('os.killpg') as kill:
            root = Path(directory)
            values = root / 'GCC128.csv'
            process = launch.return_value
            waits = []

            def advancing(timeout):
                waits.append(timeout)
                if len(waits) == 3:
                    return 0
                with values.open('a') as out:
                    out.write(f'{len(waits)},1.0\n')
                raise subprocess.TimeoutExpired('probe', timeout)

            process.wait.side_effect = advancing
            run(['probe'], root, root / 'probe.log', None, progress=values)
            self.assertEqual(waits, [1800, 1800, 1800])
            kill.assert_not_called()
            # A preexisting table is not evidence of progress from a new run.
            process.wait.side_effect = [subprocess.TimeoutExpired('probe', 1800), 0]
            with self.assertRaisesRegex(TimeoutError, 'timed out'):
                run(['probe'], root, root / 'stalled.log', None, progress=values)
            kill.assert_called_once()

    def test_growing_results_never_extend_an_explicit_deadline(self):
        run = runpy.run_path(str(MODULE.with_name('calchep-precision.py')))['run']
        with tempfile.TemporaryDirectory() as directory, mock.patch('subprocess.Popen') as launch, \
                mock.patch('time.monotonic', return_value=500), mock.patch('os.killpg') as kill:
            root = Path(directory)
            values = root / 'spinas.csv'

            def too_late(timeout):
                if timeout == 5:  # Grace period after SIGTERM.
                    return 0
                values.write_text('1,0.7\n')
                raise subprocess.TimeoutExpired('probe', timeout)

            launch.return_value.wait.side_effect = too_late
            with self.assertRaisesRegex(TimeoutError, 'timed out'):
                run(['probe'], root, root / 'probe.log', 520, progress=values)
            self.assertEqual(launch.return_value.wait.call_args_list,
                             [mock.call(timeout=20), mock.call(timeout=5)])
            kill.assert_called_once()

    def test_remaining_time_for_each_compiler_and_explicit_total_deadline(self):
        run = runpy.run_path(str(MODULE.with_name('calchep-precision.py')))['run']
        with tempfile.TemporaryDirectory() as directory, mock.patch('subprocess.Popen') as launch, \
                mock.patch('time.monotonic', return_value=3500):
            root = Path(directory)
            process = launch.return_value
            process.wait.return_value = 0
            run(['compiler'], root, root / 'compiler.log', None)
            process.wait.assert_called_with(timeout=1800)
            run(['compiler'], root, root / 'compiler.log', 3550)
            process.wait.assert_called_with(timeout=50)
            with self.assertRaises(TimeoutError):
                run(['compiler'], root, root / 'compiler.log', 3450)
            self.assertEqual(launch.call_count, 2)


class CaptureProgress(unittest.TestCase):
    def test_scratch_root_and_capture_ownership_boundary(self):
        tools = runpy.run_path(str(MODULE.with_name('calchep-precision.py')))
        with tempfile.TemporaryDirectory() as tmp, mock.patch.dict(os.environ, HEPCAT_CALCHEP_TMPDIR=tmp):
            output = Path(tmp).resolve()
            private = output / 'hepcat-calchep-As8Qq1'
            (private/'aux/tmp').mkdir(parents=True)
            (private/'aux/tmp/archive_1.bt').write_bytes(b'abc')
            state = output / 'reference-state.txt'
            state.write_text(str(private) + '\n')
            self.assertEqual(tools['capture_progress'](output), (1, 3))
            link = output / 'hepcat-calchep-Z12345'
            link.symlink_to(private, target_is_directory=True)
            for path in (link, output/'other'/private.name, output/'other', Path('/tmp')/private.name):
                self.assertFalse(tools['capture_workspace'](str(path)))
                state.write_text(str(path) + '\n')
                self.assertEqual(tools['capture_progress'](output), (0, 0))

    @mock.patch.dict(os.environ, HEPCAT_CALCHEP_TMPDIR='')
    def test_generation_and_compilation_before_first_point(self):
        tools = runpy.run_path(str(MODULE.with_name('calchep-precision.py')))
        with tempfile.TemporaryDirectory() as directory, mock.patch('subprocess.Popen') as launch, \
                mock.patch('os.killpg') as kill:
            output = Path(directory)
            progress = lambda: tools['capture_progress'](output)
            state = output / 'reference-state.txt'
            state.write_text('/tmp/unrelated\n')
            self.assertEqual(progress(), (0, 0))
            state.write_text('/tmp/hepcat-calchep-A1b2C3\n')
            aux = output / 'aux'
            (aux / 'tmp').mkdir(parents=True)
            (aux / 'results').mkdir()
            archive = aux / 'tmp/archive_1.bt'
            source = aux / 'results/f1.c'
            obj = aux / 'results/f1.o'
            writes = iter([(archive, 128), (archive, 256), (source, 80), (obj, 50),
                           (output / 'points.csv', 12), None])

            def advance(timeout):
                action = next(writes)
                if not action:
                    return 0
                path, size = action
                path.write_bytes(b'x' * size)
                raise subprocess.TimeoutExpired('capture', timeout)

            launch.return_value.wait.side_effect = advance
            with mock.patch.dict(tools['capture_progress'].__globals__, {'Path': lambda _: output}):
                tools['run'](['capture'], output, output / 'log', None, progress=progress)
            kill.assert_not_called()
            self.assertEqual(launch.return_value.wait.call_count, 6)
            launch.return_value.wait.side_effect = [subprocess.TimeoutExpired('capture', 1800), 0]
            with self.assertRaises(TimeoutError):
                tools['run'](['capture'], output, output / 'stalled', None, progress=progress)
            kill.assert_called_once()


class SharedChartInputs(unittest.TestCase):
    def test_shared_inputs_are_matched_before_widening(self):
        compiler = shutil.which('c++')
        if not compiler:
            self.skipTest('C++ compiler unavailable')
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            inputs = root / 'parameters.csv'
            inputs.write_text('name,hex_value\nMW,0xa.0c51eb851eb88p+3\n')
            config = dict(ParameterNames=['Wmass', 'unused'], ParameterMap={'Wmass': 'MW'})
            manifest = dict(ParameterOrder=['local', 'unused', 'Wmass'])
            code = chart.shared_input_code(inputs, config, manifest)
            source = r'''#include <array>
#include <complex>
using Scalar = std::complex<long double>;
int check(Scalar mass) {
    std::array<Scalar,3> parameters{Scalar(1,2), Scalar(0.31333L), mass};
    @CODE@
    return parameters[2].real() != static_cast<long double>(80.385)
        || parameters[1].real() != static_cast<long double>(0.31333)
        || parameters[0] != Scalar(1,2);
}
int main() {
    return check(80.385L) || check(80.385) || check(80.386L) != 5
        || check(Scalar(80.385L,1)) != 4;
}
'''
            program = root / 'check'
            subprocess.run([compiler, '-std=c++17', '-x', 'c++', '-', '-o', program],
                           input=source.replace('@CODE@', code), text=True, check=True)
            subprocess.run([program], check=True)

    def test_ambiguous_or_nonfinite_capture_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            inputs = Path(directory) / 'parameters.csv'
            for rows in ['x,nan', 'x,0x1p0\nx,0x1p1']:
                inputs.write_text('name,hex_value\n'+rows+'\n')
                with self.assertRaises(ValueError):
                    chart.shared_input_code(inputs, dict(ParameterNames=[]), {})


class TwoBodyReplayTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.input = Path(directory.name) / 'original.csv'
        self.chart = Path(directory.name) / 'chart.csv'
        self.keys = [f'p{i}_{j}' for i in range(1, 5) for j in range(4)]
        self.masses = [0, 80.385, 1.3, 0.095]
        self.outlier = [157.43714327445457, 0, 0, 157.43714327445457,
                        176.77161058105776, 0, 0, -157.43714327445457,
                        167.10689178558172, -55.121502927825944, -147.59387990901695, -55.683837965952797,
                        167.10186206993063, 55.121502927825944, 147.59387990901695, 55.683837965952797]

    def write(self, points):
        with self.input.open('w', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(['point', *self.keys])
            writer.writerows([[i, *p] for i, p in points])

    def test_common_chart_preserves_direction_and_restores_all_mass_shells(self):
        self.write([(1125, self.outlier)])
        changes = chart.chart_points(self.input, self.chart, self.masses)
        with localcontext() as ctx, self.chart.open() as stream:
            ctx.prec = 80
            row, = csv.DictReader(stream)
            self.assertEqual(int(row['point']), 1125)
            p = [[Decimal(row[f'p{i}_{j}']) for j in range(4)] for i in range(1, 5)]
            for (energy, *q), mass in zip(p, self.masses):
                self.assertLess(abs(energy*energy-sum(x*x for x in q)-Decimal(mass)**2), Decimal('1e-42'))
            for j in range(4):
                self.assertLess(abs(p[0][j]+p[1][j]-p[2][j]-p[3][j]), Decimal('1e-44'))
            self.assertLess(abs(p[2][1]*Decimal(self.outlier[10]) - p[2][2]*Decimal(self.outlier[9])),
                            Decimal('1e-43'))
            self.assertEqual(p[0][3], Decimal(self.outlier[3]))
            self.assertLess(changes[1125], chart.COMPONENT_LIMIT)

    def test_duplicate_and_non_rounding_kinematic_changes_are_rejected(self):
        self.write([(1125, self.outlier), (1125, self.outlier)])
        with self.assertRaisesRegex(ValueError, 'duplicated'):
            chart.chart_points(self.input, self.chart, self.masses)
        wrong = self.outlier.copy()
        wrong[12] += 0.0001
        self.write([(1125, wrong)])
        with self.assertRaisesRegex(ValueError, 'rounding'):
            chart.chart_points(self.input, self.chart, self.masses)

    def test_three_outgoing_masses_and_four_momentum_conservation(self):
        self.keys = [f'p{i}_{j}' for i in range(1, 6) for j in range(4)]
        masses = [0, 0, 4, 3, 12]
        point = [11.5, 0, 0, 11.5, 11.5, 0, 0, -11.5, 5, 3.0000000000000004, 0, 0,
                 5, 0, 4, 0, 13, -3, -4, 0]
        self.write([(23, point)])
        changes = chart.chart_points(self.input, self.chart, masses)
        self.assertGreater(changes[23], 0)
        with localcontext() as ctx, self.chart.open() as stream:
            ctx.prec = 70
            row = next(csv.DictReader(stream))
            vectors = [[Decimal(row[f'p{i}_{j}']) for j in range(4)] for i in range(1, 6)]
            for v, mass in zip(vectors, masses):
                self.assertLess(abs(v[0]**2 - sum(x*x for x in v[1:]) - mass**2), Decimal('1e-44'))
            for j in range(4):
                self.assertLess(abs(sum(v[j] for v in vectors[:2]) - sum(v[j] for v in vectors[2:])),
                                Decimal('1e-44'))
        point[-2] = -3.99
        self.write([(23, point)])
        with self.assertRaises(ValueError):
            chart.chart_points(self.input, self.chart, masses)

    def test_nonfinite_and_duplicate_evaluations_are_rejected(self):
        for rows in ('1,NaN', '1,-0.01', '1,0.1\n1,0.2'):
            with self.subTest(rows=rows):
                self.input.write_text('point,squared\n'+rows+'\n')
                with self.assertRaises(ValueError):
                    chart.read_values(self.input, 'squared')

    def test_chart_keeps_a_mass_recomputed_at_extended_precision(self):
        self.write([(1125, self.outlier)])
        masses = [Decimal(x) for x in self.masses]
        # The wide model resolves a difference smaller than a binary64 ulp.
        with localcontext() as ctx:
            ctx.prec = 80
            masses[2] += Decimal('1.7e-17')
            self.assertEqual(float(masses[2]), self.masses[2])
            chart.chart_points(self.input, self.chart, masses)
            with self.chart.open() as stream:
                row = next(csv.DictReader(stream))
            energy, *spatial = [Decimal(row[f'p3_{j}']) for j in range(4)]
            self.assertLess(abs(energy**2 - sum(x*x for x in spatial) - masses[2]**2),
                            Decimal('1e-42'))


if __name__ == '__main__':
    unittest.main()
