"""Check the physical phase-space reconstruction used for sparse CalcHEP precision replays."""
import csv
from decimal import Decimal, localcontext
import importlib.util
from pathlib import Path
import runpy
import tempfile
import unittest
from unittest import mock

MODULE = Path(__file__).resolve().parents[2] / 'source/internal/export/calchep_chart.py'
spec = importlib.util.spec_from_file_location('calchep_chart', MODULE)
chart = importlib.util.module_from_spec(spec)
spec.loader.exec_module(chart)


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
