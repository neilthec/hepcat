"""Verify the session that the exported CalcHEP Monte Carlo executable opens."""

from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


HELPER = Path(__file__).resolve().parents[2] / 'source/internal/export/calchep-session.cmake'
CMAKE = shutil.which('cmake')


@unittest.skipUnless(CMAKE, 'CMake is required to configure a CalcHEP session')
class CalcHEPSessionTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.project = Path(tmp.name)
        self.session = self.project / 'build' / 'results'
        self.saved = self.session / 'session.dat'
        self.fallback = self.session / 'aux' / 'session.dat'
        self.archive = self.session.with_name('results.previous')
        self.defaults = self.project / 'calchep-session-defaults.dat'
        self.defaults.write_text('photon cuts\n')
        self.script = self.project / 'configure.cmake'
        self.script.write_text(
            'cmake_minimum_required(VERSION 3.10)\n'
            'include("${HELPER}")\n'
            'hepcat_prepare_calchep_session("build/results" "${CUTS}" "${OVERWRITE}")\n'
        )

    def configure(self, cuts=True, overwrite=True):
        subprocess.run(
            [CMAKE, f'-DHELPER={HELPER}', f'-DCUTS={cuts}', f'-DOVERWRITE={overwrite}',
             '-P', str(self.script)],
            cwd=self.project, capture_output=True, text=True, check=True,
        )

    def test_new_session_seeds_fallback_and_reexport_preserves_edits(self):
        self.configure()
        self.assertFalse(self.saved.exists())
        self.assertEqual(self.fallback.read_text(), self.defaults.read_text())
        self.saved.write_text('user settings\n')
        self.configure()
        self.assertEqual(self.saved.read_text(), 'user settings\n')
        self.assertFalse(self.archive.exists())

    @unittest.skipUnless(shutil.which("cc"), "A C compiler is required for the CalcHEP link check")
    def test_link_helpers_without_lib_prefix(self):
        lib = self.project / "lib"
        lib.mkdir()
        for helper in ("sqme_aux", "lhapdf"):
            subprocess.run(["cc", "-shared", "-fPIC", "-x", "c", "-", "-o", str(lib / (helper + ".so"))],
                           input=f"int {helper}(void) {{ return 1; }}\n", text=True, check=True)
        (self.project / "main.c").write_text(
            "int sqme_aux(void), lhapdf(void);\nint main(void) { return sqme_aux()+lhapdf()!=2; }\n")
        (self.project / "CMakeLists.txt").write_text(
            'cmake_minimum_required(VERSION 3.10)\nproject(check C)\n'
            'include("${HELPER}")\nset(CALCHEP_ROOT "${CMAKE_CURRENT_SOURCE_DIR}")\n'
            'add_executable(n_calchep main.c)\nhepcat_link_calchep_helpers(n_calchep)\n')
        for command in [[CMAKE, "-S", ".", "-B", "build", f"-DHELPER={HELPER}"],
                        [CMAKE, "--build", "build"], ["./build/n_calchep"]]:
            subprocess.run(command, cwd=self.project, check=True, capture_output=True, text=True)

    def test_migrate_legacy_session_only_when_requesting_and_overwriting_cuts(self):
        self.fallback.parent.mkdir(parents=True)
        self.saved.write_text('saved with blank cuts\n')
        self.fallback.write_text('old defaults\n')
        (self.session / 'events_1.txt').write_text('saved events\n')
        self.configure(cuts=False)
        self.configure(overwrite=False)
        self.assertFalse(self.archive.exists())
        self.configure()
        self.assertEqual((self.archive / 'session.dat').read_text(), 'saved with blank cuts\n')
        self.assertEqual((self.archive / 'events_1.txt').read_text(), 'saved events\n')
        self.assertFalse(self.saved.exists())
        self.assertEqual(self.fallback.read_text(), self.defaults.read_text())

    def test_changed_and_removed_cuts_preserve_each_previous_session(self):
        self.configure()
        self.defaults.write_text('stricter photon cuts\n')
        self.configure()
        self.assertEqual((self.archive / 'aux/session.dat').read_text(), 'photon cuts\n')
        self.defaults.write_text('aliases only\n')
        self.configure(cuts=False)
        other = self.session.with_name('results.previous-2')
        self.assertEqual((other / 'aux/session.dat').read_text(), 'stricter photon cuts\n')
        self.assertEqual(self.fallback.read_text(), 'aliases only\n')

    def test_running_session_is_kept_in_place(self):
        self.configure()
        (self.session / '.lock').touch()
        self.defaults.write_text('stricter photon cuts\n')
        with self.assertRaises(subprocess.CalledProcessError) as failure:
            self.configure()
        self.assertIn('n_calchep', failure.exception.stderr)
        self.assertEqual(self.fallback.read_text(), 'photon cuts\n')
        self.assertFalse(self.archive.exists())
