"""Request unsquared QED diagrams from the CalcHEP 3.9.2 symbolic generator."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import tempfile

LIMIT_HEADER = Path("c_source/symb/include/model.h")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tree_digest(records):
    return hashlib.sha256(json.dumps(records, separators=(",", ":")).encode()).hexdigest()


def build_extended(stock, destination):
    """Build a temporary generator with a higher external-particle limit."""
    for folder in ("lib", "c_source", "include"):
        shutil.copytree(stock / folder, destination / folder, ignore=shutil.ignore_patterns("*.o"))
    shutil.copyfile(stock / "FlagsForMake", destination / "FlagsForMake")
    for folder in ("bin", "sbin"):
        (destination / folder).mkdir()
    header = destination / LIMIT_HEADER
    original = header.read_text()
    if original.count("#define MAXINOUT 9") != 1:
        raise ValueError(f"Expected the stock CalcHEP 3.9.2 MAXINOUT definition in {header}")
    header.write_text(original.replace("#define MAXINOUT 9", "#define MAXINOUT 11"))
    archive = destination / "lib/symb.a"
    archive.unlink()  # Only the private build is modified.
    directory = destination / "c_source/symb"
    archive_target = "../../lib/symb.a"
    subprocess.run(["make", "-j1", archive_target], cwd=directory, check=True)

    def members(path):
        return set(subprocess.check_output(["ar", "-t", path], text=True).splitlines())

    # The stock archive also contains polynomial-library objects. The diagram
    # enumerator does not use them, but the complete symbolic executable links them.
    original_archive = stock / "lib/symb.a"
    extra = sorted(members(original_archive) - members(archive))
    if extra:
        with tempfile.TemporaryDirectory() as object_directory:
            subprocess.run(["ar", "-x", original_archive, *extra], cwd=object_directory, check=True)
            subprocess.run(["ar", "-r", archive, *extra], cwd=object_directory, check=True)
    subprocess.run(["ranlib", *(["-c"] if sys.platform == "darwin" else []), archive], check=True)
    subprocess.run(["make", "../../bin/s_calchep"], cwd=directory, check=True)
    return {"stock_header_sha256": digest(stock / LIMIT_HEADER), "extended_header_sha256": digest(header),
            "extended_executable_sha256": digest(destination / "bin/s_calchep"),
            "reused_archive_objects": extra}


def prepare_model(source, target):
    """Write the repository's QED reference input in CalcHEP's fixed-column layout."""
    captions = {"prtcls": "Particles", "lgrng": "Lagrangian", "vars": "Variables", "func": "Constraints"}
    for filename, caption in captions.items():
        lines = (source / (filename+"2.mdl")).read_text().splitlines()
        start = 2 if lines[1].strip() == caption else 1
        cells = [[cell.strip() for cell in line.strip().rstrip("|").split("|")]
                 for line in lines[start:] if line.strip()]
        if any(len(row) != len(cells[0]) for row in cells):
            raise ValueError(f"Inconsistent column count in {filename}2.mdl")
        widths = [max(map(len, column))+1 for column in zip(*cells)]
        rows = ["|".join(cell.ljust(w) for cell, w in zip(row, widths))+"|" for row in cells]
        (target / (filename+"1.mdl")).write_text("\n".join([lines[0], caption, *rows])+"\n")
    (target/"extlib1.mdl").write_text("QED\nLibraries\nExternal libraries and function prototypes |\n")


def enumerate_process(stock, generator, model, n, pairs, extended=False):
    """Decode proces.tp; return None only for the explicit external-leg limit."""
    process = "e,E->" + ",".join(["e", "E"]*(pairs-1) + ["A"]*(n-2*pairs))
    with tempfile.TemporaryDirectory() as temp:
        work = Path(temp)
        for sub in ("tmp", "results", "models"):
            (work/sub).mkdir()
        prepare_model(model, work/"models")
        keys = "{[{]{" + process + "{{0"
        result = subprocess.run([generator, "-blind", keys], cwd=work, capture_output=True,
                                env={**os.environ, "CALCHEP": str(stock), "nParProc": "0"},
                                timeout=180)
        tree = work/"tmp/proces.tp"
        if not tree.is_file():
            log = (result.stdout+result.stderr).decode(errors="replace").strip()
            if n == 9 and not extended and "Too many particles" in log:
                return None
            raise RuntimeError(f"CalcHEP supplied no tree list for {process}: {log}")
        width = 19 if extended else 15
        records = [list(row[:2*n-3]) for row in struct.iter_unpack(f"@{width}hci", tree.read_bytes())]
        menu = (work/"tmp/menup.ch").read_text()
        if len(records) != int(menu.split("|")[3]) or not records:
            raise ValueError(f"Incomplete unsquared tree list for {process}")
        return records
