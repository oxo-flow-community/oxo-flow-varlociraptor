"""Mutation self-checks for test/check_rerun_guards.py.

Copies modules/ and scripts/ into a temporary root, confirms the unmutated
copy passes, then reverts each script-level rerun fix one at a time while
leaving decoy text (the datavzrd docstring mention / the earlier outdir.mkdir)
in place, and asserts the checker exits nonzero.
"""

import pathlib
import shutil
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
CHECKER = ROOT / "test" / "check_rerun_guards.py"


def run_checker(root):
    return subprocess.run(
        [sys.executable, "-I", str(CHECKER), "--root", str(root)],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        universal_newlines=True,
    )


def main():
    with tempfile.TemporaryDirectory(prefix="rerun-guards-") as tmp_name:
        tmp = pathlib.Path(tmp_name)
        shutil.copytree(str(ROOT / "modules"), str(tmp / "modules"))
        shutil.copytree(str(ROOT / "scripts"), str(tmp / "scripts"))

        base = run_checker(tmp)
        if base.returncode != 0:
            print("mutation self-check: baseline checker failed:")
            print(base.stdout)
            return 1

        # Mutation 1: remove the real datavzrd argv flag, keep docstring mention.
        dv = tmp / "scripts" / "datavzrd.py"
        orig = dv.read_text()
        needle = '                    "--overwrite-output",\n'
        if needle not in orig:
            print("mutation self-check: datavzrd argv flag line not found")
            return 1
        mutated = orig.replace(needle, "", 1)
        if "--overwrite-output" not in mutated:
            print("mutation self-check: docstring decoy unexpectedly absent")
            return 1
        dv.write_text(mutated)
        mut1 = run_checker(tmp)
        dv.write_text(orig)
        if mut1.returncode == 0:
            print("mutation self-check failed: datavzrd argv mutation was not caught")
            return 1
        if "datavzrd.py" not in mut1.stdout or "overwrite-output" not in mut1.stdout:
            print("mutation self-check: unexpected datavzrd failure output:")
            print(mut1.stdout)
            return 1

        # Mutation 2: revert targetpath.mkdir; keep the earlier outdir.mkdir.
        pv = tmp / "scripts" / "download_vep_plugins.py"
        orig = pv.read_text()
        needle = "targetpath.mkdir(parents=True, exist_ok=True)"
        if needle not in orig:
            print("mutation self-check: targetpath.mkdir fix not found")
            return 1
        mutated = orig.replace(needle, "targetpath.mkdir()", 1)
        if "outdir.mkdir(parents=True, exist_ok=True)" not in mutated:
            print("mutation self-check: outdir.mkdir decoy unexpectedly absent")
            return 1
        pv.write_text(mutated)
        mut2 = run_checker(tmp)
        pv.write_text(orig)
        if mut2.returncode == 0:
            print("mutation self-check failed: plugin extraction mutation was not caught")
            return 1
        if (
            "download_vep_plugins.py" not in mut2.stdout
            or "targetpath.mkdir" not in mut2.stdout
        ):
            print("mutation self-check: unexpected plugin failure output:")
            print(mut2.stdout)
            return 1

    print(
        "  mutation self-checks caught reverted datavzrd argv flag and "
        "targetpath.mkdir extraction fix"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
