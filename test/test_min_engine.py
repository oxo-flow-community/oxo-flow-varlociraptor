#!/usr/bin/env python3
"""Minimum-supported-engine probe for the metadata/scenario startup path.

The documented engine floor is oxo-flow >= 0.17.0: the first release that
expands {config.*} placeholders in rule-level envvars (metadata::validate_metadata
and the scenario/QC envvars depend on it). This probe runs the cheap
metadata::validate_metadata + calling::render_scenario target in an isolated
copy and checks the default and custom scenario paths. Run it with the floor
binary (CI does) as well as newer engines.

Usage: OXO=/path/to/oxo-flow python3 -I test/test_min_engine.py
"""

import hashlib
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
OXO = os.environ.get("OXO") or shutil.which("oxo-flow") or "oxo-flow"
MIN_VERSION = (0, 17, 0)

CUSTOM_SCENARIO = """# custom minimum-engine probe scenario
samples:
  sampleA:
    resolution: 0.01
    contamination:
      by: normal
      fraction: 0.5
  normal:
    resolution: 0.1
events:
  somatic_tumor_low: "sampleA:]0.0,0.1[ & normal:0.0"
  somatic_tumor_medium: "sampleA:[0.1,0.3[ & normal:0.0"
  somatic_tumor_high: "sampleA:[0.3,1.0] & normal:0.0"
  somatic_normal: "normal:]0.0,0.5["
  germline_hom: "normal:1.0"
  germline_het: "normal:0.5"
"""

IGNORE = shutil.ignore_patterns(
    ".git", ".oxo-flow", "results", "logs", "__pycache__", "*.pyc"
)


def engine_version():
    proc = subprocess.run(
        [OXO, "--version"], capture_output=True, text=True, check=False
    )
    text = proc.stdout + proc.stderr
    match = re.search(r"oxo-flow\s+(\d+)\.(\d+)\.(\d+)", text)
    if not match:
        raise AssertionError(f"could not parse engine version from: {text!r}")
    return tuple(int(part) for part in match.groups())


def stage_declared_envs(repo, env, work_dir, rule_names):
    """Pre-build the rules' declared conda specs at their content-addressed
    names under the isolated HOME's ~/.conda/envs (a default conda envs_dir
    that `conda run -n` searches, independent of CONDA_ENVS_PATH scrubbing)
    for `--skip-env-setup` runs — never touching real $HOME or host python3."""
    conda = None
    for cand in (
        env.get("CONDA_EXE"), os.environ.get("CONDA_EXE"),
        shutil.which("conda", path=env.get("PATH")), shutil.which("conda"),
        "/opt/conda/bin/conda", "/usr/local/bin/conda",
    ):
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            conda = cand
            break
    assert conda, "conda executable not found (required by declared rule conda envs)"
    env["PATH"] = str(pathlib.Path(conda).parent) + os.pathsep + env.get("PATH", "")
    env.pop("CONDA_ENVS_PATH", None)
    envs_root = pathlib.Path(env["HOME"]) / ".conda" / "envs"
    envs_root.mkdir(parents=True, exist_ok=True)
    env.setdefault("CONDA_REMOTE_CONNECT_TIMEOUT_SECS", "30")
    env.setdefault("CONDA_REMOTE_READ_TIMEOUT_SECS", "120")
    env.setdefault("CONDA_REMOTE_MAX_RETRIES", "3")

    specs = []
    for path in sorted((repo / "modules").glob("*.oxoflow")):
        for block in re.split(r"(?m)^\[\[rules\]\]\s*$", path.read_text())[1:]:
            m = re.search(r'(?m)^name\s*=\s*"([^"]+)"', block)
            if not m or m.group(1) not in rule_names:
                continue
            in_env = False
            for line in block.splitlines():
                s = line.strip()
                if s.startswith("["):
                    in_env = s == "[rules.environment]"
                    continue
                if in_env:
                    cm = re.match(r'^conda\s*=\s*"([^"]+)"', s)
                    if cm and cm.group(1) not in specs:
                        specs.append(cm.group(1))
    assert specs, f"no conda environment declared for rules {rule_names}"

    for rel in specs:
        spec_path = repo / rel
        assert spec_path.is_file(), f"missing conda spec {rel}"
        stem = ""
        for raw in spec_path.read_text().splitlines():
            if raw and not raw[0].isspace() and re.match(r"^name\s*:", raw):
                stem = raw.split(":", 1)[1].strip().strip("\"'").strip()
                break
        stem = stem or spec_path.stem
        hash8 = hashlib.sha256(spec_path.read_bytes()).hexdigest()[:8]
        full_name = f"{stem}-{hash8}"
        if not (envs_root / full_name / "conda-meta").is_dir():
            last = None
            for _ in range(2):
                last = subprocess.run(
                    [conda, "env", "create", "-y", "-p", str(envs_root / full_name), "-f", str(spec_path)],
                    cwd=str(repo), env=env, capture_output=True, text=True, timeout=900,
                )
                if last.returncode == 0:
                    break
            assert last.returncode == 0, (
                f"conda env create failed for {rel} ({full_name}):\n"
                + last.stdout + "\n" + last.stderr
            )
        py = envs_root / full_name / "bin" / "python3"
        probe = subprocess.run(
            [str(py), "-c", "import yaml; print(yaml.__version__)"],
            env=env, capture_output=True, text=True,
        )
        assert probe.returncode == 0, f"{full_name} lacks PyYAML: {probe.stderr}"


def main():
    version = engine_version()
    if version < MIN_VERSION:
        raise AssertionError(
            f"{OXO} is {'.'.join(map(str, version))}; documented floor is "
            f"{'.'.join(map(str, MIN_VERSION))} (envvars placeholder expansion)"
        )
    with tempfile.TemporaryDirectory(prefix="min-engine-") as tmp_name:
        tmp = pathlib.Path(tmp_name)
        repo = tmp / "repo"
        shutil.copytree(str(ROOT), str(repo), ignore=IGNORE)
        home = tmp / "home"
        (home / "tmp").mkdir(parents=True)
        env = dict(os.environ, HOME=str(home), TMPDIR=str(home / "tmp"))
        stage_declared_envs(repo, env, tmp, ("render_scenario", "validate_metadata"))

        def run_target(*overrides):
            cmd = [
                OXO, "run", "main.oxoflow", "--samples", "first:1",
                "-t", "calling::render_scenario", "--skip-env-setup",
                "--no-report-snapshot", "--quiet",
            ]
            for item in overrides:
                cmd.extend(["--arg", item])
            return subprocess.run(
                cmd, cwd=str(repo), env=env, capture_output=True, text=True
            )

        proc = run_target()
        assert proc.returncode == 0, proc.stdout + proc.stderr
        scenario = repo / "results" / "scenarios" / "SRR702070_group.yaml"
        reference = (ROOT / "resources" / "scenarios" / "SRR702070_group.yaml").read_text()
        assert scenario.read_text() == reference, "default scenario differs from reference"
        assert (repo / "results" / "metadata-validation.json").is_file()

        custom = repo / "-x custom scenario.yaml"
        custom.write_text(CUSTOM_SCENARIO)
        proc = run_target(
            "sample_alias=sampleA", "sample_purity=0.5",
            "scenario_file=" + str(custom),
        )
        assert proc.returncode == 0, proc.stdout + proc.stderr
        assert scenario.read_text() == CUSTOM_SCENARIO
        print(
            f"  minimum-engine probe: oxo-flow {'.'.join(map(str, version))} "
            "metadata + default/custom scenario PASS"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
