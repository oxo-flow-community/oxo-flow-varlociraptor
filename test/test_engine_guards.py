#!/usr/bin/env python3
"""Executed engine tests for scenario invalidation and fail-closed metadata.

Runs only the cheap calling::render_scenario target (plus its
metadata::validate_metadata dependency) in an isolated temporary copy of the
repository, so no repository results/checkpoint are touched:

  * editing scripts/render_scenario.py or config alias/purity invalidates/
    reruns the rule without --rerun (declared script input / command change);
  * editing a configured custom scenario_file invalidates/reruns the rule
    without --rerun (declared conditional input);
  * invalid custom scenario keys are rejected before the output is replaced;
  * unsafe/unsupported metadata overrides (spaces, quotes, bad enum, bad
    purity, mismatched population_db_alias) fail closed in
    metadata::validate_metadata before calling::render_scenario spawns.

Usage: OXO=/path/to/oxo-flow python3 -I test/test_engine_guards.py
"""

import hashlib
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
OXO = os.environ.get("OXO") or shutil.which("oxo-flow") or "oxo-flow"
ENV_PYTHON = None

CUSTOM_SCENARIO = """# custom scenario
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

NULL_OPTIONALS_SCENARIO = CUSTOM_SCENARIO.replace(
    "    contamination:\n      by: normal\n      fraction: 0.5\n",
    "    contamination: null\n"
    "    universe: null\n"
    "    ploidy: null\n"
    "    inheritance: null\n"
    "    sex: null\n"
    "    somatic-effective-mutation-rate: null\n"
    "    germline-mutation-rate: null\n",
    1,
).replace(
    "  normal:\n    resolution: 0.1\n",
    "  normal:\n    resolution: 0.1\n    contamination: null\n",
    1,
) + "species: null\n"

SHARED_PLOIDY_ALIAS_SCENARIO = CUSTOM_SCENARIO + """species:
  ploidy:
    male: &p {all: 2}
    female: *p
"""

RADIX_PLUS_SCENARIO = CUSTOM_SCENARIO.replace(
    "    resolution: 0.01\n",
    "    resolution: 0.01\n"
    "    ploidy: 0x+10\n"
    "    germline-mutation-rate: 0x+10\n",
    1,
).replace(
    "      fraction: 0.5\n", "      fraction: 0b+1\n", 1,
) + "species:\n  heterozygosity: 0o+10\n"

IGNORE = shutil.ignore_patterns(
    ".git", ".oxo-flow", "results", "logs", "__pycache__", "*.pyc"
)


def copy_repo(dest):
    shutil.copytree(str(ROOT), str(dest), ignore=IGNORE)


def clean_work(repo):
    for name in ("results", "logs", ".oxo-flow"):
        shutil.rmtree(str(repo / name), ignore_errors=True)


def engine_env(home):
    home.mkdir(parents=True, exist_ok=True)
    tmp = home / "tmp"
    tmp.mkdir(parents=True, exist_ok=True)
    return dict(os.environ, HOME=str(home), TMPDIR=str(tmp))


def find_conda(env):
    for cand in (
        env.get("CONDA_EXE"), os.environ.get("CONDA_EXE"),
        shutil.which("conda", path=env.get("PATH")), shutil.which("conda"),
        "/opt/conda/bin/conda", "/usr/local/bin/conda",
    ):
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return cand
    raise AssertionError("conda executable not found (required by declared rule conda envs)")


def rule_conda_specs(repo, rule_names):
    specs = []
    for path in sorted((repo / "modules").glob("*.oxoflow")):
        text = path.read_text()
        for block in re.split(r"(?m)^\[\[rules\]\]\s*$", text)[1:]:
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
    return specs


def conda_hashed_name(spec_path):
    name = ""
    for raw in spec_path.read_text().splitlines():
        if raw and not raw[0].isspace() and re.match(r"^name\s*:", raw):
            name = raw.split(":", 1)[1].strip().strip("\"'").strip()
            break
    stem = name or spec_path.stem
    hash8 = hashlib.sha256(spec_path.read_bytes()).hexdigest()[:8]
    return f"{stem}-{hash8}"


def stage_declared_envs(repo, env, work_dir, rule_names):
    """Build the rules' declared conda specs once at their content-addressed
    names under the isolated HOME's ~/.conda/envs (a default conda envs_dir
    that `conda run -n` searches; never touches real $HOME or shared envs, and
    does not rely on CONDA_ENVS_PATH surviving the engine's env scrubber)."""
    conda = find_conda(env)
    env["PATH"] = str(pathlib.Path(conda).parent) + os.pathsep + env.get("PATH", "")
    env.pop("CONDA_ENVS_PATH", None)
    envs_root = pathlib.Path(env["HOME"]) / ".conda" / "envs"
    envs_root.mkdir(parents=True, exist_ok=True)
    env.setdefault("CONDA_REMOTE_CONNECT_TIMEOUT_SECS", "30")
    env.setdefault("CONDA_REMOTE_READ_TIMEOUT_SECS", "120")
    env.setdefault("CONDA_REMOTE_MAX_RETRIES", "3")

    specs = rule_conda_specs(repo, rule_names)
    assert specs, f"no conda environment declared for rules {rule_names}"
    built = []
    for rel in specs:
        spec_path = repo / rel
        assert spec_path.is_file(), f"missing conda spec {rel}"
        full_name = conda_hashed_name(spec_path)
        prefix = envs_root / full_name
        if not (prefix / "conda-meta").is_dir():
            last = None
            for _ in range(2):
                last = subprocess.run(
                    [conda, "env", "create", "-y", "-p", str(prefix), "-f", str(spec_path)],
                    cwd=str(repo), env=env, capture_output=True, text=True, timeout=900,
                )
                if last.returncode == 0:
                    break
            assert last.returncode == 0, (
                f"conda env create failed for {rel} ({full_name}):\n"
                + last.stdout + "\n" + last.stderr
            )
        py = prefix / "bin" / "python3"
        assert py.is_file(), f"{full_name} has no bin/python3"
        probe = subprocess.run(
            [str(py), "-c", "import sys, yaml; print(sys.version.split()[0], yaml.__version__)"],
            env=env, capture_output=True, text=True,
        )
        assert probe.returncode == 0, f"{full_name} python3 lacks PyYAML: {probe.stderr}"
        built.append((full_name, py, probe.stdout.strip()))
    return built


def run_target(repo, env, *overrides):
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


def check_lint_and_plan(repo, env):
    """N5/N7: no empty input path/lint W020; report scripts are plan inputs."""
    proc = subprocess.run(
        [OXO, "lint", "main.oxoflow"], cwd=str(repo), env=env,
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "input file ''" not in (proc.stdout + proc.stderr), (
        "lint reports an empty input path:\n" + proc.stdout + proc.stderr
    )

    proc = subprocess.run(
        [OXO, "dry-run", "main.oxoflow", "--samples", "first:1", "--json"],
        cwd=str(repo), env=env, capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    plan = json.loads(proc.stdout)
    by_name = {rule["name"]: rule for rule in plan["plan"]}
    scenario = by_name["calling::render_scenario"]
    assert scenario["inputs_expanded"] == ["scripts/render_scenario.py"], scenario
    for report_rule in ("report::datavzrd_variants_calls", "report::datavzrd_coverage"):
        inputs = by_name[report_rule]["inputs_expanded"]
        for script in (
            "scripts/datavzrd.py",
            "scripts/report_variables.py",
            "scripts/validate_metadata.py",
        ):
            assert script in inputs, (report_rule, script, inputs)
    assert len(plan["plan"]) == 89, len(plan["plan"])
    print("  lint/plan: no empty scenario input or W020; report script inputs planned")


def check_invalidation(repo, env):
    proc = run_target(repo, env)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    scenario = repo / "results" / "scenarios" / "SRR702070_group.yaml"
    assert scenario.is_file() and "  tumor:\n" in scenario.read_text()
    assert (repo / "results" / "metadata-validation.json").is_file()

    # 1. Renderer source edit invalidates without --rerun.
    renderer = repo / "scripts" / "render_scenario.py"
    original = renderer.read_text()
    renderer.write_text(original.replace(
        "# Pre-rendered scenario for", "# INVALIDATION-MARKER scenario for", 1
    ))
    try:
        proc = run_target(repo, env)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        assert "INVALIDATION-MARKER" in scenario.read_text(), (
            "renderer script edit reused the stale scenario"
        )
    finally:
        renderer.write_text(original)

    # 1b. Config metadata change (alias/purity) invalidates without --rerun.
    proc = run_target(repo, env, "sample_alias=sampleA", "sample_purity=0.5")
    assert proc.returncode == 0, proc.stdout + proc.stderr
    text = scenario.read_text()
    assert "  sampleA:\n" in text and "fraction: 0.5\n" in text

    # 1c. N3: numeric alias is emitted as a quoted YAML string key.
    proc = run_target(repo, env, "sample_alias=123", "sample_purity=0.5")
    assert proc.returncode == 0, proc.stdout + proc.stderr
    text = scenario.read_text()
    assert '  "123":\n' in text, text
    # Parse via the staged rule env's python3 (proves PyYAML is in the env,
    # not borrowed from host python3).
    parsed = json.loads(subprocess.run(
        [str(ENV_PYTHON), "-c", "import sys, yaml, json; json.dump(yaml.safe_load(sys.stdin), sys.stdout)"],
        input=text, capture_output=True, text=True, check=True,
    ).stdout)
    assert set(parsed["samples"]) == {"123", "normal"}, parsed["samples"]
    assert all(isinstance(key, str) for key in parsed["samples"])

    # 2. Custom scenario file edit invalidates without --rerun.
    custom = repo / "custom scenario.yaml"
    custom.write_text(CUSTOM_SCENARIO)
    args = ["sample_alias=sampleA", "sample_purity=0.5", "scenario_file=" + str(custom)]
    proc = run_target(repo, env, *args)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert scenario.read_text() == CUSTOM_SCENARIO

    custom.write_text(CUSTOM_SCENARIO + "# changed\n")
    proc = run_target(repo, env, *args)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert scenario.read_text().endswith("# changed\n"), (
        "custom scenario_file edit reused the stale scenario"
    )

    # 2b. R3-5: scenario_file reaches argparse via envvar + --scenario-file=;
    # leading-hyphen and quote-containing paths must work.
    for weird_name in ("-xscenario.yaml", 'quote"scenario.yaml'):
        weird = repo / weird_name
        weird.write_text(CUSTOM_SCENARIO)
        proc = run_target(
            repo, env, "sample_alias=sampleA", "sample_purity=0.5",
            "scenario_file=" + weird_name,
        )
        assert proc.returncode == 0, (weird_name, proc.stdout, proc.stderr)
        assert scenario.read_text() == CUSTOM_SCENARIO, weird_name

    # 2c. R4-2: explicit null for optional fields is valid upstream and accepted.
    null_scenario = repo / "null-optionals.yaml"
    null_scenario.write_text(NULL_OPTIONALS_SCENARIO)
    proc = run_target(
        repo, env, "sample_alias=sampleA", "sample_purity=0.5",
        "scenario_file=" + str(null_scenario),
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert scenario.read_text() == NULL_OPTIONALS_SCENARIO

    # 2d. R5-3: shared (non-cyclic) YAML aliases are accepted and copied.
    shared_scenario = repo / "shared-ploidy.yaml"
    shared_scenario.write_text(SHARED_PLOIDY_ALIAS_SCENARIO)
    proc = run_target(
        repo, env, "sample_alias=sampleA", "sample_purity=0.5",
        "scenario_file=" + str(shared_scenario),
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert scenario.read_text() == SHARED_PLOIDY_ALIAS_SCENARIO

    # 2e. R6-2: Rust from_str_radix forms (0x+10/0b+1/0o+10) are integers
    # and pass through the engine's preflight for numeric fields.
    radix_scenario = repo / "radix-plus.yaml"
    radix_scenario.write_text(RADIX_PLUS_SCENARIO)
    proc = run_target(
        repo, env, "sample_alias=sampleA", "sample_purity=0.5",
        "scenario_file=" + str(radix_scenario),
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert scenario.read_text() == RADIX_PLUS_SCENARIO

    # 3. Invalid custom scenario is rejected; no stale output survives.
    custom.write_text(CUSTOM_SCENARIO.replace(
        "  sampleA:\n", "  wrongAlias:\n", 1
    ).replace("# custom scenario", "# bad custom scenario"))
    proc = run_target(repo, env, *args)
    assert proc.returncode != 0, "invalid custom scenario key was accepted"
    log = repo / "logs" / "scenarios" / "SRR702070_group.log"
    assert log.is_file() and "sample keys" in log.read_text(), log.read_text()
    assert not scenario.exists(), "invalid custom scenario left a stale/new scenario output"

    # 4. N4/R3-2: malformed or Varlociraptor-incompatible YAML fails before copying.
    invalid_custom = [
        ("samples: {sampleA: {}, normal: {}\n", "could not be parsed"),
        ("\ufeff" + CUSTOM_SCENARIO, "UTF-8 BOM"),
        ("foo: 1\n" + CUSTOM_SCENARIO, "unknown top-level"),
        (
            CUSTOM_SCENARIO.replace(
                'somatic_tumor_low: "sampleA:]0.0,0.1[ & normal:0.0"',
                'somatic_tumor_low: "bogus"', 1,
            ),
            "not a valid Varlociraptor formula",
        ),
        (
            CUSTOM_SCENARIO.replace(
                "    resolution: 0.01\n",
                "    resolution: 0.01\n    resolution: 0.1\n", 1,
            ),
            "duplicate key",
        ),
        # R5-1: l2fc( is a literal token in formula.pest.
        (
            CUSTOM_SCENARIO.replace(
                'somatic_tumor_low: "sampleA:]0.0,0.1[ & normal:0.0"',
                'somatic_tumor_low: "l2fc (sampleA,normal) > 0.5"', 1,
            ),
            "not a valid Varlociraptor formula",
        ),
        # R5-2: serde_yaml scalar forms, not PyYAML YAML 1.1 coercions.
        (
            CUSTOM_SCENARIO.replace(
                "    resolution: 0.01\n",
                "    resolution: 0.01\n    fragment_end_bias: yes\n", 1,
            ),
            "boolean",
        ),
        (
            CUSTOM_SCENARIO.replace(
                "    resolution: 0.01\n",
                "    resolution: 0.01\n    ploidy: 02\n", 1,
            ),
            "unsigned 32-bit integer",
        ),
        (
            CUSTOM_SCENARIO.replace(
                "    resolution: 0.01\n", "    resolution: \" 0.01 \"\n", 1,
            ),
            "resolution",
        ),
        (
            CUSTOM_SCENARIO.replace(
                "    resolution: 0.01\n",
                "    resolution: 0.01\n    germline-mutation-rate: 1_0\n", 1,
            ),
            "germline-mutation-rate",
        ),
        # R5-3: true cyclic aliases remain rejected cleanly.
        (
            CUSTOM_SCENARIO + "species:\n  ploidy: &p\n    male: *p\n",
            "cyclic mapping",
        ),
        # Explicit YAML scalar tags are rejected fail-closed.
        (
            CUSTOM_SCENARIO.replace(
                "    resolution: 0.01\n",
                "    resolution: 0.01\n    fragment_end_bias: !!bool true\n", 1,
            ),
            "explicit YAML scalar tags",
        ),
        # R6-1: u128-only integer rejected for f64 by serde's f64 visitor.
        (
            CUSTOM_SCENARIO.replace(
                "    resolution: 0.01\n",
                "    resolution: 0.01\n"
                "    germline-mutation-rate: 18446744073709551616\n", 1,
            ),
            "128-bit integer",
        ),
        # R6-2: radix-plus resolves as integer, not string, in Sex / map keys.
        (
            CUSTOM_SCENARIO.replace(
                "    resolution: 0.01\n",
                "    resolution: 0.01\n    sex: 0x+10\n", 1,
            ),
            "sex must be a string",
        ),
        (
            CUSTOM_SCENARIO.replace(
                "    resolution: 0.01\n",
                "    resolution: 0.01\n    ploidy: {0x+10: 2}\n", 1,
            ),
            "ploidy",
        ),
        # R6-3: >4300-digit decimal fails cleanly (no int-limit traceback).
        (
            CUSTOM_SCENARIO.replace(
                "    resolution: 0.01\n",
                "    resolution: 0.01\n    germline-mutation-rate: "
                + "1" * 4301 + "\n", 1,
            ),
            "germline-mutation-rate",
        ),
        # R6-4: nesting deeper than the conservative cap 10 fails closed.
        (
            CUSTOM_SCENARIO.replace(
                'somatic_tumor_low: "sampleA:]0.0,0.1[ & normal:0.0"',
                'somatic_tumor_low: "normal:0.5 & ' + "(" * 12
                + 'normal:0.5' + ")" * 12 + '"', 1,
            ),
            "maximum depth",
        ),
    ]
    for content, expected in invalid_custom:
        custom.write_text(content)
        proc = run_target(repo, env, *args)
        assert proc.returncode != 0, f"invalid custom scenario YAML was accepted: {expected}"
        assert expected in log.read_text(), (expected, log.read_text())
        assert not scenario.exists(), "invalid custom scenario left a scenario output"
    print("  invalidation: renderer/config/custom-scenario edits rerun without --rerun; invalid custom rejected")


def check_fail_closed(repo, env):
    cases = [
        (["sample_alias=a'b"], "sample_alias"),
        (["sample_id=a b"], "sample_id"),
        (["sample_alias=-x"], "sample_alias"),
        (["sample_alias=--"], "sample_alias"),
        (["group_name=-g"], "group_name"),
        (["sample_platform=-p"], "sample_platform"),
        (["sample_platform=UNKNOWN"], "sample_platform"),
        (["umi_read=BX"], "umi_read"),
        (["sample_purity=2.0"], "sample_purity"),
        (["sample_alias=sampleA", "population_db_alias=tumor"], "population_db_alias"),
    ]
    for overrides, field in cases:
        clean_work(repo)
        proc = run_target(repo, env, *overrides)
        assert proc.returncode != 0, (
            f"invalid metadata {overrides} was accepted\n{proc.stdout}\n{proc.stderr}"
        )
        assert not (repo / "results" / "scenarios").exists(), (
            f"scenario output exists after invalid metadata {overrides}"
        )
        log = repo / "logs" / "metadata-validation.log"
        assert log.is_file(), f"validator did not run for {overrides}"
        text = log.read_text()
        assert "metadata validation failed" in text and field in text, text
        assert not (repo / "logs" / "scenarios").exists(), (
            f"render_scenario spawned despite invalid metadata {overrides}"
        )
    print("  fail-closed: spaces/quotes/bad enum/bad purity/bad population alias rejected before render")


def check_host_python_never_used(repo, env, tmp):
    """Executed proof: rules run in their declared conda env, not host python3.

    A poison `python3`/`python` first on host PATH fails with exit 97 and
    touches a marker file if invoked. Both rules must still succeed via
    `conda run` ($CONDA_PREFIX/bin/python3), leaving the marker untouched.
    """
    poison_bin = pathlib.Path(tmp) / "poison-host-bin"
    poison_bin.mkdir(parents=True, exist_ok=True)
    marker = pathlib.Path(tmp) / "host-python-invoked.txt"
    for name in ("python3", "python"):
        p = poison_bin / name
        p.write_text(f"#!/bin/sh\necho called >> '{marker}'\necho 'host python3 must not be used' >&2\nexit 97\n")
        p.chmod(0o755)
    penv = dict(env, PATH=str(poison_bin) + os.pathsep + env.get("PATH", ""))
    which = subprocess.run(
        ["bash", "-c", "command -v python3"], env=penv, capture_output=True, text=True, check=True
    ).stdout.strip()
    assert which == str(poison_bin / "python3"), which

    clean_work(repo)
    proc = run_target(repo, penv)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert not marker.exists(), "a rule invoked host python3 instead of its conda env python3"
    scenario = repo / "results" / "scenarios" / "SRR702070_group.yaml"
    assert scenario.is_file() and "  tumor:\n" in scenario.read_text()
    assert (repo / "results" / "metadata-validation.json").is_file()
    clean_work(repo)
    print("  host-python isolation: poison host python3 never invoked; rules ran in declared conda env")


def main():
    global ENV_PYTHON
    with tempfile.TemporaryDirectory(prefix="engine-guards-") as tmp_name:
        tmp = pathlib.Path(tmp_name)
        repo = tmp / "repo"
        copy_repo(repo)
        env = engine_env(tmp / "home")
        built = stage_declared_envs(
            repo, env, tmp, ("render_scenario", "validate_metadata")
        )
        ENV_PYTHON = built[0][1]
        print("  staged rule conda envs: " + ", ".join(f"{n} ({v})" for n, _, v in built))
        check_host_python_never_used(repo, env, tmp)
        clean_work(repo)
        check_lint_and_plan(repo, env)
        check_invalidation(repo, env)
        check_fail_closed(repo, env)
    print("PASS: engine scenario invalidation and metadata fail-closed guards")
    return 0


if __name__ == "__main__":
    sys.exit(main())
