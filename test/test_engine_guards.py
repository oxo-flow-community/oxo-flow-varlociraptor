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

import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
OXO = os.environ.get("OXO") or shutil.which("oxo-flow") or "oxo-flow"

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
    import yaml
    parsed = yaml.safe_load(text)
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


def main():
    with tempfile.TemporaryDirectory(prefix="engine-guards-") as tmp_name:
        tmp = pathlib.Path(tmp_name)
        repo = tmp / "repo"
        copy_repo(repo)
        env = engine_env(tmp / "home")
        check_lint_and_plan(repo, env)
        check_invalidation(repo, env)
        check_fail_closed(repo, env)
    print("PASS: engine scenario invalidation and metadata fail-closed guards")
    return 0


if __name__ == "__main__":
    sys.exit(main())
