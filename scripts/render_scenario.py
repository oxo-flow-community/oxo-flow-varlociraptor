#!/usr/bin/env python3
"""Render the Varlociraptor scenario for the configured sample group.

Port of the upstream yte template `config/scenario.yaml` for the port's
single tumor/normal comparison: the tumor sample alias and purity come from
the workflow config, the normal alias is `normal`, and the contamination
fraction of the tumor sample is `1.0 - purity`. Event definitions follow the
upstream template verbatim; the scenario therefore defines the six upstream
default events consumed by the fixed table/MAF retain lists:
somatic_tumor_low, somatic_tumor_medium, somatic_tumor_high, somatic_normal,
germline_hom and germline_het.

Usage:
  render_scenario.py --group GROUP --alias ALIAS --purity PURITY \
      --output results/scenarios/GROUP.yaml [--scenario-file FILE]

When --scenario-file is a non-empty path, that hand-authored scenario YAML is
parsed with PyYAML (the same YAML semantics Varlociraptor consumes), validated
and copied verbatim instead of rendering the default scenario. The purity
argument is validated in both modes. A custom scenario must define the sample
keys `ALIAS` and `normal` as YAML strings (and no other sample keys) and the
six default event names above; validation is fail-closed before the file is
copied. Generated sample keys are quoted whenever the plain alias would resolve
as a non-string YAML scalar (numbers, booleans, null, etc.), while the shipped
default scenario stays byte-identical.

PyYAML (`python3-yaml` / `pyyaml`) is required for scenario validation.
"""

import argparse
import json
import pathlib
import re
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from validate_metadata import (  # noqa: E402
    MetadataError,
    validate_identifier,
    validate_purity,
)

try:
    import yaml
except ModuleNotFoundError:  # pragma: no cover - reported in validate_scenario_text
    yaml = None

REQUIRED_EVENTS = (
    "somatic_tumor_low",
    "somatic_tumor_medium",
    "somatic_tumor_high",
    "somatic_normal",
    "germline_hom",
    "germline_het",
)

# Plain YAML scalars that would resolve to a non-string (bool/null/number) in
# YAML 1.1/1.2 (PyYAML and serde_yaml). Any alias starting with a digit is
# quoted as well (numbers, hex, floats). The shipped defaults tumor/normal stay
# plain so the default scenario reference remains byte-identical.
_PLAIN_KEY_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_-]*$")
_YAML_KEYWORD_KEYS = {
    "true", "false", "null", "yes", "no", "on", "off", "y", "n",
    "nan", "inf", "infinity",
}


def _num(value):
    """Compact decimal text without noisy float artefacts (0.2, not 0.1999...)."""
    text = f"{round(float(value), 10):.10f}".rstrip("0")
    if text.endswith("."):
        text += "0"
    if text == "-0.0":
        text = "0.0"
    return text


def _yaml_key(alias):
    """Return a YAML mapping key that always parses back as the string alias."""
    if _PLAIN_KEY_RE.fullmatch(alias) and alias.lower() not in _YAML_KEYWORD_KEYS:
        return alias
    return json.dumps(alias)


def _validate_inputs(group, alias, purity):
    try:
        validate_identifier("group_name", group)
        validate_identifier("sample_alias", alias)
        if alias == "normal":
            raise MetadataError(
                "sample_alias 'normal' is reserved for the scenario's "
                "matching normal sample"
            )
        return validate_purity("sample_purity", purity)
    except MetadataError as exc:
        raise SystemExit(str(exc)) from None


def render(group, alias, purity):
    purity = _validate_inputs(group, alias, purity)
    contam = 1.0 - purity
    sample_key = _yaml_key(alias)
    return (
        f"# Pre-rendered scenario for {group} (upstream config/scenario.yaml\n"
        f"# rendered with yte; sample purity {_num(purity)} -> contamination fraction {_num(contam)}).\n"
        "samples:\n"
        f"  {sample_key}:\n"
        "    resolution: 0.01\n"
        '    universe: "[0.0,1.0]"\n'
        "    contamination:\n"
        "      by: normal\n"
        f"      fraction: {_num(contam)}\n"
        "  normal:\n"
        "    resolution: 0.1\n"
        '    universe: "0.0 | 0.5 | 1.0 | ]0.0,0.5["\n'
        "\n"
        "events:\n"
        f'  somatic_tumor_low: "{alias}:]0.0,0.1[ & normal:0.0"\n'
        f'  somatic_tumor_medium: "{alias}:[0.1,0.3[ & normal:0.0"\n'
        f'  somatic_tumor_high: "{alias}:[0.3,1.0] & normal:0.0"\n'
        '  somatic_normal: "normal:]0.0,0.5["\n'
        '  germline_hom: "normal:1.0"\n'
        '  germline_het: "normal:0.5"\n'
    )


def validate_scenario_text(text, alias):
    """Fail closed unless a scenario is valid YAML with the required contract.

    Uses PyYAML ``safe_load`` so anchors/aliases, merge keys, multi-line flow
    mappings, comments and a UTF-8 BOM are handled with real YAML semantics,
    and malformed YAML (unclosed flow mappings, unbalanced quotes, trailing
    content, multiple documents) is rejected before copying. Typed key
    semantics match Varlociraptor's string-keyed scenario map: unquoted
    numeric/boolean/null sample or event keys are rejected.
    """
    if yaml is None:
        raise MetadataError(
            "PyYAML is required for scenario YAML validation; install "
            "python3-yaml (or `python3 -m pip install pyyaml`)"
        )
    parse_text = text.lstrip("﻿")
    try:
        data = yaml.safe_load(parse_text)
    except yaml.YAMLError as exc:
        detail = str(exc).splitlines()[0] if str(exc) else exc.__class__.__name__
        raise MetadataError(f"scenario YAML could not be parsed: {detail}") from None

    if not isinstance(data, dict):
        raise MetadataError("scenario YAML must be a top-level mapping")

    if "samples" not in data or not isinstance(data["samples"], dict):
        raise MetadataError("scenario YAML is missing the top-level 'samples' mapping")
    if "events" not in data or not isinstance(data["events"], dict):
        raise MetadataError("scenario YAML is missing the top-level 'events' mapping")

    samples = data["samples"]
    non_string = [key for key in samples if not isinstance(key, str)]
    if non_string:
        raise MetadataError(
            "scenario YAML sample keys must be strings; unquoted YAML scalar "
            f"key(s) resolved non-string: {non_string!r}"
        )
    sample_keys = [str(key) for key in samples]
    expected_samples = {alias, "normal"}
    if set(sample_keys) != expected_samples:
        raise MetadataError(
            "scenario YAML sample keys must be exactly "
            f"{sorted(expected_samples)}; got {sorted(set(sample_keys))}"
        )

    events = data["events"]
    non_string_events = [key for key in events if not isinstance(key, str)]
    if non_string_events:
        raise MetadataError(
            "scenario YAML event keys must be strings; unquoted YAML scalar "
            f"key(s) resolved non-string: {non_string_events!r}"
        )
    event_keys = [str(key) for key in events]
    missing = [event for event in REQUIRED_EVENTS if event not in event_keys]
    if missing:
        raise MetadataError(
            "scenario YAML is missing required event(s) used by the fixed "
            "table/MAF retain lists: " + ", ".join(missing)
        )
    return sample_keys, sorted(event_keys)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", required=True, help="Sample group name")
    parser.add_argument("--alias", required=True, help="Tumor sample alias in the scenario")
    parser.add_argument("--purity", required=True, help="Tumor sample purity (0.0-1.0)")
    parser.add_argument("--output", required=True, help="Output scenario YAML path")
    parser.add_argument(
        "--scenario-file",
        default="",
        help="Optional custom scenario YAML to validate and copy verbatim (empty renders the default)",
    )
    args = parser.parse_args(argv)

    try:
        if args.scenario_file:
            # Validate the metadata contract before touching the output, even
            # though the custom file itself is copied verbatim.
            _validate_inputs(args.group, args.alias, args.purity)
            source = pathlib.Path(args.scenario_file)
            if not source.is_file() or source.stat().st_size == 0:
                raise MetadataError(
                    f"configured scenario_file is missing or empty: {args.scenario_file}"
                )
            text = source.read_text(encoding="utf-8")
            validate_scenario_text(text, args.alias)
        else:
            text = render(args.group, args.alias, args.purity)
            validate_scenario_text(text, args.alias)
    except MetadataError as exc:
        raise SystemExit(str(exc)) from None

    out = pathlib.Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text, encoding="utf-8")
    if out.stat().st_size == 0:
        raise SystemExit(f"scenario output is empty: {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
