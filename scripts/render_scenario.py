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
validated and copied verbatim instead of rendering the default scenario. The
purity argument is validated in both modes. A custom scenario must define
the sample keys `ALIAS` and `normal` (and no other sample keys) and the six
default event names above; validation is fail-closed before the file is
copied.
"""

import argparse
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from validate_metadata import (  # noqa: E402
    MetadataError,
    validate_identifier,
    validate_purity,
)

REQUIRED_EVENTS = (
    "somatic_tumor_low",
    "somatic_tumor_medium",
    "somatic_tumor_high",
    "somatic_normal",
    "germline_hom",
    "germline_het",
)


def _num(value):
    """Compact decimal text without noisy float artefacts (0.2, not 0.1999...)."""
    text = f"{round(float(value), 10):.10f}".rstrip("0")
    if text.endswith("."):
        text += "0"
    if text == "-0.0":
        text = "0.0"
    return text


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
    return (
        f"# Pre-rendered scenario for {group} (upstream config/scenario.yaml\n"
        f"# rendered with yte; sample purity {_num(purity)} -> contamination fraction {_num(contam)}).\n"
        "samples:\n"
        f"  {alias}:\n"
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


def _strip_comment(line):
    """Remove a YAML comment outside single/double quotes."""
    quote = None
    i = 0
    while i < len(line):
        ch = line[i]
        if quote:
            if quote == '"' and ch == "\\":
                i += 2
                continue
            if ch == quote:
                if quote == "'" and i + 1 < len(line) and line[i + 1] == "'":
                    i += 2
                    continue
                quote = None
            i += 1
            continue
        if ch in ("'", '"'):
            quote = ch
        elif ch == "#" and (i == 0 or line[i - 1].isspace()):
            return line[:i]
        i += 1
    return line


def _split_key_value(text):
    """Split a YAML mapping entry at the first ':' outside quotes."""
    quote = None
    i = 0
    while i < len(text):
        ch = text[i]
        if quote:
            if quote == '"' and ch == "\\":
                i += 2
                continue
            if ch == quote:
                if quote == "'" and i + 1 < len(text) and text[i + 1] == "'":
                    i += 2
                    continue
                quote = None
            i += 1
            continue
        if ch in ("'", '"'):
            quote = ch
        elif ch == ":":
            return text[:i].strip(), text[i + 1:].strip()
        i += 1
    return None, text.strip()


def _unquote(value):
    value = value.strip()
    if len(value) >= 2 and value[0] == value[-1] and value[0] in ("'", '"'):
        inner = value[1:-1]
        if value[0] == "'":
            return inner.replace("''", "'")
        return (
            inner.replace("\\\\", "\\")
            .replace('\\"', '"')
            .replace("\\n", "\n")
            .replace("\\t", "\t")
        )
    return value


def _flow_mapping_keys(text):
    """Extract top-level keys from a YAML flow mapping `{k: v, ...}`."""
    text = text.strip()
    if not text.startswith("{"):
        return None
    keys = []
    depth = 0
    quote = None
    key_start = None
    i = 0
    while i < len(text):
        ch = text[i]
        if quote:
            if quote == '"' and ch == "\\":
                i += 2
                continue
            if ch == quote:
                if quote == "'" and i + 1 < len(text) and text[i + 1] == "'":
                    i += 2
                    continue
                quote = None
            i += 1
            continue
        if ch in ("'", '"'):
            quote = ch
            i += 1
            continue
        if ch in "{[":
            depth += 1
            if depth == 1 and ch == "{" and key_start is None:
                key_start = i + 1
            i += 1
            continue
        if ch in "}]":
            if depth == 1 and ch == "}":
                break
            depth -= 1
            i += 1
            continue
        if depth == 1:
            if ch == ":" and key_start is not None:
                key = _unquote(text[key_start:i].strip())
                if key:
                    keys.append(key)
                # Skip the value to the next top-level comma or closing brace.
                i += 1
                value_depth = 0
                value_quote = None
                while i < len(text):
                    c = text[i]
                    if value_quote:
                        if value_quote == '"' and c == "\\":
                            i += 2
                            continue
                        if c == value_quote:
                            if (
                                value_quote == "'"
                                and i + 1 < len(text)
                                and text[i + 1] == "'"
                            ):
                                i += 2
                                continue
                            value_quote = None
                        i += 1
                        continue
                    if c in ("'", '"'):
                        value_quote = c
                        i += 1
                        continue
                    if c in "{[":
                        value_depth += 1
                        i += 1
                        continue
                    if c in "}]":
                        if value_depth == 0 and c == "}":
                            return keys
                        if value_depth > 0:
                            value_depth -= 1
                        i += 1
                        continue
                    if c == "," and value_depth == 0:
                        i += 1
                        break
                    i += 1
                key_start = i
                continue
            if ch == ",":
                key_start = i + 1
        i += 1
    return keys


def _mapping_keys(block_lines):
    """Return direct mapping keys of a YAML block mapping."""
    if not block_lines:
        return []
    min_indent = min(indent for indent, _ in block_lines)
    keys = []
    for indent, content in block_lines:
        if indent != min_indent or content.startswith("- "):
            continue
        key, _ = _split_key_value(content)
        if key is not None:
            keys.append(_unquote(key))
    return keys


def _parse_sections(text):
    lines = text.splitlines()
    sections = {}
    i = 0
    while i < len(lines):
        cleaned = _strip_comment(lines[i]).rstrip()
        if not cleaned.strip() or cleaned.strip() in ("---", "..."):
            i += 1
            continue
        indent = len(cleaned) - len(cleaned.lstrip(" "))
        if indent != 0:
            raise MetadataError(
                f"scenario YAML: unexpected indentation at line {i + 1}"
            )
        key, value = _split_key_value(cleaned)
        if key is None or not key:
            raise MetadataError(
                f"scenario YAML: expected a top-level mapping at line {i + 1}"
            )
        key = _unquote(key)
        value = value.strip()
        if value == "":
            block_lines = []
            j = i + 1
            while j < len(lines):
                sub = _strip_comment(lines[j]).rstrip()
                if sub.strip():
                    sub_indent = len(sub) - len(sub.lstrip(" "))
                    if sub_indent == 0:
                        break
                    block_lines.append((sub_indent, sub.strip()))
                j += 1
            sections[key] = ("block", block_lines, value)
            i = j
        else:
            sections[key] = ("scalar", [], value)
            i += 1
    return sections


def _section_keys(section):
    kind, block_lines, value = section
    if kind == "block":
        return _mapping_keys(block_lines)
    flow = _flow_mapping_keys(value)
    if flow is None:
        raise MetadataError(
            "scenario YAML: expected a mapping for a top-level section"
        )
    return flow


def validate_scenario_text(text, alias):
    """Fail closed unless a scenario defines the port's required contract."""
    try:
        sections = _parse_sections(text)
    except MetadataError:
        raise
    except Exception as exc:  # pragma: no cover - defensive parser guard
        raise MetadataError(f"scenario YAML could not be parsed: {exc}") from exc

    if "samples" not in sections:
        raise MetadataError("scenario YAML is missing the top-level 'samples' mapping")
    if "events" not in sections:
        raise MetadataError("scenario YAML is missing the top-level 'events' mapping")

    sample_keys = _section_keys(sections["samples"])
    expected_samples = {alias, "normal"}
    if set(sample_keys) != expected_samples:
        raise MetadataError(
            "scenario YAML sample keys must be exactly "
            f"{sorted(expected_samples)}; got {sorted(set(sample_keys))}"
        )

    event_keys = set(_section_keys(sections["events"]))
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
