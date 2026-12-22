#!/usr/bin/env python3
"""Render the Varlociraptor scenario for the configured sample group.

Port of the upstream yte template `config/scenario.yaml` for the port's
single tumor/normal comparison: the tumor sample alias and purity come from
the workflow config, the normal alias is `normal`, and the contamination
fraction of the tumor sample is `1.0 - purity`. Event definitions follow the
upstream template verbatim.

Usage:
  render_scenario.py --group GROUP --alias ALIAS --purity PURITY \
      --output results/scenarios/GROUP.yaml [--scenario-file FILE]

When --scenario-file is a non-empty path, that hand-authored scenario YAML is
copied verbatim instead of rendering the default scenario.
"""

import argparse
import pathlib
import sys


def _num(value):
    """Compact decimal text without noisy float artefacts (0.2, not 0.1999...)."""
    text = f"{round(float(value), 10):.10f}".rstrip("0")
    if text.endswith("."):
        text += "0"
    if text == "-0.0":
        text = "0.0"
    return text


def render(group, alias, purity):
    purity = float(purity)
    if not 0.0 <= purity <= 1.0:
        raise SystemExit(f"sample_purity must be between 0.0 and 1.0, got {purity}")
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


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group", required=True, help="Sample group name")
    parser.add_argument("--alias", required=True, help="Tumor sample alias in the scenario")
    parser.add_argument("--purity", required=True, help="Tumor sample purity (0.0-1.0)")
    parser.add_argument("--output", required=True, help="Output scenario YAML path")
    parser.add_argument(
        "--scenario-file",
        default="",
        help="Optional custom scenario YAML to copy verbatim (empty renders the default)",
    )
    args = parser.parse_args(argv)

    if args.scenario_file:
        source = pathlib.Path(args.scenario_file)
        if not source.is_file() or source.stat().st_size == 0:
            raise SystemExit(
                f"configured scenario_file is missing or empty: {args.scenario_file}"
            )
        text = source.read_text(encoding="utf-8")
    else:
        text = render(args.group, args.alias, args.purity)

    out = pathlib.Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(text, encoding="utf-8")
    if out.stat().st_size == 0:
        raise SystemExit(f"scenario output is empty: {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
