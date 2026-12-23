"""Render a datavzrd report from a yte template.

Port of the snakemake-wrapper-utils v9.14.0 utils/datavzrd wrapper (MIT,
Copyright 2017, Johannes Koester), adapted to a plain argv interface:

  datavzrd.py TEMPLATE.yaml VARIABLES.json --output OUTDIR --log LOG \
    [--spells-dir DIR] \
    [--sample-id ID --group-name GROUP --sample-alias ALIAS \
     --sample-platform PLATFORM --sample-purity PURITY --umi-read VALUE \
     --datatype TYPE --calling MODE]

VARIABLES.json carries the wrapper's `variables` dict (params, wildcards,
input). Pandas DataFrames are encoded as {"columns": [...], "data": [...]}
(plus optional "index") and rebuilt before yte processing, matching the
upstream wrapper semantics (process_yaml with require_use_yte=True, then
`datavzrd {processed} --output {output} --overwrite-output`). `--overwrite-output`
keeps reruns (`--rerun`) idempotent: datavzrd refuses a non-empty output
directory without it.

The eight optional metadata flags fill the `__SAMPLE_ID__`, `__GROUP_NAME__`,
`__SAMPLE_ALIAS__`, `__SAMPLE_PLATFORM__`, `__SAMPLE_PURITY__`,
`__UMI_READ__`, `__DATATYPE__` and `__CALLING__` placeholders in the shipped
variables templates (shared with the workflow sample metadata; values are
validated through scripts/report_variables.py). When metadata flags are
passed all eight are required and any unresolved template `__...__`
placeholder fails closed; when none are passed the variables document must
already be concrete (no remaining workflow tokens such as `__SAMPLE_ID__`),
otherwise preparation fails closed instead of silently reaching the rendered
report.

--spells-dir is optional (default empty). When set, every datavzrd `spell`
url in the yte-rendered report that is a version pattern
`vX.Y.Z/<category>/<spell>` (or the equivalent github.com/datavzrd/
datavzrd-spells raw url) is rewritten before datavzrd runs to the local
spell file `<spells-dir>/<version>/<category>/<spell>/spell.yaml`. datavzrd
treats any non-http, non-version spell url as a local file path, so the
report renders without network access on air-gapped hosts. An empty value
leaves the rendered YAML and the online fetch behaviour unchanged.
"""

import argparse
import json
import os
import re
import subprocess
from types import SimpleNamespace
import sys
import tempfile

import pandas as pd
import yaml
from yte import process_yaml

try:
    from report_variables import prepare_variables_document, render_variables_document
except ImportError:  # pragma: no cover - imported as scripts.datavzrd
    from scripts.report_variables import (
        prepare_variables_document,
        render_variables_document,
    )

DATA_FRAME_KEYS = {"samples", "group_annotations", "labels"}

# datavzrd src/spells.rs SPELL_RE (version-pattern spell urls) and the raw
# GitHub URL shape its fetch_spell turns them into.
SPELL_VERSION_RE = re.compile(r"^(v\d+\.\d+\.\d+)/([^/]+)/(.+?)/?$")
SPELL_GITHUB_URL_RE = re.compile(
    r"^https?://(?:github\.com/datavzrd/datavzrd-spells/raw|"
    r"raw\.githubusercontent\.com/datavzrd/datavzrd-spells)/"
    r"(v\d+\.\d+\.\d+)/([^/]+)/(.+?)/spell\.yaml$"
)


def rebuild_frame(encoded):
    frame = pd.DataFrame(encoded["data"], columns=encoded.get("columns", []))
    if encoded.get("index"):
        frame.set_index(encoded["index"], inplace=True)
    return frame


def to_namespace(value):
    # The yte templates use attribute access (?input.csv, ?wildcards.group) —
    # plain JSON dicts do not support it (live: yte YteError "dict object
    # has no attribute csv"). Recursively wrap dicts in SimpleNamespace.
    # Frame-encoded dicts ({"columns", "data"}) become DataFrames at any
    # nesting level — the templates use pandas .loc on them (live:
    # SimpleNamespace has no attribute loc on params.samples).
    if isinstance(value, dict):
        if set(value.keys()) >= {"columns", "data"}:
            return rebuild_frame(value)
        return SimpleNamespace(**{k: to_namespace(v) for k, v in value.items()})
    if isinstance(value, list):
        return [to_namespace(v) for v in value]
    return value


def rebuild_variables(variables):
    for key, value in variables.items():
        if isinstance(value, dict) and set(value.keys()) >= {"columns", "data"}:
            variables[key] = rebuild_frame(value)
        else:
            variables[key] = to_namespace(value)
    return variables


def _iter_spell_nodes(node):
    """Yield every datavzrd `spell` mapping carrying a string `url`."""
    if isinstance(node, dict):
        for key, value in node.items():
            if (
                key == "spell"
                and isinstance(value, dict)
                and isinstance(value.get("url"), str)
            ):
                yield value
            else:
                yield from _iter_spell_nodes(value)
    elif isinstance(node, list):
        for item in node:
            yield from _iter_spell_nodes(item)


def resolve_spell_path(url, spells_dir):
    """Resolve a report spell url to its staged local spell.yaml path.

    Mirrors datavzrd's fetch_spell: a `vX.Y.Z/<cat>/<spell>` url is fetched
    from datavzrd/datavzrd-spells as `<version>/<category>/<spell>/spell.yaml`;
    any non-http string is a local file path. Remote urls are refused in
    offline mode instead of silently trying the network.
    """
    match = SPELL_VERSION_RE.match(url) or SPELL_GITHUB_URL_RE.match(url)
    if match:
        version, category, spell = match.groups()
        path = os.path.join(spells_dir, version, category, spell, "spell.yaml")
    elif url.startswith(("http://", "https://")):
        raise ValueError(
            f"cannot resolve remote spell url {url!r} from local spells "
            f"directory {spells_dir!r}; stage the spell locally and use a "
            "vX.Y.Z/<category>/<spell> url or a local path"
        )
    else:
        path = url
    path = os.path.abspath(path)
    if not os.path.isfile(path):
        raise FileNotFoundError(
            f"spell {url!r} not found in local spells directory "
            f"{spells_dir!r}: expected {path}"
        )
    return path


def _spell_variables(with_vars):
    """Convert spell `with` values to yte variables like datavzrd does."""
    variables = {}
    for key, value in (with_vars or {}).items():
        if value is None:
            continue
        if value is True:
            value = "true"
        elif value is False:
            value = "false"
        variables[str(key)] = str(value)
    return variables


def _rewrite_custom_paths(node, spell_dir):
    """Make relative custom-path entries absolute, relative to spell_dir.

    datavzrd's fetch_content for a non-http spell url joins the custom-path
    onto the spell url string (`Path::new(url).join(relative_path)`). With a
    local url pointing at spell.yaml that would be `spell.yaml/<path>`; an
    absolute custom-path makes Path::join return the file itself (Rust's
    Path::join semantics), matching the remote behaviour where relative
    custom-path resolves next to spell.yaml. Returns True when rewritten.
    """
    changed = False
    if isinstance(node, dict):
        for key, value in list(node.items()):
            if key in ("custom_path", "custom-path") and isinstance(value, str):
                if value.startswith(("http://", "https://")):
                    raise ValueError(
                        f"local spell {spell_dir!r} has remote custom_path "
                        f"{value!r}; stage the file with the spell instead"
                    )
                path = os.path.normpath(os.path.join(spell_dir, value))
                if not os.path.isfile(path):
                    raise FileNotFoundError(
                        f"spell {spell_dir!r} custom_path {value!r} not found: "
                        f"expected {path}"
                    )
                if path != value:
                    node[key] = path
                    changed = True
            else:
                changed = _rewrite_custom_paths(value, spell_dir) or changed
    elif isinstance(node, list):
        for item in node:
            changed = _rewrite_custom_paths(item, spell_dir) or changed
    return changed


def _materialize_custom_paths(spell_path, with_vars, temp_dir):
    """Return a spell path datavzrd can consume with custom_path resolved.

    The four spells used by the shipped templates have no custom_path, so
    the fast path returns spell_path unchanged. If a spell uses custom_path,
    render the spell template with its `with` variables, rewrite the
    custom_path entries to absolute paths inside the spell directory, and
    hand datavzrd a temporary rendered spell file.
    """
    with open(spell_path, encoding="utf-8") as handle:
        template = handle.read()
    if "custom_path" not in template and "custom-path" not in template:
        return spell_path
    if temp_dir is None:
        raise RuntimeError("a temporary directory is required to materialize spells")
    rendered = process_yaml(template, variables=_spell_variables(with_vars))
    if not _rewrite_custom_paths(rendered, os.path.dirname(spell_path)):
        return spell_path
    handle = tempfile.NamedTemporaryFile(
        mode="w",
        suffix=".yaml",
        prefix="spell-",
        dir=temp_dir,
        delete=False,
        encoding="utf-8",
    )
    with handle:
        yaml.safe_dump(
            rendered,
            handle,
            sort_keys=False,
            default_flow_style=False,
            allow_unicode=True,
        )
    return handle.name


def rewrite_spell_urls(document, spells_dir, temp_dir=None):
    """Rewrite every spell url in a rendered datavzrd document in place."""
    if not spells_dir:
        return document
    spells_dir = os.path.abspath(spells_dir)
    for spell in _iter_spell_nodes(document):
        local_path = resolve_spell_path(spell["url"], spells_dir)
        spell["url"] = _materialize_custom_paths(
            local_path, spell.get("with"), temp_dir
        )
    return document


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("template", help="yte template (datavzrd config)")
    parser.add_argument("variables", help="variables JSON (params/wildcards/input)")
    parser.add_argument("--output", required=True, help="Output directory")
    parser.add_argument("--log", required=True, help="Log file (stdout/stderr redirect)")
    parser.add_argument(
        "--spells-dir",
        default="",
        help="Local datavzrd spells directory (empty = keep online resolution)",
    )
    parser.add_argument("--sample-id", default=None, help="Sample identifier (__SAMPLE_ID__)")
    parser.add_argument("--group-name", default=None, help="Sample group name (__GROUP_NAME__)")
    parser.add_argument("--sample-alias", default=None, help="Sample alias (__SAMPLE_ALIAS__)")
    parser.add_argument("--sample-platform", default=None, help="Sequencing platform (__SAMPLE_PLATFORM__)")
    parser.add_argument("--sample-purity", default=None, help="Tumor purity 0.0-1.0 (__SAMPLE_PURITY__)")
    parser.add_argument("--umi-read", default=None, help="UMI read value: fq1/fq2/both or empty (__UMI_READ__)")
    parser.add_argument("--datatype", default=None, help="Sample datatype dna/rna (__DATATYPE__)")
    parser.add_argument("--calling", default=None, help="Calling mode metadata (__CALLING__)")
    args = parser.parse_args()

    metadata = {}
    for key, value in (
        ("sample_id", args.sample_id),
        ("group_name", args.group_name),
        ("sample_alias", args.sample_alias),
        ("sample_platform", args.sample_platform),
        ("sample_purity", args.sample_purity),
        ("umi_read", args.umi_read),
        ("datatype", args.datatype),
        ("calling", args.calling),
    ):
        if value is not None:
            metadata[key] = value

    with open(args.variables) as f:
        raw_variables = json.load(f)
    try:
        if metadata:
            raw_variables = render_variables_document(raw_variables, metadata)
        else:
            raw_variables = prepare_variables_document(raw_variables)
    except ValueError as exc:
        raise SystemExit(f"datavzrd.py: {exc}") from None
    variables = rebuild_variables(raw_variables)

    with tempfile.TemporaryDirectory(prefix="datavzrd-") as tmp_dir:
        with tempfile.NamedTemporaryFile(
            mode="w", suffix=".yaml", dir=tmp_dir
        ) as processed, open(args.template) as f:
            with open(args.log, "w") as log_file:
                old_stdout, old_stderr = sys.stdout, sys.stderr
                sys.stdout = sys.stderr = log_file
                try:
                    # support templating in the config file
                    process_yaml(
                        f,
                        outfile=processed,
                        variables=variables,
                        require_use_yte=True,
                    )
                finally:
                    sys.stdout, sys.stderr = old_stdout, old_stderr
            processed.flush()

            if args.spells_dir:
                with open(processed.name, encoding="utf-8") as rendered:
                    document = yaml.safe_load(rendered)
                rewrite_spell_urls(document, args.spells_dir, temp_dir=tmp_dir)
                with open(processed.name, "w", encoding="utf-8") as rendered:
                    yaml.safe_dump(
                        document,
                        rendered,
                        sort_keys=False,
                        default_flow_style=False,
                        allow_unicode=True,
                    )

            subprocess.run(
                [
                    "datavzrd",
                    processed.name,
                    "--output",
                    args.output,
                    "--overwrite-output",
                ],
                check=True,
                stdout=open(args.log, "a"),
                stderr=subprocess.STDOUT,
            )


if __name__ == "__main__":
    main()
