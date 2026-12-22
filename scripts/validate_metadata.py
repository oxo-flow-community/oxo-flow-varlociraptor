#!/usr/bin/env python3
"""Validate workflow sample metadata and emit safe metadata documents.

Upstream dna-seq-varlociraptor validates its samples.tsv sheet against
workflow/schemas/samples.schema.yaml, which constrains sample names, aliases
and groups to ``^[a-zA-Z_0-9-]+$``. This port receives the same metadata as
``[config]`` keys instead of a samplesheet, so the checks live here and run
as the ``metadata::validate_metadata`` rule before any other rule can spawn.

The workflow rule passes values through rule-level ``envvars`` (never through
shell interpolation), so validation also works for values containing spaces
or quotes and fails closed with a clear message instead of a broken shell.

Two modes:
  validate_metadata.py --output FILE
      Validate OXO_* metadata environment variables and write a small JSON
      summary (used by metadata::validate_metadata).
  validate_metadata.py --sample-sheet-json
      Validate the same environment variables and print the frame-encoded
      samples JSON used by the somalier helper scripts. This avoids embedding
      metadata in single-quoted shell JSON literals.
"""

import argparse
import json
import math
import os
import pathlib
import re
import sys

# Upstream samples.schema.yaml: sample_name, alias and group are restricted
# to alphanumerics plus '_' and '-'. Keep the same contract for every value
# that becomes a path component, VCF sample name, JSON string or shell token.
IDENTIFIER_RE = re.compile(r"^[a-zA-Z0-9_-]+$")

UMI_READ_VALUES = ("", "fq1", "fq2", "both")
DATATYPE_VALUES = ("dna", "rna")
CALLING_VALUES = ("variants", "fusions", "variants,fusions")

ENV_KEYS = {
    "sample_id": "OXO_SAMPLE_ID",
    "group_name": "OXO_GROUP_NAME",
    "sample_alias": "OXO_SAMPLE_ALIAS",
    "sample_platform": "OXO_SAMPLE_PLATFORM",
    "sample_purity": "OXO_SAMPLE_PURITY",
    "umi_read": "OXO_UMI_READ",
    "datatype": "OXO_DATATYPE",
    "calling": "OXO_CALLING",
    "population_db_alias": "OXO_POPULATION_DB_ALIAS",
}

CORE_KEYS = tuple(key for key in ENV_KEYS if key != "population_db_alias")

SAMPLE_SHEET_COLUMNS = [
    "sample_name",
    "alias",
    "group",
    "platform",
    "purity",
    "panel",
    "umi_read",
    "umi_len",
    "datatype",
    "calling",
]


class MetadataError(ValueError):
    """Raised when configured metadata violates the port contract."""


def validate_identifier(field, value):
    text = "" if value is None else str(value)
    if not text:
        raise MetadataError(f"{field} must not be empty")
    if not IDENTIFIER_RE.fullmatch(text):
        raise MetadataError(
            f"{field} must match ^[a-zA-Z0-9_-]+$ (got {text!r})"
        )
    return text


def validate_purity(field, value):
    if isinstance(value, bool) or value is None:
        raise MetadataError(f"{field} must be a number between 0.0 and 1.0 (got {value!r})")
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise MetadataError(
            f"{field} must be a number between 0.0 and 1.0 (got {value!r})"
        ) from None
    if not math.isfinite(number) or not 0.0 <= number <= 1.0:
        raise MetadataError(
            f"{field} must be between 0.0 and 1.0 (got {value!r})"
        )
    return number


def validate_metadata(metadata):
    """Validate a metadata dict and return normalized values.

    The returned dict has a resolved ``population_db_alias`` (explicit value
    when set, otherwise ``sample_alias``) and a float ``sample_purity``.
    """
    missing = [key for key in CORE_KEYS if key not in metadata]
    if missing:
        raise MetadataError(
            "metadata missing required key(s): " + ", ".join(missing)
        )

    normalized = {}
    for key in ("sample_id", "group_name", "sample_alias", "sample_platform"):
        normalized[key] = validate_identifier(key, metadata[key])
    if normalized["sample_alias"] == "normal":
        raise MetadataError(
            "sample_alias 'normal' is reserved for the scenario's matching "
            "normal sample; choose a different tumor alias"
        )
    normalized["sample_purity"] = validate_purity(
        "sample_purity", metadata["sample_purity"]
    )

    umi_read = "" if metadata["umi_read"] is None else str(metadata["umi_read"])
    if umi_read not in UMI_READ_VALUES:
        raise MetadataError(
            "umi_read must be one of 'fq1', 'fq2', 'both' (or empty to "
            f"disable the UMI flow); got {umi_read!r}"
        )
    normalized["umi_read"] = umi_read

    datatype = str(metadata["datatype"])
    if datatype not in DATATYPE_VALUES:
        raise MetadataError(
            f"datatype must be one of {', '.join(DATATYPE_VALUES)}; got {datatype!r}"
        )
    normalized["datatype"] = datatype

    calling = str(metadata["calling"])
    if calling == "fusions,variants":
        raise MetadataError(
            "calling='fusions,variants' is not supported by the port's gating "
            "expressions; use calling='variants,fusions'"
        )
    if calling not in CALLING_VALUES:
        raise MetadataError(
            f"calling must be one of {', '.join(CALLING_VALUES)}; got {calling!r}"
        )
    normalized["calling"] = calling

    raw_pop_alias = metadata.get("population_db_alias", "")
    pop_alias = "" if raw_pop_alias is None else str(raw_pop_alias)
    if pop_alias:
        validate_identifier("population_db_alias", pop_alias)
        if pop_alias != normalized["sample_alias"]:
            raise MetadataError(
                "population_db_alias is set to "
                f"{pop_alias!r} but the final-calls VCF sample is "
                f"sample_alias={normalized['sample_alias']!r}; leave "
                "population_db_alias empty (it then follows sample_alias) or "
                "set it to the same value"
            )
        normalized["population_db_alias"] = pop_alias
    else:
        normalized["population_db_alias"] = normalized["sample_alias"]

    return normalized


def metadata_from_env(environ=None):
    env = os.environ if environ is None else environ
    missing = [var for var in ENV_KEYS.values() if var not in env]
    if missing:
        raise MetadataError(
            "metadata environment variable(s) missing: " + ", ".join(missing)
        )
    return {key: env[var] for key, var in ENV_KEYS.items()}


def sample_sheet_document(metadata):
    normalized = validate_metadata(metadata)
    return {
        "columns": list(SAMPLE_SHEET_COLUMNS),
        "data": [[
            normalized["sample_id"],
            normalized["sample_alias"],
            normalized["group_name"],
            normalized["sample_platform"],
            normalized["sample_purity"],
            "",
            normalized["umi_read"],
            "",
            normalized["datatype"],
            normalized["calling"],
        ]],
    }


def summarize(metadata):
    normalized = validate_metadata(metadata)
    return {
        "validated": True,
        "sample_id": normalized["sample_id"],
        "group_name": normalized["group_name"],
        "sample_alias": normalized["sample_alias"],
        "sample_platform": normalized["sample_platform"],
        "sample_purity": normalized["sample_purity"],
        "umi_read": normalized["umi_read"],
        "datatype": normalized["datatype"],
        "calling": normalized["calling"],
        "population_db_alias": normalized["population_db_alias"],
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--output",
        help="Write the validated metadata JSON summary to this path",
    )
    mode.add_argument(
        "--sample-sheet-json",
        action="store_true",
        help="Print the frame-encoded samples JSON used by somalier helpers",
    )
    args = parser.parse_args(argv)

    try:
        metadata = metadata_from_env()
        if args.sample_sheet_json:
            print(json.dumps(sample_sheet_document(metadata), separators=(",", ":")))
            return 0
        summary = summarize(metadata)
    except MetadataError as exc:
        print(f"metadata validation failed: {exc}", file=sys.stderr)
        return 1

    out = pathlib.Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
