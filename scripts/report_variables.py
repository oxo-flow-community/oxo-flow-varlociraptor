#!/usr/bin/env python3
"""Render the datavzrd variables templates from the workflow sample metadata.

`resources/datavzrd/*.variables.json` are JSON templates carrying placeholders
(`__SAMPLE_ID__`, `__GROUP_NAME__`, `__SAMPLE_ALIAS__`, `__SAMPLE_PLATFORM__`,
`__SAMPLE_PURITY__`, `__UMI_READ__`, `__DATATYPE__`, `__CALLING__`). This
module substitutes them from the configured sample metadata so the interactive
reports follow `sample_id`, `group_name`, `sample_alias`, `sample_platform`,
`sample_purity`, `umi_read`, `datatype` and `calling` without hand-editing the
resource files.

Validation is fail-closed: metadata must satisfy the same identifier/enum/
purity contract as `scripts/validate_metadata.py`, and any unknown or
unresolved `__...__` placeholder present in the input template raises
ValueError. Placeholder detection scans the template before substitution, so
valid metadata values containing paired double underscores (for example
``group_name=G__1__2``) are never mistaken for placeholders; known tokens are
substituted in a single pass so replacement text is never rescanned either.

Standard library only: `scripts/datavzrd.py` imports it, and the offline tests
can exercise the rendering without pandas/yte installed.
"""

import pathlib
import re
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from validate_metadata import validate_metadata  # noqa: E402

TOKENS = {
    "__SAMPLE_ID__": "sample_id",
    "__GROUP_NAME__": "group_name",
    "__SAMPLE_ALIAS__": "sample_alias",
    "__SAMPLE_PLATFORM__": "sample_platform",
    "__SAMPLE_PURITY__": "sample_purity",
    "__UMI_READ__": "umi_read",
    "__DATATYPE__": "datatype",
    "__CALLING__": "calling",
}

REQUIRED_KEYS = tuple(TOKENS.values())
PLACEHOLDER_RE = re.compile(r"__[A-Za-z0-9_]+__")


def _typed_values(metadata):
    normalized = validate_metadata(metadata)
    values = {}
    for token, key in TOKENS.items():
        values[token] = normalized[key]
    return values


def unresolved_placeholders(document):
    """Return the sorted unknown `__...__` placeholders left in a document."""
    found = set()

    def walk(node):
        if isinstance(node, dict):
            for key, value in node.items():
                walk(key)
                walk(value)
        elif isinstance(node, list):
            for item in node:
                walk(item)
        elif isinstance(node, str):
            for match in PLACEHOLDER_RE.finditer(node):
                found.add(match.group(0))

    walk(document)
    return sorted(found)


def _substitute_template(text, values, unresolved):
    """Substitute known tokens in `text` in one pass.

    Placeholder-like runs are detected on the original template only; values
    inserted from metadata are never rescanned, so legitimate double
    underscores in an identifier do not raise as unresolved placeholders.
    """
    parts = []
    position = 0
    for match in PLACEHOLDER_RE.finditer(text):
        token = match.group(0)
        parts.append(text[position:match.start()])
        if token in values:
            parts.append(str(values[token]))
        else:
            unresolved.add(token)
            parts.append(token)
        position = match.end()
    parts.append(text[position:])
    return "".join(parts)


def _substitute(node, values, unresolved):
    if isinstance(node, dict):
        return {_substitute(k, values, unresolved): _substitute(v, values, unresolved)
                for k, v in node.items()}
    if isinstance(node, list):
        return [_substitute(item, values, unresolved) for item in node]
    if isinstance(node, str):
        if node in values:
            return values[node]
        return _substitute_template(node, values, unresolved)
    return node


def render_variables_document(document, metadata):
    """Return a copy of `document` with metadata tokens substituted."""
    values = _typed_values(metadata)
    unresolved = set()
    rendered = _substitute(document, values, unresolved)
    if unresolved:
        raise ValueError(
            "unresolved report variables placeholder(s): " + ", ".join(sorted(unresolved))
        )
    return rendered


def prepare_variables_document(document, metadata=None):
    """Prepare a datavzrd variables document, failing closed on leftovers.

    With metadata, substitute all eight tokens through render_variables_document
    (which validates metadata and rejects unknown template placeholders).
    Without metadata, the document must already be concrete: only the eight
    workflow template tokens (`__SAMPLE_ID__`, `__GROUP_NAME__`, ...) are
    treated as unresolved, so pre-rendered metadata values containing paired
    underscores (e.g. `G__1__2`) are not falsely rejected. The shipped tokenized
    templates therefore fail with an actionable error instead of silently
    passing `__SAMPLE_ID__`-style strings to datavzrd.
    """
    if metadata:
        return render_variables_document(document, metadata)
    computed = unresolved_placeholders(document)
    leftover = [token for token in computed if token in TOKENS]
    if leftover:
        raise ValueError(
            "unresolved report variables placeholder(s): "
            + ", ".join(leftover)
            + "; pass all eight metadata flags (--sample-id, --group-name, "
            "--sample-alias, --sample-platform, --sample-purity, --umi-read, "
            "--datatype, --calling) or pre-render the variables JSON"
        )
    return document
