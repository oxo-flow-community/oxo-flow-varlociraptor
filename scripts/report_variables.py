#!/usr/bin/env python3
"""Render the datavzrd variables templates from the workflow sample metadata.

`resources/datavzrd/*.variables.json` are JSON templates carrying placeholders
(`__SAMPLE_ID__`, `__GROUP_NAME__`, `__SAMPLE_ALIAS__`, `__SAMPLE_PLATFORM__`,
`__SAMPLE_PURITY__`, `__UMI_READ__`, `__DATATYPE__`, `__CALLING__`). This
module substitutes them from the configured sample metadata so the interactive
reports follow `sample_id`, `group_name`, `sample_alias`, `sample_platform`,
`sample_purity`, `umi_read`, `datatype` and `calling` without hand-editing the
resource files.

Standard library only: `scripts/datavzrd.py` imports it, and the offline tests
can exercise the rendering without pandas/yte installed.
"""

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


def _typed_values(metadata):
    missing = [key for key in REQUIRED_KEYS if key not in metadata]
    if missing:
        raise ValueError(
            "report variables metadata missing required key(s): " + ", ".join(missing)
        )
    values = {}
    for token, key in TOKENS.items():
        value = metadata[key]
        if key == "sample_purity":
            value = float(value)
        elif value is None:
            value = ""
        else:
            value = str(value)
        values[token] = value
    return values


def _substitute(node, values, unresolved):
    if isinstance(node, dict):
        return {_substitute(k, values, unresolved): _substitute(v, values, unresolved)
                for k, v in node.items()}
    if isinstance(node, list):
        return [_substitute(item, values, unresolved) for item in node]
    if isinstance(node, str):
        if node in values:
            return values[node]
        for token, value in values.items():
            if token in node:
                node = node.replace(token, str(value))
        for token in TOKENS:
            if token in node:
                unresolved.add(token)
        return node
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
