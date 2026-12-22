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
checked by a conservative preflight aligned with Varlociraptor's scenario
schema and parser rules and copied verbatim instead of rendering the default
scenario. Varlociraptor remains the canonical runtime parser. The purity
argument is validated in both modes. A custom scenario must define the sample
keys `ALIAS` and `normal` as YAML strings (and no other sample keys) and the
six default event names above; validation is fail-closed before the file is
copied. Generated sample keys are quoted whenever the plain alias would resolve
as a non-string YAML scalar (numbers, booleans, null, etc.), while the shipped
default scenario stays byte-identical.

Conservative Varlociraptor preflight: top-level keys are restricted to
`expressions`, `events`, `samples` and `species`; sample/species/contamination
mappings reject unknown fields; event/expression formulas and VAF universe
strings/maps are checked against Varlociraptor's formula grammar; inheritance
variants and u32 ploidy values are validated; duplicate keys/fields are
rejected; UTF-8 BOM and YAML merge keys (`<<`) are rejected because yaml-rust
0.4.5 / serde_yaml 0.8 do not support them; explicit null is accepted for
optional fields. Inline anchors, aliases, multi-line flow mappings and comments
remain supported. This is a fail-closed preflight, not a full reimplementation
of Varlociraptor's parser or runtime semantics; Varlociraptor remains canonical.

PyYAML (`python3-yaml` / `pyyaml`) is required for scenario validation on every
calling::render_scenario run (both the generated default and custom files).
"""

import argparse
import collections.abc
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

SCENARIO_TOP_LEVEL_KEYS = {"expressions", "events", "samples", "species"}
SAMPLE_KEYS = {
    "contamination",
    "resolution",
    "universe",
    "somatic-effective-mutation-rate",
    "germline-mutation-rate",
    "ploidy",
    "inheritance",
    "sex",
    "fragment_end_bias",
}
CONTAMINATION_KEYS = {"by", "fraction"}
SPECIES_KEYS = {
    "heterozygosity",
    "germline-mutation-rate",
    "somatic-effective-mutation-rate",
    "variant-fractions",
    "ploidy",
    "genome-size",
}
VARIANT_FRACTION_KEYS = {"indel", "mnv", "sv"}


class _NoMergeSafeLoader(yaml.SafeLoader if yaml is not None else object):
    """SafeLoader without implicit YAML merge-key flattening.

    Varlociraptor's serde_yaml 0.8 / yaml-rust 0.4.5 does not apply merge keys;
    keeping ``<<`` as a literal mapping key lets validation reject it instead
    of silently accepting a mapping Varlociraptor will misparse.
    """

    def construct_mapping(self, node, deep=False):
        if not isinstance(node, yaml.MappingNode):
            raise yaml.constructor.ConstructorError(
                None, None, f"expected a mapping node, but found {node.id}", node.start_mark
            )
        mapping = {}
        for key_node, value_node in node.value:
            key = self.construct_object(key_node, deep=deep)
            if not isinstance(key, collections.abc.Hashable):
                raise yaml.constructor.ConstructorError(
                    "while constructing a mapping", node.start_mark,
                    f"complex mapping key of type {type(key).__name__} is not supported "
                    "(scalar keys only)",
                    key_node.start_mark,
                )
            if key in mapping:
                raise yaml.constructor.ConstructorError(
                    "while constructing a mapping", node.start_mark,
                    f"duplicate key {key!r} (duplicate struct fields are rejected by "
                    "Varlociraptor's serde structs)",
                    key_node.start_mark,
                )
            value = self.construct_object(value_node, deep=deep)
            mapping[key] = value
        return mapping


if yaml is not None:
    # Preserve YAML merge keys as literal '<<' entries so _reject_merge_keys can
    # report them with an actionable Varlociraptor-parity error.
    _NoMergeSafeLoader.add_constructor(
        "tag:yaml.org,2002:merge", lambda loader, node: "<<"
    )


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


def _is_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _reject_merge_keys(value, path="scenario", seen=None):
    if seen is None:
        seen = set()
    if isinstance(value, (dict, list)):
        if id(value) in seen:
            return
        seen.add(id(value))
    if isinstance(value, dict):
        for key, child in value.items():
            if key == "<<":
                raise MetadataError(
                    "scenario YAML merge key ('<<') at "
                    f"{path} is not supported: Varlociraptor's serde_yaml 0.8 "
                    "does not apply YAML merge keys; expand the mapping explicitly"
                )
            _reject_merge_keys(child, f"{path}.{key}", seen)
    elif isinstance(value, list):
        for index, child in enumerate(value):
            _reject_merge_keys(child, f"{path}[{index}]", seen)


_IDENT_TOKEN_RE = re.compile(r"[A-Za-z0-9_.-]+")
_VAF_TOKEN_RE = re.compile(r"(?:0\.\d+|1\.0)")
_NUMBER_TOKEN_RE = re.compile(r"-?(?:0|[1-9]\d*)(?:\.\d*)?(?:[eE][+-]?\d+)?")
_IUPAC_CHARS = set("ACGTRYSWKMBDHVN")
_CMP_OPS = ("<=", "<", ">=", ">", "!=", "==")


class _GrammarError(ValueError):
    pass


class _ScenarioGrammarParser:
    """Small recursive-descent parser for Varlociraptor's formula.pest grammar.

    Covers the `formula` and `universe` rules (sample:vaf/range/set, variant
    IUPAC>A substitutions, $expression, comparisons, l2fc, true/false,
    conjunctions/disjunctions/negations and parenthesized subformulas).
    This is a conservative preflight check; Varlociraptor's pest parser remains
    the canonical runtime parser.
    """

    def __init__(self, text):
        self.text = text
        self.pos = 0
        self.length = len(text)

    def _skip(self):
        while self.pos < self.length:
            if self.text[self.pos] == " ":
                self.pos += 1
            elif self.text.startswith("/*", self.pos):
                end = self.text.find("*/", self.pos + 2)
                if end < 0:
                    raise _GrammarError("unterminated /* comment")
                self.pos = end + 2
            else:
                break

    def _expect_char(self, char):
        self._skip()
        if self.pos < self.length and self.text[self.pos] == char:
            self.pos += 1
            return
        raise _GrammarError(f"expected {char!r}")

    def _expect_any(self, chars):
        self._skip()
        if self.pos < self.length and self.text[self.pos] in chars:
            char = self.text[self.pos]
            self.pos += 1
            return char
        raise _GrammarError(f"expected one of {chars!r}")

    def _match_regex(self, pattern):
        self._skip()
        match = pattern.match(self.text, self.pos)
        if not match:
            raise _GrammarError(f"expected {pattern.pattern}")
        self.pos = match.end()
        return match.group(0)

    def _identifier(self):
        return self._match_regex(_IDENT_TOKEN_RE)

    def _vaf(self):
        return self._match_regex(_VAF_TOKEN_RE)

    def _vafrange(self):
        self._expect_any("[]")
        self._vaf()
        self._expect_char(",")
        self._vaf()
        self._expect_any("[]")

    def _vafset(self):
        self._expect_char("{")
        self._vaf()
        self._expect_char(",")
        self._vaf()
        while True:
            save = self.pos
            try:
                self._expect_char(",")
                self._vaf()
            except _GrammarError:
                self.pos = save
                break
        self._expect_char("}")

    def _vafdef(self):
        return self._choice([self._vaf, self._vafrange, self._vafset])

    def _choice(self, methods):
        start = self.pos
        last_error = None
        for method in methods:
            self.pos = start
            try:
                return method()
            except _GrammarError as exc:
                last_error = exc
        self.pos = start
        raise last_error or _GrammarError("no alternative matched")

    def _sample_vafdef(self):
        self._identifier()
        self._expect_char(":")
        return self._choice([self._vaf, self._vafrange, self._vafset])

    def _variant(self):
        self._skip()
        if self.pos >= self.length or self.text[self.pos] not in _IUPAC_CHARS:
            raise _GrammarError("expected IUPAC base")
        self.pos += 1
        self._expect_char(">")
        self._skip()
        if self.pos >= self.length or self.text[self.pos] not in _IUPAC_CHARS:
            raise _GrammarError("expected IUPAC base")
        self.pos += 1

    def _expression(self):
        self._expect_char("$")
        self._identifier()

    def _compare_op(self):
        self._skip()
        for op in _CMP_OPS:
            if self.text.startswith(op, self.pos):
                self.pos += len(op)
                return
        raise _GrammarError("expected comparison operator")

    def _compare(self):
        self._identifier()
        self._compare_op()
        self._identifier()

    def _lfc(self):
        self._skip()
        word = "l2fc"
        if not self.text.startswith(word, self.pos):
            raise _GrammarError("expected l2fc")
        self.pos += len(word)
        self._expect_char("(")
        self._identifier()
        self._expect_char(",")
        self._identifier()
        self._expect_char(")")
        self._compare_op()
        self._match_regex(_NUMBER_TOKEN_RE)

    def _parenthesized(self, method):
        self._expect_char("(")
        method()
        self._expect_char(")")

    def _negation(self):
        self._expect_char("!")
        self._subformula()

    def _literal(self, word):
        self._skip()
        if self.text.startswith(word, self.pos):
            self.pos += len(word)
            return
        raise _GrammarError(f"expected {word}")

    def _conjunction(self):
        self._subformula()
        self._expect_char("&")
        self._subformula()
        while True:
            save = self.pos
            try:
                self._expect_char("&")
                self._subformula()
            except _GrammarError:
                self.pos = save
                break

    def _disjunction(self):
        self._subformula()
        self._expect_char("|")
        self._subformula()
        while True:
            save = self.pos
            try:
                self._expect_char("|")
                self._subformula()
            except _GrammarError:
                self.pos = save
                break

    def _subformula(self):
        return self._choice([
            self._variant,
            self._sample_vafdef,
            lambda: self._parenthesized(self._conjunction),
            lambda: self._parenthesized(self._disjunction),
            self._negation,
            self._expression,
            self._compare,
            self._lfc,
            lambda: self._parenthesized(self._subformula),
        ])

    def parse_formula(self):
        self._skip()
        self._choice([
            self._conjunction,
            self._disjunction,
            self._negation,
            self._sample_vafdef,
            self._variant,
            self._expression,
            self._compare,
            self._lfc,
            lambda: self._literal("false"),
            lambda: self._literal("true"),
        ])
        self._skip()
        if self.pos != self.length:
            raise _GrammarError(f"unexpected trailing text at {self.pos}")

    def parse_universe(self):
        self._skip()
        self._vafdef()
        while True:
            save = self.pos
            try:
                self._expect_char("|")
                self._vafdef()
            except _GrammarError:
                self.pos = save
                break
        self._skip()
        if self.pos != self.length:
            raise _GrammarError(f"unexpected trailing text at {self.pos}")


def _validate_formula_string(text, path):
    try:
        _ScenarioGrammarParser(text).parse_formula()
    except (_GrammarError, RecursionError) as exc:
        raise MetadataError(
            f"scenario YAML {path} is not a valid Varlociraptor formula "
            f"({exc}): {text!r}"
        ) from None
    return text


def _validate_universe_string(text, path):
    try:
        _ScenarioGrammarParser(text).parse_universe()
    except (_GrammarError, RecursionError) as exc:
        raise MetadataError(
            f"scenario YAML {path} is not a valid Varlociraptor VAF universe "
            f"({exc}): {text!r}"
        ) from None
    return text


def _validate_universe_value(value, path):
    if value is None:
        return
    if isinstance(value, str):
        _validate_universe_string(value, path)
        return
    if isinstance(value, dict):
        if not value:
            return
        for key, child in value.items():
            if not isinstance(key, str):
                raise MetadataError(f"scenario YAML {path} contig keys must be strings")
            if not isinstance(child, str):
                raise MetadataError(
                    f"scenario YAML {path}.{key} must be a VAF universe string, "
                    f"got {type(child).__name__}"
                )
            _validate_universe_string(child, f"{path}.{key}")
        return
    raise MetadataError(
        f"scenario YAML {path} must be a VAF universe string or contig mapping"
    )


def _validate_u32(value, path):
    if not isinstance(value, int) or isinstance(value, bool):
        raise MetadataError(f"scenario YAML {path} must be an unsigned 32-bit integer, got {value!r}")
    if not 0 <= value <= 4294967295:
        raise MetadataError(f"scenario YAML {path} must be in [0, 4294967295], got {value!r}")
    return value


def _validate_ploidy(value, path, seen=None):
    if seen is None:
        seen = set()
    if isinstance(value, dict):
        if id(value) in seen:
            raise MetadataError(f"scenario YAML {path} contains a cyclic mapping")
        seen.add(id(value))
        for key, child in value.items():
            if not isinstance(key, str):
                raise MetadataError(f"scenario YAML {path} contig keys must be strings")
            _validate_u32(child, f"{path}.{key}")
        return
    _validate_u32(value, path)


def _validate_sex_ploidy(value, path, seen=None):
    if seen is None:
        seen = set()
    if isinstance(value, dict):
        if id(value) in seen:
            raise MetadataError(f"scenario YAML {path} contains a cyclic mapping")
        seen.add(id(value))
        if not value:
            return
        for key, child in value.items():
            if not isinstance(key, str):
                raise MetadataError(f"scenario YAML {path} keys must be strings")
            if isinstance(child, dict):
                _validate_ploidy(child, f"{path}.{key}", seen)
            else:
                _validate_u32(child, f"{path}.{key}")
        return
    _validate_u32(value, path)


def _validate_inheritance(value, path):
    if not isinstance(value, dict) or len(value) != 1:
        raise MetadataError(
            f"scenario YAML {path} must be a mapping with exactly one of "
            "mendelian/clonal/subclonal"
        )
    variant, payload = next(iter(value.items()))
    if variant not in ("mendelian", "clonal", "subclonal"):
        raise MetadataError(
            f"scenario YAML {path} has unknown inheritance variant {variant!r}; "
            "expected mendelian, clonal or subclonal"
        )
    if not isinstance(payload, dict):
        raise MetadataError(f"scenario YAML {path}.{variant} must be a mapping")
    allowed = {
        "mendelian": {"from"},
        "clonal": {"from", "somatic"},
        "subclonal": {"from"},
    }[variant]
    unknown = sorted(str(key) for key in payload if key not in allowed)
    if unknown:
        raise MetadataError(
            f"scenario YAML {path}.{variant} has unknown field(s): " + ", ".join(unknown)
        )
    missing = sorted(allowed - set(payload))
    if missing:
        raise MetadataError(
            f"scenario YAML {path}.{variant} is missing field(s): " + ", ".join(missing)
        )
    if variant == "mendelian":
        parents = payload["from"]
        if not (isinstance(parents, list) and len(parents) == 2
                and all(isinstance(parent, str) and parent for parent in parents)):
            raise MetadataError(
                f"scenario YAML {path}.mendelian.from must be a two-element list of sample names"
            )
    else:
        if not isinstance(payload["from"], str) or not payload["from"]:
            raise MetadataError(f"scenario YAML {path}.{variant}.from must be a sample name string")
    if variant == "clonal" and not isinstance(payload["somatic"], bool):
        raise MetadataError(f"scenario YAML {path}.clonal.somatic must be a boolean")


def _formula_text(value, path):
    """Validate a Formula field against Varlociraptor's formula grammar."""
    if isinstance(value, str):
        return _validate_formula_string(value, path)
    if isinstance(value, bool):
        text = "true" if value else "false"
        return _validate_formula_string(text, path)
    if _is_number(value):
        text = str(value)
        return _validate_formula_string(text, path)
    raise MetadataError(f"scenario YAML {path} must be a formula string, got {type(value).__name__}")


def _validate_sample(sample_name, sample):
    if not isinstance(sample, dict):
        raise MetadataError(
            f"scenario YAML sample {sample_name!r} must be a mapping, got {type(sample).__name__}"
        )
    unknown = sorted(str(key) for key in sample if key not in SAMPLE_KEYS)
    if unknown:
        raise MetadataError(
            f"scenario YAML sample {sample_name!r} has unknown field(s): "
            + ", ".join(unknown)
            + "; allowed fields: " + ", ".join(sorted(SAMPLE_KEYS))
        )
    base_path = f"samples.{sample_name}"
    if sample.get("contamination") is not None:
        contamination = sample["contamination"]
        if not isinstance(contamination, dict):
            raise MetadataError(
                f"scenario YAML {base_path}.contamination must be a mapping or null"
            )
        unknown = sorted(str(k) for k in contamination if k not in CONTAMINATION_KEYS)
        if unknown:
            raise MetadataError(
                f"scenario YAML {base_path}.contamination has unknown field(s): "
                + ", ".join(unknown)
            )
        if "by" not in contamination or "fraction" not in contamination:
            raise MetadataError(
                f"scenario YAML {base_path}.contamination requires 'by' and 'fraction'"
            )
        if not isinstance(contamination["by"], str) or not contamination["by"]:
            raise MetadataError(
                f"scenario YAML {base_path}.contamination.by must be a sample name string"
            )
        fraction = contamination["fraction"]
        if not _is_number(fraction) or not 0.0 <= fraction <= 1.0:
            raise MetadataError(
                f"scenario YAML {base_path}.contamination.fraction must be a number in [0, 1]"
            )
    if "resolution" in sample:
        resolution = sample["resolution"]
        if isinstance(resolution, str):
            try:
                resolution_value = float(resolution)
            except ValueError:
                raise MetadataError(
                    f"scenario YAML {base_path}.resolution must be a number in (0, 1)"
                ) from None
        elif _is_number(resolution):
            resolution_value = float(resolution)
        else:
            raise MetadataError(
                f"scenario YAML {base_path}.resolution must be a number in (0, 1)"
            )
        if not 0.0 < resolution_value < 1.0:
            raise MetadataError(
                f"scenario YAML {base_path}.resolution must be in (0, 1)"
            )
    if "universe" in sample:
        _validate_universe_value(sample["universe"], f"{base_path}.universe")
    for rate_key in ("somatic-effective-mutation-rate", "germline-mutation-rate"):
        if rate_key in sample and sample[rate_key] is not None and not _is_number(sample[rate_key]):
            raise MetadataError(
                f"scenario YAML {base_path}.{rate_key} must be a number or null"
            )
    if "ploidy" in sample and sample["ploidy"] is not None:
        _validate_ploidy(sample["ploidy"], f"{base_path}.ploidy")
    if "inheritance" in sample and sample["inheritance"] is not None:
        _validate_inheritance(sample["inheritance"], f"{base_path}.inheritance")
    if "sex" in sample and sample["sex"] is not None and not isinstance(sample["sex"], str):
        raise MetadataError(f"scenario YAML {base_path}.sex must be a string or null")
    if "fragment_end_bias" in sample and not isinstance(sample["fragment_end_bias"], bool):
        raise MetadataError(f"scenario YAML {base_path}.fragment_end_bias must be a boolean")


def _validate_species(species):
    if species is None:
        return
    if not isinstance(species, dict):
        raise MetadataError("scenario YAML species must be a mapping or null")
    unknown = sorted(str(key) for key in species if key not in SPECIES_KEYS)
    if unknown:
        raise MetadataError(
            "scenario YAML species has unknown field(s): " + ", ".join(unknown)
        )
    for key in (
        "heterozygosity",
        "germline-mutation-rate",
        "somatic-effective-mutation-rate",
        "genome-size",
    ):
        if key in species and species[key] is not None and not _is_number(species[key]):
            raise MetadataError(f"scenario YAML species.{key} must be a number or null")
    if "variant-fractions" in species:
        fractions = species["variant-fractions"]
        if not isinstance(fractions, dict):
            raise MetadataError("scenario YAML species.variant-fractions must be a mapping")
        unknown = sorted(str(k) for k in fractions if k not in VARIANT_FRACTION_KEYS)
        if unknown:
            raise MetadataError(
                "scenario YAML species.variant-fractions has unknown field(s): "
                + ", ".join(unknown)
            )
        for key, value in fractions.items():
            if not _is_number(value):
                raise MetadataError(
                    f"scenario YAML species.variant-fractions.{key} must be a number"
                )
    if "ploidy" in species and species["ploidy"] is not None:
        _validate_sex_ploidy(species["ploidy"], "species.ploidy")


def validate_scenario_text(text, alias):
    """Fail closed unless a scenario passes the conservative Varlociraptor preflight.

    Uses a no-merge, duplicate-rejecting PyYAML SafeLoader: anchors/aliases,
    comments and multi-line flow mappings are parsed as YAML, while UTF-8
    BOMs, YAML merge keys, duplicate keys, complex keys, unknown top-level/
    sample/species/contamination fields, malformed formulas/universes,
    malformed inheritance/ploidy values and invalid schemas are rejected
    before copying. Explicit null is allowed for Option fields. This is a
    conservative preflight, not a full reimplementation of Varlociraptor's
    serde_yaml 0.8/pest parsers; Varlociraptor remains the canonical runtime
    parser.
    """
    if yaml is None:
        raise MetadataError(
            "PyYAML is required for scenario YAML validation; install "
            "python3-yaml (or `python3 -m pip install pyyaml`)"
        )
    if "﻿" in text:
        raise MetadataError(
            "scenario YAML must not contain a UTF-8 BOM: Varlociraptor's "
            "yaml-rust 0.4.5 does not skip it; save the file as UTF-8 without BOM"
        )
    try:
        data = yaml.load(text, Loader=_NoMergeSafeLoader)
    except (yaml.YAMLError, RecursionError) as exc:
        detail = " ".join(str(exc).split()) if str(exc) else exc.__class__.__name__
        raise MetadataError(f"scenario YAML could not be parsed: {detail}") from None

    _reject_merge_keys(data)
    if not isinstance(data, dict):
        raise MetadataError("scenario YAML must be a top-level mapping")

    unknown_top = sorted(str(key) for key in data if key not in SCENARIO_TOP_LEVEL_KEYS)
    if unknown_top:
        raise MetadataError(
            "scenario YAML has unknown top-level field(s): "
            + ", ".join(unknown_top)
            + "; Varlociraptor Scenario allows only expressions, events, samples, species"
        )

    if "expressions" in data:
        expressions = data["expressions"]
        if not isinstance(expressions, dict):
            raise MetadataError("scenario YAML 'expressions' must be a mapping")
        for key, value in expressions.items():
            if not isinstance(key, str):
                raise MetadataError("scenario YAML expressions keys must be strings")
            _formula_text(value, f"expressions.{key}")

    if "events" not in data or not isinstance(data["events"], dict):
        raise MetadataError("scenario YAML is missing the top-level 'events' mapping")
    events = data["events"]
    non_string_events = [key for key in events if not isinstance(key, str)]
    if non_string_events:
        raise MetadataError(
            "scenario YAML event keys must be strings; unquoted YAML scalar "
            f"key(s) resolved non-string: {non_string_events!r}"
        )
    event_keys = []
    for key, value in events.items():
        event_keys.append(key)
        _formula_text(value, f"events.{key}")
    missing = [event for event in REQUIRED_EVENTS if event not in event_keys]
    if missing:
        raise MetadataError(
            "scenario YAML is missing required event(s) used by the fixed "
            "table/MAF retain lists: " + ", ".join(missing)
        )

    if "samples" not in data or not isinstance(data["samples"], dict):
        raise MetadataError("scenario YAML is missing the top-level 'samples' mapping")
    samples = data["samples"]
    non_string = [key for key in samples if not isinstance(key, str)]
    if non_string:
        raise MetadataError(
            "scenario YAML sample keys must be strings; unquoted YAML scalar "
            f"key(s) resolved non-string: {non_string!r}"
        )
    for sample_name, sample in samples.items():
        _validate_sample(sample_name, sample)
    sample_keys = [str(key) for key in samples]
    expected_samples = {alias, "normal"}
    if set(sample_keys) != expected_samples:
        raise MetadataError(
            "scenario YAML sample keys must be exactly "
            f"{sorted(expected_samples)}; got {sorted(set(sample_keys))}"
        )

    if "species" in data:
        _validate_species(data["species"])

    return sample_keys, sorted(event_keys)


def _normalize_scenario_file_arg(argv):
    """Convert a separate --scenario-file VALUE pair to --scenario-file=VALUE.

    argparse otherwise treats a leading-hyphen path (e.g. ``-x``) as an
    option. The workflow rule already passes the equals form via an envvar;
    this also makes direct CLI calls with ``--scenario-file -x`` work.
    """
    result = []
    index = 0
    while index < len(argv):
        if argv[index] == "--scenario-file" and index + 1 < len(argv):
            result.append("--scenario-file=" + argv[index + 1])
            index += 2
        else:
            result.append(argv[index])
            index += 1
    return result


def main(argv=None):
    if argv is None:
        argv = _normalize_scenario_file_arg(sys.argv[1:])
    else:
        argv = _normalize_scenario_file_arg(list(argv))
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
