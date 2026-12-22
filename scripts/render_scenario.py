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
strings/maps are checked against Varlociraptor's formula.pest grammar (including
the literal `l2fc(` prefix, with no inline whitespace before `(`); formula
parsing is linear in input size with a conservative maximum nesting depth of 10
(parenthesized/negated levels; upstream pest grows ~3^depth, with debug-probe
times depth 12 ~4.7s and depth 13 ~13.8s). Inheritance variants and u32 ploidy
values are validated; duplicate keys/fields are rejected; UTF-8 BOM and YAML
merge keys (`<<`) are rejected because yaml-rust 0.4.5 / serde_yaml 0.8 do not
support them. Explicit null is accepted for optional fields only (plain `key:`,
`~`, or `null`; quoted empties remain strings).

Scalar checking uses a raw-lexeme YAML loader (not PyYAML SafeLoader coercions):
plain/quoted/block style is preserved and scalar acceptance mirrors serde_yaml
0.8.26 for the modeled fields. Plain lowercase `true`/`false` are the only
booleans; quoted `"true"`/`"0.01"` are rejected where serde expects bool/f64/u32;
YAML 1.1 spellings (`True`, `yes`, `on`, octal `02`, `1_0`) are not accepted.
YAML 1.2 `0x`/`0o`/`0b` integers (including Rust `from_str_radix` forms such as
`0x+10`) and `.inf`/`.nan` floats follow serde_yaml, while u128/i128-only
integers are rejected for f64 fields by serde's f64 visitor. Resolution strings
must parse with Rust f64 syntax (no spaces/underscores). Explicit YAML scalar
tags (`!!str`, `!!bool`, ...) are rejected fail-closed. Shared anchors/aliases
are accepted; cyclic mappings are rejected. Multi-line flow mappings, comments,
document markers and the shipped default render stay supported.

Deliberate fail-closed restrictions beyond serde_yaml (documented in README)
are: sample/event/expression keys and universe/ploidy contig/sex keys must
resolve as strings; formula identifiers have no embedded spaces or comments;
inheritance payloads must be complete without extra fields or empty names and
with string sample-name fields; struct fields must use mapping form;
contamination.by must be a non-empty name and fraction finite in [0, 1]; and
duplicate map keys are rejected. This is a conservative preflight, not a full
reimplementation of Varlociraptor's parser or runtime semantics; Varlociraptor
remains canonical.

PyYAML (`python3-yaml` / `pyyaml`) is required for scenario validation on every
calling::render_scenario run (both the generated default and custom files).
"""

import argparse
import collections.abc
import json
import math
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


class _RawScalar:
    """Raw YAML scalar lexeme + style/tag, before YAML 1.1/1.2 coercion."""

    __slots__ = ("text", "plain", "tag", "style")

    def __init__(self, text, style, tag):
        self.text = text
        self.plain = style is None
        self.style = style
        self.tag = tag

    def __repr__(self):
        return f"_RawScalar({self.text!r}, plain={self.plain})"


class _Key(str):
    """Scalar mapping key carrying whether its YAML form was plain."""

    def __new__(cls, text, plain, tag):
        obj = str.__new__(cls, text)
        obj.plain = plain
        obj.tag = tag
        return obj


class _RawScenarioLoader(yaml.BaseLoader if yaml is not None else object):
    """BaseLoader that preserves raw scalar lexemes and rejects bad mappings.

    PyYAML's SafeLoader applies YAML 1.1 coercions (yes/on -> bool, 02 -> octal
    int, 1_0 -> int) that serde_yaml 0.8 does not apply the same way. This
    loader keeps every scalar as a raw lexeme plus plain/quoted style so the
    preflight can mirror serde_yaml scalar semantics. It also disables YAML
    merge-key flattening, rejects duplicate mapping keys/struct fields and
    complex non-scalar keys with clean ConstructorErrors.
    """

    def compose_scalar_node(self, anchor):
        """Reject explicit YAML scalar tags (!!str/!!bool/!!float/...).

        The conservative preflight models default YAML scalar resolution
        (plain vs quoted/block); explicit tags change serde_yaml dispatch, so
        rejecting them avoids silently accepting an upstream-invalid tagged
        scalar while keeping behavior fail-closed.
        """
        event = self.get_event()
        if event.tag is not None:
            raise yaml.composer.ComposerError(
                "while composing a scalar node", event.start_mark,
                "explicit YAML scalar tags (!!...) are not supported by the "
                "conservative scenario preflight; remove the tag and use a "
                "plain or quoted scalar",
                event.start_mark,
            )
        tag = self.resolve(yaml.ScalarNode, event.value, event.implicit)
        node = yaml.ScalarNode(
            tag, event.value, event.start_mark, event.end_mark, style=event.style
        )
        if anchor is not None:
            self.anchors[anchor] = node
        return node

    def construct_scalar(self, node):
        if not isinstance(node, yaml.ScalarNode):
            raise yaml.constructor.ConstructorError(
                None, None, f"expected a scalar node, but found {node.id}", node.start_mark
            )
        return _RawScalar(node.value, node.style, node.tag)

    def construct_raw_sequence(self, node):
        """Generator-based sequence constructor so aliases may be cyclic."""
        if not isinstance(node, yaml.SequenceNode):
            raise yaml.constructor.ConstructorError(
                None, None, f"expected a sequence node, but found {node.id}", node.start_mark
            )
        data = []
        yield data
        data.extend(self.construct_sequence(node))

    def construct_raw_mapping(self, node):
        """Generator-based mapping constructor so aliases may be cyclic."""
        data = {}
        yield data
        data.update(self.construct_mapping(node))

    def construct_mapping(self, node, deep=False):
        if not isinstance(node, yaml.MappingNode):
            raise yaml.constructor.ConstructorError(
                None, None, f"expected a mapping node, but found {node.id}", node.start_mark
            )
        mapping = {}
        for key_node, value_node in node.value:
            raw_key = self.construct_object(key_node, deep=deep)
            if isinstance(raw_key, _RawScalar):
                key = _Key(raw_key.text, raw_key.plain, raw_key.tag)
            elif isinstance(raw_key, str):
                key = raw_key
            else:
                raise yaml.constructor.ConstructorError(
                    "while constructing a mapping", node.start_mark,
                    f"complex mapping key of type {type(raw_key).__name__} is not supported "
                    "(scalar keys only)",
                    key_node.start_mark,
                )
            if key in mapping:
                raise yaml.constructor.ConstructorError(
                    "while constructing a mapping", node.start_mark,
                    f"duplicate key {str(key)!r} (duplicate struct fields are rejected by "
                    "Varlociraptor's serde structs)",
                    key_node.start_mark,
                )
            mapping[key] = self.construct_object(value_node, deep=deep)
        return mapping


if yaml is not None:  # pragma: no branch - module imports yaml in normal runs
    _RawScenarioLoader.add_constructor(
        "tag:yaml.org,2002:seq", _RawScenarioLoader.construct_raw_sequence
    )
    _RawScenarioLoader.add_constructor(
        "tag:yaml.org,2002:map", _RawScenarioLoader.construct_raw_mapping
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


_RUST_FLOAT_RE = re.compile(r"^[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?$")


def _is_rust_float_literal(text):
    """Linear-time equivalent of ``_RUST_FLOAT_RE.fullmatch(text)``.

    The equivalent regex backtracks quadratically on long malformed scalars
    (e.g. ``"1" * 100000 + "x"`` takes minutes to reject), so the scalar
    classifier walks the same grammar in a single pass instead: an operator
    -authored pathological scenario file fails closed fast. Differential
    tests (test_sample_parameterization.py) pin this scanner to the regex
    oracle; keep the two in sync.
    """
    n = len(text)
    i = 0
    if i < n and text[i] in "+-":
        i += 1
    int_digits = 0
    while i < n and "0" <= text[i] <= "9":
        i += 1
        int_digits += 1
    if i < n and text[i] == ".":
        i += 1
        frac_digits = 0
        while i < n and "0" <= text[i] <= "9":
            i += 1
            frac_digits += 1
        if int_digits == 0 and frac_digits == 0:
            return False
    elif int_digits == 0:
        return False
    if i < n and text[i] in "eE":
        i += 1
        if i < n and text[i] in "+-":
            i += 1
        exp_digits = 0
        while i < n and "0" <= text[i] <= "9":
            i += 1
            exp_digits += 1
        if exp_digits == 0:
            return False
    return i == n
_ASCII_INT_RE = re.compile(r"^[+-]?[0-9]+$")
_HEX_DIGITS_RE = re.compile(r"^[0-9a-fA-F]+$")
_OCT_DIGITS_RE = re.compile(r"^[0-7]+$")
_BIN_DIGITS_RE = re.compile(r"^[01]+$")


def _yaml_kind(value):
    if isinstance(value, dict):
        return "mapping"
    if isinstance(value, list):
        return "sequence"
    if isinstance(value, _RawScalar):
        return "scalar"
    return type(value).__name__


_DECIMAL_INT_MAX_DIGITS = 39  # u128::MAX/i128::MIN have 39 decimal digits
_RADIX_MAX_DIGITS = {16: 16, 8: 22, 2: 64}  # u64::MAX in hex/oct/bin


def _radix_magnitude(digits, base, digit_re, allow_plus, max_value):
    """Parse Rust from_str_radix digits (optionally with one leading +).

    Returns the unsigned magnitude, or None when serde_yaml's from_str_radix
    call would fail/overflow. Leading zeros are accepted without materializing
    a huge integer.
    """
    if allow_plus and digits.startswith("+"):
        digits = digits[1:]
    if not digits or not digit_re.fullmatch(digits):
        return None
    stripped = digits.lstrip("0")
    if not stripped:
        return 0
    if len(stripped) > _RADIX_MAX_DIGITS[base]:
        return None
    value = int(stripped, base)
    return value if value <= max_value else None


def _resolve_plain_scalar(text):
    """Mirror serde_yaml 0.8.26 visit_untagged_str for a plain scalar.

    Returns (kind, value): kind is one of
    null/bool/int/int128/float/inf/nan/str. ``int`` covers u64/i64 values
    (which serde's f64 visitor accepts); ``int128`` covers u128/i128-only
    values (which serde_yaml 0.8.26 cannot deserialize into f64). Decimal
    conversion is bounded before int() so Python 3.11+'s 4300-digit limit
    cannot escape as an uncaught ValueError.
    """
    if text in ("~", "null"):
        return "null", None
    if text == "true":
        return "bool", True
    if text == "false":
        return "bool", False
    for prefix, base, digit_re in (
        ("0x", 16, _HEX_DIGITS_RE),
        ("0o", 8, _OCT_DIGITS_RE),
        ("0b", 2, _BIN_DIGITS_RE),
    ):
        rest = None
        if text.startswith(prefix):
            rest = text[len(prefix):]
        elif text.startswith("+" + prefix):
            rest = text[len(prefix) + 1:]
        if rest is not None:
            value = _radix_magnitude(
                rest, base, digit_re, True, (1 << 64) - 1
            )
            if value is not None:
                return "int", value
        if text.startswith("-" + prefix):
            rest = text[len(prefix) + 1:]
            magnitude = _radix_magnitude(
                rest, base, digit_re, False, 1 << 63
            )
            if magnitude is not None:
                return "int", -magnitude
    unsigned_digits = text.lstrip("+-")
    if (len(unsigned_digits) > 1 and unsigned_digits.startswith("0")
            and all("0" <= char <= "9" for char in unsigned_digits)):
        # Leading-zero decimal numerals are strings in YAML 1.2 / serde_yaml.
        return "str", text
    if _ASCII_INT_RE.fullmatch(text):
        sign = "-" if text.startswith("-") else (
            "+" if text.startswith("+") else ""
        )
        digits = text[1:] if sign else text
        if len(digits) <= _DECIMAL_INT_MAX_DIGITS:
            magnitude = int(digits)
            if sign != "-":
                if magnitude <= (1 << 64) - 1:
                    return "int", magnitude
                if magnitude <= (1 << 128) - 1:
                    return "int128", magnitude
            else:
                value = -magnitude
                if value >= -(1 << 63):
                    return "int", value
                if value >= -(1 << 127):
                    return "int128", value
        # Above u128/i128 with >309 digits (leading-zero forms are strings
        # above), serde_yaml's f64 parse overflows to non-finite and falls
        # through to visit_str; avoid int()/float() on unbounded text.
        if len(digits) > 309:
            return "str", text
    if text.lstrip("+") in (".inf", ".Inf", ".INF"):
        return "inf", float("inf")
    if text in ("-.inf", "-.Inf", "-.INF"):
        return "inf", float("-inf")
    if text in (".nan", ".NaN", ".NAN"):
        return "nan", float("nan")
    if _is_rust_float_literal(text):
        try:
            value = float(text)
        except (ValueError, OverflowError):
            return "str", text
        if math.isfinite(value):
            return "float", value
    return "str", text


def _raw_is_serde_string(value):
    if isinstance(value, _Key):
        return True if not value.plain else _resolve_plain_scalar(str(value))[0] == "str"
    if not isinstance(value, _RawScalar):
        return False
    if not value.plain:
        return True
    return _resolve_plain_scalar(value.text)[0] == "str"


def _key_is_serde_string(key):
    return isinstance(key, str) and _raw_is_serde_string(key)


def _is_option_null(value):
    # serde_yaml deserialize_option maps plain ~/null/empty scalars to None;
    # quoted "null"/"~"/"" is Some(string) and must type-check normally.
    return (isinstance(value, _RawScalar) and value.plain
            and value.text in ("~", "null", ""))


def _raw_boolean(value, path):
    if (not isinstance(value, _RawScalar) or not value.plain
            or value.text not in ("true", "false")):
        raise MetadataError(
            f"scenario YAML {path} must be a plain YAML boolean true/false "
            "(serde_yaml rejects quoted/True/yes/on spellings)"
        )
    return value.text == "true"


def _raw_f64(value, path):
    if not isinstance(value, _RawScalar):
        raise MetadataError(f"scenario YAML {path} must be a number, got {_yaml_kind(value)}")
    if not value.plain:
        raise MetadataError(
            f"scenario YAML {path} must be an unquoted YAML number "
            "(serde_yaml does not parse quoted strings as f64)"
        )
    kind, number = _resolve_plain_scalar(value.text)
    if kind == "int":
        return float(number)
    if kind in ("float", "inf", "nan"):
        return number
    if kind == "int128":
        raise MetadataError(
            f"scenario YAML {path} must be a number; serde_yaml 0.8.26 rejects "
            f"128-bit integer {value.text!r} for f64 fields (visit_i128/u128 "
            "are unsupported by serde's f64 visitor)"
        )
    raise MetadataError(
        f"scenario YAML {path} must be a valid YAML number "
        f"(serde_yaml scalar form), got {value.text!r}"
    )


def _raw_u32(value, path):
    if not isinstance(value, _RawScalar):
        raise MetadataError(
            f"scenario YAML {path} must be an unsigned 32-bit integer, "
            f"got {_yaml_kind(value)}"
        )
    if not value.plain:
        raise MetadataError(
            f"scenario YAML {path} must be an unquoted unsigned 32-bit integer "
            "(serde_yaml does not parse quoted strings as u32)"
        )
    kind, number = _resolve_plain_scalar(value.text)
    if kind != "int":
        raise MetadataError(
            f"scenario YAML {path} must be an unsigned 32-bit integer "
            f"(serde_yaml scalar form), got {value.text!r}"
        )
    if not 0 <= number <= 4294967295:
        raise MetadataError(
            f"scenario YAML {path} must be in [0, 4294967295], got {value.text!r}"
        )
    return number


def _reject_merge_keys(value, path="scenario", seen=None):
    if seen is None:
        seen = set()
    if isinstance(value, (dict, list)):
        if id(value) in seen:
            return
        seen.add(id(value))
    if isinstance(value, dict):
        for key, child in value.items():
            is_plain_merge = (key == "<<" and
                              (not isinstance(key, _Key) or key.plain))
            if is_plain_merge:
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


# Upstream formula.pest parses nested parenthesized subformulas with a
# ~3^depth combinatorial shape (debug pest probe: depth 12 ~4.7s, depth 13
# ~13.8s, depth 14 >15s; depth 10 ~0.4-1.1s). Cap preflight nesting at 10
# parenthesized/negated levels so accepted formulas cannot practically stall
# canonical Varlociraptor parsing after the preflight.
MAX_FORMULA_DEPTH = 10


class _ScenarioGrammarParser:
    """Linear-time parser for Varlociraptor's formula.pest grammar.

    Covers the `formula` and `universe` rules (sample:vaf/range/set, variant
    IUPAC>A substitutions, $expression, comparisons, l2fc, true/false,
    conjunctions/disjunctions/negations and parenthesized subformulas).
    Parenthesized expressions are parsed once rather than through the three
    overlapping pest alternatives, so deeply nested formulas stay linear;
    nesting is bounded by MAX_FORMULA_DEPTH (10 conservative levels) with a
    clean error. This is a conservative preflight check; Varlociraptor's pest
    parser remains the canonical runtime parser.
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
        self._skip()
        if self.pos < self.length and self.text[self.pos] in "[]":
            return self._vafrange()
        if self.pos < self.length and self.text[self.pos] == "{":
            return self._vafset()
        return self._vaf()

    def _sample_vafdef(self):
        self._identifier()
        self._expect_char(":")
        self._skip()
        if self.pos < self.length and self.text[self.pos] in "[]":
            return self._vafrange()
        if self.pos < self.length and self.text[self.pos] == "{":
            return self._vafset()
        return self._vaf()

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
        # formula.pest: lfc = { "l2fc(" ~ identifier ~ "," ~ identifier ~
        # ")" ~ cmp_ops ~ number }. The literal "l2fc(" admits no inline
        # whitespace/comment between l2fc and '('.
        if not self.text.startswith("l2fc(", self.pos):
            raise _GrammarError("expected literal 'l2fc('")
        self.pos += len("l2fc(")
        self._identifier()
        self._expect_char(",")
        self._identifier()
        self._expect_char(")")
        self._compare_op()
        self._match_regex(_NUMBER_TOKEN_RE)

    def _simple_subformula(self):
        """variant | sample_vafdef | expression | cmp | lfc (linear)."""
        start = self.pos
        last_error = None
        for method in (
            self._variant,
            self._sample_vafdef,
            self._expression,
            self._compare,
            self._lfc,
        ):
            self.pos = start
            try:
                method()
                return "simple"
            except _GrammarError as exc:
                last_error = exc
        self.pos = start
        raise _GrammarError(str(last_error) if last_error else "expected a formula term")

    def _depth_error(self):
        return _GrammarError(
            "formula nesting exceeds conservative maximum depth "
            f"{MAX_FORMULA_DEPTH} (parenthesized/negation levels)"
        )

    def _subformula(self, depth=0):
        # depth = current open parenthesis/negation nesting level.
        if depth > MAX_FORMULA_DEPTH:
            raise self._depth_error()
        self._skip()
        if self.pos >= self.length:
            raise _GrammarError("expected a subformula")
        char = self.text[self.pos]
        if char == "(":
            if depth >= MAX_FORMULA_DEPTH:
                raise self._depth_error()
            return self._parenthesized(depth + 1)
        if char == "!":
            if depth >= MAX_FORMULA_DEPTH:
                raise self._depth_error()
            self.pos += 1
            self._subformula(depth + 1)
            return "negation"
        return self._simple_subformula()

    def _parenthesized(self, depth):
        # depth already counts this opening parenthesis.
        self.pos += 1  # '('
        self._skip()
        if self.pos >= self.length or self.text[self.pos] == ")":
            raise _GrammarError("empty parenthesized subformula")
        self._subformula(depth)
        self._skip()
        if self.pos < self.length and self.text[self.pos] == ")":
            self.pos += 1
            return "paren"
        if self.pos >= self.length or self.text[self.pos] not in "&|":
            raise _GrammarError("expected ')' or '&'/'|' inside parentheses")
        operator = self.text[self.pos]
        self.pos += 1
        self._subformula(depth)
        while True:
            self._skip()
            if self.pos < self.length and self.text[self.pos] == operator:
                self.pos += 1
                self._subformula(depth)
            else:
                break
        self._skip()
        if self.pos >= self.length or self.text[self.pos] != ")":
            raise _GrammarError(f"expected ')' after {operator!r} subformula")
        self.pos += 1
        return "paren"

    def _literal(self, word):
        self._skip()
        if self.text.startswith(word, self.pos):
            self.pos += len(word)
            return
        raise _GrammarError(f"expected {word}")

    def parse_formula(self):
        self._skip()
        if self.pos >= self.length:
            raise _GrammarError("empty formula")
        start = self.pos
        try:
            kind = self._subformula(0)
        except _GrammarError as subformula_error:
            # Top-level false/true literals are not valid subformulas.
            for word in ("false", "true"):
                self.pos = start
                try:
                    self._literal(word)
                except _GrammarError:
                    continue
                self._skip()
                if self.pos != self.length:
                    raise _GrammarError(
                        f"unexpected trailing text at {self.pos}"
                    ) from None
                return
            raise subformula_error from None
        self._skip()
        if self.pos < self.length and self.text[self.pos] in "&|":
            operator = self.text[self.pos]
            self.pos += 1
            self._subformula(0)
            while True:
                self._skip()
                if self.pos < self.length and self.text[self.pos] == operator:
                    self.pos += 1
                    self._subformula(0)
                else:
                    break
        elif kind == "paren":
            raise _GrammarError(
                "a parenthesized subformula must be combined with '&' or '|' "
                "at the top level"
            )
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
    if _is_option_null(value):
        return
    if isinstance(value, _RawScalar):
        if not _raw_is_serde_string(value):
            raise MetadataError(
                f"scenario YAML {path} must be a VAF universe string or contig mapping "
                "(serde_yaml treats an unquoted numeric/boolean scalar as non-string)"
            )
        _validate_universe_string(value.text, path)
        return
    if isinstance(value, dict):
        if not value:
            return
        for key, child in value.items():
            if not _key_is_serde_string(key):
                raise MetadataError(f"scenario YAML {path} contig keys must be strings")
            if not isinstance(child, _RawScalar) or not _raw_is_serde_string(child):
                raise MetadataError(
                    f"scenario YAML {path}.{key} must be a VAF universe string, "
                    f"got {_yaml_kind(child)}"
                )
            _validate_universe_string(child.text, f"{path}.{key}")
        return
    raise MetadataError(
        f"scenario YAML {path} must be a VAF universe string or contig mapping"
    )


def _validate_resolution(value, path):
    if not isinstance(value, _RawScalar):
        raise MetadataError(
            f"scenario YAML {path} must be a number in (0, 1), got {_yaml_kind(value)}"
        )
    text = value.text
    if not _is_rust_float_literal(text):
        raise MetadataError(
            f"scenario YAML {path} must be a number in (0, 1) using Rust f64 "
            f"syntax (no spaces/underscores), got {text!r}"
        )
    number = float(text)
    if not 0.0 < number < 1.0:
        raise MetadataError(f"scenario YAML {path} must be in (0, 1), got {text!r}")
    return number


def _validate_ploidy(value, path, ancestors=None):
    if ancestors is None:
        ancestors = set()
    if isinstance(value, dict):
        if id(value) in ancestors:
            raise MetadataError(f"scenario YAML {path} contains a cyclic mapping")
        ancestors.add(id(value))
        try:
            for key, child in value.items():
                if not _key_is_serde_string(key):
                    raise MetadataError(f"scenario YAML {path} contig keys must be strings")
                _raw_u32(child, f"{path}.{key}")
        finally:
            ancestors.discard(id(value))
        return value
    _raw_u32(value, path)
    return value


def _validate_sex_ploidy(value, path, ancestors=None):
    if ancestors is None:
        ancestors = set()
    if isinstance(value, dict):
        if id(value) in ancestors:
            raise MetadataError(f"scenario YAML {path} contains a cyclic mapping")
        ancestors.add(id(value))
        try:
            if not value:
                return value
            for key, child in value.items():
                if not _key_is_serde_string(key):
                    raise MetadataError(f"scenario YAML {path} keys must be strings")
                if isinstance(child, dict):
                    _validate_ploidy(child, f"{path}.{key}", ancestors)
                else:
                    _raw_u32(child, f"{path}.{key}")
        finally:
            ancestors.discard(id(value))
        return value
    _raw_u32(value, path)
    return value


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
        if not isinstance(parents, list) or len(parents) != 2:
            raise MetadataError(
                f"scenario YAML {path}.mendelian.from must be a two-element list "
                "of sample names"
            )
        for parent in parents:
            if (not isinstance(parent, _RawScalar) or not _raw_is_serde_string(parent)
                    or not parent.text):
                raise MetadataError(
                    f"scenario YAML {path}.mendelian.from must contain sample name strings"
                )
    else:
        parent = payload["from"]
        if (not isinstance(parent, _RawScalar) or not _raw_is_serde_string(parent)
                or not parent.text):
            raise MetadataError(
                f"scenario YAML {path}.{variant}.from must be a sample name string"
            )
    if variant == "clonal":
        _raw_boolean(payload["somatic"], f"{path}.clonal.somatic")


def _formula_text(value, path):
    """Validate a raw YAML scalar Formula against Varlociraptor's grammar."""
    if not isinstance(value, _RawScalar):
        raise MetadataError(
            f"scenario YAML {path} must be a formula string, got {_yaml_kind(value)}"
        )
    return _validate_formula_string(value.text, path)


def _validate_sample(sample_name, sample):
    if not isinstance(sample, dict):
        raise MetadataError(
            f"scenario YAML sample {sample_name!r} must be a mapping, "
            f"got {_yaml_kind(sample)}"
        )
    unknown = sorted(str(key) for key in sample if key not in SAMPLE_KEYS)
    if unknown:
        raise MetadataError(
            f"scenario YAML sample {sample_name!r} has unknown field(s): "
            + ", ".join(unknown)
            + "; allowed fields: " + ", ".join(sorted(SAMPLE_KEYS))
        )
    base_path = f"samples.{sample_name}"
    if "contamination" in sample and not _is_option_null(sample["contamination"]):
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
        by = contamination["by"]
        if (not isinstance(by, _RawScalar) or not by.text
                or (by.plain and by.text in ("~", "null"))):
            raise MetadataError(
                f"scenario YAML {base_path}.contamination.by must be a sample name string"
            )
        fraction = _raw_f64(contamination["fraction"], f"{base_path}.contamination.fraction")
        if not math.isfinite(fraction) or not 0.0 <= fraction <= 1.0:
            raise MetadataError(
                f"scenario YAML {base_path}.contamination.fraction must be a finite "
                "number in [0, 1]"
            )
    if "resolution" in sample:
        _validate_resolution(sample["resolution"], f"{base_path}.resolution")
    if "universe" in sample:
        _validate_universe_value(sample["universe"], f"{base_path}.universe")
    for rate_key in ("somatic-effective-mutation-rate", "germline-mutation-rate"):
        if rate_key in sample and not _is_option_null(sample[rate_key]):
            _raw_f64(sample[rate_key], f"{base_path}.{rate_key}")
    if "ploidy" in sample and not _is_option_null(sample["ploidy"]):
        _validate_ploidy(sample["ploidy"], f"{base_path}.ploidy")
    if "inheritance" in sample and not _is_option_null(sample["inheritance"]):
        _validate_inheritance(sample["inheritance"], f"{base_path}.inheritance")
    if "sex" in sample and not _is_option_null(sample["sex"]):
        if not isinstance(sample["sex"], _RawScalar) or not _raw_is_serde_string(sample["sex"]):
            raise MetadataError(
                f"scenario YAML {base_path}.sex must be a string or null "
                "(serde_yaml rejects unquoted bool/number scalars)"
            )
    if "fragment_end_bias" in sample:
        _raw_boolean(sample["fragment_end_bias"], f"{base_path}.fragment_end_bias")


def _validate_species(species):
    if _is_option_null(species):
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
        if key in species and not _is_option_null(species[key]):
            _raw_f64(species[key], f"species.{key}")
    if "variant-fractions" in species:
        fractions = species["variant-fractions"]
        if not isinstance(fractions, dict):
            raise MetadataError(
                "scenario YAML species.variant-fractions must be a mapping"
            )
        unknown = sorted(str(k) for k in fractions if k not in VARIANT_FRACTION_KEYS)
        if unknown:
            raise MetadataError(
                "scenario YAML species.variant-fractions has unknown field(s): "
                + ", ".join(unknown)
            )
        for key, value in fractions.items():
            _raw_f64(value, f"species.variant-fractions.{key}")
    if "ploidy" in species and not _is_option_null(species["ploidy"]):
        _validate_sex_ploidy(species["ploidy"], "species.ploidy")


def validate_scenario_text(text, alias):
    """Fail closed unless a scenario passes the conservative Varlociraptor preflight.

    Uses a no-merge, duplicate-rejecting raw-scalar PyYAML BaseLoader: anchors/
    aliases, comments and multi-line flow mappings are parsed as YAML, while
    scalar lexemes retain their plain/quoted style so the preflight can apply
    serde_yaml 0.8.26 scalar rules (plain lowercase true/false only, YAML 1.2
    numbers including radix-plus Rust forms, 128-bit integers rejected for
    f64 fields, no unquoted quoted-string coercion). UTF-8 BOMs, YAML merge keys,
    duplicate keys, complex keys, unknown top-level/sample/species/contamination
    fields, malformed formulas/universes, malformed inheritance/ploidy values
    and invalid schemas are rejected before copying. Explicit null/empty is
    allowed for Option fields only (plain key:/~/null; quoted empties are
    strings). A few deliberate fail-closed restrictions remain
    (documented in README): sample/event/expression and universe/ploidy keys
    must resolve as strings, formula nesting is capped at 10 and identifiers
    have no embedded spaces/comments, inheritance payloads must be complete
    without extra fields or empty names, species must be a mapping, contamination
    fraction must be finite in [0, 1], and duplicate map keys are rejected.
    This is a conservative preflight, not a full reimplementation of
    Varlociraptor's serde_yaml 0.8/pest parsers; Varlociraptor remains the
    canonical runtime parser.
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
        data = yaml.load(text, Loader=_RawScenarioLoader)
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
            if not _key_is_serde_string(key):
                raise MetadataError(
                    "scenario YAML expressions keys must be strings; unquoted YAML "
                    f"scalar key {str(key)!r} resolved non-string"
                )
            _formula_text(value, f"expressions.{key}")

    if "events" not in data or not isinstance(data["events"], dict):
        raise MetadataError("scenario YAML is missing the top-level 'events' mapping")
    events = data["events"]
    non_string_events = [str(key) for key in events if not _key_is_serde_string(key)]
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
    non_string = [str(key) for key in samples if not _key_is_serde_string(key)]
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
