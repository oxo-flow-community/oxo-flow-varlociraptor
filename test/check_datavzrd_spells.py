#!/usr/bin/env python3
"""Check local datavzrd spell resolution in scripts/datavzrd.py.

The rewrite helpers need yaml/yte/pandas from the datavzrd rule environment;
when those are absent on a local host, the check skips after a message, like
check_candidate_filter.py does for vembrane. CI installs pinned pandas, yte
and PyYAML and fails on any skip line, and test/run.sh still asserts the
config key and --spells-dir wiring through oxo-flow debug/dry-run.
"""

import importlib.util
import json
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = ROOT / "resources/datavzrd/variant-calls-template.datavzrd.yaml"
VARIABLES = ROOT / "resources/datavzrd/variant-calls.variables.json"

REQUIRED = ("pandas", "yte", "yaml")

SPELLS = {
    "v1.6.0/stats/p-value": "v1.6.0/stats/p-value/spell.yaml",
    "v1.2.2/med/clin-sig": "v1.2.2/med/clin-sig/spell.yaml",
    "v1.5.0/med/alleles": "v1.5.0/med/alleles/spell.yaml",
    "v1.2.2/logic/boolean": "v1.2.2/logic/boolean/spell.yaml",
}


def load_module():
    sys.path.insert(0, str(ROOT / "scripts"))
    try:
        import datavzrd  # noqa: PLC0415
    finally:
        sys.path.pop(0)
    return datavzrd


def make_spell_tree(base):
    for rel in SPELLS.values():
        path = base / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("__use_yte__: true\n\nplot:\n  pills: {}\n", encoding="utf-8")
    return base


def check_url_rewrites(dv):
    with tempfile.TemporaryDirectory() as tmp:
        spells = make_spell_tree(Path(tmp) / "spells")
        doc = {
            "views": {
                "v": {
                    "render-table": {
                        "columns": {
                            "a": {"spell": {"url": "v1.6.0/stats/p-value",
                                            "with": {"significance_threshold": 0.05}}},
                            "b": {"spell": {"url": "v1.2.2/med/clin-sig"}},
                            "c": {"spell": {"url": "v1.5.0/med/alleles"}},
                            "d": {"spell": {"url": "v1.2.2/logic/boolean"}},
                            "e": {
                                "spell": {
                                    "url": "https://github.com/datavzrd/"
                                    "datavzrd-spells/raw/v1.2.2/med/clin-sig/"
                                    "spell.yaml"
                                }
                            },
                        }
                    }
                }
            }
        }
        before = json.loads(json.dumps(doc))
        dv.rewrite_spell_urls(doc, "")
        assert doc == before, "empty spells dir must leave urls unchanged"

        dv.rewrite_spell_urls(doc, str(spells))
        cols = doc["views"]["v"]["render-table"]["columns"]
        for name, rel in (
            ("a", SPELLS["v1.6.0/stats/p-value"]),
            ("b", SPELLS["v1.2.2/med/clin-sig"]),
            ("c", SPELLS["v1.5.0/med/alleles"]),
            ("d", SPELLS["v1.2.2/logic/boolean"]),
            ("e", SPELLS["v1.2.2/med/clin-sig"]),
        ):
            got = cols[name]["spell"]["url"]
            want = str((spells / rel).resolve())
            assert got == want, f"{name}: expected {want}, got {got}"

        missing = {"spell": {"url": "v0.0.0/nope/missing"}}
        try:
            dv.rewrite_spell_urls(missing, str(spells))
        except FileNotFoundError:
            pass
        else:
            raise AssertionError("missing local spell was not rejected")

        remote = {"spell": {"url": "https://example.org/custom/spell.yaml"}}
        try:
            dv.rewrite_spell_urls(remote, str(spells))
        except ValueError:
            pass
        else:
            raise AssertionError("unmapped remote spell url was not rejected")


def check_custom_path(dv):
    with tempfile.TemporaryDirectory() as tmp:
        spells = Path(tmp) / "spells"
        spell_dir = spells / "v9.9.9/test/custom"
        spell_dir.mkdir(parents=True)
        (spell_dir / "data.js").write_text("function(value) { return value; }\n")
        (spell_dir / "spell.yaml").write_text(
            "__use_yte__: true\n\n"
            "custom-path: data.js\n"
            "?if flag:\n"
            "  custom: \"rendered-custom\"\n",
            encoding="utf-8",
        )
        doc = {
            "spell": {
                "url": "v9.9.9/test/custom",
                "with": {"flag": True},
            }
        }
        dv.rewrite_spell_urls(doc, str(spells), temp_dir=tmp)
        url = doc["spell"]["url"]
        assert url != str((spell_dir / "spell.yaml").resolve()), (
            "custom_path spell should be materialized to a rendered copy"
        )
        rendered = dv.yaml.safe_load(Path(url).read_text(encoding="utf-8"))
        assert rendered["custom-path"] == str(
            (spell_dir / "data.js").resolve()
        ), rendered
        assert rendered["custom"] == "rendered-custom", rendered


def check_real_template(dv):
    with tempfile.TemporaryDirectory() as tmp:
        spells = make_spell_tree(Path(tmp) / "spells")
        metadata = {
            "sample_id": "SRR702070",
            "group_name": "SRR702070_group",
            "sample_alias": "tumor",
            "sample_platform": "ILLUMINA",
            "sample_purity": 1.0,
            "umi_read": "",
            "datatype": "dna",
            "calling": "variants",
        }
        rendered_vars = dv.render_variables_document(
            json.loads(VARIABLES.read_text(encoding="utf-8")), metadata
        )
        variables = dv.rebuild_variables(rendered_vars)
        # Satisfy the gene-oncoprint branch so all 7 spell blocks (including
        # the two v1.6.0/stats/p-value p-value dependency columns) render.
        color_domains = Path(tmp) / "color-domains.json"
        color_domains.write_text('{"gene": [], "variant": []}', encoding="utf-8")
        variables["input"].gene_oncoprint = ["gene-oncoprint.parquet"]
        variables["input"].color_domains = str(color_domains)
        rendered_path = Path(tmp) / "rendered.yaml"
        with TEMPLATE.open(encoding="utf-8") as template, rendered_path.open(
            "w", encoding="utf-8"
        ) as out:
            dv.process_yaml(
                template,
                outfile=out,
                variables=variables,
                require_use_yte=True,
            )
        document = dv.yaml.safe_load(rendered_path.read_text(encoding="utf-8"))
        nodes = list(dv._iter_spell_nodes(document))
        assert len(nodes) == 7, f"expected 7 spell blocks, got {len(nodes)}"
        dv.rewrite_spell_urls(document, str(spells), temp_dir=tmp)
        expected_files = {str((spells / rel).resolve()) for rel in SPELLS.values()}
        rewritten = {node["url"] for node in dv._iter_spell_nodes(document)}
        assert rewritten == expected_files, (
            f"rewritten spell urls {sorted(rewritten)} != {sorted(expected_files)}"
        )


def main():
    if any(importlib.util.find_spec(name) is None for name in REQUIRED):
        print("skip: pandas/yte/yaml not installed; spell rewrite runtime not checked")
        return 0
    dv = load_module()
    check_url_rewrites(dv)
    check_custom_path(dv)
    check_real_template(dv)
    print("datavzrd spell urls rewrite to staged local spell.yaml files")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
