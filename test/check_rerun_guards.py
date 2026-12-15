"""Offline guards for --rerun idempotency in the varlociraptor port.

oxo-flow --rerun re-executes rules without deleting their declared outputs.
Tools invoked by the workflow therefore need explicit overwrite handling
(VEP --stats_file, bcftools index, multiqc, datavzrd) and pipelines must fail
closed when an upstream command fails. This checker parses every module rule
shell and asserts those guards so future edits cannot silently regress them.
"""

import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent

SHELL_RE = re.compile(
    r'(?ms)^shell\s*=\s*(?:"""(.*?)"""|\'\'\'(.*?)\'\'\'|"((?:\\.|[^"\\])*)")\s'
)


def iter_rules():
    for path in sorted((ROOT / "modules").glob("*.oxoflow")):
        text = path.read_text()
        parts = re.split(r"(?m)^\[\[rules\]\]\s*$", text)
        for block in parts[1:]:
            name_match = re.search(r'(?m)^name\s*=\s*"([^"]+)"', block)
            shell_match = SHELL_RE.search(block)
            if not name_match or not shell_match:
                continue
            shell = next(g for g in shell_match.groups() if g is not None)
            yield path.name, name_match.group(1), shell


def main():
    errors = []
    vep_rules = []
    index_rules = []
    multiqc_rules = []
    total = 0

    for module, name, shell in iter_rules():
        total += 1
        rule = "%s:%s" % (module, name)

        # Every VEP annotate invocation must overwrite safely, clean stale
        # declared outputs, and fail closed when VEP or bcftools fails.
        if re.search(r"(?m)^\s*vep\s", shell):
            vep_rules.append(name)
            if "--force_overwrite" not in shell:
                errors.append(rule + ": vep invocation missing --force_overwrite")
            if "rm -f" not in shell or "{output[0]}" not in shell or "{output[1]}" not in shell:
                errors.append(rule + ": vep rule missing stale output cleanup")
            if "set -euo pipefail" not in shell and "set -eo pipefail" not in shell:
                errors.append(rule + ": vep rule missing fail-closed shell (set -euo pipefail)")
            if "|" not in shell:
                errors.append(rule + ": vep rule unexpectedly has no pipeline")

        # Every bcftools index call must force-overwrite an existing .csi.
        for match in re.finditer(r"(?m)^\s*bcftools index([^\n]*)", shell):
            index_rules.append(name)
            rest = match.group(1)
            if not re.match(r"\s+(?:-f|--force)\b", rest):
                errors.append(rule + ": bcftools index missing -f/--force")

        # MultiQC must overwrite its declared report rather than suffixing it.
        if re.search(r"(?m)^\s*multiqc\s", shell):
            multiqc_rules.append(name)
            if not re.search(r"(?m)^\s*multiqc\s[^\n]*--force\b", shell):
                errors.append(rule + ": multiqc missing --force")

    expected_vep = {
        "annotate_variants",
        "annotate_candidate_variants_freebayes",
        "annotate_candidate_variants_delly",
    }
    if set(vep_rules) != expected_vep:
        errors.append(
            "expected VEP rules %s, found %s"
            % (sorted(expected_vep), sorted(vep_rules))
        )
    if not index_rules:
        errors.append("no bcftools index invocations found")
    if len(multiqc_rules) != 1:
        errors.append("expected one multiqc rule, found %s" % multiqc_rules)

    datavzrd = (ROOT / "scripts" / "datavzrd.py").read_text()
    if "--overwrite-output" not in datavzrd:
        errors.append("scripts/datavzrd.py: missing --overwrite-output")

    plugins = (ROOT / "scripts" / "download_vep_plugins.py").read_text()
    if "mkdir(parents=True, exist_ok=True)" not in plugins:
        errors.append(
            "scripts/download_vep_plugins.py: directory extraction not idempotent"
        )

    if errors:
        for err in errors:
            print("rerun guard failure: " + err)
        sys.exit(1)
    print(
        "  %d rules checked: %d VEP fail-closed/overwrite rules, %d bcftools index -f calls, "
        "multiqc --force, datavzrd --overwrite-output, idempotent VEP plugin extraction"
        % (total, len(vep_rules), len(index_rules))
    )


if __name__ == "__main__":
    main()
