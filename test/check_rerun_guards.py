"""Offline guards for --rerun idempotency in the varlociraptor port.

oxo-flow --rerun re-executes rules without deleting their declared outputs.
Tools invoked by the workflow therefore need explicit overwrite handling
(VEP --stats_file, bcftools index, multiqc, datavzrd) and pipelines must fail
closed when an upstream command fails. This checker parses every module rule
shell and the real script AST/argv (not docstrings) and asserts those guards so
future edits cannot silently regress them.
"""

import ast
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent

SHELL_RE = re.compile(
    r'(?ms)^shell\s*=\s*(?:"""(.*?)"""|\'\'\'(.*?)\'\'\'|"((?:\\.|[^"\\])*)")\s'
)


def iter_rules(root):
    for path in sorted((root / "modules").glob("*.oxoflow")):
        text = path.read_text()
        parts = re.split(r"(?m)^\[\[rules\]\]\s*$", text)
        for block in parts[1:]:
            name_match = re.search(r'(?m)^name\s*=\s*"([^"]+)"', block)
            shell_match = SHELL_RE.search(block)
            if not name_match or not shell_match:
                continue
            shell = next(g for g in shell_match.groups() if g is not None)
            yield path.name, name_match.group(1), shell


def _strip_comment_lines(shell):
    return re.sub(r"(?m)^\s*#.*$", "", shell)


def _join_continuations(shell):
    return re.sub(r"\\\s*\n", " ", shell)


def _str_const(node):
    cls = type(node).__name__
    if cls == "Constant":
        return node.value if isinstance(node.value, str) else None
    if cls == "Str":
        return node.s
    return None


def _bool_const(node):
    if node is None:
        return None
    cls = type(node).__name__
    if cls in ("Constant", "NameConstant"):
        return node.value if isinstance(node.value, bool) else None
    return None


def _subprocess_argv_has_overwrite(tree):
    """True iff a real subprocess.run argv list has --output OUT --overwrite-output."""
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        if not (
            isinstance(func, ast.Attribute)
            and func.attr == "run"
            and isinstance(func.value, ast.Name)
            and func.value.id == "subprocess"
        ):
            continue
        argv = node.args[0] if node.args else None
        if argv is None:
            for kw in node.keywords:
                if kw.arg == "args":
                    argv = kw.value
                    break
        if not isinstance(argv, ast.List):
            continue
        vals = [_str_const(elt) for elt in argv.elts]
        if "--output" not in vals or "--overwrite-output" not in vals:
            continue
        out_idx = vals.index("--output")
        ow_idx = vals.index("--overwrite-output")
        if ow_idx <= out_idx or out_idx + 1 >= len(argv.elts):
            continue
        out_val = argv.elts[out_idx + 1]
        if isinstance(out_val, ast.Attribute) and out_val.attr == "output":
            return True
    return False


def _targetpath_mkdir_idempotent(tree):
    """True iff every targetpath.mkdir(...) call uses parents+exist_ok=True."""
    found = False
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        if not (
            isinstance(func, ast.Attribute)
            and func.attr == "mkdir"
            and isinstance(func.value, ast.Name)
            and func.value.id == "targetpath"
        ):
            continue
        kwargs = {kw.arg: kw.value for kw in node.keywords if kw.arg}
        parents = _bool_const(kwargs.get("parents"))
        exist_ok = _bool_const(kwargs.get("exist_ok"))
        if node.args or parents is not True or exist_ok is not True:
            return False
        found = True
    return found


def check(root):
    errors = []
    vep_rules = []
    index_rules = []
    multiqc_rules = []
    total = 0

    for module, name, shell in iter_rules(root):
        total += 1
        rule = "%s:%s" % (module, name)
        clean = _strip_comment_lines(shell)
        flat = _join_continuations(clean)

        # Every VEP annotate invocation must overwrite safely, clean stale
        # declared outputs on their own line, and fail closed as a pipeline.
        if re.search(r"(?m)^\s*vep\s", clean):
            vep_rules.append(name)
            if not re.search(r"\bvep\b[^\n]*--force_overwrite\b", flat):
                errors.append(rule + ": vep invocation missing --force_overwrite")
            if not re.search(
                r"(?m)^\s*rm\s+-f\s+\{output\[0\]\}\s+\{output\[1\]\}\s*$", clean
            ):
                errors.append(
                    rule + ": vep rule missing exact stale output cleanup line"
                )
            if not re.search(r"(?m)^\s*[({]?\s*set\s+-euo\s+pipefail\s*$", clean):
                errors.append(
                    rule + ": vep rule missing fail-closed shell (set -euo pipefail)"
                )
            if not (
                re.search(r"\bbcftools\s+view\b[^\n]*\|\s*vep\b", flat)
                and re.search(r"\bvep\b[^\n]*\|\s*bcftools\b", flat)
            ):
                errors.append(rule + ": vep invocation is not the checked bcftools pipeline")

        # Every bcftools index call must force-overwrite an existing .csi.
        for match in re.finditer(r"(?m)^\s*bcftools\s+index\b([^\n]*)", clean):
            index_rules.append(name)
            rest = match.group(1)
            if not re.match(r"\s+(?:-f|--force)\b", rest):
                errors.append(rule + ": bcftools index missing -f/--force")

        # MultiQC must overwrite its declared report rather than suffixing it.
        if re.search(r"(?m)^\s*multiqc\s", clean):
            multiqc_rules.append(name)
            if not re.search(r"(?m)^\s*multiqc\s[^\n]*--force\b", flat):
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

    datavzrd_tree = ast.parse(
        (root / "scripts" / "datavzrd.py").read_text(), filename="datavzrd.py"
    )
    if not _subprocess_argv_has_overwrite(datavzrd_tree):
        errors.append(
            "scripts/datavzrd.py: subprocess.run argv missing --output <out> --overwrite-output"
        )

    plugins_tree = ast.parse(
        (root / "scripts" / "download_vep_plugins.py").read_text(),
        filename="download_vep_plugins.py",
    )
    if not _targetpath_mkdir_idempotent(plugins_tree):
        errors.append(
            "scripts/download_vep_plugins.py: targetpath.mkdir not parents=True, exist_ok=True"
        )

    return errors, total, vep_rules, index_rules, multiqc_rules


def main():
    root = ROOT
    args = sys.argv[1:]
    if args:
        if len(args) == 2 and args[0] == "--root":
            root = pathlib.Path(args[1]).resolve()
        else:
            print("usage: check_rerun_guards.py [--root DIR]")
            sys.exit(2)

    errors, total, vep_rules, index_rules, multiqc_rules = check(root)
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
