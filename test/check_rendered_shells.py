#!/usr/bin/env python3
"""Validate engine-rendered commands for bwa read groups and primer branches.

Unlike static module checks, this reads `oxo-flow debug` output (after TOML
unescaping/rendering) and asserts that the five gated bwa mem rules carry
escaped read-group tabs (never literal TABs), then executes the rendered
single/paired primer mapping shells with a bwa stub that rejects literal tabs
exactly like bwa 0.7.17 and samtools stub writing BAM.
"""

import argparse
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent

BWA_RULES = {
    "mapping_bwa::map_reads_bwa": "SRR702070",
    "primers::map_primers": "uniform",
    "primers::map_primers_paired": "uniform",
    "consensus::map_consensus_reads_pe": "SRR702070",
    "consensus::map_consensus_reads_se": "SRR702070",
}


def parse_debug(path):
    blocks = {}
    current = None
    lines = pathlib.Path(path).read_text().splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        m = re.search(r"Rule:\s+(\S+)", line)
        if m:
            current = m.group(1)
            i += 1
            continue
        prefix = "  Shell (expanded): "
        if current and line.startswith(prefix):
            shell = [line[len(prefix):]]
            i += 1
            while i < len(lines):
                nxt = lines[i]
                if (
                    nxt.strip() == ""
                    or nxt.startswith("── Rule:")
                    or re.match(r"^  (Description|Outputs|Inputs|Dependencies|Threads|Resources|Environment|Log):", nxt)
                ):
                    break
                shell.append(nxt)
                i += 1
            blocks[current] = "\n".join(shell)
            current = None
            continue
        i += 1
    return blocks


def check_rg(debug_path):
    blocks = parse_debug(debug_path)
    errors = []
    for rule, sample in BWA_RULES.items():
        shell = blocks.get(rule)
        if not shell:
            errors.append(f"{debug_path}: rule {rule} missing from debug output")
            continue
        if "\t" in shell:
            errors.append(f"{rule}: rendered shell contains a literal TAB")
            continue
        escaped = f"@RG\\tID:{sample}\\tSM:{sample}"
        if escaped not in shell:
            errors.append(
                f"{rule}: rendered shell lacks escaped read-group {escaped!r}"
            )
        if sample == "SRR702070" and f"\\tPL:ILLUMINA" not in shell:
            errors.append(f"{rule}: rendered shell lacks escaped PL field")
        for line in shell.splitlines():
            if "bwa mem" in line and "-R " in line and "@RG" in line:
                if "\t" in line:
                    errors.append(f"{rule}: bwa mem -R line contains literal TAB")
    if errors:
        raise AssertionError("\n".join(errors))
    print(f"  rendered debug: {len(BWA_RULES)} bwa mem rules have escaped RG tabs and no literal TAB")


def make_tool(directory, name, body):
    path = directory / name
    path.write_text("#!/usr/bin/env bash\n" + body)
    path.chmod(0o755)


def run_rendered_primer(debug_path, rule, expected_fixtures):
    blocks = parse_debug(debug_path)
    shell = blocks.get(rule)
    if not shell:
        raise AssertionError(f"{rule}: missing from {debug_path}")
    if "\t" in shell:
        raise AssertionError(f"{rule}: rendered primer shell contains literal TAB")
    for fixture in expected_fixtures:
        if fixture not in shell:
            raise AssertionError(f"{rule}: rendered shell does not reference {fixture}")
    with tempfile.TemporaryDirectory(prefix="rendered-primer-") as tmp_name:
        tmp = pathlib.Path(tmp_name)
        (tmp / "bin").mkdir()
        (tmp / "logs" / "bwa_mem").mkdir(parents=True)
        (tmp / "results" / "primers").mkdir(parents=True)
        (tmp / "test" / "fixtures").mkdir(parents=True)
        for rel in ("primers_fa1.fa", "primers_fa2.fa"):
            shutil.copy2(ROOT / "test" / "fixtures" / rel, tmp / "test" / "fixtures" / rel)
        make_tool(
            tmp / "bin",
            "bwa",
            """
for a in "$@"; do
  case "$a" in
    *$'\\t'*)
      echo "the read group line contained literal <tab> characters -- replace with escaped tabs: \\\\t" >&2
      exit 1
      ;;
  esac
done
printf '%s\\n' "$*" >> "$BWA_LOG"
printf 'sam\\n'
""",
        )
        make_tool(
            tmp / "bin",
            "samtools",
            """
out=""
prev=""
for a in "$@"; do
  if [ "$prev" = "-o" ]; then out="$a"; prev=""; continue; fi
  if [ "$a" = "-o" ]; then prev="-o"; fi
done
cat > /dev/null
if [ -n "$out" ]; then printf 'bamdata' > "$out"; else printf 'bamdata'; fi
""",
        )
        bwa_log = tmp / "bwa.log"
        env = dict(
            os.environ,
            PATH=f"{tmp / 'bin'}:{os.environ['PATH']}",
            BWA_LOG=str(bwa_log),
        )
        proc = subprocess.run(
            ["bash", "-c", shell],
            cwd=str(tmp),
            env=env,
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise AssertionError(
                f"{rule}: rendered shell failed rc={proc.returncode}: {proc.stderr}"
            )
        output = tmp / "results" / "primers" / "uniform_primers.bam"
        if not output.exists() or output.stat().st_size == 0:
            raise AssertionError(f"{rule}: rendered shell did not create output BAM")
        log_text = bwa_log.read_text()
        if "@RG\\tID:uniform\\tSM:uniform" not in log_text:
            raise AssertionError(f"{rule}: bwa argv lacks escaped uniform read group: {log_text!r}")
        if "-L 100" not in log_text:
            raise AssertionError(f"{rule}: bwa argv lacks -L 100")
        for fixture in expected_fixtures:
            if fixture not in log_text:
                raise AssertionError(f"{rule}: bwa argv lacks fixture {fixture}: {log_text!r}")
    print(f"  rendered {rule}: executed with fixtures {expected_fixtures}; escaped RG accepted, no literal TAB")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--default-debug", required=True)
    parser.add_argument("--primers-single-debug", required=True)
    parser.add_argument("--primers-paired-debug", required=True)
    args = parser.parse_args()
    try:
        check_rg(args.default_debug)
        run_rendered_primer(
            args.primers_single_debug,
            "primers::map_primers",
            ["test/fixtures/primers_fa1.fa"],
        )
        run_rendered_primer(
            args.primers_paired_debug,
            "primers::map_primers_paired",
            ["test/fixtures/primers_fa1.fa", "test/fixtures/primers_fa2.fa"],
        )
    except AssertionError as exc:
        print(f"rendered shell failure: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
