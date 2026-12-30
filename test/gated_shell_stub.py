#!/usr/bin/env python3
"""Deterministic multi-tool stub for test/test_gated_shells.py.

The test copies this file into a temporary bin directory under the tool names
the hardened rule shells invoke (bcftools, samtools, bwa, vembrane, fgbio,
rust-script, somalier, python, varlociraptor, fastqc, multiqc, arriba, STAR,
rbt, gatk, annotate_exon_numbers.sh, convert_fusions_to_vcf.sh, bamToBed,
vcf2maf.pl).

Behaviour is controlled by environment variables understood by every tool:

  STUB_FAIL=1          print an error and exit 7
  STUB_EMPTY=1         exit 0 but produce empty/missing outputs (fake-green probe)
  STUB_MALFORMED=1     emit malformed non-header content where applicable
  STUB_PARTIAL=1       exit 0 after writing only a subset of required outputs
  STUB_PARTIAL_FAIL=1  write a partial bwa index and exit 7
  STUB_HELP_FAIL=1     make `arriba -h` exit 7 before version parsing
  STUB_BAD_VERSION=1   make `arriba -h` print a non-numeric Version line
  STUB_NO_BAI=1        GATK ApplyBQSR writes the BAM but no .bai
  STUB_EMPTY_BAI=1     GATK ApplyBQSR writes the BAM and an empty .bai
  STUB_ARGV_LOG=...    append "<tool> <argv...>" lines for flag assertions

Outputs are derived deterministically from tiny text fixtures so tests can
assert numeric/content values (row counts, positions, depths, flags) rather
than merely exit status.
"""
import os
import re
import sys


def env_flag(name):
    return os.environ.get(name) == "1"


FAIL = env_flag("STUB_FAIL")
EMPTY = env_flag("STUB_EMPTY")
MALFORMED = env_flag("STUB_MALFORMED")
PARTIAL = env_flag("STUB_PARTIAL")
PARTIAL_FAIL = env_flag("STUB_PARTIAL_FAIL")
HELP_FAIL = env_flag("STUB_HELP_FAIL")
BAD_VERSION = env_flag("STUB_BAD_VERSION")
NO_BAI = env_flag("STUB_NO_BAI")
EMPTY_BAI = env_flag("STUB_EMPTY_BAI")
ARGV_LOG = os.environ.get("STUB_ARGV_LOG")
TOOL = os.path.basename(sys.argv[0])
ARGS = sys.argv[1:]


def log_argv():
    if ARGV_LOG:
        with open(ARGV_LOG, "a", encoding="utf-8") as fh:
            fh.write(TOOL + " " + " ".join(ARGS) + "\n")


def die(msg, code=2):
    sys.stderr.write(f"stub {TOOL}: {msg}\n")
    sys.exit(code)


def read_text(path):
    with open(path, encoding="utf-8") as fh:
        return fh.read()


def write_text(path, text):
    parent = os.path.dirname(path)
    if parent:
        os.makedirs(parent, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)


def token(path, key, default=None):
    try:
        text = read_text(path)
    except OSError:
        return default
    m = re.search(re.escape(key) + r"=([^\s]+)", text)
    return m.group(1) if m else default


def data_lines(path):
    try:
        lines = read_text(path).splitlines()
    except OSError:
        return []
    return [ln for ln in lines if ln.strip() and not ln.startswith("#") and not ln.startswith("@")]


def first_pos(path):
    rows = data_lines(path)
    if not rows:
        return "0"
    cols = rows[0].split("\t")
    if len(cols) >= 2:
        return cols[1]
    parts = cols[0].split()
    return parts[1] if len(parts) >= 2 else "0"


def parse_option(args, *names):
    for i, a in enumerate(args):
        if a in names and i + 1 < len(args):
            return args[i + 1]
        for n in names:
            if a.startswith(n + "="):
                return a.split("=", 1)[1]
    return None


def has_flag(args, name):
    return name in args


def option_values(args, name, count=1):
    values = []
    for i, a in enumerate(args):
        if a == name:
            values.extend(args[i + 1:i + 1 + count])
    return values


def positional(args, options_with_value=(), options_with_two=()):
    out = []
    i = 0
    while i < len(args):
        a = args[i]
        if a in options_with_two:
            i += 3
            continue
        if a in options_with_value:
            i += 2
            continue
        if a.startswith("-"):
            i += 1
            continue
        out.append(a)
        i += 1
    return out


# ---------------------------------------------------------------------------
# bcftools
# ---------------------------------------------------------------------------
def bcftools(args):
    if not args:
        die("missing subcommand")
    sub = args[0]
    rest = args[1:]
    if sub == "index":
        out = parse_option(rest, "-o", "--output")
        pos = positional(rest, options_with_value=("-o", "--output", "-O"), options_with_two=("--threads",))
        inp = pos[-1] if pos else None
        target = out or ((inp + ".csi") if inp else None)
        if not target or not inp:
            die("index missing input/output")
        if EMPTY:
            write_text(target, "")
            return 0
        if MALFORMED:
            write_text(target, "BROKEN-CSI\n")
            return 0
        rows = data_lines(inp)
        write_text(target, f"CSI\trows={len(rows)}\tfirst_pos={first_pos(inp)}\n")
        return 0

    if sub == "view":
        out = parse_option(rest, "-o", "--output")
        sample_pat = parse_option(rest, "--samples", "-s")
        pos = positional(rest, options_with_value=("-o", "--output", "-O", "--output-type", "--samples", "-s", "-i", "-e"))
        inp = pos[0] if pos else None
        if inp and not os.path.exists(inp):
            die(f"view input missing: {inp}", 3)
        text = read_text(inp) if inp else sys.stdin.read()
        if EMPTY:
            content = ""
        elif MALFORMED:
            content = "NOT-A-VCF\n"
        else:
            content = text
            if sample_pat:
                lines = content.splitlines()
                kept = None
                out_lines = []
                for ln in lines:
                    if ln.startswith("#CHROM"):
                        cols = ln.split("\t")
                        fixed, samples = cols[:9], cols[9:]
                        if sample_pat.startswith("^"):
                            pat = sample_pat[1:]
                            keep_idx = [i for i, s in enumerate(samples) if s != pat]
                        else:
                            keep_idx = [i for i, s in enumerate(samples) if s == sample_pat]
                            if not keep_idx:
                                keep_idx = list(range(len(samples)))
                        kept = keep_idx
                        out_lines.append("\t".join(fixed + [samples[i] for i in kept]))
                    elif ln.startswith("#") or not ln.strip():
                        out_lines.append(ln)
                    elif kept is not None:
                        cols = ln.split("\t")
                        fixed, vals = cols[:9], cols[9:]
                        out_lines.append("\t".join(fixed + [vals[i] for i in kept if i < len(vals)]))
                    else:
                        out_lines.append(ln)
                content = "\n".join(out_lines) + ("\n" if out_lines else "")
        if out:
            write_text(out, content)
        else:
            sys.stdout.write(content)
        return 0

    if sub == "concat":
        out = parse_option(rest, "--output", "-o")
        inputs = positional(rest, options_with_value=("--output", "-o", "--output-type", "-O", "-d"))
        if not inputs:
            die("concat missing inputs")
        for p in inputs:
            if not os.path.exists(p):
                die(f"concat input missing: {p}", 3)
        if EMPTY:
            content = ""
        elif MALFORMED:
            content = "NOT-A-VCF\n"
        else:
            header = []
            rows = []
            for p in inputs:
                for ln in read_text(p).splitlines():
                    if ln.startswith("#"):
                        if ln not in header:
                            header.append(ln)
                    elif ln.strip():
                        rows.append(ln)
            content = "\n".join(header + rows) + ("\n" if (header or rows) else "")
        if out:
            write_text(out, content)
        else:
            sys.stdout.write(content)
        return 0

    if sub == "merge":
        out = parse_option(rest, "-o", "--output")
        inputs = positional(rest, options_with_value=("-o", "--output", "-O", "--output-type", "-m"))
        if EMPTY:
            content = ""
        elif MALFORMED:
            content = "NOT-A-VCF\n"
        else:
            header = []
            rows = []
            for p in inputs:
                for ln in read_text(p).splitlines():
                    if ln.startswith("#"):
                        if ln not in header:
                            header.append(ln)
                    elif ln.strip():
                        rows.append(ln)
            content = "\n".join(header + rows) + ("\n" if (header or rows) else "")
        if out:
            write_text(out, content)
        else:
            sys.stdout.write(content)
        return 0

    if sub in ("annotate", "reheader"):
        if EMPTY:
            return 0
        if MALFORMED:
            sys.stdout.write("NOT-A-VCF\n")
            return 0
        sys.stdout.write(sys.stdin.read())
        return 0

    if sub == "sort":
        out = parse_option(rest, "--output", "-o")
        pos = positional(rest, options_with_value=("--output", "-o", "--output-type", "-O", "--max-mem", "-m", "--temp-dir"))
        inp = pos[0] if pos else None
        if not inp:
            die("sort missing input")
        if EMPTY:
            content = ""
        elif MALFORMED:
            content = "NOT-A-VCF\n"
        else:
            content = read_text(inp)
        if out:
            write_text(out, content)
        else:
            sys.stdout.write(content)
        return 0

    die(f"unsupported subcommand {sub}")


# ---------------------------------------------------------------------------
# samtools
# ---------------------------------------------------------------------------
def samtools(args):
    if not args:
        die("missing subcommand")
    sub = args[0]
    rest = args[1:]
    if sub == "index":
        pos = positional(rest, options_with_value=("-o", "-@"))
        if len(pos) < 2:
            die("index needs input and output")
        inp, out = pos[0], pos[-1]
        if EMPTY:
            write_text(out, "")
            return 0
        if MALFORMED:
            write_text(out, "BROKEN\n")
            return 0
        write_text(out, f"BAI\tinput={os.path.basename(inp)}\trows={len(data_lines(inp))}\n")
        return 0

    if sub == "idxstats":
        pos = positional(rest, options_with_value=("-o", "-@"))
        inp = pos[0] if pos else None
        if not inp:
            die("idxstats missing input")
        if EMPTY:
            return 0
        if MALFORMED:
            sys.stdout.write("BROKEN\n")
            return 0
        depth = token(inp, "idxstats_depth", "0")
        sys.stdout.write(f"chr1\t1000\t{depth}\t3\n*\t0\t0\t0\n")
        return 0

    if sub == "stats":
        pos = positional(rest, options_with_value=("-o", "-@"))
        inp = pos[0] if pos else None
        if not inp:
            die("stats missing input")
        if EMPTY:
            return 0
        if MALFORMED:
            sys.stdout.write("BROKEN\n")
            return 0
        reads = token(inp, "stats_reads", "0")
        sys.stdout.write(f"SN\traw total sequences:\t{reads}\n")
        return 0

    if sub == "merge":
        out = parse_option(rest, "-o", "--output")
        inputs = positional(rest, options_with_value=("-o", "--output", "--threads", "-@"))
        if not out:
            die("merge needs -o")
        if EMPTY:
            write_text(out, "")
            return 0
        if MALFORMED:
            write_text(out, "BROKEN\n")
            return 0
        total_rows = sum(len(data_lines(p)) for p in inputs)
        write_text(out, f"BAM\tmerged_inputs={len(inputs)}\trows={total_rows}\n")
        return 0

    if sub == "sort":
        out = parse_option(rest, "-o")
        tmp = parse_option(rest, "-T")
        pos = positional(rest, options_with_value=("-o", "-T", "-m", "-@", "--threads", "--output-fmt"))
        inp = pos[0] if pos else None
        if EMPTY:
            content = ""
        elif MALFORMED:
            content = "BROKEN\n"
        elif inp:
            raw = read_text(inp)
            rows = len(data_lines(inp))
            content = f"#SORT prefix={tmp or ''} rows={rows}\n" + raw
        else:
            raw = sys.stdin.read()
            rows = len([l for l in raw.splitlines() if l.strip() and not l.startswith("@")])
            content = f"#SORT prefix={tmp or ''} rows={rows}\n" + raw
        if out:
            write_text(out, content)
        else:
            sys.stdout.write(content)
        return 0

    if sub == "view":
        filt = parse_option(rest, "-F")
        pos = positional(rest, options_with_value=("-F", "-f", "-o", "-@", "--threads"))
        inp = pos[0] if pos else None
        text = read_text(inp) if inp else sys.stdin.read()
        if EMPTY:
            content = ""
        elif MALFORMED:
            content = "BROKEN\n"
        else:
            content = f"BAM\trows={len([l for l in text.splitlines() if l.strip() and not l.startswith('@')])}\tfilter={filt or 'none'}\n"
        out = parse_option(rest, "-o")
        if out:
            write_text(out, content)
        else:
            sys.stdout.write(content)
        return 0

    die(f"unsupported subcommand {sub}")


# ---------------------------------------------------------------------------
# bwa
# ---------------------------------------------------------------------------
def bwa(args):
    if not args:
        die("missing subcommand")
    sub = args[0]
    rest = args[1:]
    if sub == "index":
        prefix = parse_option(rest, "-p")
        pos = positional(rest, options_with_value=("-p", "-a", "-b", "-o"))
        inp = pos[-1] if pos else None
        if not prefix or not inp:
            die("index needs -p prefix and input")
        raw = read_text(inp)
        if MALFORMED or not raw.lstrip().startswith(">"):
            die("malformed fasta input", 3)
        bases = 0
        for ln in raw.splitlines():
            if ln.startswith(">"):
                continue
            bases += len(re.sub(r"\s+", "", ln))
        if PARTIAL_FAIL:
            write_text(prefix + ".amb", f"length={bases}\n")
            die("injected partial bwa index failure", 7)
        for ext in (".amb", ".ann", ".bwt", ".pac", ".sa"):
            write_text(prefix + ext, "" if EMPTY else f"length={bases}\n")
        return 0

    if sub == "mem":
        pos = positional(rest, options_with_value=("-t", "-R", "-L", "-T", "-k", "-C"))
        if EMPTY:
            return 0
        if MALFORMED:
            sys.stdout.write("BROKEN\n")
            return 0
        rg = parse_option(rest, "-R") or ""
        sys.stdout.write(
            "@HD\tVN:1.6\n"
            f"@RG\t{rg}\n"
            "r1\t0\tchr1\t42\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n"
            "r2\t0\tchr1\t77\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n"
        )
        return 0

    die(f"unsupported subcommand {sub}")


# ---------------------------------------------------------------------------
# vembrane
# ---------------------------------------------------------------------------
def vembrane(args):
    if not args or args[0] != "table":
        die("expected vembrane table")
    header = None
    exprs = None
    out = None
    inp = None
    i = 1
    while i < len(args):
        a = args[i]
        if a == "--header":
            header = args[i + 1] if i + 1 < len(args) else None
            exprs = args[i + 2] if i + 2 < len(args) else None
            i += 3
            continue
        if a in ("--output", "-o"):
            out = args[i + 1] if i + 1 < len(args) else None
            i += 2
            continue
        if a == "--output-fmt":
            i += 2
            continue
        if a == "--wide":
            i += 1
            continue
        if not a.startswith("-"):
            inp = a
        i += 1
    if not inp or not out:
        die("table needs input and --output")
    if EMPTY:
        write_text(out, "")
        return 0
    if MALFORMED:
        write_text(out, "NOTPARQUET\n")
        return 0
    rows = data_lines(inp)
    cols = len(header.split(",")) if header else 0
    n_exprs = len(exprs.split(",")) if exprs else 0
    write_text(
        out,
        "PAR1\n"
        f"cols={cols}\n"
        f"exprs={n_exprs}\n"
        f"rows={len(rows)}\n"
        f"first_pos={first_pos(inp)}\n"
        "PAR1\n",
    )
    return 0


# ---------------------------------------------------------------------------
# fgbio
# ---------------------------------------------------------------------------
def fgbio(args):
    if not args:
        die("missing subcommand")
    sub = args[0]
    rest = args[1:]
    if sub == "AssignPrimers":
        inp = parse_option(rest, "-i")
        primers = parse_option(rest, "-p")
        metric = parse_option(rest, "-m")
        out = parse_option(rest, "-o")
        if not all([inp, primers, metric, out]):
            die("AssignPrimers missing path option")
        reads = len(data_lines(inp))
        prows = len(data_lines(primers))
        if EMPTY:
            write_text(out, "")
            write_text(metric, "")
            return 0
        if MALFORMED:
            write_text(out, "BROKEN\n")
            write_text(metric, "BROKEN\n")
            return 0
        write_text(out, f"ASSIGNED\treads={reads}\tprimers={prows}\n")
        write_text(metric, f"METRIC\tprimers={prows}\treads={reads}\n")
        return 0
    if sub == "TrimPrimers":
        inp = parse_option(rest, "-i")
        primers = parse_option(rest, "-p")
        out = parse_option(rest, "-o")
        if not all([inp, primers, out]):
            die("TrimPrimers missing path option")
        reads = len(data_lines(inp))
        first = 1 if has_flag(rest, "--first-of-pair") else 0
        if EMPTY:
            write_text(out, "")
            return 0
        if MALFORMED:
            write_text(out, "BROKEN\n")
            return 0
        write_text(out, f"TRIMMED\treads={reads}\tfirst_of_pair={first}\n")
        return 0
    die(f"unsupported subcommand {sub}")


# ---------------------------------------------------------------------------
# rust-script
# ---------------------------------------------------------------------------
def rust_script(args):
    if len(args) < 5:
        die("rust-script needs script, input, --primers, --primerless")
    script = args[0]
    inp = args[1]
    primers = parse_option(args[2:], "--primers")
    primerless = parse_option(args[2:], "--primerless")
    if not primers or not primerless:
        die("rust-script missing --primers/--primerless")
    lines = data_lines(inp)
    n_primers = sum(1 for ln in lines if "ra:" in ln or "ma:" in ln)
    n_primerless = len(lines) - n_primers
    if EMPTY:
        write_text(primers, "")
        write_text(primerless, "")
        return 0
    if MALFORMED:
        write_text(primers, "BROKEN\n")
        write_text(primerless, "BROKEN\n")
        return 0
    write_text(primers, f"PRIMERS\tcount={n_primers}\tscript={os.path.basename(script)}\n")
    write_text(primerless, f"PRIMERLESS\tcount={n_primerless}\n")
    return 0


# ---------------------------------------------------------------------------
# somalier
# ---------------------------------------------------------------------------
def somalier(args):
    if not args:
        die("missing subcommand")
    sub = args[0]
    rest = args[1:]
    if sub == "find-sites":
        out = parse_option(rest, "--output-vcf", "-o")
        pos = positional(rest, options_with_value=("--output-vcf", "-o", "--min-AF", "--min-AN", "--AF-field", "--AN-field"))
        inp = pos[0] if pos else None
        if not out or not inp:
            die("find-sites missing path")
        if EMPTY:
            write_text(out, "")
            return 0
        if MALFORMED:
            write_text(out, "BROKEN\n")
            return 0
        count = token(inp, "site_count", "0")
        write_text(out, f"##fileformat=VCFv4.2\n##site_count={count}\n#CHROM\tPOS\tID\tREF\tALT\nchr1\t42\t.\tA\tT\n")
        return 0
    if sub == "extract":
        outdir = parse_option(rest, "-d")
        sites = parse_option(rest, "--sites")
        fasta = parse_option(rest, "-f")
        pos = positional(rest, options_with_value=("-d", "--sites", "-f"))
        inp = pos[0] if pos else None
        if not all([outdir, sites, fasta, inp]):
            die("extract missing path")
        if not os.path.isdir(outdir):
            die(f"extract output dir does not exist: {outdir}", 5)
        sample = os.path.basename(inp)
        if sample.endswith(".bam"):
            sample = sample[:-4]
        target = os.path.join(outdir, sample + ".somalier")
        if EMPTY:
            write_text(target, "")
            return 0
        if MALFORMED:
            write_text(target, "BROKEN\n")
            return 0
        depth = token(inp, "extract_depth", "0")
        write_text(target, f"SOMALIER\tsample={sample}\tdepth={depth}\n")
        return 0
    if sub == "relate":
        prefix = parse_option(rest, "-o")
        groups = parse_option(rest, "--groups")
        sites = parse_option(rest, "--sites")
        pos = positional(rest, options_with_value=("-o", "--groups", "--sites"))
        inp = pos[0] if pos else None
        if not all([prefix, groups, sites, inp]):
            die("relate missing path")
        parent = os.path.dirname(prefix)
        if parent and not os.path.isdir(parent):
            die(f"relate prefix dir does not exist: {parent}", 6)
        if EMPTY:
            for suffix in (".samples.tsv", ".pairs.tsv", ".html"):
                write_text(prefix + suffix, "")
            return 0
        if MALFORMED:
            for suffix in (".samples.tsv", ".pairs.tsv", ".html"):
                write_text(prefix + suffix, "BROKEN\n")
            return 0
        rel = token(inp, "relatedness", "0")
        write_text(prefix + ".samples.tsv", f"SAMPLES\tcount={len(data_lines(groups))}\n")
        write_text(prefix + ".pairs.tsv", f"PAIRS\trelatedness={rel}\n")
        write_text(prefix + ".html", f"<html>relatedness={rel}</html>\n")
        return 0
    die(f"unsupported subcommand {sub}")


# ---------------------------------------------------------------------------
# python helper scripts (the shell's `python scripts/...`)
# ---------------------------------------------------------------------------
def stub_python(args):
    if not args:
        die("python stub needs script argument")
    script = os.path.basename(args[0])
    rest = args[1:]
    if script == "somalier_groups.py":
        out = parse_option(rest, "--output")
        log = parse_option(rest, "--log")
        if not out or not log:
            die("somalier_groups missing paths")
        if not all(os.environ.get(k) for k in ("OXO_SAMPLE_ID", "OXO_GROUP_NAME", "OXO_SAMPLE_ALIAS")):
            die("somalier_groups missing OXO metadata env", 8)
        if EMPTY:
            write_text(out, "")
            write_text(log, "")
            return 0
        if MALFORMED:
            write_text(out, "BROKEN\n")
            write_text(log, "BROKEN\n")
            return 0
        write_text(
            out,
            f"GROUP\t{os.environ['OXO_GROUP_NAME']}\tSAMPLE\t{os.environ['OXO_SAMPLE_ID']}\t"
            f"ALIAS\t{os.environ['OXO_SAMPLE_ALIAS']}\n",
        )
        write_text(log, "somalier_groups ok\n")
        return 0
    if script == "plot_putative_sample_swaps.py":
        pairs = parse_option(rest, "--pairs")
        graph = parse_option(rest, "--graph")
        heat = parse_option(rest, "--heatmap")
        log = parse_option(rest, "--log")
        if not all([pairs, graph, heat, log]):
            die("plot_putative missing paths")
        if not all(os.environ.get(k) for k in ("OXO_SAMPLE_ID", "OXO_GROUP_NAME", "OXO_SAMPLE_ALIAS")):
            die("plot_putative missing OXO metadata env", 8)
        rel = token(pairs, "relatedness", "0")
        if EMPTY:
            write_text(graph, "")
            write_text(heat, "")
            write_text(log, "")
            return 0
        if MALFORMED:
            write_text(graph, "BROKEN\n")
            write_text(heat, "BROKEN\n")
            write_text(log, "BROKEN\n")
            return 0
        write_text(graph, f"<html>graph relatedness={rel}</html>\n")
        write_text(heat, f"<html>heatmap relatedness={rel}</html>\n")
        write_text(log, f"plot ok relatedness={rel}\n")
        return 0
    if script == "build_primer_regions.py":
        out = parse_option(rest, "--output")
        log = parse_option(rest, "--log")
        pos = positional(rest, options_with_value=("--output", "--log"))
        inp = pos[0] if pos else None
        if not all([inp, out, log]):
            die("build_primer_regions missing paths")
        rows = len(data_lines(inp))
        if EMPTY:
            write_text(out, "")
            write_text(log, "")
            return 0
        if MALFORMED:
            write_text(out, "BROKEN\n")
            write_text(log, "BROKEN\n")
            return 0
        write_text(out, f"primer\tstart\tend\n{rows} rows\n")
        write_text(log, f"build_primer_regions rows={rows}\n")
        return 0
    die(f"unsupported python script {script}")


# ---------------------------------------------------------------------------
# varlociraptor
# ---------------------------------------------------------------------------
def varlociraptor(args):
    if not args:
        die("missing subcommand")
    if args[0] == "estimate" and len(args) > 1 and args[1] == "alignment-properties":
        rest = args[2:]
        pos = positional(rest, options_with_value=("--bams",))
        bam = parse_option(rest, "--bams")
        if not bam:
            die("estimate missing --bams")
        if EMPTY:
            return 0
        if MALFORMED:
            sys.stdout.write("BROKEN\n")
            return 0
        depth = token(bam, "mean_depth", "0")
        sys.stdout.write(f'{{"mean_depth": {depth}, "sample": "SRR702070"}}\n')
        return 0

    if args[0] == "preprocess" and len(args) > 1 and args[1] == "variants":
        rest = args[2:]
        candidates = parse_option(rest, "--candidates")
        out = parse_option(rest, "--output", "-o")
        bam = parse_option(rest, "--bam")
        maxd = parse_option(rest, "--max-depth", "-d") or "0"
        props = option_values(rest, "--propagate-info-fields", 3) if has_flag(rest, "--propagate-info-fields") else []
        atomic = 1 if has_flag(rest, "--atomic-candidate-variants") else 0
        if not candidates or not out or not bam:
            die("preprocess missing --candidates/--output/--bam")
        rows = data_lines(candidates)
        if not rows and not EMPTY:
            die("malformed candidate BCF (no variant records)", 4)
        if EMPTY:
            write_text(out, "")
            return 0
        if MALFORMED:
            write_text(out, "BROKEN\n")
            return 0
        write_text(
            out,
            f"BCF\trows={len(rows)}\tpos={first_pos(candidates)}\tmax_depth={maxd}\t"
            f"atomic={atomic}\tpropagate={','.join(props)}\n",
        )
        return 0

    if args[0] == "call" and len(args) > 1 and args[1] == "variants":
        rest = args[2:]
        if has_flag(rest, "--testcase-prefix"):
            prefix = parse_option(rest, "--testcase-prefix")
            locus = parse_option(rest, "--testcase-locus")
            obs = parse_option(rest, "--obs")
            if not prefix or not locus or not obs:
                die("testcase missing prefix/locus/obs")
            if EMPTY:
                return 0
            if MALFORMED:
                write_text(os.path.join(prefix, "testcase.yaml"), "BROKEN\n")
                return 0
            alias = obs.split("=", 1)[0]
            write_text(os.path.join(prefix, "testcase.yaml"), f"TESTCASE\tlocus={locus}\tobs={obs}\n")
            if PARTIAL:
                return 0
            write_text(
                os.path.join(prefix, "candidates.vcf"),
                "##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                "chr1\t42\t.\tA\tT\t99\tPASS\t.\n",
            )
            write_text(os.path.join(prefix, "ref.fa"), ">chr1\nACGTACGTACGT\n")
            write_text(os.path.join(prefix, "scenario.yaml"), "event: test\n")
            write_text(os.path.join(prefix, alias + ".bam"), "BAM\ttestcase=1\n")
            return 0
        obs = parse_option(rest, "--obs")
        props = option_values(rest, "--propagate-info-fields", 3) if has_flag(rest, "--propagate-info-fields") else []
        if not obs:
            die("call missing --obs")
        if EMPTY:
            return 0
        if MALFORMED:
            sys.stdout.write("BROKEN\n")
            return 0
        sys.stdout.write(f"CALL\tobs={obs}\tpropagate={','.join(props)}\n")
        return 0

    if args[0] == "filter-calls":
        if EMPTY:
            return 0
        if MALFORMED:
            sys.stdout.write("BROKEN\n")
            return 0
        sys.stdout.write(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumor\tother\n"
            "chr1\t42\t.\tA\tT\t99\tPASS\tAC=3\tGT\t0/1\t0/0\n"
            "chr1\t77\t.\tC\tG\t50\tPASS\tAC=5\tGT\t0/1\t0/1\n"
        )
        return 0

    die(f"unsupported varlociraptor invocation {args[:2]}")


# ---------------------------------------------------------------------------
# fastqc / multiqc / arriba / STAR / vcf2maf / tiny helpers
# ---------------------------------------------------------------------------
def fastqc(args):
    outdir = parse_option(args, "--outdir", "-o")
    pos = positional(args, options_with_value=("--outdir", "-o", "--threads", "-t", "--memory"))
    inp = pos[0] if pos else None
    if not outdir or not inp:
        die("fastqc missing --outdir/input")
    if not os.path.isdir(outdir):
        die(f"fastqc outdir missing: {outdir}", 5)
    base = os.path.basename(inp)
    for suffix in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
        if base.endswith(suffix):
            base = base[:-len(suffix)]
            break
    html = os.path.join(outdir, base + "_fastqc.html")
    zpath = os.path.join(outdir, base + "_fastqc.zip")
    reads = token(inp, "reads", "0")
    if EMPTY:
        write_text(html, "")
        write_text(zpath, "")
        return 0
    if MALFORMED:
        write_text(html, "BROKEN\n")
        write_text(zpath, "BROKEN\n")
        return 0
    write_text(html, f"<html>FASTQC\tbase={base}\treads={reads}</html>\n")
    write_text(zpath, f"ZIP\tbase={base}\treads={reads}\n")
    return 0


def multiqc(args):
    outdir = parse_option(args, "--outdir", "-o")
    filename = parse_option(args, "--filename", "-n") or "multiqc"
    pos = positional(args, options_with_value=("--outdir", "-o", "--filename", "-n", "--exclude"))
    if not outdir:
        die("multiqc missing --outdir")
    if not os.path.isdir(outdir):
        die(f"multiqc outdir missing: {outdir}", 5)
    out = os.path.join(outdir, filename + ".html")
    if not out.endswith(".html"):
        out += ".html"
    if EMPTY:
        write_text(out, "")
        return 0
    if MALFORMED:
        write_text(out, "BROKEN\n")
        return 0
    write_text(out, f"<html>MULTIQC\tinputs={len(pos)}\tfilename={filename}</html>\n")
    return 0


def arriba(args):
    if "-h" in args or "--help" in args or has_flag(args, "--version"):
        if HELP_FAIL:
            die("injected arriba help failure", 7)
        if BAD_VERSION:
            sys.stdout.write("Arriba gene fusion detector\nUsage: arriba [options]\nVersion: detector\n")
            return 0
        sys.stdout.write("Arriba gene fusion detector\nUsage: arriba [options]\nVersion: 7.3.0\n")
        return 0
    out = parse_option(args, "-o")
    discarded = parse_option(args, "-O")
    if not out or not discarded:
        die("arriba missing -o/-O")
    if EMPTY:
        write_text(out, "")
        write_text(discarded, "")
        return 0
    if MALFORMED:
        write_text(out, "BROKEN\n")
        write_text(discarded, "BROKEN\n")
        return 0
    write_text(out, "fusion_id\tgene1\tgene2\nF1\tA\tB\nF2\tC\tD\n")
    write_text(discarded, "fusion_id\treason\nD1\tlow_entropy\n")
    return 0


def star(args):
    if "--runMode" in args and "genomeGenerate" in args:
        genome_dir = parse_option(args, "--genomeDir")
        tmpdir = parse_option(args, "--outTmpDir")
        if not genome_dir or not tmpdir:
            die("STAR genomeGenerate missing dirs")
        if EMPTY:
            return 0
        if MALFORMED:
            die("STAR malformed input", 3)
        write_text(os.path.join(genome_dir, "Genome"), "GENOME\tbases=12\n")
        if PARTIAL:
            return 0
        write_text(os.path.join(genome_dir, "SA"), "SA\tbases=12\n")
        write_text(os.path.join(genome_dir, "SAindex"), "SAindex\tbases=12\n")
        write_text(os.path.join(genome_dir, "genomeParameters.txt"), "versionGenome 2.7.11b\n")
        return 0
    prefix = parse_option(args, "--outFileNamePrefix")
    tmpdir = parse_option(args, "--outTmpDir")
    if not prefix or not tmpdir:
        die("STAR align missing prefix/tmpdir")
    if EMPTY:
        return 0
    if MALFORMED:
        sys.stdout.write("BROKEN\n")
        return 0
    sys.stdout.write("STAR_ALIGN\treads=2\n")
    write_text(os.path.join(prefix, "ReadsPerGene.out.tab"), "GENE\tcount=3\n")
    return 0


def vcf2maf(args):
    out = parse_option(args, "--output-maf")
    inp = parse_option(args, "--input-vcf")
    if not out or not inp:
        die("vcf2maf missing paths")
    if EMPTY:
        write_text(out, "")
        return 0
    if MALFORMED:
        write_text(out, "BROKEN\n")
        return 0
    write_text(out, "Hugo_Symbol\nMSH6\n")
    sys.stderr.write("WARNING: No genotype column for NORMAL in VCF!\n")
    return 0


def annotate_exon_numbers(args):
    if len(args) < 3:
        die("annotate_exon_numbers needs input gtf output")
    inp, gtf, out = args[0], args[1], args[2]
    if not os.path.exists(inp) or not os.path.exists(gtf):
        die("annotate input missing", 3)
    raw = read_text(inp)
    if MALFORMED or not raw.splitlines() or not raw.splitlines()[0].startswith("fusion_id"):
        die("malformed fusion table", 4)
    fusions = [r for r in data_lines(inp) if not r.startswith("fusion_id")]
    exons = sum(1 for ln in read_text(gtf).splitlines() if "\texon\t" in ln)
    if EMPTY:
        write_text(out, "")
        return 0
    lines = ["fusion_id\tgene1\tgene2\texon_count"]
    for i, row in enumerate(fusions, 1):
        cols = row.split("\t")
        gene1 = cols[1] if len(cols) > 1 else "."
        gene2 = cols[2] if len(cols) > 2 else "."
        lines.append(f"{cols[0]}\t{gene1}\t{gene2}\t{exons}")
    write_text(out, "\n".join(lines) + "\n")
    return 0


def convert_fusions(args):
    if len(args) < 3:
        die("convert_fusions needs fasta annotated output")
    fasta, annotated, out = args[0], args[1], args[2]
    if MALFORMED:
        write_text(out, "NOT-A-VCF\n")
        return 0
    if EMPTY:
        write_text(out, "")
        return 0
    rows = [r for r in data_lines(annotated) if not r.startswith("fusion_id")]
    if not rows:
        die("malformed annotated fusion input", 4)
    lines = [
        "##fileformat=VCFv4.2",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    ]
    for i, row in enumerate(rows, 1):
        cols = row.split("\t")
        lines.append(f"chr1\t{41 + i}\tF{i}\tA\tT\t99\tPASS\tEXON_COUNT={cols[-1] if cols else 0}")
    write_text(out, "\n".join(lines) + "\n")
    return 0


def bam_to_bed(args):
    bedpe = has_flag(args, "-bedpe")
    raw = sys.stdin.read()
    rows = [ln for ln in raw.splitlines() if ln.startswith("bed_line")]
    if EMPTY:
        return 0
    if MALFORMED:
        sys.stdout.write("BROKEN\n")
        return 0
    if bedpe:
        for ln in rows:
            parts = ln.split()
            sys.stdout.write(f"{parts[1]}\t{parts[2]}\t{parts[3]}\t{parts[4]}\t0\t+\t-\n")
    else:
        for ln in rows:
            parts = ln.split()
            sys.stdout.write(f"{parts[1]}\t{parts[2]}\t{parts[3]}\t{parts[4]}\t60\t+\n")
    return 0


def rbt(args):
    if len(args) < 4 or args[0] != "collapse-reads-to-fragments" or args[1] != "bam":
        die("expected collapse-reads-to-fragments bam")
    if len(args) < 7:
        die("rbt needs input and four outputs")
    inp = args[2]
    outs = args[3:7]
    rows = len(data_lines(inp)) if os.path.exists(inp) else 0
    if EMPTY:
        return 0
    if MALFORMED:
        for out in outs:
            write_text(out, "BROKEN\n")
        return 0
    write_text(outs[0], f"@read1\nACGT\n+\nIIII\nfragments={rows}\n")
    write_text(outs[1], f"@read2\nACGT\n+\nIIII\nfragments={rows}\n")
    write_text(outs[2], f"@read3\nACGT\n+\nIIII\nfragments={rows}\n")
    write_text(outs[3], f"RBT\tinput={os.path.basename(inp)}\tfragments={rows}\n")
    return 0


def gatk(args):
    out = parse_option(args, "--output")
    if not out:
        die("gatk missing --output")
    if EMPTY:
        return 0
    if MALFORMED:
        write_text(out, "BROKEN\n")
        return 0
    if "BaseRecalibratorSpark" in args:
        write_text(out, "GATK\tmode=BaseRecalibratorSpark\tbqsr=1\n")
    elif "ApplyBQSR" in args:
        write_text(out, "GATK\tmode=ApplyBQSR\n")
        if NO_BAI:
            return 0
        bai = os.path.splitext(out)[0] + ".bai"
        if EMPTY_BAI:
            write_text(bai, "")
            return 0
        write_text(bai, "BAI\tmode=ApplyBQSR\n")
    else:
        die("unsupported gatk tool")
    return 0


DISPATCH = {
    "bcftools": bcftools,
    "samtools": samtools,
    "bwa": bwa,
    "vembrane": vembrane,
    "fgbio": fgbio,
    "rust-script": rust_script,
    "somalier": somalier,
    "python": stub_python,
    "varlociraptor": varlociraptor,
    "fastqc": fastqc,
    "multiqc": multiqc,
    "arriba": arriba,
    "STAR": star,
    "rbt": rbt,
    "gatk": gatk,
    "vcf2maf.pl": vcf2maf,
    "annotate_exon_numbers.sh": annotate_exon_numbers,
    "convert_fusions_to_vcf.sh": convert_fusions,
    "bamToBed": bam_to_bed,
}


def main():
    log_argv()
    fn = DISPATCH.get(TOOL)
    if fn is None:
        die(f"no stub dispatch for {TOOL}")
    if FAIL:
        # arriba's STUB_FAIL failure injection exercises the main command;
        # STUB_HELP_FAIL and STUB_BAD_VERSION separately exercise the -h
        # probe failure and version-validation branches.
        if TOOL == "arriba" and ("-h" in ARGS or "--help" in ARGS):
            return fn(ARGS)
        die("injected tool failure", 7)
    return fn(ARGS)


if __name__ == "__main__":
    sys.exit(main() or 0)
