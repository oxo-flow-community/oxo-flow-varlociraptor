#!/usr/bin/env python3
"""Executed tests for the --samples-from-env branches of the somalier helpers.

Runs offline with lightweight pandas/polars/networkx/altair stubs so the new
branches are exercised in CI without scientific packages or binaries:
  * somalier_groups.py --samples-from-env writes the expected group file;
  * plot_putative_sample_swaps.py --samples-from-env builds the same
    validated sample sheet and passes it to plot();
  * missing OXO_* metadata fails both scripts closed with a clear error.
"""

import json
import os
import pathlib
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent

ENV_SPEC = {
    "OXO_SAMPLE_ID": "NA12878",
    "OXO_GROUP_NAME": "NA12878_group",
    "OXO_SAMPLE_ALIAS": "sampleA",
    "OXO_SAMPLE_PLATFORM": "DNBSEQ",
    "OXO_SAMPLE_PURITY": "0.8",
    "OXO_UMI_READ": "fq1",
    "OXO_DATATYPE": "dna",
    "OXO_CALLING": "fusions",
    "OXO_POPULATION_DB_ALIAS": "",
}

PANDAS_STUB = '''
class _Series:
    def __init__(self, values):
        self._values = values

    def to_csv(self, path, index=False, header=False, sep=","):
        with open(path, "w", encoding="utf-8") as handle:
            for value in self._values:
                handle.write(str(value) + "\\n")


class _GroupBy:
    def __init__(self, frame):
        self._frame = frame

    def apply(self, func, include_groups=False):
        group_idx = self._frame._columns.index("group")
        groups = {}
        for row in self._frame._rows:
            groups.setdefault(row[group_idx], []).append(row)
        return _Series([
            func(_DataFrame(groups[key], self._frame._columns))
            for key in sorted(groups)
        ])


class _DataFrame:
    def __init__(self, rows, columns):
        self._rows = rows
        self._columns = columns

    def __getitem__(self, name):
        index = self._columns.index(name)
        return [row[index] for row in self._rows]

    def groupby(self, name):
        return _GroupBy(self)


def DataFrame(data, columns):
    return _DataFrame(data, columns)
'''

PLOT_DRIVER = '''
import importlib.util
import json
import sys

script = sys.argv[1]
args = sys.argv[2:]
spec = importlib.util.spec_from_file_location("plot_putative_sample_swaps", script)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
captured = {}
module.plot = lambda pairs, samples, graph, heatmap: captured.update(
    pairs=pairs, samples=samples, graph=graph, heatmap=heatmap
)
sys.argv = ["plot_putative_sample_swaps.py", *args]
module.main()
print(json.dumps(captured))
'''


def run(cmd, env):
    return subprocess.run(cmd, env=env, capture_output=True, text=True)


def main():
    with tempfile.TemporaryDirectory(prefix="somalier-env-") as tmp_name:
        tmp = pathlib.Path(tmp_name)
        stubs = tmp / "stubs"
        stubs.mkdir()
        (stubs / "pandas.py").write_text(PANDAS_STUB)
        for module in ("polars", "networkx", "altair"):
            (stubs / f"{module}.py").write_text("")

        base_env = {
            key: value for key, value in os.environ.items()
            if not key.startswith("OXO_")
        }
        base_env["PYTHONPATH"] = str(stubs)
        env = dict(base_env, **ENV_SPEC)

        out = tmp / "groups.txt"
        proc = run(
            [
                sys.executable, str(ROOT / "scripts" / "somalier_groups.py"),
                "--samples-from-env", "--output", str(out),
                "--log", str(tmp / "groups.log"),
            ],
            env,
        )
        assert proc.returncode == 0, proc.stdout + proc.stderr
        assert out.read_text() == "NA12878\n", out.read_text()

        out_bad = tmp / "groups-bad.txt"
        proc = run(
            [
                sys.executable, str(ROOT / "scripts" / "somalier_groups.py"),
                "--samples-from-env", "--output", str(out_bad),
                "--log", str(tmp / "groups-bad.log"),
            ],
            base_env,
        )
        assert proc.returncode != 0, (
            "somalier_groups --samples-from-env accepted missing metadata"
        )
        assert "metadata environment variable(s) missing" in (
            (tmp / "groups-bad.log").read_text()
        )
        assert not out_bad.exists()

        driver = tmp / "drive_plot.py"
        driver.write_text(PLOT_DRIVER)
        plot_args = [
            str(ROOT / "scripts" / "plot_putative_sample_swaps.py"),
            "--pairs", "dummy.pairs", "--samples-from-env",
            "--graph", str(tmp / "graph.html"),
            "--heatmap", str(tmp / "heatmap.html"),
            "--log", str(tmp / "plot.log"),
        ]
        proc = run([sys.executable, str(driver), *plot_args], env)
        assert proc.returncode == 0, proc.stdout + proc.stderr
        payload = json.loads(proc.stdout.strip().splitlines()[-1])
        assert payload["pairs"] == "dummy.pairs"
        assert payload["samples"]["columns"][:5] == [
            "sample_name", "alias", "group", "platform", "purity"
        ]
        assert payload["samples"]["data"] == [[
            "NA12878", "sampleA", "NA12878_group", "DNBSEQ", 0.8,
            "", "fq1", "", "dna", "fusions",
        ]], payload["samples"]

        bad_log = tmp / "plot-bad.log"
        plot_args_bad = list(plot_args)
        plot_args_bad[plot_args_bad.index("--log") + 1] = str(bad_log)
        proc = run([sys.executable, str(driver), *plot_args_bad], base_env)
        assert proc.returncode != 0, (
            "plot_putative_sample_swaps --samples-from-env accepted missing metadata"
        )
        assert "metadata environment variable(s) missing" in bad_log.read_text()

    print(
        "  somalier env modes: somalier_groups + plot_putative_sample_swaps "
        "executed; missing env fails closed"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
