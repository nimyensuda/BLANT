#!/usr/bin/env python3

import csv
import os
import re
import signal
import statistics
import subprocess
import sys
from collections.abc import Callable
from itertools import chain, product, repeat
from pathlib import Path
from time import perf_counter, strftime
from typing import Literal, TextIO

# required args
SCRIPTS: dict[str, set[str]] = {
    # "scripts/blant-clusters.sh": {"-X", "-XD"},
    # "scripts/blant_clusters_versions/blant-clusters-v1.sh": set(),
    # "scripts/blant_clusters_versions/blant-clusters-v2-core.sh": {"-X"},
    "scripts/blant_clusters_versions/blant-clusters-v3-jeremy.sh": {"-B"},
    # "scripts/blant_clusters_versions/blant-clusters-v4-bfs-rescue.sh": {"-R"},
    # "scripts/blant_clusters_versions/blant-clusters-v5-merge-overlap.sh": {"-G"},
    # "scripts/blant_clusters_versions/blant-clusters-v6-prune.sh": {"-X"},
    # "scripts/blant_clusters_versions/blant-clusters-v7-bfs-plus.sh": {"-X", "-XD"},
    # "scripts/blant_clusters_versions/blant-clusters-v8-faster-prune.sh": {"-X"},
    # "scripts/blant_clusters_versions/blant-clusters-v81-estimate.sh": {"-X", "-NE"},
    # "scripts/blant_clusters_versions/blant-clusters-v82-skip-revert.sh": {"-X", "-NS", "-NR"},
    # "scripts/blant_clusters_versions/blant-clusters-v61-bucket-prune.sh": {"-X"},
    # "scripts/blant_clusters_ver1/blant-clusters-v1.sh": set(),
    "scripts/blant_clusters_ver1/blant-clusters-v2-postprocess.sh": {"-X"},
    # "scripts/blant_clusters_ver1/blant-clusters-v3-jeremy.sh": {"-X", "-B"},
    # "scripts/blant_clusters_ver1/blant-clusters-v4-merge-overlap.sh": {"-G"},
}
SCRIPTS_NAMES = list(SCRIPTS.keys())

NETWORKS = [
    # "networks/AThaliana.el",
    # "networks/CElegans.el",
    # "networks/DMelanogaster.el",
    # "networks/HI-union.el",
    # "networks/HSapiens.el",
    # "networks/syeast.el",
    # "networks/yeast.el",
    "networks/FlyWire-Max-Clique-Challenge.el",
]
K_GRAPHLETS = [
    # "4",
    "6",
]
EDGE_DENSITIES = [
    "0.6",
    # "0.8",
    "1.0",
]

# optional args
# boolean flag: "" (True), None (False)
OPTIONS: dict[str, tuple[str, ...] | tuple[Literal[""] | None, ...]] = {
    "-X": (
        "0",
        "1",
        # "2",
        # "5",
        # "10",
        # "20",
    ),
    # "-NS": ("",),
    # "-NR": ("",),
    "-B": ("",),
    # "-XD": ("",),
    # "-NE": (
    #     "",
    #     None,
    # ),
    # "-R": (
    #     # "5",
    #     "10",
    #     # "20",
    #     # "50",
    # ),
    # "-G": (
    #     # "5",
    #     "10",
    #     # "20",
    # ),
}

RANDOM_SEED = 1
ITERATIONS = 1  # per cmd with random seed
TIMEOUT_S: int | None = None  # per run
TIMEOUT_STATUS = 124  # same code as GNU `timeout`, so timeouts are distinguishable from script errors

OUTPUT = Path("benchmark_results")
OUTPUT_TMP = OUTPUT / "tmp"
OUTPUT_CACHE = OUTPUT / "cache"
OUTPUT_RESULTS = OUTPUT / "results"
OUTPUT_LOGS = OUTPUT / "logs"
OUTPUT_SUMMARY = (
    OUTPUT / "summary.tsv"
)  # one row per (script, instance, options), aggregated over seeds
OUTPUT_RUNS = (
    OUTPUT / "runs.tsv"
)  # one row per run (raw values; aggregate at plot time)

# per-run metrics, as returned by run_once() / get_metrics()
METRICS = [
    "wall_s",
    "max_cluster",  # top-1
    "mean_top10_clusters",
    "median_cluster",
    "min_cluster",
    "mean_density",  # %, as printed by the scripts (ED is a fraction)
    "num_clusters",
]
CLUSTER_METRICS = [m for m in METRICS if m != "wall_s"]


# how each per-run metric is aggregated across seeds:
#  - time: right-skewed -> median + min/max; mean kept for total compute budget
#  - top-k sizes: extreme-value, possibly bimodal -> median + min/max (max = best run)
#  - density: bounded, well behaved -> mean
AGGREGATIONS: dict[str, tuple[str, ...]] = {
    "wall_s": ("median", "min", "max", "mean"),
    "max_cluster": ("median", "min", "max"),
    "mean_top10_clusters": ("median", "min", "max"),
    "median_cluster": ("median",),
    "min_cluster": ("median",),
    "mean_density": ("mean",),
    "num_clusters": ("median", "min", "max"),
}
assert set(AGGREGATIONS) == set(METRICS), "every metric needs an aggregation"

STATS: dict[str, Callable[[list[float]], float]] = {
    "median": statistics.median,
    "min": min,
    "max": max,
    "mean": statistics.mean,
}

ID_FIELDS = ["script", "network", "k", "ed", "x", "options"]

RUN_FIELDS = [*ID_FIELDS, "seed", "status", *METRICS]

SUMMARY_FIELDS = [
    *ID_FIELDS,
    *(f"{m}_{s}" for m, stats in AGGREGATIONS.items() for s in stats),
    "runs_ok",
    "runs_total",
    "success_rate_%",
    "statuses",
]

# one cluster per line, e.g.
# 30 nodes, 261/435 edges, 60% density from k4, nodeSet { 137 138 ... 2187 }
LINE_RE = re.compile(
    r"^(\d+) nodes, (\d+)/(\d+) edges, ([0-9.eE+-]+)% density from (k[0-9]+).*nodeSet \{ ([^}]+) \}"
)


def check_setup() -> None:
    missing = [p for p in [*SCRIPTS, *NETWORKS, "./blant"] if not Path(p).exists()]
    if missing:
        sys.exit(f"Missing files (are you in the BLANT repo root?): {missing}")
    for k in K_GRAPHLETS:
        if not Path(f"canon_maps/canon_list{k}.txt").exists():
            sys.exit(f"canon_maps/canon_list{k}.txt missing")


def cache_blant(network: str, k: str, seed: int) -> Path:
    d = OUTPUT_CACHE / f"{Path(network).stem}" / f"r{seed}"
    out = d / f"blant{k}.out"
    if not out.exists():
        d.mkdir(parents=True, exist_ok=True)
        tmp = out.with_suffix(".partial")
        with tmp.open("wb") as f:
            # default args
            subprocess.run(
                [
                    "./blant",
                    "-p0.9L",
                    "-q",
                    "-r",
                    str(seed),
                    f"-k{k}",
                    "-sEBE",
                    "-mcg",
                    network,
                ],
                stdout=f,
                check=True,
            )
        # rename only once complete, so an interrupted BLANT run is never reused as cache
        tmp.rename(out)
    return d


def parse_line(line: str) -> tuple[int, float] | None:
    match = LINE_RE.search(line)
    if match:
        nodes, _, _, density, _, _ = match.groups()
        return int(nodes), float(density)
    return None


def get_metrics(out_file: Path) -> dict[str, float | str]:
    # .out files are sorted by cluster size, largest first
    sizes: list[int] = []
    densities: list[float] = []
    unparsed = 0
    with out_file.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.strip():
                continue
            parsed = parse_line(line)
            if parsed is None:
                unparsed += 1
                continue
            nodes, density = parsed
            sizes.append(nodes)
            densities.append(density)

    if unparsed:
        # a format change in one script would otherwise silently undercount its clusters
        print(f"\t[!] {unparsed} non-cluster line(s) ignored in {out_file}")

    if not sizes:
        return {m: "" for m in CLUSTER_METRICS} | {"num_clusters": 0}  # type: ignore

    return {
        "max_cluster": sizes[0],
        "mean_top10_clusters": round(statistics.mean(sizes[:10]), 4),
        "median_cluster": statistics.median(sizes),
        "min_cluster": sizes[-1],
        "mean_density": round(statistics.mean(densities), 4),
        "num_clusters": len(sizes),
    }


def run_paths(network: str, seed: int, filename: str) -> tuple[Path, Path]:
    sub = Path(Path(network).stem) / f"r{seed}"
    return (
        OUTPUT_RESULTS / sub / f"{filename}.out",
        OUTPUT_LOGS / sub / f"{filename}.log",
    )


def run_once(
    script: str,
    network: str,
    k: str,
    ed: str,
    seed: int,
    options: list[str],
    filename: str,
) -> dict[str, float | str]:
    str_cache = str(cache_blant(network, k, seed))

    out_f, log_f = run_paths(network, seed, filename)
    out_f.parent.mkdir(parents=True, exist_ok=True)
    log_f.parent.mkdir(parents=True, exist_ok=True)

    cmd = [
        "bash",
        script,
        "-r",
        str(seed),
        "-D",
        str_cache,
        "-T",
        str(OUTPUT_TMP),
        *options,
        "./blant",
        k,
        ed,
        network,
    ]

    t0 = perf_counter()
    with out_f.open("wb") as fo, log_f.open("wb") as fe:
        # own process group so a timeout kills BLANT + the awk pipeline, not just bash
        proc = subprocess.Popen(cmd, stdout=fo, stderr=fe, start_new_session=True)
        try:
            status = proc.wait(timeout=TIMEOUT_S)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            status = TIMEOUT_STATUS
        except BaseException:
            # Ctrl-C only reaches our process group; don't leave the script running
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            raise
    wall = perf_counter() - t0

    # metrics are recorded for failed runs too (partial output); filter on status when plotting
    return {
        "status": status,
        "wall_s": round(wall, 4),
        "options": " ".join(options),
        **get_metrics(out_f),
    }


def get_option_value(
    key: str, script: str, options: list[tuple[str, str]], default: str
) -> str:
    return next((v for k, v in options if k == key and key in SCRIPTS[script]), default)


def summarize(
    ids: dict[str, str],
    runs: list[dict[str, float | str]],
) -> dict[str, float | str]:
    # failed runs are excluded from the statistics; always read them next to success_rate_%
    ok = [r for r in runs if r["status"] == 0]
    row: dict[str, float | str] = {
        **ids,
        "runs_ok": len(ok),
        "runs_total": len(runs),
        "success_rate_%": round(100 * len(ok) / len(runs), 2),
        "statuses": ",".join(str(r["status"]) for r in runs),
    }
    for metric, stats in AGGREGATIONS.items():
        values: list[float] = [r[metric] for r in ok if r.get(metric, "") != ""]  # type: ignore
        for stat in stats:
            row[f"{metric}_{stat}"] = round(STATS[stat](values), 4) if values else ""
    return row


def open_tsv(path: Path, fields: list[str]) -> tuple["csv.DictWriter[str]", TextIO]:
    """Open a TSV in append mode; if it exists with a different header, back it up and start fresh."""
    if path.exists() and path.stat().st_size > 0:
        with path.open("r", encoding="utf-8") as f:
            header = f.readline().rstrip("\n").split("\t")
        if header != fields:
            backup = path.with_name(
                f"{path.stem}.{strftime('%Y%m%d-%H%M%S')}{path.suffix}"
            )
            path.rename(backup)
            print(f"[!] {path} had an old header; moved to {backup}")
    f = path.open("a", encoding="utf-8", newline="")
    writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
    if f.tell() == 0:
        writer.writeheader()
    return writer, f


def fmt(v: float | str, spec: str = "") -> str:
    return format(v, spec) if v != "" else "-"


def benchmark() -> None:
    check_setup()

    OUTPUT_CACHE.mkdir(parents=True, exist_ok=True)
    OUTPUT_TMP.mkdir(parents=True, exist_ok=True)
    OUTPUT_RESULTS.mkdir(parents=True, exist_ok=True)
    OUTPUT_LOGS.mkdir(parents=True, exist_ok=True)

    required_args_combinations = product(NETWORKS, K_GRAPHLETS, EDGE_DENSITIES)
    options_combinations = list(
        product(*(zip(repeat(k), vals) for k, vals in OPTIONS.items()))
    )

    tested_cmds: set[str] = set()

    print("Starting benchmark...")

    summary_writer, summary_f = open_tsv(OUTPUT_SUMMARY, SUMMARY_FIELDS)
    runs_writer, runs_f = open_tsv(OUTPUT_RUNS, RUN_FIELDS)
    try:
        for network, k, ed in required_args_combinations:
            print(f"========== {network} k={k} ED={ed} ==========")

            for options in options_combinations:
                scripts_runs: dict[str, list[dict[str, float | str]]] = {
                    s: [] for s in SCRIPTS
                }
                scripts_options: dict[str, str] = {s: "" for s in SCRIPTS}

                filtered_options: list[tuple[str, str]] = [
                    opt for opt in options if opt[1] is not None
                ]  # type: ignore
                print(
                    f"===== {' '.join(f'{opt[0]}={opt[1]}' if opt[1] != '' else opt[0] for opt in filtered_options)} ====="
                )
                for i in range(ITERATIONS):
                    # rotate the script order each iteration so no version always runs first (cache/thermal bias)
                    r = i % len(SCRIPTS_NAMES)
                    print(f"{i:02d}| ")
                    for script in SCRIPTS_NAMES[r:] + SCRIPTS_NAMES[:r]:
                        valid_options = [
                            opt for opt in filtered_options if opt[0] in SCRIPTS[script]
                        ]
                        seed = RANDOM_SEED + i
                        filename = f"{Path(script).stem}_{Path(network).stem}_k{k}_ed{ed}_r{seed}_{'_'.join(opt[0][1:] + opt[1] for opt in valid_options)}"

                        # avoid testing the same cmds
                        # (a script that ignores an option runs only in the first combination that reaches it)
                        if filename in tested_cmds:
                            continue
                        tested_cmds.add(filename)

                        print(
                            f"   {script} {network} k={k} ED={ed} seed={seed}",
                            flush=True,
                        )
                        cmd_options = [
                            v for v in chain.from_iterable(valid_options) if v != ""
                        ]
                        res = run_once(
                            script,
                            network,
                            k,
                            ed,
                            seed,
                            cmd_options,
                            filename,
                        )
                        if res["status"] != 0:
                            reason = (
                                "timed out"
                                if res["status"] == TIMEOUT_STATUS
                                else f"failed ({res['status']})"
                            )
                            print(
                                f"\t[!] seed {seed} {reason}; see {run_paths(network, seed, filename)[1]}"
                            )
                        else:
                            print(
                                f"\t{res['wall_s']:.2f}s wall time, {res['num_clusters']} clusters, "
                                f"top1 {fmt(res['max_cluster'])}, top10 mean {fmt(res['mean_top10_clusters'], '.1f')}, "
                                f"median {fmt(res['median_cluster'])}, mean density {fmt(res['mean_density'], '.1f')}%"
                            )
                        x = get_option_value("-X", script, filtered_options, "0")
                        scripts_runs[script].append(res)
                        scripts_options[script] = " ".join(cmd_options)

                        # raw per-run row, written immediately so a crash loses nothing
                        runs_writer.writerow(
                            {
                                "script": script,
                                "network": network,
                                "k": k,
                                "ed": ed,
                                "x": x,
                                "seed": seed,
                                **res,
                            }
                        )
                        runs_f.flush()

                rows = [
                    summarize(
                        {
                            "script": s,
                            "network": network,
                            "k": k,
                            "ed": ed,
                            "x": get_option_value("-X", s, filtered_options, "0"),
                            "options": scripts_options[s],
                        },
                        scripts_runs[s],
                    )
                    for s in SCRIPTS
                    if scripts_runs[s]
                ]
                summary_writer.writerows(rows)
                summary_f.flush()
    finally:
        summary_f.close()
        runs_f.close()
    print(
        f"Benchmark ended.\nSee summary: {OUTPUT_SUMMARY}\nPer-run data: {OUTPUT_RUNS}"
    )


if __name__ == "__main__":
    benchmark()
