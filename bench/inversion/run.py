#!/usr/bin/env python3
"""Run time of the inverted ranking polynomials: dichotomy against closed form.

    bench/inversion/run.py                    # everything, ~5 min
    bench/inversion/run.py --headers DIR      # with headers generated elsewhere

Every domain is measured with symbolic parameters (one header for all sizes) and
instantiated ("-fixed": a header per size, with the values of N and T in the
domain). Builds trahrhe (--ref), generates the headers, checks every size
(untimed, in parallel), then times them (one process at a time, on one core).
Writes OUT/results.json, drawn by plot.py. See docs/inversion-benchmark.md.
Needs the dev shell (`nix develop`), or only a C compiler with --headers. Run
it on an idle machine.
"""

import argparse
import datetime
import json
import os
import platform
import re
import shlex
import subprocess
import sys

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
FORMS = {"dichotomy": [], "closed": ["-n"], "dichotomy-fixed": [], "closed-fixed": ["-n"]}
ALL, DICHOTOMY_ONLY = tuple(FORMS), ("dichotomy", "dichotomy-fixed")

# name -> (isl domain, forms). Parameters are (N), or (T, N) with T = N/4.
DOMAINS = {
    "rect2": ("[N]->{[i,j]: 0<=i<N and 0<=j<N}", ALL),
    "tri2": ("[N]->{[i,j]: 0<=i<N and 0<=j<=i}", ALL),
    "tetra3": ("[N]->{[i,j,k]: 0<=i<N and 0<=j<=i and 0<=k<=j}", ALL),
    "seidel": ("[T,N]->{[t,i,j]: 0<=t<T and 1<=i<=N-2 and 1<=j<=N-2}", ALL),
    # (t, t+i, 2t+i+j)
    "seidel-skewed": ("[T,N]->{[x,y,z]: 0<=x<T and x+1<=y<=x+N-2 and x+y+1<=z<=x+y+N-2}",
                      ALL),
    # (2t+i, t+i, 2t+i+j), parallel along y: its ranking has floor terms, which
    # the closed forms do not support
    "seidel-wavefront": ("[T,N]->{[x,y,z]: 0<=x-y<T and 1<=2y-x<=N-2 and x+1<=z<=x+N-2}",
                         DICHOTOMY_ONLY),
}


def output(cmd: list) -> str:
    """Standard output of a command that must succeed."""
    return subprocess.run(cmd, check=True, stdout=subprocess.PIPE, text=True).stdout


def build_trahrhe(ref: str, out: Path) -> Path:
    """The CLI of a git ref, in Release, outside the working tree."""
    commit = output(["git", "-C", REPO, "rev-parse", f"{ref}^{{commit}}"]).strip()
    src = out / "src" / commit
    cli = src / "build" / "cli" / "trahrhe"
    if not cli.exists():
        src.mkdir(parents=True, exist_ok=True)
        archive = subprocess.run(["git", "-C", REPO, "archive", commit], check=True,
                                 stdout=subprocess.PIPE).stdout
        subprocess.run(["tar", "-x", "-C", src], input=archive, check=True)
        with (out / "build.log").open("w") as log:
            for cmd in (["cmake", "-S", src, "-B", src / "build", "-DCMAKE_BUILD_TYPE=Release",
                         "-DTRAHRHE_BUILD_TESTS=OFF"],
                        ["cmake", "--build", src / "build", "-j", str(os.cpu_count())]):
                subprocess.run(cmd, check=True, stdout=log, stderr=log)
    return cli


def unit(name: str, form: str, size: int) -> str:
    """Base name of the header and programs of a point: shared by the sizes unless fixed."""
    return f"{name}-{form}-{size}" if form.endswith("-fixed") else f"{name}-{form}"


def instantiate(domain: str, size: int) -> str:
    """The domain with the values of its parameters."""
    domain = domain.split("->")[1]
    return re.sub(r"\bT\b", str(size // 4), re.sub(r"\bN\b", str(size), domain))


def generate(job: tuple) -> None:
    """The untiled header of a point."""
    cli, headers, name, form, size = job
    domain = DOMAINS[name][0]
    if form.endswith("-fixed"):
        domain = instantiate(domain, size)
    subprocess.run([cli, "-q", "-g", "-t0", "-o", headers / f"{unit(name, form, size)}.h",
                    "--domain", domain, *FORMS[form]], check=True, timeout=300)


def compile_one(job: tuple) -> None:
    """Compile bench.c for a point and a kind (time or check)."""
    args, name, form, size, kind = job
    domain = DOMAINS[name][0]
    dims = domain.split("{[")[1].split("]")[0].split(",")
    params = "" if form.endswith("-fixed") else ",T,N" if domain.startswith("[T,N]") else ",N"
    flags = shlex.split(args.cflags) if kind == "time" else [
        "-O1", "-DCHECK", "-fsanitize=signed-integer-overflow", "-fno-sanitize-recover=all"]
    header = (args.headers / f"{unit(name, form, size)}.h").resolve()
    p = subprocess.run(
        [args.cc, "-std=gnu17", "-w", *flags, f'-DHEADER="{header}"', f"-DNDIM={len(dims)}",
         *(f"-DINV{i}=trahrhe_{d}" for i, d in enumerate(dims)), f"-DPARAMS={params}",
         HERE / "bench.c", "-o", args.out / "bin" / f"{unit(name, form, size)}-{kind}", "-lm"],
        # the compiler of nixpkgs drops -march=native by default
        env={**os.environ, "NIX_ENFORCE_NO_NATIVE": "0"},
        stderr=subprocess.PIPE, text=True, check=False)
    if p.returncode != 0 or "Skipping" in p.stderr:
        raise RuntimeError(f"{unit(name, form, size)}: {p.stderr}")


def check_one(job: tuple) -> dict:
    """Check a point, in its own process: an overflow stops the program."""
    args, name, form, size = job
    p = subprocess.run([args.out / "bin" / f"{unit(name, form, size)}-check", str(size)],
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=False)
    if p.returncode != 0:
        err = p.stderr.strip().splitlines()
        return {"error": err[0] if err else f"exit code {p.returncode}"}
    _, points, failures, fallbacks, digest = p.stdout.split()
    return {"points": int(points), "failures": int(failures),
            "fallbacks": int(fallbacks), "hash": digest}


def valid_sizes(checks: dict, name: str, sizes: list) -> list:
    """The sizes where every form of a domain is right and gives the same points."""
    valid = []
    for n in sizes:
        got = [checks[f"{name}/{form}/{n}"] for form in DOMAINS[name][1]]
        if all(c.get("failures") == 0 for c in got) and len({c["hash"] for c in got}) == 1:
            valid.append(n)
        else:
            why = "; ".join(sorted({c.get("error") or f"{c['failures']} failures, hash {c['hash']}"
                                    for c in got}))
            print(f"note: {name}, N={n} left out: {why}", file=sys.stderr)
    return valid


def cpu_name() -> str:
    """Model of the processor."""
    for line in Path("/proc/cpuinfo").read_text(encoding="utf-8").splitlines():
        if line.startswith("model name"):
            return line.split(":", 1)[1].strip()
    return platform.processor()


def main() -> int:
    """Entry point."""
    ap = argparse.ArgumentParser(description="Time dichotomy against closed form.")
    ap.add_argument("-o", "--out", type=Path, default=REPO / "build" / "bench-inversion")
    ap.add_argument("--ref", default="v7.1.0", help="trahrhe version to build (default %(default)s)")
    ap.add_argument("--headers", type=Path, help="use the headers of this directory, generated by "
                    "another run (OUT/headers): trahrhe is not built")
    ap.add_argument("--procs", type=int, default=40, help="processes per point (default %(default)s)")
    ap.add_argument("--min-log2", type=int, default=4)
    ap.add_argument("--max-log2", type=int, default=20)
    ap.add_argument("--cpu", type=int, default=max(os.sched_getaffinity(0)),
                    help="core of the timed runs (default: the last one)")
    ap.add_argument("--cc", default=os.environ.get("CC", "gcc"))
    ap.add_argument("--cflags", default="-march=native -O3", help="of the timed programs")
    args = ap.parse_args()
    args.out = args.out.resolve()
    args.out.mkdir(parents=True, exist_ok=True)

    (args.out / "bin").mkdir(exist_ok=True)
    sizes = [2**k for k in range(args.min_log2, args.max_log2 + 1)]
    points = [(name, form, n) for name, (_, forms) in DOMAINS.items() for form in forms for n in sizes]
    # one point per header: the first size stands for all of them when it is symbolic
    units = list({unit(*p): p for p in reversed(points)}.values())

    with ThreadPoolExecutor(os.cpu_count()) as pool:
        if args.headers is None:
            args.headers = args.out / "headers"
            args.headers.mkdir(exist_ok=True)
            cli = build_trahrhe(args.ref, args.out)
            list(pool.map(generate, [(cli, args.headers, *u) for u in units]))
            version = output([cli, "--version"]).strip()
            (args.headers / "version.txt").write_text(f"{version} ({args.ref})\n")
        list(pool.map(compile_one, [(args, *u, kind) for u in units for kind in ("time", "check")]))
        found = pool.map(check_one, [(args, *p) for p in points])
        checks = {"/".join(map(str, p)): c for p, c in zip(points, found)}
    valid = {name: valid_sizes(checks, name, sizes) for name in DOMAINS}
    points = [p for p in points if p[2] in valid[p[0]]]

    # one process at a time, the points in turn: a slow drift of the machine is
    # spread over all of them. The closed forms run at different speeds from one
    # process to the next (address randomization): many short processes
    samples: dict = {f"{name}/{form}": {} for name, form, _ in points}
    for i in range(args.procs):
        print(f"\rprocess {i + 1}/{args.procs}", end="", file=sys.stderr, flush=True)
        for name, form, n in points:
            ns = output(["taskset", "-c", str(args.cpu),
                         args.out / "bin" / f"{unit(name, form, n)}-time", str(n)]).split()[2]
            samples[f"{name}/{form}"].setdefault(n, []).append(float(ns))
    print(file=sys.stderr)

    results = args.out / "results.json"
    results.write_text(json.dumps({
        "date": datetime.date.today().isoformat(),
        "trahrhe": (args.headers / "version.txt").read_text().strip(),
        "cpu": cpu_name(), "core": args.cpu, "kernel": platform.release(),
        "compiler": output([args.cc, "--version"]).splitlines()[0], "cflags": args.cflags,
        "procs": args.procs, "checks": checks, "samples_ns": samples,
    }, indent=1) + "\n")
    print(f"wrote {results}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
