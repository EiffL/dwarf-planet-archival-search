"""Build the results that astra.yaml declares, and record how each one was made.

    uv run python run.py                 every result that is missing or stale
    uv run python run.py orbit           the named outputs, and what they need

This is the ASTRA runner of this analysis.  It runs each recipe from the top of the repository, in a checkout
of the current commit that nothing but results has changed, in the environment of uv.lock and in dependency
order, and writes a provenance record for each result under .astra/records/.  A result whose record still
holds is not built again.  The file of a result that another one reads is built again if it is not here,
which is the case of the TESS cubes in a fresh clone: they are too large to keep in git.
"""
import hashlib
import os
import subprocess
import sys
from datetime import UTC, datetime
from pathlib import Path

from astra import api

ROOT = Path(__file__).resolve().parent
RUNNER = api.Runner("dwarf-planet-archival-search/run.py", "1.0.1")
# The environment of a run is the lock file of its commit, which `uv sync --frozen` recreates.
ENVIRONMENT = "https://github.com/NolanKoblischke/dwarf-planet-archival-search/blob/{commit}/uv.lock"


def now():
    return datetime.now(UTC).isoformat(timespec="milliseconds").replace("+00:00", "Z")


def digest(path):
    h, size = hashlib.sha256(), 0
    with open(path, "rb") as f:
        while block := f.read(1 << 24):
            h.update(block)
            size += len(block)
    return f"sha256:{h.hexdigest()}", size


def main(targets):
    analysis, report = api.resolve(ROOT), api.status(ROOT)
    if analysis.head is None or report.head != analysis.head:
        raise SystemExit("the repository has no commit, or moved while it was read")
    results = {r.id: r for r in analysis.results}
    inputs = {each.ref: each for one in analysis.analyses for each in one.inputs}
    status = report.statuses
    places = {p for r in analysis.results for p in (r.places[0].file_path, r.places[0].record_path)}

    def check_clean():
        """A recipe runs in a checkout of the commit the run started at, in which only results and their records have changed."""
        head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, check=True, capture_output=True, text=True).stdout.strip()
        if head != analysis.head:
            raise SystemExit("the repository moved to another commit during the run: start it again")
        lines = subprocess.run(["git", "status", "--porcelain", "--untracked-files=all"], cwd=ROOT, check=True,
                               capture_output=True, text=True).stdout.splitlines()
        other = [line[3:] for line in lines if line[3:] not in places]
        if other:
            raise SystemExit("commit or remove these changes before building:\n  " + "\n  ".join(other))

    check_clean()
    subprocess.run(["uv", "sync", "--frozen", "--quiet"], cwd=ROOT, check=True)
    environment = api.Environment(ENVIRONMENT.format(commit=analysis.head))
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    env["PATH"] = f"{ROOT / '.venv' / 'bin'}{os.pathsep}{env['PATH']}"
    env["PYTHONUNBUFFERED"] = "1"                              # so that a recipe's output shows as it runs
    (ROOT / "logs").mkdir(exist_ok=True)

    runs = []            # result ids, in the order their recipes ran
    made = {}            # result id -> (hash, size) of the file this run built
    read_by = {}         # result id -> {entry: hash} of what its recipe read in this run
    hashed = {}          # input path -> (hash, size)

    def content(source):
        """Hash and size of what an entry of `inputs` reads: an input's file, or a result's."""
        if source.input:
            path = ROOT / inputs[source.input].path
            if path not in hashed:
                hashed[path] = digest(path)
            return hashed[path]
        if source.result in made:
            return made[source.result]
        record = status[source.result].record                  # not built in this run: its file holds the recorded bytes
        return record.content_hash, record.size

    def here(rid):
        return rid in made or ((ROOT / results[rid].places[0].file_path).is_file() and status[rid].bytes.state == "present")

    def needs_building(r):
        if r.id not in made:
            if status[r.id].state == "missing" or any(d.level == "error" for d in status[r.id].why):
                return True                                    # no record, or stale in itself
            recorded = {i.entry: i.content_hash for i in status[r.id].record.generated_by.inputs}
        else:
            recorded = read_by[r.id]
        # otherwise only if something it reads no longer has the bytes it was made from
        return any(content(s)[0] != recorded.get(s.entry) for s in r.inputs)

    def build(r):
        for s in r.inputs:                                     # the files it reads have to be here
            if s.result and not here(s.result):
                build(results[s.result])
        check_clean()
        place = r.places[0]
        out = ROOT / place.file_path
        out.parent.mkdir(parents=True, exist_ok=True)
        out.unlink(missing_ok=True)
        read = tuple(api.RecordedInput(s.entry, *content(s)) for s in r.inputs)
        print(f"\n=== {place.address}\n$ {r.command}", flush=True)
        started = now()
        with open(ROOT / "logs" / (place.address.replace("#", ".") + ".log"), "w") as log:
            process = subprocess.Popen(r.command, shell=True, cwd=ROOT, env=env, text=True,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            for line in process.stdout:
                print(line, end="", flush=True)
                log.write(line)
        if process.wait() != 0 or not out.is_file():
            out.unlink(missing_ok=True)
            raise SystemExit(f"{place.address}: the recipe failed (exit code {process.returncode})")
        finished = now()
        made[r.id] = digest(out)
        read_by[r.id] = {i.entry: i.content_hash for i in read}
        runs.append(r.id)
        api.write_records(ROOT, r, *made[r.id], api.Generation(commit=analysis.head, environment=environment, runner=RUNNER,
                                                               inputs=read, started=started, finished=finished))
        print(f"=== {place.address}: {made[r.id][0][:19]}, {made[r.id][1]:,} bytes", flush=True)

    # the results to look at: all of them, or the named outputs and everything they read
    wanted, named = set(results), []
    if targets:
        named = [r.id for r in analysis.results if r.places[0].address.split("#")[0] in targets]
        if len({results[i].places[0].address.split("#")[0] for i in named}) != len(set(targets)):
            raise SystemExit("not every one of these is an output: " + " ".join(targets))
        wanted, stack = set(), list(named)
        while stack:
            rid = stack.pop()
            if rid not in wanted:
                wanted.add(rid)
                stack += [s.result for s in results[rid].inputs if s.result]

    while True:                                                # again after a pass that built something others read
        before = len(runs)
        for r in analysis.results:                             # each comes after every result it reads
            if r.id in wanted and r.command is not None and (needs_building(r) or (r.id in named and not here(r.id))):
                build(r)
        if len(runs) == before:
            break

    counts = {}
    for s in api.status(ROOT).statuses.values():
        counts[s.state] = counts.get(s.state, 0) + 1
    print(f"\n{len(runs)} recipe(s) run; the analysis has " + ", ".join(f"{n} {s}" for s, n in sorted(counts.items())))


if __name__ == "__main__":
    main(sys.argv[1:])
