"""Thin wrapper around the vg binary (tested with vg v1.79.0)."""
from __future__ import annotations

import json
import logging
import os
import re
import shutil
import subprocess
import tempfile
import time
from typing import Dict, Iterator, List, Optional

log = logging.getLogger("pandia")

# giraffe warnings that a tail or connection was not aligned because of a DP size limit (one
# per event: a refused banded global fill also prints "Would need to fill N cells", not counted)
_DP_LIMIT = re.compile(r"Refusing to (?:fill|align)|alignment too big for")


class VGError(RuntimeError):
    """A vg command failed. returncode < 0 means it was killed by that signal (e.g. -9:
    SIGKILL, from the kernel out-of-memory killer or from Pandia's own limits). limit is
    "memory" or "timeout" when Pandia killed it for exceeding one (see VG.run)."""

    def __init__(self, msg: str, returncode: Optional[int] = None, stderr: str = "",
                 limit: Optional[str] = None):
        super().__init__(msg)
        self.returncode = returncode
        self.stderr = stderr
        self.limit = limit

    @property
    def out_of_memory(self) -> bool:
        """Exceeded Pandia's memory cap, killed by SIGKILL (typically the kernel OOM killer)
        or failed to allocate memory."""
        if self.limit is not None:
            return self.limit == "memory"
        return self.returncode == -9 or "bad_alloc" in self.stderr


def _rss_reader(pid: int):
    """Function returning the resident set size (bytes) of process pid, or None where
    /proc is not available (the memory cap is then not enforced)."""
    path = f"/proc/{pid}/statm"
    try:
        page = os.sysconf("SC_PAGE_SIZE")
        open(path).close()
    except (OSError, ValueError, AttributeError):
        return None

    def rss() -> int:
        try:
            with open(path) as fh:
                return int(fh.read().split()[1]) * page
        except (OSError, ValueError, IndexError):
            return 0
    return rss


def physical_memory() -> int:
    """Bytes of physical memory (0 if unknown)."""
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ValueError, OSError, AttributeError):
        return 0


def find_vg(explicit: Optional[str] = None) -> str:
    """The vg binary: --vg if given, else $PANDIA_VG if set, else vg on PATH. A binary that
    is named explicitly must exist and be executable; it is never replaced by another vg. A
    name without a directory part (e.g. "vg") is taken from the current directory if an
    executable file of that name is there, else looked up on PATH. An empty value counts as
    not given."""
    for cand, source in ((explicit, "--vg"), (os.environ.get("PANDIA_VG"), "PANDIA_VG")):
        if cand:
            if os.path.isfile(cand) and os.access(cand, os.X_OK):
                return os.path.abspath(cand)
            found = shutil.which(cand) if os.sep not in cand else None
            if found:
                return os.path.abspath(found)
            raise VGError(f"vg binary given by {source} not found or not executable: {cand}")
    cand = shutil.which("vg")
    if cand:
        return os.path.abspath(cand)
    raise VGError("vg binary not found: pass --vg, set PANDIA_VG, or put vg on PATH")


class VG:
    def __init__(self, binary: Optional[str] = None, threads: int = 1):
        self.bin = find_vg(binary)
        self.threads = max(1, int(threads))
        self.snarl_limit = 200
        self.timings: Dict[str, float] = {}
        # limits for each vg giraffe call (0 = none): resident memory in bytes and wall-clock
        # seconds per query in the call; a call exceeding one is killed (see run)
        self.giraffe_mem: int = 0
        self.giraffe_timeout: float = 0.0
        self.dp_limit_warnings = 0           # giraffe tails/connections refused for DP size

    def version(self) -> str:
        r = subprocess.run([self.bin, "version"], capture_output=True, text=True)
        return r.stdout.splitlines()[0] if r.stdout else "unknown"

    def run(self, args: List[str], out: Optional[str] = None, label: str = "",
            mem_limit: int = 0, timeout: float = 0.0) -> subprocess.CompletedProcess:
        """Run vg; raise VGError if it fails. mem_limit > 0 (bytes) kills it once its resident
        memory exceeds that (checked every 0.2 s; Linux /proc only), timeout > 0 (seconds) once
        it has run that long; either raises VGError with .limit set."""
        cmd = [self.bin] + [str(a) for a in args]
        t0 = time.time()
        limit = None
        if mem_limit > 0 or timeout > 0:
            r, limit = self._run_watched(cmd, out, mem_limit, timeout)
        elif out:
            with open(out, "wb") as fh:
                r = subprocess.run(cmd, stdout=fh, stderr=subprocess.PIPE)
        else:
            r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        dt = time.time() - t0
        key = label or args[0]
        self.timings[key] = self.timings.get(key, 0.0) + dt
        if r.returncode != 0 or limit:
            text = r.stderr.decode(errors="replace").strip()
            err = text.splitlines()
            if limit == "memory":
                why = f"killed: resident memory exceeded the {mem_limit / 2 ** 30:.1f} GB cap"
            elif limit == "timeout":
                why = f"killed: still running after {timeout:g} s"
            else:
                why = f"killed by signal {-r.returncode}" if r.returncode < 0 else f"exit {r.returncode}"
            raise VGError(f"vg {args[0]} failed ({why}): {' '.join(cmd)}\n" + "\n".join(err[-20:]),
                          r.returncode, text[-20000:], limit)
        log.debug("vg %s %.2fs", " ".join(str(a) for a in args[:3]), dt)
        return r

    @staticmethod
    def _run_watched(cmd: List[str], out: Optional[str], mem_limit: int, timeout: float):
        """Run cmd, killing it if it exceeds mem_limit bytes resident or timeout seconds.
        Returns (CompletedProcess, None | "memory" | "timeout")."""
        with tempfile.TemporaryFile() as err, \
                (open(out, "wb") if out else tempfile.TemporaryFile()) as fh:
            p = subprocess.Popen(cmd, stdout=fh, stderr=err)
            rss = _rss_reader(p.pid) if mem_limit > 0 else None
            t0 = time.time()
            limit = None
            try:
                while True:
                    try:
                        p.wait(timeout=0.2)
                        break
                    except subprocess.TimeoutExpired:
                        pass
                    if rss is not None and rss() > mem_limit:
                        limit = "memory"
                    elif timeout > 0 and time.time() - t0 > timeout:
                        limit = "timeout"
                    if limit and p.poll() is not None:
                        limit = None       # it finished on its own since the last wait
                        break
                    if limit:
                        p.kill()
                        p.wait()
                        break
            except BaseException:          # e.g. KeyboardInterrupt: do not leave giraffe running
                p.kill()
                p.wait()
                raise
            err.seek(0)
            stderr = err.read()
            stdout = b""
            if not out:
                fh.seek(0)
                stdout = fh.read()
        return subprocess.CompletedProcess(cmd, p.returncode, stdout, stderr), limit

    # ------------------------------------------------------------- building blocks
    def construct(self, fasta: str, out: str, max_node: int = 32) -> None:
        self.run(["construct", "-r", fasta, "-m", max_node], out, "construct")

    def circularize(self, graph: str, path: str, out: str) -> None:
        # vg circularize only reads protobuf .vg; graphs from vg construct are protobuf.
        self.run(["circularize", "-p", path, graph], out, "circularize")

    def retain_paths(self, graph: str, names_file: str, out: str) -> None:
        """Copy of the graph keeping only the named paths (all nodes and edges kept)."""
        self.run(["paths", "-x", graph, "-r", "-p", names_file], out, "paths")

    def index_for_giraffe(self, graph: str, prefix: str, k: int, w: int) -> Dict[str, str]:
        """GBZ from embedded paths (keeps node IDs, unlike vg autoindex), distance
        index and minimizer+zipcode index."""
        gbz, dist, mn, zp = prefix + ".gbz", prefix + ".dist", prefix + ".min", prefix + ".zip"
        self.run(["gbwt", "-x", graph, "-E", "--gbz-format", "-g", gbz], None, "gbwt")
        # oversized snarls (divergent regions) get hub labeling instead of full distance
        # tables: same alignments, ~10x faster and smaller on divergent graphs
        self.run(["index", "--snarl-limit", self.snarl_limit, "-j", dist, gbz], None, "distindex")
        self.minimizer(gbz, dist, prefix, k, w)
        return {"gbz": gbz, "dist": dist, "min": mn, "zip": zp}

    def minimizer(self, gbz: str, dist: str, prefix: str, k: int, w: int) -> None:
        self.run(["minimizer", "-k", k, "-w", w, "-d", dist, "-z", prefix + ".zip",
                  "-o", prefix + ".min", "-t", self.threads, gbz], None, "minimizer")

    def giraffe(self, idx: Dict[str, str], fasta: str, out: str, preset: str = "r10",
                max_dp_cells: int = 0, n_queries: int = 1) -> None:
        """max_dp_cells > 0 caps the dynamic-programming matrix of any one tail or
        between-seed connection (the presets allow up to 8e9 cells). The call runs under
        self.giraffe_mem and self.giraffe_timeout (x n_queries), see run."""
        timeout = self.giraffe_timeout * max(1, n_queries) if self.giraffe_timeout > 0 else 0.0
        args = ["giraffe", "-Z", idx["gbz"], "-d", idx["dist"], "-m", idx["min"], "-z", idx["zip"],
                "-b", preset, "-f", fasta, "-t", self.threads]
        if max_dp_cells and max_dp_cells > 0:
            args += ["--max-dp-cells", int(max_dp_cells)]
        r = self.run(args, out, "giraffe", self.giraffe_mem, timeout)
        for line in r.stderr.decode(errors="replace").splitlines():
            if _DP_LIMIT.search(line):
                self.dp_limit_warnings += 1
                log.debug("giraffe: %s", line.strip())

    def augment(self, graph: str, gam: str, out: str) -> None:
        # -i embeds the query as a path; -S keeps soft clips so the path spells the whole query
        self.run(["augment", "-i", "-S", "-t", self.threads, graph, gam], out, "augment")

    def chop(self, graph: str, out: str, max_node: int = 32) -> None:
        self.run(["mod", "-X", max_node, graph], out, "chop")

    def to_gfa(self, graph: str, out: str) -> None:
        self.run(["convert", "-f", graph], out, "gfa")

    def gam_records(self, gam: str) -> Iterator[dict]:
        r = self.run(["view", "-a", gam], None, "view")
        for line in r.stdout.decode().splitlines():
            line = line.strip()
            if line:
                yield json.loads(line)
