"""Thin wrapper around the vg binary (tested with vg v1.79.0)."""
from __future__ import annotations

import json
import logging
import os
import re
import shutil
import subprocess
import time
from typing import Dict, Iterator, List, Optional

log = logging.getLogger("pandia")

# giraffe warnings that a tail or connection was not aligned because of a DP size limit (one
# per event: a refused banded global fill also prints "Would need to fill N cells", not counted)
_DP_LIMIT = re.compile(r"Refusing to (?:fill|align)|alignment too big for")


class VGError(RuntimeError):
    """A vg command failed. returncode < 0 means it was killed by that signal (e.g. -9:
    SIGKILL, typically from the kernel out-of-memory killer)."""

    def __init__(self, msg: str, returncode: Optional[int] = None, stderr: str = ""):
        super().__init__(msg)
        self.returncode = returncode
        self.stderr = stderr

    @property
    def out_of_memory(self) -> bool:
        """Killed by SIGKILL (the kernel OOM killer) or failed to allocate memory."""
        return self.returncode == -9 or "bad_alloc" in self.stderr


def _data_limit(nbytes: int):
    """preexec_fn capping the data segment (heap and anonymous mappings) of the child."""
    def f():
        try:
            import resource
            soft, hard = resource.getrlimit(resource.RLIMIT_DATA)
            lim = nbytes if hard == resource.RLIM_INFINITY else min(nbytes, hard)
            resource.setrlimit(resource.RLIMIT_DATA, (lim, hard))
        except (ImportError, ValueError, OSError):
            pass
    return f


def physical_memory() -> int:
    """Bytes of physical memory (0 if unknown)."""
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ValueError, OSError, AttributeError):
        return 0


def find_vg(explicit: Optional[str] = None) -> str:
    for cand in (explicit, os.environ.get("PANDIA_VG"), shutil.which("vg")):
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return os.path.abspath(cand)
    raise VGError("vg binary not found: pass --vg, set PANDIA_VG, or put vg on PATH")


class VG:
    def __init__(self, binary: Optional[str] = None, threads: int = 1):
        self.bin = find_vg(binary)
        self.threads = max(1, int(threads))
        self.snarl_limit = 200
        self.timings: Dict[str, float] = {}
        # address-space cap for vg giraffe (RLIMIT_DATA, bytes; 0 = none): a pathological
        # query then fails with bad_alloc instead of exhausting the machine's memory
        self.giraffe_mem: int = 0
        self.dp_limit_warnings = 0           # giraffe tails/connections refused for DP size

    def version(self) -> str:
        r = subprocess.run([self.bin, "version"], capture_output=True, text=True)
        return r.stdout.splitlines()[0] if r.stdout else "unknown"

    def run(self, args: List[str], out: Optional[str] = None, label: str = "",
            mem_limit: int = 0) -> subprocess.CompletedProcess:
        cmd = [self.bin] + [str(a) for a in args]
        t0 = time.time()
        pre = _data_limit(mem_limit) if mem_limit > 0 else None
        if out:
            with open(out, "wb") as fh:
                r = subprocess.run(cmd, stdout=fh, stderr=subprocess.PIPE, preexec_fn=pre)
        else:
            r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, preexec_fn=pre)
        dt = time.time() - t0
        key = label or args[0]
        self.timings[key] = self.timings.get(key, 0.0) + dt
        if r.returncode != 0:
            text = r.stderr.decode(errors="replace").strip()
            err = text.splitlines()
            why = f"killed by signal {-r.returncode}" if r.returncode < 0 else f"exit {r.returncode}"
            raise VGError(f"vg {args[0]} failed ({why}): {' '.join(cmd)}\n" + "\n".join(err[-20:]),
                          r.returncode, text[-20000:])
        log.debug("vg %s %.2fs", " ".join(str(a) for a in args[:3]), dt)
        return r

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
                max_dp_cells: int = 0) -> None:
        """max_dp_cells > 0 caps the dynamic-programming matrix of any one tail or
        between-seed connection (the presets allow up to 8e9 cells, which can need tens of GB)."""
        args = ["giraffe", "-Z", idx["gbz"], "-d", idx["dist"], "-m", idx["min"], "-z", idx["zip"],
                "-b", preset, "-f", fasta, "-t", self.threads]
        if max_dp_cells and max_dp_cells > 0:
            args += ["--max-dp-cells", int(max_dp_cells)]
        r = self.run(args, out, "giraffe", self.giraffe_mem)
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
