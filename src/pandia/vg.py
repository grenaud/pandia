"""Thin wrapper around the vg binary (tested with vg v1.79.0)."""
from __future__ import annotations

import json
import logging
import os
import shutil
import subprocess
import time
from typing import Dict, Iterator, List, Optional

log = logging.getLogger("pandia")


class VGError(RuntimeError):
    pass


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

    def version(self) -> str:
        r = subprocess.run([self.bin, "version"], capture_output=True, text=True)
        return r.stdout.splitlines()[0] if r.stdout else "unknown"

    def run(self, args: List[str], out: Optional[str] = None, label: str = "") -> subprocess.CompletedProcess:
        cmd = [self.bin] + [str(a) for a in args]
        t0 = time.time()
        if out:
            with open(out, "wb") as fh:
                r = subprocess.run(cmd, stdout=fh, stderr=subprocess.PIPE)
        else:
            r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        dt = time.time() - t0
        key = label or args[0]
        self.timings[key] = self.timings.get(key, 0.0) + dt
        if r.returncode != 0:
            err = r.stderr.decode(errors="replace").strip().splitlines()
            raise VGError(f"vg {args[0]} failed (exit {r.returncode}): {' '.join(cmd)}\n" + "\n".join(err[-20:]))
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

    def giraffe(self, idx: Dict[str, str], fasta: str, out: str, preset: str = "r10") -> None:
        self.run(["giraffe", "-Z", idx["gbz"], "-d", idx["dist"], "-m", idx["min"], "-z", idx["zip"],
                  "-b", preset, "-f", fasta, "-t", self.threads], out, "giraffe")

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
