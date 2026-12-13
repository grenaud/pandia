import random

import numpy as np
import pytest

from pandia.graph import PathIndex, input_to_path, locate, path_to_input, project
from pandia.kmers import KmerProfile, distance_matrix, kmer_codes, relative_strand
from pandia.seqio import revcomp, rotate
from pandia.tree import ladder_order, ladderize, midpoint_root, neighbor_joining


def rseq(n, seed=0):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def mutate(s, rate, seed=1):
    rng = random.Random(seed)
    return "".join(rng.choice([b for b in "ACGT" if b != c]) if rng.random() < rate else c for c in s)


# ---------------------------------------------------------------- k-mers
def test_kmer_profile_rotation_and_strand_invariant():
    s = rseq(3000)
    a = KmerProfile(s, 11)
    for t in (rotate(s, 1234), revcomp(s), revcomp(rotate(s, 77))):
        b = KmerProfile(t, 11)
        assert np.array_equal(a.canon, b.canon)


def test_kmer_codes_revcomp_consistency():
    s = rseq(200, 3)
    f, r = kmer_codes(s, 7, circular=False)
    f2, r2 = kmer_codes(revcomp(s), 7, circular=False)
    assert set(f.tolist()) == set(r2.tolist())
    assert set(r.tolist()) == set(f2.tolist())


def test_kmer_skips_non_acgt():
    f, _ = kmer_codes("ACGTNACGTACGT", 4, circular=False)
    assert len(f) == 6   # 10 windows, 4 of which contain the N


def test_relative_strand():
    s = rseq(5000, 5)
    t = mutate(s, 0.05)
    a, b = KmerProfile(s, 11), KmerProfile(revcomp(rotate(t, 999)), 11)
    st, cis, trans = relative_strand(a, b)
    assert st == "-" and trans > 10 * max(cis, 1)


def test_distance_monotone_with_divergence():
    s = rseq(8000, 7)
    profs = [KmerProfile(x, 11) for x in (s, mutate(s, 0.01, 2), mutate(s, 0.05, 3), mutate(s, 0.15, 4))]
    D = distance_matrix(profs)
    assert D[0, 1] < D[0, 2] < D[0, 3]
    assert np.allclose(D, D.T)


# ---------------------------------------------------------------- tree
def test_nj_recovers_additive_tree_and_order():
    # ((A:1,B:2):1,(C:4,D:8):1) additive distances
    names = ["A", "B", "C", "D"]
    D = np.array([[0, 3, 7, 11], [3, 0, 8, 12], [7, 8, 0, 12], [11, 12, 12, 0]], float)
    order, root = ladder_order(D, names, "branch")
    assert sorted(order) == names
    # A and B are siblings, C and D are siblings
    pos = {n: i for i, n in enumerate(order)}
    assert abs(pos["A"] - pos["B"]) == 1 and abs(pos["C"] - pos["D"]) == 1
    # midpoint root lies on D's branch; following shorter branches gives A, B, C, D
    assert order == ["A", "B", "C", "D"]


def test_ladder_shorter_branch_left():
    from pandia.tree import Node
    root = Node(children=[Node("x", length=5.0), Node(children=[Node("a", length=2.0), Node("b", length=1.0)], length=1.0)])
    ladderize(root, "branch")
    assert root.leaves() == ["b", "a", "x"]
    ladderize(root, "height")
    assert root.leaves() == ["b", "a", "x"]


def test_nj_small_inputs():
    order, root = ladder_order(np.zeros((2, 2)), ["a", "b"])
    assert sorted(order) == ["a", "b"]
    order, root = ladder_order(np.array([[0, 1, 2], [1, 0, 2], [2, 2, 0]], float), ["a", "b", "c"])
    assert sorted(order) == ["a", "b", "c"]


# ---------------------------------------------------------------- locate / projection
@pytest.mark.parametrize("strand", ["+", "-"])
def test_locate_and_coordinate_maps(strand):
    s = rseq(2000, 11)
    r = 777
    X = s if strand == "+" else revcomp(s)
    path = rotate(X, r)
    st, rr = locate(path, s)
    assert (st, rr) == (strand, r)
    for i in (0, 1, 500, 1999):
        assert path_to_input(input_to_path(i, st, rr, len(s)), st, rr, len(s)) == i
        # path base must equal the input base (complemented on the reverse strand)
        b = path[input_to_path(i, st, rr, len(s))]
        exp = s[i] if strand == "+" else revcomp(s[i])
        assert b == exp


def test_locate_ignores_n():
    s = rseq(1500, 12)
    s_n = s[:100] + "N" + s[101:]
    st, rr = locate(rotate(s, 300), s_n)
    assert (st, rr) == ("+", 300)


def _toy_paths():
    # nodes 1..4 of length 10 each; backbone B = 1+ 2+ 3+ 4+, S = reverse traversal rotated
    nl = {1: 10, 2: 10, 3: 10, 4: 10}
    B = PathIndex.build("B", [(1, "+"), (2, "+"), (3, "+"), (4, "+")], nl)
    S = PathIndex.build("S", [(2, "-"), (1, "-"), (4, "-"), (3, "-")], nl)
    return nl, B, S


def test_project_reverse_path():
    nl, B, S = _toy_paths()
    pr = project(B, 0, S, nl)          # first base of node 1 (forward offset 0)
    assert pr.strand == "-"
    # S traverses node 1 reverse at S coords 10..19; forward offset 0 is the last base -> 19
    assert pr.pos == 19 and pr.extrapolated == 0
    pr = project(B, 25, S, nl)          # node 3 forward offset 5; S has node 3 at 30..39 reversed -> 34
    assert pr.pos == 34


def test_project_extrapolates_over_missing_node():
    nl = {1: 10, 2: 10, 3: 10}
    B = PathIndex.build("B", [(1, "+"), (2, "+"), (3, "+")], nl)
    S = PathIndex.build("S", [(1, "+"), (3, "+")], nl)   # S lacks node 2 (deletion)
    pr = project(B, 12, S, nl)          # inside node 2, 3 bp after node 1's last base
    assert pr.strand == "+"
    assert pr.extrapolated == 3 and pr.pos == (9 + 3) % S.length


# ---------------------------------------------------------------- regressions from review
from pandia.kmers import frame_offset, minority_strand_run  # noqa: E402
from pandia.tree import _nwk_label, neighbor_joining as _nj  # noqa: E402


@pytest.mark.parametrize("indel_at", [500, 3000, 6000, 9000])
@pytest.mark.parametrize("strand", ["+", "-"])
def test_frame_offset_with_large_indel(indel_at, strand):
    s = rseq(12000, 21)
    t = mutate(s, 0.03, 22)
    t = t[:indel_at] + rseq(400, 23) + t[indel_at:]          # 400 bp insertion in q
    # homologous base of frame position 0 is t[0]
    q = rotate(t, 5000)
    true_q0 = (0 - 5000) % len(t)
    if strand == "-":
        q = revcomp(q)
    st, q0, _ = frame_offset(s, q, 15)
    assert st == strand
    assert q0 == true_q0          # index in q (+) or in revcomp(q) (-)


def test_locate_tolerates_iupac_resolution():
    s = rseq(3000, 31)
    s_amb = s[:1000] + "R" + s[1001:2000] + "Y" + s[2001:]
    path = rotate(s, 1234)
    path = path[:10] + ("A" if path[10] != "A" else "C") + path[11:]   # one extra vg-made mismatch
    st, rr = locate(path, s_amb)
    assert (st, rr) == ("+", 1234)


def test_minority_strand_run_detects_partial_inversion():
    s = rseq(16000, 41)
    t = mutate(s, 0.02, 42)
    t_inv = t[:5000] + revcomp(t[5000:7000]) + t[7000:]
    run = minority_strand_run(t_inv, s, k=15)
    assert 1500 <= run <= 2600
    assert minority_strand_run(t, s, k=15) == 0


def test_nj_negative_branch_goes_to_sister():
    D = np.array([[0, 1, 5, 5], [1, 0, 6, 6], [5, 6, 0, 2], [5, 6, 2, 0]], float) * 1.0
    D[0, 2] = D[2, 0] = 0.5          # non-additive: forces a negative estimate
    adj = _nj(D, list("abcd"))
    for v, nbrs in adj.items():
        assert all(w >= 0 for _, w in nbrs)


def test_newick_escape():
    assert _nwk_label("it's x") == "'it''s x'"


def test_graph_seq_resolves_ambiguity_compatibly():
    from pandia.seqio import graph_seq, _IUPAC
    s = "ACGTNNNNRYSWKMBDHVacgtn"
    g = graph_seq(s)
    assert len(g) == len(s) and set(g) <= set("ACGT")
    for a, b in zip(s.upper(), g):
        assert b == a if a in "ACGT" else b in _IUPAC[a]
    assert graph_seq("ACGT") == "ACGT"


def _aln(identity, aligned, score=0, mapped=True, qlen=1000):
    from pandia.gam import AlnSummary
    return AlnSummary("q", qlen, identity, score, aligned, 0, qlen - aligned, 0, aligned, mapped)


def test_better_prefers_usable_identity_over_length():
    from pandia.pipeline import _better
    good_short = _aln(0.80, 880)
    junk_long = _aln(0.42, 950)
    assert _better(good_short, junk_long, 0.5)
    assert not _better(junk_long, good_short, 0.5)
    # both usable: more aligned bases wins
    assert _better(_aln(0.7, 950), _aln(0.9, 880), 0.5)
    assert _better(_aln(0.3, 10), _aln(0.0, 0, mapped=False), 0.5)


def test_path_components():
    from pandia.graph import Graph
    from pandia.pipeline import _path_components
    seqs = {i: "ACGT" for i in range(1, 8)}
    G = Graph(seqs)
    nl = G.node_len
    G.paths = {"a": PathIndex.build("a", [(1, "+"), (2, "+")], nl),
               "b": PathIndex.build("b", [(2, "-"), (3, "+")], nl),
               "c": PathIndex.build("c", [(4, "+"), (5, "+")], nl),
               "d": PathIndex.build("d", [(5, "+"), (6, "+")], nl),
               "e": PathIndex.build("e", [(7, "+")], nl)}
    lab = _path_components(G, list("abcde"))
    assert lab["a"] == lab["b"] and lab["c"] == lab["d"]
    assert len({lab["a"], lab["c"], lab["e"]}) == 3
    assert lab["a"] == 0


def test_haplotype_subset_seeds_then_nearest_round_robin():
    import types
    import numpy as np
    from pandia.pipeline import Options, Pandia
    n = 8
    D = np.full((n, n), 0.5)
    for j, d in zip(range(1, 6), (0.01, 0.02, 0.03, 0.04, 0.05)):   # nearest to 6
        D[6, j] = D[j, 6] = d
    D[7, 5] = D[5, 7] = 0.001                                         # nearest to 7
    ids = [f"s{i}" for i in range(n)]
    stub = types.SimpleNamespace(o=Options(max_haplotypes=4), frames={j: "" for j in range(6)},
                                 D=D, _seed_ids=["s0"])
    assert Pandia._haplotype_subset(stub, [6, 7], ids) == ["s0", "s1", "s5", "s2"]
    stub.o = Options(max_haplotypes=6)
    assert Pandia._haplotype_subset(stub, [6, 7], ids) is None     # every placed path fits
    stub.o = Options(max_haplotypes=0)
    assert Pandia._haplotype_subset(stub, [6], ids) is None


# ---------------------------------------------------------------- command line (no vg needed)
def test_cli_requires_input_and_output(capsys):
    from pandia.cli import build_parser
    p = build_parser()
    with pytest.raises(SystemExit) as e:
        p.parse_args(["-o", "out/mito"])
    assert e.value.code == 2
    assert "-i/--input" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        p.parse_args(["-i", "in.fasta"])
    assert "-o/--output" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        p.parse_args(["in.fasta", "-o", "out/mito"])      # no positional input any more
    a = p.parse_args(["-i", "in.fasta", "-o", "out/mito"])
    assert (a.input, a.output) == ("in.fasta", "out/mito")


def test_cli_output_prefix_not_directory(tmp_path, capsys):
    import os
    from pandia.cli import main
    from pandia.pipeline import check_prefix, output_paths
    for bad in (str(tmp_path), str(tmp_path) + os.sep, "newdir" + os.sep):
        with pytest.raises(ValueError, match="prefix"):
            check_prefix(bad)
        with pytest.raises(SystemExit) as e:               # rejected before vg is looked up
            main(["-i", "in.fasta", "-o", bad, "--vg", "/nonexistent/vg"])
        assert e.value.code == 2
        assert "-o is a prefix" in capsys.readouterr().err
    check_prefix(str(tmp_path / "mito"))
    check_prefix("mito")
    paths = output_paths("out/mito")
    assert sorted(paths.values()) == sorted(
        ["out/mito.fasta", "out/mito.report.tsv", "out/mito.tree.nwk", "out/mito.order.txt",
         "out/mito.distances.tsv", "out/mito.gfa", "out/mito.run.json"])


def test_cli_output_must_not_overwrite_input_or_directory(tmp_path, capsys, caplog):
    import os
    from pandia.cli import build_parser, main
    from pandia.pipeline import check_prefix
    inp = tmp_path / "genomes.fasta"
    inp.write_text(">a\nACGT\n")
    prefix = str(tmp_path / "genomes")
    with pytest.raises(ValueError, match="overwrite the input"):
        check_prefix(prefix, (str(inp),))
    rel = os.path.relpath(prefix)                          # same file through another spelling
    with pytest.raises(ValueError, match="overwrite the input"):
        check_prefix(rel, (str(inp),))
    with pytest.raises(SystemExit) as e:                   # rejected before vg is looked up
        main(["-i", str(inp), "-o", prefix, "--vg", "/nonexistent/vg"])
    assert e.value.code == 2
    assert "overwrite the input" in capsys.readouterr().err
    check_prefix(str(tmp_path / "out"), (str(inp),))
    os.mkdir(tmp_path / "x.gfa")                           # a derived output path is a directory
    with pytest.raises(ValueError, match="existing directory"):
        check_prefix(str(tmp_path / "x"))
    with pytest.raises(SystemExit):                        # no ambiguous/abbreviated options
        build_parser().parse_args(["-i", "in.fasta", "--out", "out/mito"])
    # a prefix with a FASTA extension is accepted, with a warning (fails later at vg lookup)
    from pandia.vg import VGError
    with caplog.at_level("WARNING", logger="pandia"), pytest.raises(VGError):
        main(["-i", str(inp), "-o", str(tmp_path / "res.fasta"), "--vg", "/nonexistent/vg"])
    assert "res.fasta.fasta" in caplog.text


def test_find_vg_never_replaces_an_explicit_binary(tmp_path, monkeypatch):
    """--vg and $PANDIA_VG must name a usable binary; a wrong one is an error, not a silent
    fallback to another vg on PATH (which may be a different version)."""
    import os
    from pandia.vg import VGError, find_vg
    bindir = tmp_path / "bin"
    bindir.mkdir()
    on_path = bindir / "vg"
    other = tmp_path / "vg-1.79"
    not_exec = tmp_path / "vg-noexec"
    for f, mode in ((on_path, 0o755), (other, 0o755), (not_exec, 0o644)):
        f.write_text("#!/bin/sh\n")
        f.chmod(mode)
    monkeypatch.setenv("PATH", str(bindir))
    monkeypatch.delenv("PANDIA_VG", raising=False)
    assert find_vg() == str(on_path)                         # PATH as the last resort
    assert find_vg(str(other)) == str(other)
    for bad in (str(tmp_path / "missing"), str(not_exec), str(tmp_path)):
        with pytest.raises(VGError, match="--vg"):
            find_vg(bad)
    monkeypatch.setenv("PANDIA_VG", str(other))
    assert find_vg() == str(other)                           # $PANDIA_VG before PATH
    assert find_vg(str(on_path)) == str(on_path)             # --vg before $PANDIA_VG
    monkeypatch.setenv("PANDIA_VG", str(tmp_path / "missing"))
    with pytest.raises(VGError, match="PANDIA_VG"):
        find_vg()
    assert find_vg(str(other)) == str(other)                 # a valid --vg overrides it
    monkeypatch.delenv("PANDIA_VG")
    monkeypatch.chdir(tmp_path)
    assert find_vg("vg-1.79") == str(other)                  # a file in the cwd, made absolute
    assert find_vg("vg") == str(on_path)                     # a bare name is looked up on PATH
    monkeypatch.setenv("PANDIA_VG", "vg")
    assert find_vg() == str(on_path)
    monkeypatch.delenv("PANDIA_VG")
    for bad in ("nosuch-vg", "vg-noexec", os.path.join(".", "nosuch-vg")):
        with pytest.raises(VGError, match="--vg"):
            find_vg(bad)
    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    with pytest.raises(VGError, match="--vg"):
        find_vg("vg")
    with pytest.raises(VGError, match="not found"):
        find_vg()


# ---------------------------------------------------------------- ambiguity codes
@pytest.mark.parametrize("seed", range(40))
def test_graph_seq_invariant_to_rotation_and_strand(seed):
    """The graph sequence of a genome must not depend on the rotation or strand in which it
    is given: resolving the input and then rotating/flipping it into a common frame gives
    the same sequence as resolving the rotated/flipped input."""
    from pandia.seqio import graph_seq, _IUPAC
    rng = random.Random(seed)
    L = rng.randint(50, 3000)
    s = list(rseq(L, seed + 100))
    codes = "".join(_IUPAC) + "nrywsU-X"
    for _ in range(rng.randint(1, 30)):                  # scattered codes and N runs
        p = rng.randrange(L)
        run = rng.choice([1, 1, 1, 5, 40])
        c = rng.choice(codes)
        for x in range(p, min(L, p + run)):
            s[x] = c
    s = "".join(s)
    g = graph_seq(s)
    assert len(g) == L and set(g) <= set("ACGT")
    for a, b in zip(s.upper(), g):
        a = {"U": "T"}.get(a, a)
        assert b == a if a in "ACGT" else b in _IUPAC.get(a, "ACGT")
    for _ in range(5):
        r = rng.randrange(L)
        assert graph_seq(rotate(s, r)) == rotate(g, r)
        assert graph_seq(revcomp(rotate(s, r))) == revcomp(rotate(g, r))


def test_graph_seq_complementary_codes_resolve_complementarily():
    from pandia.seqio import graph_seq
    s = rseq(500, 7)
    s = s[:100] + "R" + s[101:200] + "NNNN" + s[204:300] + "S" + s[301:]
    g, h = graph_seq(s), graph_seq(revcomp(s))
    assert h == revcomp(g)
    assert h[len(s) - 1 - 100] == {"A": "T", "G": "C"}[g[100]]      # R -> A|G, Y -> T|C


def test_graph_seq_self_complementary_circle_is_the_documented_exception():
    """All-N (its own reverse complement everywhere): resolved to valid bases, but no strand
    can be preferred, so strand invariance cannot hold there (documented in graph_seq)."""
    from pandia.seqio import graph_seq
    g = graph_seq("N" * 40)
    assert len(g) == 40 and set(g) <= set("ACGT")
    assert graph_seq("N" * 40) == g


# ---------------------------------------------------------------- start check
from pandia.kmers import flank_start_offsets, frame_offset, local_start_offset  # noqa: E402


def _diverged(s, seed, fast=(4000, 8000)):
    """Mutate s at 12% except in `fast` (1%): k-mer anchors are then dense far from the start."""
    a, b = fast
    return mutate(s[:a], 0.12, seed) + mutate(s[a:b], 0.01, seed + 1) + mutate(s[b:], 0.12, seed + 2)


def test_local_start_offset_ignores_length_change_far_from_start():
    s = rseq(16000, 51)
    t = _diverged(s, 52)
    t = t[:4000] + rseq(700, 53) + t[4000:]           # 700 bp longer region far from the start
    lo = local_start_offset(s, t)
    assert lo is not None and abs(lo[0]) <= 5
    # global diagonal voting is dominated by the well-conserved block past the insertion
    st, q0, _ = frame_offset(s, t, 15)
    assert st == "+" and abs(q0 - 700) <= 5


@pytest.mark.parametrize("shift", [400, -400, 1500])
def test_local_start_offset_detects_real_displacement(shift):
    s = rseq(16000, 61)
    t = _diverged(s, 62)
    t = t[:4000] + rseq(700, 63) + t[4000:]
    q = rotate(t, -shift)            # q starts `shift` bp before the base homologous to s[0]
    lo = local_start_offset(s, q)
    assert lo is not None and abs(lo[0] - shift) <= 5


def test_local_start_offset_no_local_evidence():
    assert local_start_offset(rseq(16000, 71), rseq(16000, 72)) is None


def test_check_starts_flags_only_real_displacements():
    import types
    from pandia.pipeline import Options, Pandia, SeqResult
    from pandia.seqio import Record
    root = rseq(16000, 81)
    seqs = []
    for x in range(5):
        t = _diverged(root, 90 + 10 * x)
        if x % 2:
            t = t[:4000] + rseq(300 * x, 200 + x) + t[4000:]   # length differences far from the start
        seqs.append(t)
    seqs[4] = rotate(seqs[4], -400)                          # a genuinely displaced start
    recs = [Record(f"s{x}", f"s{x}", t) for x, t in enumerate(seqs)]
    res = [SeqResult(name=r.name, index=x, cut=0, strand="+") for x, r in enumerate(recs)]
    stub = types.SimpleNamespace(o=Options(), D=np.ones((5, 5)) - np.eye(5))
    Pandia._check_starts(stub, recs, res)
    assert [r.note.startswith("start disagrees") for r in res] == [False] * 4 + [True]
    assert abs(int(res[4].kmer_start_diff) - 400) <= 5
    assert all(abs(int(r.kmer_start_diff)) <= 5 for r in res[:4])
    assert stub.n_start_flags == 1


def _run_check_starts(seqs, D=None, **kw):
    import types
    from pandia.pipeline import Options, Pandia, SeqResult
    from pandia.seqio import Record
    n = len(seqs)
    recs = [Record(f"s{x}", f"s{x}", t) for x, t in enumerate(seqs)]
    res = [SeqResult(name=r.name, index=x) for x, r in enumerate(recs)]
    stub = types.SimpleNamespace(o=Options(), D=np.ones((n, n)) - np.eye(n) if D is None else D)
    Pandia._check_starts(stub, recs, res, **kw)
    return res, stub


def test_check_starts_ignores_mirrored_inversions_at_the_start():
    """Two relatives whose partial inversions both span the start (with different centers)
    share a collinear but displaced k-mer cluster there, on both sides of the start; the
    other relatives keep the median at 0, so neither start is flagged."""
    root = rseq(16000, 301)

    def inv(t, a, b):                  # invert circular segment [a, b) (a may be negative)
        u = rotate(t, a)
        return rotate(revcomp(u[:b - a]) + u[b - a:], -a)

    seqs = [mutate(root, 0.02, 310 + x) for x in range(4)]
    seqs[0] = inv(seqs[0], -1000, 1000)
    seqs[1] = inv(seqs[1], -700, 1500)
    assert local_start_offset(seqs[1], seqs[0])[0] not in range(-250, 251)   # spurious local cluster
    D = np.ones((4, 4)) - np.eye(4)
    D[0, 1] = D[1, 0] = 0.1
    res, _ = _run_check_starts(seqs, D)
    assert not any(r.note.startswith("start disagrees") for r in res)
    assert all(abs(int(r.kmer_start_diff)) <= 5 for r in res)


@pytest.mark.parametrize("shift", [400, -400, 800])
def test_check_starts_detects_displacement_masked_by_length_change(shift):
    """A real displacement plus an equal length change far from the start: the
    whole-sequence estimate is ~0, but both sides of the start agree on the displacement."""
    root = rseq(16000, 81)
    seqs = [_diverged(root, 90 + 10 * x) for x in range(5)]
    t = seqs[4]
    t = t[:3600] + t[3600 + shift:] if shift > 0 else t[:3600] + rseq(-shift, 85) + t[3600:]
    seqs[4] = rotate(t, -shift)
    assert abs(_signed_q0(frame_offset(seqs[0], seqs[4]), len(seqs[4]))) <= 5     # masked globally
    res, stub = _run_check_starts(seqs)
    assert [r.note.startswith("start disagrees") for r in res] == [False] * 4 + [True]
    assert abs(int(res[4].kmer_start_diff) - shift) <= 5
    assert stub.n_start_flags == 1


def _signed_q0(fo, L):
    return fo[1] if fo[1] <= L // 2 else fo[1] - L


def test_flank_start_offsets_disagree_on_indel_at_the_cut():
    s = rseq(16000, 91)
    q = _diverged(s, 92)[:-300]                     # q lacks the 300 bp just before the start
    left, right = flank_start_offsets(s, q)
    assert abs(left - 300) <= 5 and abs(right) <= 5


def test_local_evidence_requires_non_overlapping_anchors():
    """A single chance match of a few bp more than k must not pass as several anchors."""
    hits = sum(local_start_offset(rseq(16000, 1000 + x), rseq(16000, 5000 + x), k=11) is not None
               for x in range(60))
    assert hits == 0
    s = rseq(16000, 95)
    t = rseq(16000, 96)
    t = t[:500] + s[100:118] + t[518:]               # one 18 bp exact match near both starts
    assert local_start_offset(s, t, k=11) is None


def test_check_starts_notes_missing_local_evidence():
    """Homologous sequences whose start regions are unrelated: no flag, but a note."""
    root = rseq(16000, 401)
    seqs = [rseq(1600, 410 + x) + mutate(root[1600:-1600], 0.02, 420 + x) + rseq(1600, 430 + x)
            for x in range(3)]
    res, stub = _run_check_starts(seqs)
    assert all(r.kmer_start_diff == "NA" for r in res)
    assert all("start not checked (no local k-mer evidence" in r.note for r in res)
    assert stub.n_start_flags == 0


# ---------------------------------------------------------------- giraffe failures (vg mocked)
class _FakeVG:
    """Stands in for pandia.vg.VG: giraffe 'aligns' every query perfectly unless the call
    contains a query in `bad` (or bad_at says so for its minimizer file), then it fails
    like an out-of-memory kill."""

    def __init__(self, bad=(), probe_fails=False, bad_at=None):
        self.bad, self.probe_fails, self.bad_at = set(bad), probe_fails, bad_at
        self.calls = []

    def giraffe(self, idx, fasta, out, preset="r10", max_dp_cells=0, n_queries=1):
        from pandia.vg import VGError
        names = [ln[1:].strip() for ln in open(fasta) if ln.startswith(">")]
        self.calls.append((names, idx["min"], max_dp_cells))
        fail = any(n in self.bad or (self.bad_at and self.bad_at(n, idx)) for n in names) or \
            (self.probe_fails and "pandia_probe" in names)
        if fail:
            raise VGError("vg giraffe failed (killed by signal 9)", -9)
        with open(out, "w") as fh:
            fh.write("\n".join(names))

    def gam_records(self, gam):
        for n in open(gam).read().split():
            yield {"name": n, "identity": 0.97, "score": 900,
                   "path": {"mapping": [{"position": {"node_id": 1},
                                         "edit": [{"from_length": 1000, "to_length": 1000}]}]}}

    def minimizer(self, gbz, dist, prefix, k, w):
        pass


def _stub_pandia(fake, **opts):
    from pandia.pipeline import Options, Pandia
    p = Pandia.__new__(Pandia)
    p.o = Options(**opts)
    p.vg = fake
    p.giraffe_failures = {}
    p._names = {f"q{i}": f"seq{i}" for i in range(10)}
    p._probe = "ACGT" * 250
    return p


_IDX = {"gbz": "g.gbz", "dist": "g.dist", "min": "g.min", "zip": "g.zip"}


def test_giraffe_batch_failure_retries_each_query_alone(tmp_path, caplog):
    fake = _FakeVG(bad={"q1"})
    p = _stub_pandia(fake)
    qs = {"q0": "A" * 1000, "q1": "C" * 1000, "q2": "G" * 1000}
    got = p._giraffe(_IDX, qs, str(tmp_path), "1_0a", rung="round 1, minimizer k=19")
    assert set(got) == {"q0", "q2"} and got["q0"][0].mapped
    assert [c[0] for c in fake.calls] == [["q0", "q1", "q2"], ["q0"], ["q1"], ["q2"]]
    assert p.giraffe_failures == {"q1": ["killed by signal 9, likely out of memory"]}
    assert "vg giraffe failed on seq1 (round 1, minimizer k=19)" in caplog.text
    assert all(c[2] == p.o.max_dp_cells > 0 for c in fake.calls)   # the cap is passed on


def test_giraffe_single_query_failure_is_no_alignment_if_probe_aligns(tmp_path):
    fake = _FakeVG(bad={"q0"})
    p = _stub_pandia(fake)
    assert p._giraffe(_IDX, {"q0": "A" * 1000}, str(tmp_path), "1_0a") == {}
    assert [c[0] for c in fake.calls] == [["q0"], ["pandia_probe"]]
    assert list(p.giraffe_failures) == ["q0"]


def test_giraffe_systemic_failure_raises_original_error(tmp_path):
    from pandia.vg import VGError
    fake = _FakeVG(bad={"q0", "q1"}, probe_fails=True)
    p = _stub_pandia(fake)
    with pytest.raises(VGError) as e:
        p._giraffe(_IDX, {"q0": "A" * 1000, "q1": "C" * 1000}, str(tmp_path), "1_0a")
    assert e.value.returncode == -9
    assert [c[0] for c in fake.calls] == [["q0", "q1"], ["q0"], ["q1"], ["pandia_probe"]]
    assert p.giraffe_failures == {}
    # tolerate=False (motif alignment) raises at once
    fake2 = _FakeVG(bad={"motif"})
    with pytest.raises(VGError):
        _stub_pandia(fake2)._giraffe(_IDX, {"motif": "A" * 100}, str(tmp_path), "motif", tolerate=False)
    assert len(fake2.calls) == 1


def test_align_batch_failed_query_goes_down_the_ladder(tmp_path):
    # q1 kills giraffe with the default minimizers only: the k=15 rung aligns it
    fake = _FakeVG(bad_at=lambda n, idx: n == "q1" and idx["min"] == "g.min")
    p = _stub_pandia(fake, prerotate="never")
    out = p._align_batch({"q0": "A" * 1000, "q1": "C" * 1000}, _IDX, "g.vg", str(tmp_path), 3,
                         str(tmp_path / "idx3"))
    assert out["q0"][0].mapped and out["q0"][4] == 19
    assert out["q1"][0].mapped and out["q1"][4] == 15
    assert list(p.giraffe_failures) == ["q1"]


def test_align_batch_query_that_always_fails_is_bounded(tmp_path):
    fake = _FakeVG(bad={"q1"})
    p = _stub_pandia(fake, prerotate="never")
    out = p._align_batch({"q0": "A" * 1000, "q1": "C" * 1000}, _IDX, "g.vg", str(tmp_path), 3,
                         str(tmp_path / "idx3"))
    assert out["q0"][0].mapped
    assert out["q1"][0] is None and out["q1"][4] == 13         # no alignment at any rung
    # one batch call + one call per query on the first rung, then on every later rung one own
    # call and a probe (to tell a failing query from a failing giraffe)
    assert [c[0] for c in fake.calls[3:]] == [["q1"], ["pandia_probe"]] * len(p.o.retry_k)
    assert len(p.giraffe_failures["q1"]) == 1 + len(p.o.retry_k)


def test_vg_giraffe_passes_dp_cap_and_memory_cap(monkeypatch):
    import types
    from pandia.vg import VG
    v = VG.__new__(VG)
    v.threads, v.giraffe_mem, v.giraffe_timeout, v.dp_limit_warnings = 2, 3 << 30, 10.0, 0
    seen = []
    err = (b"warning[MinimizerMapper::align_sequence_between]: error:[BandedGlobalAligner] Would need "
           b"to fill 3955430325407 cells but limited to 100000000\n"
           b"warning[MinimizerMapper::find_link_alignment]: BGA alignment too big for 278 bp connection\n"
           b"warning[vg::Watchdog]: slow\n")
    monkeypatch.setattr(v, "run", lambda args, out=None, label="", mem_limit=0, timeout=0.0:
                        seen.append((args, mem_limit, timeout)) or types.SimpleNamespace(stderr=err),
                        raising=False)
    v.giraffe(_IDX, "q.fa", "q.gam", "r10", 1234, n_queries=3)
    v.giraffe(_IDX, "q.fa", "q.gam", "r10", 0)
    assert seen[0][0][-2:] == ["--max-dp-cells", 1234] and seen[0][1] == 3 << 30
    assert seen[0][2] == 30.0 and seen[1][2] == 10.0            # timeout per query in the call
    assert "--max-dp-cells" not in seen[1][0]
    assert v.dp_limit_warnings == 2


def _py_vg():
    import sys
    from pandia.vg import VG
    v = VG.__new__(VG)
    v.bin, v.timings = sys.executable, {}
    return v


@pytest.mark.skipif(not __import__("os").path.exists("/proc/self/statm"), reason="needs /proc")
def test_vg_run_kills_a_call_over_the_resident_memory_cap(tmp_path):
    from pandia.vg import VGError
    v = _py_vg()
    grow = "import time\nx = []\nfor _ in range(40):\n    x.append(bytearray(10 << 20)); time.sleep(0.05)\ntime.sleep(30)"
    with pytest.raises(VGError) as e:
        v.run(["-c", grow], str(tmp_path / "o"), "giraffe", mem_limit=150 << 20)
    assert e.value.limit == "memory" and e.value.out_of_memory and e.value.returncode == -9
    assert "resident memory exceeded" in str(e.value)
    # reserving address space (as giraffe does per thread) without touching it is not counted
    reserve = "import mmap\nm = mmap.mmap(-1, 1 << 30)\nprint('ok')"
    assert v.run(["-c", reserve], None, "x", mem_limit=150 << 20).stdout.strip() == b"ok"


def test_vg_run_timeout_and_plain_failures(tmp_path):
    from pandia.vg import VGError
    v = _py_vg()
    with pytest.raises(VGError) as e:
        v.run(["-c", "import time; time.sleep(30)"], str(tmp_path / "o"), "giraffe", timeout=0.5)
    assert e.value.limit == "timeout" and not e.value.out_of_memory
    # a watched call that fails on its own keeps its exit code and stderr; output goes to out
    with pytest.raises(VGError) as e:
        v.run(["-c", "import sys; print('x'); sys.stderr.write('boom'); sys.exit(3)"],
              str(tmp_path / "o"), "giraffe", mem_limit=1 << 30, timeout=30)
    assert e.value.limit is None and e.value.returncode == 3 and e.value.stderr == "boom"
    assert open(tmp_path / "o").read() == "x\n"
    r = v.run(["-c", "print('fine')"], None, "x", mem_limit=1 << 30, timeout=30)
    assert r.returncode == 0 and r.stdout == b"fine\n"


def test_giraffe_mem_default_and_failure_reasons():
    from pandia.pipeline import _vg_why, giraffe_mem_bytes
    from pandia.vg import VGError
    assert 0 < giraffe_mem_bytes(None) <= 16 << 30
    assert giraffe_mem_bytes(0) == 0 and giraffe_mem_bytes(2.5) == int(2.5 * 2 ** 30)
    assert _vg_why(VGError("x", -9)) == "killed by signal 9, likely out of memory"
    assert _vg_why(VGError("x", -9, limit="memory")) == "exceeded the giraffe memory cap"
    assert _vg_why(VGError("x", -9, limit="timeout")) == "exceeded the giraffe time limit"
    assert _vg_why(VGError("x", 134, "Unhandled exception of type St9bad_alloc")) == "exit 134, out of memory"
    assert _vg_why(VGError("x", 1, "error: no such file")) == "exit 1"


def test_cli_giraffe_mem(capsys):
    from pandia.cli import build_parser
    p = build_parser()
    assert p.parse_args(["-i", "a.fa", "-o", "o", "--giraffe-mem", "4"]).giraffe_mem == 4.0
    assert p.parse_args(["-i", "a.fa", "-o", "o"]).giraffe_mem is None
    assert p.parse_args(["-i", "a.fa", "-o", "o"]).giraffe_timeout == 0
    assert p.parse_args(["-i", "a.fa", "-o", "o", "--giraffe-timeout", "600"]).giraffe_timeout == 600
    for opt in ("--giraffe-mem", "--giraffe-timeout"):
        for bad in ("-1", "lots", "inf", "nan"):
            with pytest.raises(SystemExit):
                p.parse_args(["-i", "a.fa", "-o", "o", opt, bad])


class _FakeGraphVG(_FakeVG):
    """_FakeVG that also 'builds' graphs and indexes (empty files), for _progressive."""

    def __init__(self, **kw):
        super().__init__(**kw)
        self.dp_limit_warnings, self.giraffe_mem, self.giraffe_timeout, self.timings = 0, 0, 0.0, {}

    def _touch(self, out):
        open(out, "w").close()

    def construct(self, fasta, out, max_node=32):
        self._touch(out)

    def circularize(self, graph, path, out):
        self._touch(out)

    def chop(self, graph, out):
        self._touch(out)

    def augment(self, graph, gam, out):
        self._touch(out)

    def retain_paths(self, graph, names_file, out):
        self._touch(out)

    def run(self, args, out=None, label=""):
        if out:
            self._touch(out)

    def index_for_giraffe(self, graph, prefix, k, w):
        return {"gbz": prefix + ".gbz", "dist": prefix + ".dist", "min": prefix + ".min",
                "zip": prefix + ".zip"}

    def version(self):
        return "fake"


@pytest.mark.parametrize("batch", ["1", "2"])
def test_progressive_query_on_which_giraffe_always_fails(tmp_path, batch):
    """One sequence makes every giraffe call it is in fail: the run goes on, the sequence
    founds a new component (or is left unplaced), and report.tsv / run.json record it. With
    batches of 2 it is first deferred to the next round, and its failures accumulate."""
    import json
    from pandia.pipeline import Options, Pandia, SeqResult, output_paths
    from pandia.seqio import Record
    seqs = [rseq(1000, 500 + x) for x in range(4)]
    recs = [Record(f"seq{x}", "", s) for x, s in enumerate(seqs)]
    ids = [f"s{x:05d}" for x in range(4)]
    for components, n_found in ((True, 1), (False, 0)):
        fake = _FakeGraphVG(bad={"s00002"})
        p = Pandia.__new__(Pandia)
        p.o = Options(prerotate="never", conserved_origin=False, batch=batch, components=components)
        p.vg, p.giraffe_failures, p._probe = fake, {}, None
        p._names = {sid: r.name for sid, r in zip(ids, recs)}
        p.D = np.ones((4, 4)) - np.eye(4)
        p.profiles = None
        res = [SeqResult(r.name, x, length=1000) for x, r in enumerate(recs)]
        work = tmp_path / f"w{components}"
        work.mkdir()
        p._progressive(recs, ids, [0, 1, 2, 3], res, str(work))
        rounds = 1 if batch == "1" else 2          # deferred once from a batch of 2
        n_rungs = 1 + len(p.o.retry_k)
        n_fail = n_rungs * rounds
        assert len(p.giraffe_failures["s00002"]) == n_fail
        assert [r.placed for r in res] == [True, True, components, True]
        assert all(r.identity == 0.97 for k, r in enumerate(res) if k not in (0, 2))
        note = res[2].note
        assert ("founded a new graph component" if components else "unplaced: no usable alignment") in note
        assert f"vg giraffe failed on this sequence {n_fail} time(s) (killed by signal 9, likely out of memory)" in note
        assert len(p._seed_ids) == 1 + n_found
        # a failing call with only s00002 left is followed by a probe (which works); in a batch
        # with a sequence that aligns on its own, no probe is needed
        assert sum(c[0] == ["pandia_probe"] for c in fake.calls) == n_fail - (rounds if batch == "2" else 0)
        paths = output_paths(str(tmp_path / f"out{components}"))
        p._report(res, paths, 1.0)
        meta = json.load(open(paths["run"]))
        assert meta["n_giraffe_failures"] == n_fail
        assert "vg giraffe failed on this sequence" in open(paths["report"]).read()
