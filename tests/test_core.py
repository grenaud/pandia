import random

import numpy as np
import pytest

from panthous.graph import PathIndex, input_to_path, locate, path_to_input, project
from panthous.kmers import KmerProfile, distance_matrix, kmer_codes, relative_strand
from panthous.seqio import revcomp, rotate
from panthous.tree import ladder_order, ladderize, midpoint_root, neighbor_joining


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
    from panthous.tree import Node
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
