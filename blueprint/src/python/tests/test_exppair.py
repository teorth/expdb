from functions import *
from hypotheses import *
from literature import *
from exponent_pair import *
from transform import Transform
from constants import Proof_Optimization_Method
from reference import *


def run_exp_pair_transform_tests():

    transforms = literature.list_hypotheses(hypothesis_type="Exponent pair transform")
    A_process = next(t for t in transforms if t.name == "van der Corput A transform")
    B_process = next(t for t in transforms if t.name == "van der Corput B transform")
    E = literature_exp_pair(frac(1, 6), frac(2, 3), Reference.make("Test", 2024))

    # B(1/6, 2/3) = (1/6, 2/3)
    BE = B_process.data.transform(E)
    assert BE.data.k == frac(1, 6) and BE.data.l == frac(2, 3)

    # A(1/6, 2/3) = (1/14, 11/14)
    AE = A_process.data.transform(E)
    assert AE.data.k == frac(1, 14) and AE.data.l == frac(11, 14)

run_exp_pair_transform_tests()


def test_prove_convex_combination_of_two_pairs():
    left = trivial_exp_pair
    right = literature_exp_pair(frac(1, 2), frac(1, 2), Reference.make("Test", 2024))
    hypotheses = Hypothesis_Set([left, right])
    for deep_search in (False, True):
        result = construct_proof(frac(1, 4), frac(3, 4), hypotheses,
                                     reduce_dependencies=True, deep_search=deep_search)
        assert result.data == Exp_pair(frac(1, 4), frac(3, 4))
        assert result.dependencies == {left, right}
    assert construct_proof(frac(1, 4), frac(1, 2), hypotheses) is None
    assert construct_proof(0, 1, Hypothesis_Set([left])) is left


test_prove_convex_combination_of_two_pairs()


def test_triangle_containment_is_independent_of_vertex_order():
    import itertools
    for vertices in itertools.permutations([(0, 0), (1, 0), (0, 1)]):
        assert in_triangle(*vertices, (frac(1, 4), frac(1, 4)))
        assert in_triangle(*vertices, (frac(1, 2), frac(1, 2)))
        assert not in_triangle(*vertices, (1, 1))
    assert in_triangle((0, 0), (1, 0), (2, 0), (frac(1, 2), 0))
    assert not in_triangle((0, 0), (1, 0), (2, 0), (3, 0))
    assert not in_triangle((0, 0), (0, 0), (0, 0), (1, 1))


test_triangle_containment_is_independent_of_vertex_order()

def test_collinear_and_duplicate_exponent_pair_hulls():
    for coordinates in ([(0, 1), (frac(1, 4), frac(3, 4)), (frac(1, 2), frac(1, 2))],
                        [(0, 1), (0, 1), (0, 1)],
                        [(0, frac(1, 2)), (0, frac(3, 4)), (0, 1)]):
        pairs = [literature_exp_pair(k, l, Reference.make(str(i), 2024))
                 for i, (k, l) in enumerate(coordinates)]
        hypotheses = Hypothesis_Set(pairs)
        expected = {min(coordinates), max(coordinates)}
        hull = compute_convex_hull(hypotheses)
        assert {(p.data.k, p.data.l) for p in hull} == expected
        expanded = compute_exp_pairs(hypotheses, search_depth=2, prune=True)
        # Duplicate coordinates are collapsed even when no pruning is needed.
        assert {(p.data.k, p.data.l) for p in expanded} == expected


test_collinear_and_duplicate_exponent_pair_hulls()


def test_none_proof_uses_pairs_produced_by_transforms():
    def shift(h):
        return derived_exp_pair(h.data.k + frac(1, 2), h.data.l, "shift", {h})

    transform = Hypothesis(
        "shift transform",
        "Exponent pair transform",
        Transform("shift transform", shift),
        "test",
        Reference.make("Test", 2000),
    )
    hypotheses = Hypothesis_Set([trivial_exp_pair, transform])
    # Five applications of k -> k + 1/2, which is what NONE's default depth does.
    # Pruning keeps the far endpoint and drops the points in between.
    found = find_best_proof(frac(5, 2), frac(1), hypotheses, Proof_Optimization_Method.NONE)
    assert found is not None
    assert (found.data.k, found.data.l) == (frac(5, 2), frac(1))


test_none_proof_uses_pairs_produced_by_transforms()


def test_date_proof_ignores_conjectures():
    pairs = [
        trivial_exp_pair,
        literature_exp_pair(frac(1, 6), frac(2, 3), Reference.make("Test", 1920)),
        literature_exp_pair(frac(1, 2), frac(1, 2), Reference.make("Test", 1922)),
    ]
    k, l = frac(1, 12), frac(5, 6)
    expected = find_best_proof(k, l, Hypothesis_Set(pairs), Proof_Optimization_Method.DATE)
    assert expected.proof_date() == 1920

    # The conjecture has year +inf, which range() cannot count up to.
    with_conjecture = Hypothesis_Set(pairs + [exponent_pair_conjecture])
    found = find_best_proof(k, l, with_conjecture, Proof_Optimization_Method.DATE)
    assert found.proof_date() == 1920
    assert exponent_pair_conjecture not in found.recursive_dependencies()

    # A conjecture is not a proof, even when it is the only way to reach the pair.
    only_conjecture = Hypothesis_Set([exponent_pair_conjecture])
    assert find_best_proof(0, 0, only_conjecture, Proof_Optimization_Method.DATE) is None


test_date_proof_ignores_conjectures()
