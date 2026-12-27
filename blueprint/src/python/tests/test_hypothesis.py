import os
import sys
from copy import copy

_TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [_TESTS_DIR, os.path.dirname(_TESTS_DIR)]

from hypotheses import Hypothesis, Hypothesis_Set
from reference import Reference


def _hyp(name="leaf"):
    return Hypothesis(name, "Upper bound on mu", type("D", (), {"__repr__": lambda self: "d"})(), "leaf", Reference.classical())


def test_dependency_closure_of_deep_and_shared_proofs():
    chain = [_hyp(str(i)) for i in range(sys.getrecursionlimit() + 1)]
    for parent, child in zip(chain, chain[1:]):
        parent.add_dependency(child)
    root = _hyp("root")
    root.add_dependency(chain[0])
    root.add_dependency(chain[1])
    out = Hypothesis_Set([chain[0]])
    root.add_recursive_dependencies(out)
    assert set(out) == set(chain)

    chain[-1].add_dependency(root)
    assert set(root.recursive_dependencies()) == set(chain)


test_dependency_closure_of_deep_and_shared_proofs()


def test_proof_depth_on_a_leaf():
    # max() of an empty generator used to raise here.
    h = _hyp()
    assert h.proof_depth() == 1
    assert h.proof_complexity() == 1
    assert h.proof_date() == -1


def test_proof_depth_on_a_tree():
    leaf = _hyp("a")
    mid = Hypothesis("mid", "Upper bound on mu", type("D", (), {"__repr__": lambda self: "d"})(), "mid", Reference.derived(1990))
    mid.add_dependency(leaf)
    root = Hypothesis("root", "Upper bound on mu", type("D", (), {"__repr__": lambda self: "d"})(), "root", Reference.derived(2001))
    root.add_dependency(mid)
    assert mid.proof_depth() == 2
    assert root.proof_depth() == 3
    assert root.proof_complexity() == 3
    assert root.proof_date() == 2001


def test_hypothesis_set_copy_does_not_share_cached_data():
    hs = Hypothesis_Set()
    hs.data["hull"] = [1]
    other = copy(hs)
    other.data["hull"] = [2]
    assert hs.data["hull"] == [1]


def test_add_hypotheses_accepts_a_tuple():
    a = _hyp("a")
    b = _hyp("b")
    hs = Hypothesis_Set()
    hs.add_hypotheses((a, b))
    assert len(hs) == 2


def test_find_hypothesis_returns_none_quietly():
    hs = Hypothesis_Set()
    assert hs.find_hypothesis(name="missing") is None


def test_is_match_accepts_year_as_string():
    h = Hypothesis("x", "Upper bound on mu", type("D", (), {"__repr__": lambda self: "d"})(), "p", Reference.make("X", 1999))
    assert h.is_match(year="2000")
    assert not h.is_match(year="1990")


def test_hypothesis_set_iterates():
    a = _hyp("a")
    hs = Hypothesis_Set([a])
    assert list(hs) == [a]
    # a second pass must work
    assert list(hs) == [a]
    try:
        next(hs)
        raise AssertionError("Hypothesis_Set is not an iterator")
    except TypeError:
        pass


test_proof_depth_on_a_leaf()
test_proof_depth_on_a_tree()
test_hypothesis_set_copy_does_not_share_cached_data()
test_add_hypotheses_accepts_a_tuple()
test_find_hypothesis_returns_none_quietly()
test_is_match_accepts_year_as_string()
test_hypothesis_set_iterates()


def test_list_hypotheses_compares_years_as_ints():
    h = Hypothesis("x", "Upper bound on mu", type("D", (), {"__repr__": lambda self: "d"})(), "p", Reference.make("X", 1999))
    hs = Hypothesis_Set([h])
    assert hs.list_hypotheses(year="1999") == [h]
    assert hs.list_hypotheses(year="1998") == []


test_list_hypotheses_compares_years_as_ints()


def test_derived_hypothesis_respects_the_requested_year():
    data = type("D", (), {"__repr__": lambda self: "d"})()
    derived = Hypothesis("late", "Upper bound on mu", data, "p", Reference.derived(2020))
    classical = Hypothesis("old", "Upper bound on mu", data, "p", Reference.classical())
    hs = Hypothesis_Set([derived, classical])
    assert derived.is_match(year=1990) is False
    assert classical.is_match(year=1990) is True
    assert [h.name for h in hs.list_hypotheses(year=1990)] == ["old"]


def test_find_hypothesis_matches_year_as_text_or_int():
    h = Hypothesis(
        "named",
        "Upper bound on mu",
        type("D", (), {"__repr__": lambda self: "d"})(),
        "p",
        Reference.make("X", 1999),
    )
    hs = Hypothesis_Set([h])
    assert hs.find_hypothesis(year=1999) is h
    assert hs.find_hypothesis(year="1999") is h
    assert hs.find_hypothesis(year=1998) is None


def test_proof_date_of_a_conjecture_is_unknown():
    h = Hypothesis(
        "conj",
        "Upper bound on mu",
        type("D", (), {"__repr__": lambda self: "d"})(),
        "p",
        Reference.conjectured(),
    )
    assert h.proof_date() == -1


test_derived_hypothesis_respects_the_requested_year()
test_find_hypothesis_matches_year_as_text_or_int()
test_proof_date_of_a_conjecture_is_unknown()


def test_exact_year_lookup_skips_conjectures():
    conjecture = Hypothesis("guess", "Upper bound on mu", 0, "p", Reference.conjectured())
    facts = Hypothesis_Set([conjecture])
    assert facts.find_hypothesis(year=2024) is None
    assert facts.find_hypothesis(year="2024") is None
    assert facts.find_hypothesis() is conjecture

    published = Hypothesis("bound", "Upper bound on mu", 1, "p", Reference.make("A", 2024))
    facts.add_hypothesis(published)
    assert facts.find_hypothesis(year="2024") is published


test_exact_year_lookup_skips_conjectures()
