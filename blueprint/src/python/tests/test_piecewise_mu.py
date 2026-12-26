from fractions import Fraction as F
from bound_mu import best_mu_bound, best_mu_bound_piecewise, classical_bound_mu
from functions import Affine, Interval
from hypotheses import Hypothesis_Set


def test_piecewise_mu_domains_and_pointwise_values():
    for stronger in ([], [classical_bound_mu(F(1, 2), F(1, 6))]):
        for left, right in [(-2, -1), (2, 3), (-1, 2), (0, 1), (F(1, 4), F(3, 4)), (F(1, 2), F(1, 2))]:
            for lower, upper in [(True, True), (False, False), (True, False), (False, True)]:
                domain = Interval(left, right, lower, upper)
                h = Hypothesis_Set(stronger)
                pieces = best_mu_bound_piecewise(domain, h)
                assert all(isinstance(p, Affine) for p in pieces)
                for x in [left - 1, left, (F(left) + F(right)) / 2, right, right + 1]:
                    containing = [p for p in pieces if p.domain.contains(x)]
                    assert bool(containing) == domain.contains(x)
                    if containing:
                        expected = best_mu_bound(x, Hypothesis_Set(stronger)).data.mu
                        assert all(p.at(x) == expected for p in containing)


test_piecewise_mu_domains_and_pointwise_values()


def test_mu_convexity_rejects_theta_outside_the_segment():
    from bound_mu import apply_mu_convexity
    left = classical_bound_mu(0, 1)
    right = classical_bound_mu(1, 0)
    try:
        apply_mu_convexity(left, right, 2)
    except ValueError:
        return
    raise AssertionError("theta outside [0, 1] still produced a bound")


test_mu_convexity_rejects_theta_outside_the_segment()


def test_mu_bounds_from_beta_bounds_keep_their_sources():
    from bound_beta import derived_bound_beta
    from bound_mu import beta_bounds_to_mu_bounds
    from exponent_pair import literature_exp_pair
    from reference import Reference
    pair = literature_exp_pair(F(1, 6), F(2, 3), Reference.make("Test", 2000))
    domains = [Interval(0, F(1, 4), True, True), Interval(F(1, 4), F(1, 2), True, True)]
    betas = [derived_bound_beta(Affine(F(1, 2), F(1, 6), d), "Test", {pair}) for d in domains]
    bounds = beta_bounds_to_mu_bounds(betas)
    assert bounds
    for b in bounds:
        assert b.dependencies == set(betas)
        assert b.reference.year() == 2000
    assert Hypothesis_Set(bounds).list_hypotheses("Upper bound on mu", 1950) == []


test_mu_bounds_from_beta_bounds_keep_their_sources()
