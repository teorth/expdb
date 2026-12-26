from fractions import Fraction as frac

import additive_energy as ad
import zero_density_energy_estimate as ze
from functions import Affine, Interval
from hypotheses import Hypothesis_Set
from literature import literature


def run_best_bound_dependencies_regression():
    # Restricting a bound to the range where it is best does not change what
    # it depends on.
    import zero_density_estimate as zd
    from hypotheses import Hypothesis
    from reference import Reference
    source = Hypothesis("Source", "Test", None, "Test", Reference.make("Test", 2000))
    interval = Interval(frac(1, 2), 1)
    energy = ze.derived_zero_density_energy_estimate(
        ze.Zero_Density_Energy_Estimate("6", interval), "Test", {source})
    density = zd.derived_zero_density_estimate(
        zd.Zero_Density_Estimate("2", interval), "Test", {source})
    for best in (ze.compute_best_energy_bound(Hypothesis_Set([energy])),
                 zd.best_zero_density_estimate(Hypothesis_Set([density]))):
        assert len(best) == 1
        assert best[0].dependencies == {source}
        assert best[0].proof_depth() == 2


run_best_bound_dependencies_regression()


def run_empty_zeta_range_regression():
    # With tau0 = 2, the zeta supremum in Corollary zeroe-large-cor-0 is over the
    # empty range 2 <= tau < 2. lver_to_energy_bound used to raise
    # "disjoint_union requires at least one region" here, which broke
    # prove_zero_density_energy_5() (the derivation of imp-energy-bound6).
    hypotheses = Hypothesis_Set()
    for k in range(2, 4):
        hypotheses.add_hypothesis(ad.get_raise_to_power_hypothesis(k))
    hypotheses.add_hypothesis(
        literature.find_hypothesis(keywords="Jutila large value estimate with k = 6")
    )
    hypotheses.add_hypothesis(
        literature.find_hypothesis(keywords="Heath-Brown large value energy region 2a")
    )
    hypotheses.add_hypotheses(ad.lv_to_lver(hypotheses, zeta=False))
    hypotheses.add_hypotheses(ad.lv_to_lver(hypotheses, zeta=True))

    lo, hi = frac(42, 55), frac(97, 127)
    bounds = ze.lver_to_energy_bound(hypotheses, Affine(0, 2, Interval(lo, hi)))
    assert bounds

    # The first bound of Theorem imp-energy-bound6 on this range.
    for sigma in (lo, (lo + hi) / 2):
        values = [h.data.at(sigma) for h in bounds if h.data.interval.contains(sigma)]
        expected = (18 - 19 * sigma) / (6 * (15 * sigma - 11) * (1 - sigma))
        assert values == [expected], (sigma, values, expected)
    assert all("and 0 zeta large value energy regions" in h.proof for h in bounds)


run_empty_zeta_range_regression()


def run_trivial_estimate_year_regression():
    # A* <= 3A is only known once the bound on A is known.
    from reference import Reference
    from zero_density_estimate import Zero_Density_Estimate
    from hypotheses import Hypothesis
    source = Hypothesis(
        "Test zero density estimate",
        "Zero density estimate",
        Zero_Density_Estimate("30/13", Interval(frac(7, 10), frac(8, 10))),
        "Test",
        Reference.make("Test", 2024),
    )
    hypotheses = Hypothesis_Set([source])
    ze.add_trivial_zero_density_energy_estimates(hypotheses)

    kind = "Zero density energy estimate"
    assert [h.data.expr for h in hypotheses.list_hypotheses(kind, 1950)] == ["3 / (1 - x)"]
    late = [h for h in hypotheses.list_hypotheses(kind, 2024) if h.dependencies]
    assert len(late) == 1
    assert late[0].dependencies == {source}
    assert late[0].proof_date() == 2024
    # visualizations.py selects these by name
    assert late[0].name == "Trivial zero density energy estimate"


run_trivial_estimate_year_regression()
