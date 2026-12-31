from fractions import Fraction as frac


def run_chae_2026_tests():
    import derived
    from functions import Interval
    from literature import literature

    chae = literature.find_hypothesis(name="Chae large value estimate")
    region = chae.data.region

    # rho <= max(4 - 4 sigma, 4 - 6 sigma + 3 tau / 4) for 2 <= tau <= 3
    assert region.contains([frac(2, 3), frac(8, 3), 2])
    assert not region.contains([frac(2, 3), frac(8, 3), 2 + frac(1, 100)])
    assert region.contains([frac(7, 10), frac(5, 2), frac(67, 40)])
    assert not region.contains([frac(7, 10), frac(5, 2), frac(67, 40) + frac(1, 100)])
    # rho <= max(2 - 2 sigma, 3 - 4 sigma + tau / 2) for sigma > 3/4 and tau >= 1
    assert region.contains([frac(4, 5), frac(11, 10), frac(2, 5)])
    assert not region.contains([frac(4, 5), frac(11, 10), frac(2, 5) + frac(1, 100)])
    assert region.contains([frac(4, 5), frac(7, 2), frac(31, 20)])
    assert not region.contains([frac(4, 5), frac(7, 2), frac(31, 20) + frac(1, 100)])
    # no restriction outside these ranges
    assert region.contains([frac(7, 10), frac(3, 2), 10])
    assert region.contains([frac(7, 10), frac(7, 2), 10])
    assert region.contains([frac(4, 5), frac(1, 2), 10])

    zdes = derived.prove_zero_density_chae_2026(verbose=False)

    def values(sigma):
        return [h.data.at(sigma) for h in zdes if h.data.interval.contains(sigma)]

    # A(sigma) <= 9/4 on [2/3, 11/15)
    for sigma in (frac(2, 3), frac(7, 10), frac(73, 100)):
        assert values(sigma) == [frac(9, 4)], (sigma, values(sigma))

    # A(sigma) <= 2 (method 2) and A(sigma) <= 3/(2 sigma) (method 1) on (3/4, 1)
    for sigma in (frac(19, 25), frac(4, 5), frac(9, 10), frac(99, 100)):
        assert sorted(values(sigma)) == [frac(3, 2) / sigma, 2], (sigma, values(sigma))

    # Without the Guth--Maynard estimate the bound 9/4 holds up to 5/7, and the
    # Guth--Maynard estimate is needed after that
    zdes = derived.prove_zero_density([chae], False, Interval(frac(2, 3), frac(3, 4)), "Chae", tau0=frac(3))
    for sigma in (frac(2, 3), frac(7, 10)):
        assert [h.data.at(sigma) for h in zdes if h.data.interval.contains(sigma)] == [frac(9, 4)]
    assert all(h.data.at(frac(73, 100)) > frac(9, 4) for h in zdes if h.data.interval.contains(frac(73, 100)))


run_chae_2026_tests()
print("All Chae (2026) test cases passed.")
