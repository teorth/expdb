import sympy
from fractions import Fraction as frac

from functions import Interval, RationalFunction as RF


def run_infinite_constant_regressions():
    # RF.max returns the constant -oo on cells that no function covers. Feeding that
    # output into another RF.max used to raise sympy's "only univariate polynomials
    # are allowed", because the intersection of -oo with a finite function was passed
    # to sympy.real_roots.
    domain = Interval(0, 1)
    inner = RF.max([(RF([1, 0]), Interval(frac(1, 2), 1))], domain, track_dependencies=False)
    assert any(f.at(frac(1, 4)) == -sympy.oo for f, i in inner if i.contains(frac(1, 4)))

    outer = RF.max(inner + [(RF([frac(1, 10)]), domain)], domain, track_dependencies=False)
    for x, expected in ((frac(1, 4), frac(1, 10)), (frac(3, 4), frac(3, 4))):
        values = [f.at(x) for f, i in outer if i.contains(x)]
        assert values == [expected], (x, values)

    # The same for min, with +oo.
    low = RF.min([(RF([1, 0]), Interval(frac(1, 2), 1))], domain, track_dependencies=False)
    outer = RF.min(low + [(RF([2]), domain)], domain, track_dependencies=False)
    assert [f.at(frac(1, 4)) for f, i in outer if i.contains(frac(1, 4))] == [2]


run_infinite_constant_regressions()
