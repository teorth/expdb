# Code for handing upper bounds on $\mu(\sigma)$, defined as the best exponent in the bound
#
# $$ |\zeta(\sigma+it)| \ll (1+|t|)^{\mu(\sigma)+o(1)}.$$
#
# No support for lower bounds is implemented, since conjecturally (Lindelof hypothesis) the trivial lower bound is the truth.

from hypotheses import *
from exponent_pair import *

# from mpmath import fraction as frac
from fractions import Fraction as frac
import numpy as np
from scipy.spatial import ConvexHull
from reference import *


########################################################################################
# A Bound_mu is simply an upper bound on mu(sigma) at a particular choice of sigma.  It is raw data, containing no metadata;
# to upgrade the bound to a hypothesis containing metadata as well, use one of the constructors below.


class Bound_mu:
    def __init__(self, sigma, mu):
        self.sigma = sigma
        self.mu = mu

    def __repr__(self):
        return f"\\mu({self.sigma}) \\leq {self.mu}"

    def __eq__(self, other):
        if isinstance(other, Bound_mu):
            return (self.sigma, self.mu) == (other.sigma, other.mu)
        return NotImplemented


# use this constructor to create an upper bound on mu that is so classical it does not require citation
def classical_bound_mu(sigma, mu):
    return Hypothesis(
        f"Classical bound on \\mu({sigma})",
        "Upper bound on mu",
        Bound_mu(sigma, mu),
        "Classical",
        Reference.classical(),
    )


# use this constructor to create an upper bound on mu from the literature
def literature_bound_mu(sigma, mu, ref):
    return Hypothesis(
        f"{ref.author()} bound on \\mu({sigma})",
        "Upper bound on mu",
        Bound_mu(sigma, mu),
        f"See [{ref.author()}, {ref.year()}]",
        ref,
    )


# use this constructor to create a conjectural upper bound hypothesis
def conjecture_bound_mu(sigma, mu, name):
    return Hypothesis(
        name,
        "Upper bound on mu",
        Bound_mu(sigma, mu),
        "Conjecture",
        Reference.conjectured(),
    )


# use this constructor to create an upper bound hypothesis derived from other hypotheses
def derived_bound_mu(sigma, mu, proof, dependencies):
    year = Reference.max_year(tuple(d.reference for d in dependencies))
    bound = Hypothesis(
        f"Derived bound on \\mu({sigma})",
        "Upper bound on mu",
        Bound_mu(sigma, mu),
        proof,
        Reference.derived(year),
    )
    bound.dependencies = dependencies
    return bound


# this trivial bound will be automatically added to the optimization routine; no need to explicitly add them to the list of hypotheses
bound_mu_trivial = classical_bound_mu(1, 0)

Lindelof_hypothesis = conjecture_bound_mu(frac(1, 2), 0, "The Lindelof hypothesis")


########################################################################################
# Methods for computing upper bounds on mu from a given list of hypotheses


# The trivial upper bound
def trivial_mu_bound(sigma):
    if sigma <= 0:
        return frac(1, 2) - sigma
    if sigma >= 1:
        return 0
    return frac(1, 2) - sigma / 2


def apply_trivial_mu_bound(sigma):
    return derived_bound_mu(
        sigma,
        trivial_mu_bound(sigma),
        "This is the convexity bound on the Riemann zeta function",
        set(),
    )

# ---------------------------------------------------------------------------
# Cleaning up a list of mu bounds
#
# A bound mu(sigma) <= m is a point (sigma, m).  Since mu is convex, the bound is
# *redundant* if the point lies in the convex hull of the other points, i.e. on or
# above the lower convex envelope of the others.  The trivial (convexity) bound
# mu(sigma) <= trivial_mu_bound(sigma) is always available, so it is included.
# ---------------------------------------------------------------------------

def _lower_hull(points):
    """Lower convex hull (exact arithmetic) of (sigma, mu) pairs, sorted by sigma.
    Collinear points are dropped."""
    pts = sorted(set(points))
    hull = []
    for p in pts:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            # pop if hull[-1] lies on or above the segment hull[-2] -> p
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) <= 0:
                hull.pop()
            else:
                break
        hull.append(p)
    # points sharing the same sigma: keep only the smallest mu
    cleaned = []
    for p in hull:
        if cleaned and cleaned[-1][0] == p[0]:
            continue
        cleaned.append(p)
    return cleaned


def _envelope_at(hull, sigma):
    """Value of the piecewise linear lower envelope at sigma, or None if sigma
    lies outside the range of the hull (then convexity gives no information)."""
    if not hull or sigma < hull[0][0] or sigma > hull[-1][0]:
        return None
    for (x1, y1), (x2, y2) in zip(hull, hull[1:]):
        if x1 <= sigma <= x2:
            return y1 + (y2 - y1) * (sigma - x1) / (x2 - x1)
    return hull[0][1]  # single-point hull, sigma == hull[0][0]


def _reflect(sigma, mu):
    # functional equation: mu(1 - s) = mu(s) + s - 1/2
    return (1 - sigma, mu + sigma - frac(1, 2))


def remove_redundant_mu_bounds(bounds, use_functional_equation=True):
    """
    Return a sub-list of `bounds` (Hypotheses of type "Upper bound on mu") with every
    redundant bound removed, i.e. every bound already implied by the trivial bound,
    convexity of mu, and (optionally) the functional equation applied to the *other* bounds.

    Removing a redundant bound never changes the best bound obtainable at any sigma.
    Bounds are tested one at a time against the bounds that are still kept, so for
    duplicates exactly one copy survives, and no bound is removed because of its
    own functional-equation reflection.
    """
    kept = list(bounds)
    i = 0
    while i < len(kept):
        s, m = kept[i].data.sigma, kept[i].data.mu
        redundant = m >= trivial_mu_bound(s)
        if not redundant:
            pts = [(frac(0), frac(1, 2)), (frac(1), frac(0))]  # trivial bounds
            for j, b in enumerate(kept):
                if j == i:
                    continue
                pts.append((b.data.sigma, b.data.mu))
                if use_functional_equation:
                    pts.append(_reflect(b.data.sigma, b.data.mu))
            v = _envelope_at(_lower_hull(pts), s)
            redundant = v is not None and v <= m
        if redundant:
            kept.pop(i)
        else:
            i += 1
    return kept


# Apply the functional equation to a bound on mu to obtain another bound on mu
def apply_functional_equation(bound):
    new_sigma = 1 - bound.data.sigma
    new_mu = bound.data.mu + bound.data.sigma - frac(1, 2)
    return derived_bound_mu(
        new_sigma,
        new_mu,
        f'Follows from "{bound.name}" and the functional equation',
        {bound},
    )

# Apply the convexity of mu to two bounds on mu to obtain another bound on mu
def apply_mu_convexity(b1, b2, theta):
    if theta < 0 or theta > 1:
        raise ValueError(f"theta={theta} is not between 0 and 1")
    mu = (1 - theta) * b1.data.mu + theta * b2.data.mu
    sigma = (1 - theta) * b1.data.sigma + theta * b2.data.sigma
    return derived_bound_mu(
        sigma,
        mu,
        f'This bound follows from convexity and the bounds "{b1}", "{b2}"',
        {b1, b2},
    )

def exponent_pair_to_mu_bound(exp_pair: Hypothesis) -> Hypothesis:
    """
    Convert an exponent pair hypothesis to a bound on \\mu

    Parameters
    ----------
    exp_pair: Hypothesis
        The assumed exponent pair (a Hypothesis object of type "Exponent pair")

    Returns
    -------
    Hypothesis
        A Hypothesis object representing the derived bound on mu.
    """

    return derived_bound_mu(
        exp_pair.data.l - exp_pair.data.k,
        exp_pair.data.k,
        f"This bound follows from the exponent pair ({exp_pair.data.k}, {exp_pair.data.l})",
        {exp_pair},
    )


# Lemma 6.7 (Connection with dual exponent pairs)
# If bounds are the current best known upper bounds for \beta then the best known bounds for \mu are returned
# (As of this commit)
# Lemma 6.7 takes a supremum over the whole range of alpha, so each bound on mu depends on all of `bounds`.
# TODO work out how to keep track of which pieces of the beta bounds contribute to which bounds on mu
def beta_bounds_to_mu_bounds(bounds):
    MyAffs = []
    bd = bounds[0]
    p = bd.data.bound.deep_copy()
    C = p.c
    M = p.m
    V0 = p.domain.x0
    V1 = p.domain.x1
    if M <= frac(1,2):
        MyAffs.append( Affine( -V0, M*V0 + C, Interval( frac(1,2), 1, True, True ) ) )
    elif M >= 1:
        MyAffs.append( Affine( -V1, M*V1 + C, Interval( frac(1,2), 1, True, True ) ) )
    else:
        MyAffs.append( Affine( -V1, M*V1 + C, Interval( frac(1,2), M, True, True ) ) )
        MyAffs = Affine( -V0, M*V0 + C, Interval( M, 1 ) ).max_with( MyAffs, Interval( frac(1,2), 1, True, True )  )
    for i in range(1, len(bounds)):
        bd = bounds[i]
        p = bd.data.bound.deep_copy()
        C = p.c
        M = p.m
        V0 = p.domain.x0
        V1 = p.domain.x1
        if M <= frac(1,2):
            MyAffs = Affine( -V0, M*V0 + C, Interval( frac(1,2), 1, True, True ) ).max_with( MyAffs, Interval( frac(1,2), 1, True, True )  )
        elif M >= 1:
            MyAffs = Affine( -V1, M*V1 + C, Interval( frac(1,2), 1, True, True ) ).max_with( MyAffs, Interval( frac(1,2), 1, True, True )  )
        else:
            MyAffs = Affine( -V1, M*V1 + C, Interval( frac(1,2), M , True, True) ).max_with( MyAffs, Interval( frac(1,2), 1, True, True )  )
            MyAffs = Affine( -V0, M*V0 + C, Interval( M, 1, True, True ) ).max_with( MyAffs, Interval( frac(1,2), 1, True, True )  )

    new_mbs = [ derived_bound_mu( Aff.domain.x0, Aff.at(Aff.domain.x0, True), "Using beta bounds and Lemma 6.7", set(bounds),)  for Aff in  MyAffs]
    Aff = MyAffs[-1]
    new_mbs.append( derived_bound_mu( Aff.domain.x1, Aff.at(Aff.domain.x1, True), "Using beta bounds and Lemma 6.7", set(bounds),)  )
    return new_mbs


# Calculate the set of bounds on mu(sigma) implied by a hypothesis set
def get_bounds(hypothesis_set):
    # create the list of available bounds
    bounds = hypothesis_set.list_hypotheses("Upper bound on mu")
    bounds.append(bound_mu_trivial)

    # add bounds derived from exponent pairs. If (k, l) is an exponent pair,
    # then \mu(l - k) \leq k (see e.g. Ivic 1980)
    exp_pairs = compute_exp_pairs(hypothesis_set)
    bounds.extend(exponent_pair_to_mu_bound(p) for p in exp_pairs)

    # add bounds coming from the functional equation
    for bound in bounds:
        # mpmath does not currently support comparisons between Fraction and
        # the mpf object, use this for now to determine whether sigma > 1/2
        if 2 * bound.data.sigma > 1:
            bounds.append(apply_functional_equation(bound))
    return bounds

# Compute the 2-d convex hull containing all points (sigma, mu) implied
# by mu bounds in 'bounds' list and saves it in the 'hypothesis_set' object.
def compute_convex_hull(bounds, hypothesis_set):
    conv = ConvexHull(np.array([[b.data.sigma, b.data.mu] for b in bounds]))
    vertices = [bounds[v] for v in conv.vertices]
    hypothesis_set.data['mu_convex_hull'] = vertices
    hypothesis_set.data_valid = True


# The best bound for mu(sigma) given a set of hypotheses, returned in the format
# of a new hypothesis
def best_mu_bound(sigma, hypothesis_set):
    # deal with trivial cases
    if sigma <= 0 or sigma >= 1:
        return apply_trivial_mu_bound(sigma)

    # Find the best bound on \mu(sigma).  ans is the current best candidate
    ans = apply_trivial_mu_bound(sigma)

    # Computed convex hull is stored within `hypothesis_list` the first time
    # to avoid repeatedly computing it for multiple values of sigma.
    if not hypothesis_set.data_valid or 'mu_convex_hull' not in hypothesis_set.data:
        # Generate set of bounds on mu implied by hypothesis set
        bounds = get_bounds(hypothesis_set)
        # The convex hull package requires us to provide at least 3 points, while some
        # hypothesis sets may only contain 2 points, so we include a placeholder point as
        # a third point to account for this edge case.
        pts = [b for b in bounds] + [conjecture_bound_mu(1 / 2, 10, "Placeholder")]
        compute_convex_hull(pts, hypothesis_set)

    # The vertices are guaranteed to be in counterclockwise order for 2D hulls
    verts = hypothesis_set.data['mu_convex_hull']
    for i in range(len(verts)):
        b1 = verts[i]
        b2 = verts[(i + 1) % len(verts)]
        if b1.data.sigma <= sigma and sigma <= b2.data.sigma:
            # Handle edge case
            if b1.data.sigma == b2.data.sigma:
                if b1.data.mu < b2.data.mu:
                    bound = b1
                else:
                    bound = b2
            else:
                theta = frac(sigma - b1.data.sigma, b2.data.sigma - b1.data.sigma)
                bound = apply_mu_convexity(b1, b2, theta)
            if bound.data.mu < ans.data.mu:
                ans = bound
    return ans


# TODO: supply not just a human-readable proof in the above method, but also a Lean-compilable proof.

def best_mu_bound_piecewise(
        sigma_interval: Interval,
        hypothesis_set: Hypothesis_Set
    ) -> list[Affine]:
    """
    Computes the best bound on mu(sigma) in a certain range of sigma, as a piecewise
    linear function that the given hypotheses imply.
    """
    sigma0, sigma1 = sigma_interval.x0, sigma_interval.x1

    if sigma0 > sigma1:
        raise ValueError("sigma0 must be <= sigma1")

    if sigma_interval.is_empty():
        return []

    # Outside the critical strip the trivial bound is exact. Clip each piece
    # to the requested interval, including requests wholly outside [0, 1].
    if sigma1 <= 0:
        return [Affine(-1, frac(1, 2), sigma_interval.deep_copy())]
    if sigma0 >= 1:
        return [Affine(0, 0, sigma_interval.deep_copy())]
    if sigma0 < 0:
        left = Interval(sigma0, 0, sigma_interval.include_lower, False)
        return [Affine(-1, frac(1, 2), left)] + best_mu_bound_piecewise(
            Interval(0, sigma1, True, sigma_interval.include_upper), hypothesis_set)
    if sigma1 > 1:
        right = Interval(1, sigma1, False, sigma_interval.include_upper)
        return best_mu_bound_piecewise(
            Interval(sigma0, 1, sigma_interval.include_lower, True), hypothesis_set
        ) + [Affine(0, 0, right)]

    # Computed convex hull is stored within `hypothesis_set` the first time
    # to avoid repeatedly computing it for multiple values of sigma.
    if not hypothesis_set.data_valid or 'mu_convex_hull' not in hypothesis_set.data:
        bounds = get_bounds(hypothesis_set)
        # As in best_mu_bound, ensure the trivial two-point case has a hull.
        bounds.append(conjecture_bound_mu(frac(1, 2), 10, "Placeholder"))
        compute_convex_hull(bounds, hypothesis_set)

    # The vertices are guaranteed to be in counterclockwise order for 2D hulls
    verts = hypothesis_set.data['mu_convex_hull']
    mu_bounds = []
    for i in range(len(verts)):
        b1 = verts[i].data
        b2 = verts[(i + 1) % len(verts)].data
        if b1.sigma >= b2.sigma:
            continue
        interval = sigma_interval.intersect(Interval(b1.sigma, b2.sigma, True, True))
        if not interval.is_empty():
            mu_bounds.append(
                Affine(
                    (b2.mu - b1.mu) / (b2.sigma - b1.sigma),
                    (b2.sigma * b1.mu - b1.sigma * b2.mu) / (b2.sigma - b1.sigma),
                    interval
                )
            )
    return mu_bounds

# This method attempts to prove the bound mu(sigma) <= mu (or better) from the set of hypotheses.
# If successful, it adds the bound to the set; otherwise, it returns an error.
def prove_mu_bound(sigma, mu, hypothesis_list):
    bound = best_mu_bound(sigma, hypothesis_list)
    if bound.data.mu <= mu:
        # add the new hypothesis without requiring recomputation of cached data
        hypothesis_list.add_hypothesis(bound, invalidate_data=False)
        print(f"Proved {bound.description}.  {bound.proof}.")
        return bound
    else:
        print(
            f"FAILED to prove \\mu({sigma}) <= {mu}.  The best bound found on \\mu({sigma}) was {bound.data.mu}."
        )
        # should throw some exception here
        return False
