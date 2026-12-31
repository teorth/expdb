# Make both this directory and its parent (the directory holding the modules under test)
# importable, so that this file works when invoked as `python tests/test_all.py` and as
# `python -m tests.test_all`.
import os
import sys

_TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [_TESTS_DIR, os.path.dirname(_TESTS_DIR)]

# Tests will run as part of these imports
import test_affine2
import test_affine_envelope_regression

print("All Affine2 test cases passed.")

import test_beta_reflection

import test_hypothesis_cache

import test_piecewise_mu

import test_exppair

print("All exponent pair test cases passed.")

import test_interval

print("All interval test cases passed.")

import test_polynomial

print("All Polynomial test cases passed.")

import test_polytope
import test_coverage_regression
import test_equality_regression
import test_subset_regression

print("All Polytope test cases passed.")

import test_rationalfunction
import test_rationalfunction_eq_regression
import test_rational_roots_regression
import test_rational_subtraction
import test_rational_infinite_regression
import test_function_degree_regression
import test_polynomial_input_regression

print("All RationalFunction test cases passed.")

import test_region
import test_region_projection_regression
import test_unbounded_projection_regression
import test_thin_union_regression

print("All Region test cases passed.")

import test_ep_to_zd
import test_zero_density_tau_domain
import test_zero_density_energy_regression

print("All ep_to_zd regression test cases passed.")

import test_chae_2026

import test_hypothesis

print("All Hypothesis test cases passed.")

import test_reference

print("All Reference test cases passed.")

import test_str_helper

print("All Str_Helper test cases passed.")

import test_rational_envelope_regression

print("All test cases passed.")
