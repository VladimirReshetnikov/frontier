"""Small exact examples from the manuscript; no fast external oracle is used."""

from fractions import Fraction

from moments import positive_indicator, histogram_moment, support_residual
from spectrum import recover_spectrum, exact_level_filter, count_filtered


def main():
    histogram = {1: 2, 4: 3}
    oracle = histogram_moment(histogram)
    result = positive_indicator(oracle)
    profile = recover_spectrum(result, hidden_bits=2)
    print('Fiber list: (0,0,1,1,4,4,4,0)')
    print('Moments:', tuple(result.queried.values()))
    print('Indicator coefficients (constant first):', result.coefficients)
    print('Positive output count:', result.count)
    print('Histogram:', profile.histogram())
    print('Residual certificate:', support_residual(result.coefficients, oracle))
    print('Zero fibers:', count_filtered(exact_level_filter(profile, 0), oracle, 8))
    print()

    # A two-level circuit family can have exponentially large fibers.
    p, r = 4, 200
    huge = {1: 1 << (p+r), 1 << r: 1 << p}
    huge_result = positive_indicator(histogram_moment(huge))
    huge_profile = recover_spectrum(huge_result, hidden_bits=r)
    print('Large-fiber example: p=4, r=200')
    print('Distinct positive levels:', huge_result.distinct)
    print('Levels:', huge_profile.levels)
    print('Histogram frequencies:', huge_profile.multiplicities)
    print('Visited root-isolation intervals:', huge_profile.isolation.occupied_intervals)
    print()

    from quantum import Q2
    alpha = Q2(Fraction(1, 2), Fraction(1, 4))
    beta = Q2(Fraction(1, 4), Fraction(-1, 8))
    quantum_moment = lambda t: alpha**t + 2 * beta**t
    quantum_result = positive_indicator(quantum_moment)
    print('Irrational quantum distribution: (alpha,beta,0,beta)')
    print('alpha =', alpha)
    print('beta =', beta)
    print('Indicator coefficients:', quantum_result.coefficients)
    print('Exact support:', quantum_result.count)
    print('Residual certificate:', support_residual(quantum_result.coefficients, quantum_moment))


if __name__ == '__main__':
    main()
