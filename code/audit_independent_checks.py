"""Check finite positivity and hidden-drift examples with exact arithmetic."""

from fractions import Fraction
from math import comb, isqrt


def audit_check_moments():
    """Verify Appendix C.2 at the enlarged choice of the moment parameter."""
    cases = 0
    for q in (Fraction(1, 2), Fraction(1, 8), Fraction(1, 100)):
        for degree in range(1, 8):
            r = q / (8 * degree)
            masks = range(1 << degree)
            for s in (0, 1):
                inclusions = [
                    r ** size * q ** ((s ^ (size % 2)) - s)
                    for size in (mask.bit_count() for mask in masks)
                ]
                atoms = inclusions.copy()
                for bit in (1 << index for index in range(degree)):
                    for mask in masks:
                        if mask & bit == 0:
                            atoms[mask] -= atoms[mask | bit]
                assert sum(atoms) == 1
                for mask in masks:
                    assert atoms[mask] >= inclusions[mask] / 2
                    assert sum(atoms[sup] for sup in masks if sup & mask == mask) == inclusions[mask]
                    cases += 1
    print(f"Check-moment envelope r=q/(8d): {cases} exact atom and inclusion checks")


def audit_flip_threshold():
    """Invert a single fault that simultaneously flips b independent checks."""
    q = Fraction(1, 4)
    for b in range(1, 5):
        masks = range(1 << b)
        flip = (1 << b) - 1
        gibbs = [q ** mask.bit_count() / (1 + q) ** b for mask in masks]
        threshold = q ** b / (1 + q ** b)
        signs = []
        for p in (threshold / 2, threshold, 3 * threshold / 2):
            prewrite = [
                ((1 - p) * gibbs[mask] - p * gibbs[mask ^ flip]) / (1 - 2 * p)
                for mask in masks
            ]
            final = [(1 - p) * prewrite[mask] + p * prewrite[mask ^ flip] for mask in masks]
            assert final == gibbs and sum(prewrite) == 1
            assert min(prewrite) == prewrite[flip]
            signs.append((prewrite[flip] > 0) - (prewrite[flip] < 0))

        assert signs == [1, 0, -1]
        print(f"One fault, b={b}, q={q}, p_c={threshold}, minimum prewrite mass signs +/0/-")


def binomial_coefficients(n, one, zero, hi):
    """Coefficients through degree hi of (zero + one*z)**n."""
    return [comb(n, k) * one ** k * zero ** (n - k) for k in range(hi + 1)]


def window_weight_by_prewrite_count(n, flip, stay, lo, hi):
    """Yield unnormalized post-write window masses for each prewrite count.

    At count x, the coefficient of z**k in
    (flip + stay*z)**x * (stay + flip*z)**(n-x) is the weight at count k.
    To increment x, divide by (stay + flip*z), then multiply by (flip + stay*z).
    Only coefficients through the upper edge of the window are needed.
    """
    coefficients = binomial_coefficients(n, flip, stay, hi)
    yield sum(coefficients[lo:hi + 1])
    for _ in range(n):
        previous = 0
        for k, coefficient in enumerate(coefficients):
            quotient, remainder = divmod(coefficient - flip * previous, stay)
            assert remainder == 0
            coefficients[k] = flip * quotient + stay * previous
            previous = quotient
        yield sum(coefficients[lo:hi + 1])


def audit_count_recurrence():
    """Compare the truncated polynomial calculation with direct enumeration."""
    n, flip, stay, lo, hi = 5, 2, 5, 1, 3
    expected = []
    for x in range(n + 1):
        prewrite = (1 << x) - 1
        expected.append(sum(
            flip ** fault.bit_count() * stay ** (n - fault.bit_count())
            for fault in range(1 << n)
            if lo <= (prewrite ^ fault).bit_count() <= hi
        ))
    assert list(window_weight_by_prewrite_count(n, flip, stay, lo, hi)) == expected


def decimal_lower_bound(value, places=6):
    """Truncate downward so displayed bounds remain valid."""
    scale = 10 ** places
    scaled = (value.numerator * scale) // value.denominator
    whole, digits = divmod(scaled, scale)
    return f"{whole}.{digits:0{places}d}"


def product_tv(n, left, right):
    """Compute TV between Bernoulli products via their Hamming-weight laws."""
    left_weights = binomial_coefficients(n, left.numerator, left.denominator - left.numerator, n)
    right_weights = binomial_coefficients(n, right.numerator, right.denominator - right.numerator, n)
    left_scale = left.denominator ** n
    right_scale = right.denominator ** n
    numerator = sum(
        abs(a * right_scale - b * left_scale) for a, b in zip(left_weights, right_weights)
    )
    return Fraction(numerator, 2 * left_scale * right_scale)


def audit_hidden_drift():
    """Give a finite worst-case TV lower bound over hidden final-write rates.

    With identical reference data the prewrite count law is shared. The
    average final probability of a common target window is at most the
    maximum over deterministic input counts; one rate is at most that good.
    Each drift rate admits its own exact compensation with matched reference.
    """
    target = Fraction(2, 7)
    rate_denominator = 32
    rate_numerators = (4, 5, 6, 7, 8)
    rates = [Fraction(numerator, rate_denominator) for numerator in rate_numerators]
    compensation = [(target - rate) / (1 - 2 * rate) for rate in rates]
    for prewrite, rate in zip(compensation, rates):
        assert 0 < rate < target and 0 < prewrite < 1
        assert rate + (1 - 2 * rate) * prewrite == target

    stale = rates[-1] + (1 - 2 * rates[-1]) * compensation[0]
    print("Independent-check drift, Gibbs bit rate=2/7, hidden flip rates=4/32 through 8/32")
    print("Each matched Bernoulli product write has exact TV=0")
    for n in (64, 256, 1024):
        center = n * target.numerator // target.denominator
        half_width = isqrt(n) // 2
        lo, hi = center - half_width, center + half_width
        gibbs_weights = binomial_coefficients(n, 2, 5, hi)
        target_window = Fraction(sum(gibbs_weights[lo:hi + 1]), 7 ** n)
        average_numerators = [0] * (n + 1)
        for flip in rate_numerators:
            masses = window_weight_by_prewrite_count(n, flip, rate_denominator - flip, lo, hi)
            for count, mass in enumerate(masses):
                average_numerators[count] += mass

        maximum_average = Fraction(max(average_numerators), len(rates) * rate_denominator ** n)
        minimax_lower = max(0, target_window - maximum_average)
        stale_tv = product_tv(n, stale, target)
        assert 0 < minimax_lower <= stale_tv < 1
        print(
            f"{n:4} checks, window [{lo}, {hi}], "
            f"worst-case TV >= {decimal_lower_bound(minimax_lower)}, "
            f"stale low-rate compensation TV >= {decimal_lower_bound(stale_tv)}"
        )


if __name__ == "__main__":
    audit_check_moments()
    audit_flip_threshold()
    audit_count_recurrence()
    audit_hidden_drift()
