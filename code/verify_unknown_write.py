"""Exact finite checks for whole-layer Pauli compensation with unknown SPAM."""

from fractions import Fraction as F
from itertools import combinations
from math import comb, prod


def phase(x, y):
    """The commutation character for packed two-bit Pauli labels."""
    parity = ((x & (y >> 1)) ^ (y & (x >> 1))) & 0x55555555
    return (-1) ** parity.bit_count()


def move(label, source, target):
    """Embed a Pauli label from ordered source sites into ordered target sites."""
    output = 0
    for index, site in enumerate(source):
        if site in target:
            output |= ((label >> (2 * index)) & 3) << (2 * target.index(site))
    return output


def subsets(sites):
    return [
        subset
        for size in range(len(sites) + 1)
        for subset in combinations(sites, size)
    ]


def convolution(left, right):
    result = [F(0)] * len(left)
    for x, left_value in enumerate(left):
        if not left_value:
            continue
        for y, right_value in enumerate(right):
            if right_value:
                result[x ^ y] += left_value * right_value
    return result


def distribution(size, seed, scale):
    probability = [F(0)] + [
        scale * ((3 * error + seed) % 7 + 1) if (error + seed) % 6 else F(0)
        for error in range(1, size)
    ]
    probability[0] = 1 - sum(probability)
    return probability


def signal(eigenvalue, label):
    contrast = F(3 + label % 5, 12)
    offset = F((label % 3) - 1, 11)
    observations = []
    for exponent in (0, 1):
        expectation = F(0)
        for prepared_sign in (-1, 1):
            output_mean = offset + prepared_sign * contrast * eigenvalue**exponent
            assert abs(output_mean) < 1
            for measured_sign in (-1, 1):
                readout_probability = (1 + measured_sign * output_mean) / 2
                expectation += prepared_sign * measured_sign * readout_probability / 2
        observations.append(expectation)
    assert observations == [contrast, contrast * eigenvalue]
    return observations


def race(numerator, denominator, coefficient_bound):
    """Sum a normalized two-branch race exactly, including rejection."""
    plus = numerator / (2 * coefficient_bound)
    minus = (denominator - numerator) / (2 * coefficient_bound)
    assert 0 < plus < 1 and 0 < minus < 1
    success = plus + minus
    assert 0 < success <= 1
    return plus / success


def local_factors(layer_eigenvalues, support, sites):
    factors = {}
    for char in range(4 ** len(support)):
        numerators, denominators = [], []
        for subset in subsets(support):
            restriction = move(move(char, support, subset), subset, sites)
            before, after = signal(layer_eigenvalues[restriction], restriction)
            if (len(support) - len(subset)) % 2 == 0:
                numerators.append(after)
                denominators.append(before)
            else:
                numerators.append(before)
                denominators.append(after)
        numerator, denominator = prod(numerators), prod(denominators)
        factors[char] = (numerator, denominator)
        assert race(denominator / 2, numerator, 2) == denominator / (2 * numerator)
    return factors


def verify_moments(max_tags, boltzmann, c):
    for count in range(max_tags + 1):
        for check in (0, 1):
            moments = [
                c**size * boltzmann**((check ^ (size % 2)) - check)
                for size in range(count + 1)
            ]
            atom = [
                sum(
                    (-1) ** extra * comb(count - size, extra) * moments[size + extra]
                    for extra in range(count - size + 1)
                )
                for size in range(count + 1)
            ]
            assert min(atom) >= 0
            for size in range(count + 1):
                assert moments[size] == sum(
                    comb(count - size, extra) * atom[size + extra]
                    for extra in range(count - size + 1)
                )


def run_example(name, sites, checks, location_supports):
    pauli_count = 4 ** len(sites)
    syndrome_count = 2 ** len(checks)
    syndrome = [
        sum((phase(error, check) == -1) << index for index, check in enumerate(checks))
        for error in range(pauli_count)
    ]
    assert all(phase(x, y) == 1 for x in checks for y in checks)
    legal = set(syndrome)
    supports = sorted({item for support in location_supports for item in subsets(support) if item})
    effects = {
        support: [syndrome[move(error, support, sites)] for error in range(4 ** len(support))]
        for support in supports
    }
    max_tags = max(
        2 * sum((mask >> j) & 1 for entries in effects.values() for mask in entries)
        for j in range(len(checks))
    )
    max_shift = max(mask.bit_count() for entries in effects.values() for mask in entries)
    c = F(1, 100 * max_tags)
    scale = c**max_shift / 10**7
    boltzmann = F(1, 3)
    verify_moments(max_tags, boltzmann, c)

    def layer(drift):
        law = [F(1)] + [F(0)] * (pauli_count - 1)
        for index, support in enumerate(location_supports):
            local = distribution(4 ** len(support), index + 1, scale * (1 + drift * (index + 1)))
            embedding = [F(0)] * pauli_count
            for error, weight in enumerate(local):
                embedding[move(error, support, sites)] = weight
            for character in range(1, len(local)):
                anti = sum(
                    value for error, value in enumerate(local) if phase(character, error) < 0
                )
                assert anti < F(1, 8)
                assert F(1, 2) / (1 - 2 * anti) == F(1, 2) / (1 - F(1, 2) * 4 * anti)
            law = convolution(law, embedding)
        return law

    actual = layer(F(1, 5))
    design = layer(0)
    actual_fourier = [
        sum(phase(error, char) * value for error, value in enumerate(actual))
        for char in range(pauli_count)
    ]
    factors = {support: local_factors(actual_fourier, support, sites) for support in supports}
    for char in range(pauli_count):
        assert actual_fourier[char] == prod(
            factors[support][move(char, sites, support)][0]
            / factors[support][move(char, sites, support)][1]
            for support in supports
        )
    assert any(num > den for pair in factors.values() for num, den in pair.values())

    bound = max(abs(1 - num / den) for pair in factors.values() for num, den in pair.values())
    b = 2 * bound + scale
    signed_inverse = [F(1)] + [F(0)] * (syndrome_count - 1)
    positive_masks = [F(1)] + [F(0)] * (syndrome_count - 1)
    principal_normalizer = F(1)
    probability_identities = 0
    for support in supports:
        entries = factors[support]
        size = len(entries)
        inv_spectrum = [den / num for num, den in entries.values()]
        inverse = [
            sum(phase(error, char) * inv_spectrum[char] for char in entries) / size
            for error in range(size)
        ]
        assert sum(inverse) == 1 and inverse[0] > 0
        shift_kernel = [F(0)] * syndrome_count
        for error, value in enumerate(inverse):
            shift_kernel[effects[support][error]] += value
        signed_inverse = convolution(signed_inverse, shift_kernel)

        contracted = [F(1)] + [F(0)] * (syndrome_count - 1)
        marks = F(0)
        principal_normalizer *= inverse[0]
        for error in range(1, size):
            shift = effects[support][error]
            count = shift.bit_count()
            mark_factor = c**count
            signed_sum = F(0)
            for sign in (-1, 1):
                proposed = F(0)
                for char, (numerator, denominator) in entries.items():
                    value = denominator / 2 + sign * phase(error, char) * (
                        denominator - numerator
                    ) / (2 * b)
                    selected = race(value, denominator, 2 + 1 / b)
                    assert F(1, 4) <= selected <= F(3, 4)
                    proposed += selected * inv_spectrum[char] / sum(inv_spectrum)
                    probability_identities += 1
                assert 2 * (size - 1) * b / mark_factor < 1
                expected = (b + sign * inverse[error] / inverse[0]) / (2 * mark_factor)
                actual_mark = b * proposed / mark_factor
                assert actual_mark == expected > 0
                marks += actual_mark
                signed_sum += sign * actual_mark * mark_factor
            assert signed_sum == inverse[error] / inverse[0]
            contracted[shift] += signed_sum
        assert 0 < marks < F(1, 2)
        positive_masks = convolution(positive_masks, contracted)

    def push(law):
        result = [F(0)] * syndrome_count
        for error, value in enumerate(law):
            result[syndrome[error]] += value
        return result

    weight = [boltzmann**label.bit_count() if label in legal else F(0) for label in range(syndrome_count)]
    gibbs = [w / sum(weight) for w in weight]
    precompensated = convolution(signed_inverse, gibbs)
    positive_precompensated = [
        p * principal_normalizer for p in convolution(positive_masks, gibbs)
    ]
    assert precompensated == positive_precompensated
    assert sum(precompensated) == 1 and all(precompensated[s] > 0 for s in legal)
    assert convolution(precompensated, push(actual)) == gibbs
    assert min(gibbs) == 0

    design_reciprocals = [
        1 / sum(phase(e, char) * prob for e, prob in enumerate(design))
        for char in range(pauli_count)
    ]
    design_inverse = [
        sum(phase(error, char) * eigen for char, eigen in enumerate(design_reciprocals))
        / pauli_count
        for error in range(pauli_count)
    ]
    mismatched = convolution(convolution(push(design_inverse), gibbs), push(actual))
    drift_tv = sum(abs(p - q) for p, q in zip(mismatched, gibbs)) / 2
    assert drift_tv > 0
    print(
        f"{name}: {len(checks)} checks, {len(legal)} legal syndromes, "
        f"{len(supports)} factors, {probability_identities} exact mark identities; "
        f"matched TV=0, plug-in drift TV={float(drift_tv):.8g}"
    )


def checked_string(sequence):
    return sum(symbol << (2 * i) for i, symbol in enumerate(sequence))


def run_drift_stress():
    """A measurable change after testing, outside the conservative sampler bound."""
    checks = tuple(map(checked_string, ((1, 1), (1, 1), (2, 2), (2, 2))))
    syndromes = [
        sum((phase(error, check) < 0) << j for j, check in enumerate(checks))
        for error in range(16)
    ]
    legal = set(syndromes)
    target_weight = [F(1, 2) ** value.bit_count() if value in legal else F(0) for value in range(16)]
    target = [weight / sum(target_weight) for weight in target_weight]

    def channel(rates):
        probabilities = [F(0)] * 16
        for first in range(4):
            for second in range(4):
                probabilities[syndromes[first | second << 2]] += rates[0][first] * rates[1][second]
        return probabilities

    def inverse(law):
        def character(x, y):
            return (-1) ** (x & y).bit_count()

        eigenvalues = [sum(character(x, y) * p for x, p in enumerate(law)) for y in range(16)]
        assert min(eigenvalues) > 0
        return [sum(character(x, y) / val for y, val in enumerate(eigenvalues)) / 16 for x in range(16)]

    def total_variation(law):
        return sum(abs(found - true) for found, true in zip(law, target)) / 2

    test_noise = channel(
        ((F(970, 1000), F(13, 1000), F(7, 1000), F(10, 1000)),
         (F(960, 1000), F(11, 1000), F(17, 1000), F(12, 1000)))
    )
    changed_noise = channel(
        ((F(945, 1000), F(18, 1000), F(23, 1000), F(14, 1000)),
         (F(935, 1000), F(14, 1000), F(31, 1000), F(20, 1000)))
    )
    old_prewritten = convolution(inverse(test_noise), target)
    new_prewritten = convolution(inverse(changed_noise), target)
    assert sum(old_prewritten) == sum(new_prewritten) == 1
    assert all(old_prewritten[x] == new_prewritten[x] == 0 for x in range(16) if x not in legal)
    minimum = min(min(old_prewritten[x], new_prewritten[x]) for x in legal)
    assert minimum > 0
    assert convolution(old_prewritten, test_noise) == target
    assert convolution(new_prewritten, changed_noise) == target
    stale = total_variation(convolution(old_prewritten, changed_noise))
    unmanaged = total_variation(convolution(target, changed_noise))
    assert stale > F(1, 100) and unmanaged > stale
    print(
        "post-test drift, outside the sufficient sampler bound: "
        f"minimum lawful preweight={float(minimum):.8g}, "
        f"stale TV={float(stale):.8g}, without compensation TV={float(unmanaged):.8g}, "
        "new matched TV=0"
    )


if __name__ == "__main__":
    run_example(
        "one redundant CSS sector",
        (0, 1, 2),
        tuple(map(checked_string, ((1, 1, 0), (0, 1, 1), (1, 0, 1), (2, 2, 2)))),
        ((0, 1), (1, 2), (2,)),
    )
    run_example(
        "two redundant CSS sectors",
        (0, 1, 2, 3),
        tuple(
            map(
                checked_string,
                ((1, 1, 0, 0), (0, 0, 1, 1), (1, 1, 1, 1),
                 (2, 2, 0, 0), (0, 0, 2, 2), (2, 2, 2, 2)),
            )
        ),
        ((0, 1), (1, 2), (1, 3), (3,)),
    )
    run_drift_stress()
