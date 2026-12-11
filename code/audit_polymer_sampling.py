"""Exact finite checks for the history-to-polymer reduction and sampler."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import lcm


def subsets(mask):
    choice = mask
    while True:
        yield choice
        if not choice:
            return
        choice = (choice - 1) & mask


def sites(mask):
    return [i for i in range(mask.bit_length()) if mask & (1 << i)]


def components(mask, adjacency):
    while mask:
        part = 0
        pending = mask & -mask
        while pending:
            site = pending & -pending
            part |= site
            vertex = site.bit_length() - 1
            pending = (pending | (adjacency[vertex] & mask)) & ~part
        yield part
        mask ^= part


def restriction(word, mask):
    return tuple(label if mask & (1 << i) else 0 for i, label in enumerate(word))


def support(word):
    return sum(1 << vertex for vertex, label in enumerate(word) if label)


def neighbourhood(mask, adjacency):
    near = mask
    for vertex in sites(mask):
        near |= adjacency[vertex]
    return near


def compatible(left, right, adjacency):
    return not (left & neighbourhood(right, adjacency))


def history_test():
    # Independent toy cochain: top columns (a,b,u), (d,e,v), and w.
    # The seed has legal words c0=c1. F sends c to (c,c,0) per block,
    # and delta sends f=(f0,f1,f2) to positions u,v,w.
    constraints = [
        ((7, 8), lambda a, b: a == b),
        ((0, 7), lambda a, c: a == c),
        ((1, 7), lambda b, c: b == c),
        ((3, 8), lambda d, c: d == c),
        ((4, 8), lambda e, c: e == c),
        ((2, 9), lambda u, f: u == f),
        ((5, 10), lambda v, f: v == f),
        ((6, 11), lambda w, f: w == f),
    ]
    n = 12
    top = (1 << 7) - 1
    adjacency = [0] * n
    for scope, _ in constraints:
        for vertex in scope:
            adjacency[vertex] |= sum(1 << other for other in scope if other != vertex)

    def valid(word):
        return all(test(*(word[i] for i in scope)) for scope, test in constraints)

    valid_words = {word for word in product((0, 1), repeat=n) if valid(word)}
    feasible_top = {
        (c, c, f0, c, c, f1, f2)
        for c, f0, f1, f2 in product((0, 1), repeat=4)
    }
    assert len(valid_words) == len(feasible_top)
    assert {word[:7] for word in valid_words} == feasible_top

    polymers = {
        word for word in valid_words
        if support(word) and list(components(support(word), adjacency)) == [support(word)]
    }
    collections = set()
    for word in valid_words:
        collection = frozenset(restriction(word, part) for part in components(support(word), adjacency))
        assert collection <= polymers
        assert sum((support(part) & top).bit_count() for part in collection) == (support(word) & top).bit_count()
        collections.add(collection)
    all_polymers = list(polymers)
    independently_compatible = set()
    for collection_mask in subsets((1 << len(polymers)) - 1):
        collection = [all_polymers[i] for i in sites(collection_mask)]
        if all(compatible(support(a), support(b), adjacency)
               for j, a in enumerate(collection) for b in collection[j + 1:]):
            combined = tuple(sum(part[i] for part in collection) for i in range(n))
            assert combined in valid_words
            independently_compatible.add(frozenset(collection))
    assert independently_compatible == collections
    for polymer in polymers:
        occupied = support(polymer)
        assert occupied.bit_count() <= 2 * (occupied & top).bit_count()
    print(f'History: {2**n} assignments, {len(valid_words)} legal, '
          f'{len(polymers)} polymers, {len(collections)} compatible collections')


def proposal_law(root, adjacency, weights, labels, p):
    """Enumerate independent colorings with the root forced to be active."""
    mass = defaultdict(Fraction)
    for colors in product(range(labels + 1), repeat=len(adjacency)):
        if not colors[root]:
            continue
        occupied = support(colors)
        raw_mass = (
            (p / labels) ** (occupied.bit_count() - 1)
            * (1 - p) ** (len(adjacency) - occupied.bit_count()) / labels
        )
        containing_root = next((piece for piece in components(occupied, adjacency) if piece & (1 << root)), 0)
        mass[restriction(colors, containing_root)] += raw_mass
    assert sum(mass.values()) == 1
    accepted = {}
    for polymer, raw_mass in mass.items():
        mask = support(polymer)
        if not mask:
            continue
        boundary = neighbourhood(mask, adjacency) & ~mask
        formula = (p / labels) ** (mask.bit_count() - 1) * (1 - p) ** boundary.bit_count() / labels
        assert raw_mass == formula
        weight = weights.get(polymer, Fraction(0))
        assert 0 <= weight <= formula
        accepted[polymer] = raw_mass * (weight / formula)
        assert accepted[polymer] == weight
    assert sum(accepted.values()) <= 1
    return accepted


def apply_step(configuration, action, masks, adjacency):
    kind, item = action
    if kind == 'delete':
        return frozenset(polymer for polymer in configuration if not masks[polymer] & (1 << item))
    if kind == 'birth' and all(compatible(masks[polymer], masks[item], adjacency)
                               for polymer in configuration - {item}):
        return configuration | {item}
    return configuration


def apply_bound(known, unknown, action, masks, adjacency):
    kind, item = action
    if kind == 'delete':
        return apply_step(known, action, masks, adjacency), unknown & ~(1 << item)
    if kind != 'birth' or item in known:
        return known, unknown
    if any(not compatible(masks[polymer], masks[item], adjacency) for polymer in known):
        return known, unknown
    if compatible(masks[item], unknown, adjacency):
        return known | {item}, unknown
    return known, unknown | masks[item]


def sampler_test(name, adjacency, disabled_vertices):
    n = len(adjacency)
    masks = {}
    weights = {}
    for word in product(range(3), repeat=n):
        mask = support(word)
        if mask and not mask & disabled_vertices and list(components(mask, adjacency)) == [mask]:
            masks[word] = mask
            weights[word] = Fraction(1, 512) ** mask.bit_count()

    actions = defaultdict(Fraction)
    for root in range(n):
        actions['delete', root] += Fraction(1, 2 * n)
        accepted = proposal_law(root, adjacency, weights, labels=2, p=Fraction(1, 8))
        actions['none', None] += (1 - sum(accepted.values())) / (2 * n)
        for polymer, weight in accepted.items():
            if weight:
                actions['birth', polymer] += weight / (2 * n)
    assert sum(actions.values()) == 1
    for vertex in range(n):
        birth_coefficient = sum(
            masks[polymer].bit_count() ** 2 * weight
            for polymer, weight in weights.items()
            if not compatible(masks[polymer], 1 << vertex, adjacency)
        )
        assert birth_coefficient <= Fraction(1, 2)

    configurations = set()
    for word in product(range(3), repeat=n):
        pieces = frozenset(restriction(word, part) for part in components(support(word), adjacency))
        if pieces <= masks.keys():
            configurations.add(pieces)
    stationary = {}
    transitions = {}
    for configuration in configurations:
        mass = Fraction(1)
        row = defaultdict(Fraction)
        for polymer in configuration:
            mass *= weights[polymer]
        stationary[configuration] = mass
        for action, probability in actions.items():
            updated = apply_step(configuration, action, masks, adjacency)
            assert updated in configurations
            row[updated] += probability
        assert sum(row.values()) == 1
        transitions[configuration] = row
    for x, y in product(configurations, repeat=2):
        assert stationary[x] * transitions[x][y] == stationary[y] * transitions[y][x]

    # Every exact start X, every subset B contained in X, and every U
    # covering X\B, including cases where U contains unnecessary vertices.
    state_checks = 0
    drift_checks = set()
    for configuration in configurations:
        polymers = list(configuration)
        for known_mask in subsets((1 << len(polymers)) - 1):
            known = frozenset(polymers[i] for i in sites(known_mask))
            unfixed = sum(masks[polymer] for polymer in configuration - known)
            remaining = ((1 << n) - 1) ^ unfixed
            for excess in subsets(remaining):
                unknown = unfixed | excess
                if (known, unknown) not in drift_checks:
                    updated_size = sum(
                        probability * apply_bound(known, unknown, action, masks, adjacency)[1].bit_count()
                        for action, probability in actions.items()
                    )
                    assert updated_size <= Fraction(4 * n - 1, 4 * n) * unknown.bit_count()
                    drift_checks.add((known, unknown))
                for action in actions:
                    actual = apply_step(configuration, action, masks, adjacency)
                    next_known, next_unknown = apply_bound(known, unknown, action, masks, adjacency)
                    assert next_known <= actual
                    actual_unknown = sum(masks[polymer] for polymer in actual - next_known)
                    assert not actual_unknown & ~next_unknown
                    state_checks += 1
    print(f'{name}: {len(configurations)} configurations, '
          f'{len(configurations)**2} detailed-balance pairs, '
          f'{state_checks} coupling steps, {len(drift_checks)} drift checks')


def standard_bath_test():
    """Check exact absorption certificates and a positive-temperature violation."""
    moves = (16, 29, 5, 27, 10, 9)
    n = 32
    reachable = {0}
    for move in moves:
        reachable |= {state ^ move for state in reachable}
    assert len(reachable) == n
    transient = [state for state in range(n) if state.bit_count() == 2]
    q = Fraction(1, 10_000)
    certificates = (
        ('Heat bath', Fraction(1, 2), 391,
         (205, 275, 205, 227, 275, 205, 113, 85, 85, 113), Fraction(396, 391)),
        ('Metropolis', Fraction(1), 49,
         (24, 30, 24, 25, 30, 24, 17, 14, 14, 17), Fraction(62, 49)),
    )
    for name, exchange_rate, denominator, numerators, expected_sum in certificates:
        absorption = {state: Fraction(num, denominator) for state, num in zip(transient, numerators)}
        absorption.update({0: 1, 1: 0, 2: 0, 4: 0, 8: 0, 16: 1})
        for state in transient:
            rates = {
                state ^ move: exchange_rate if (state ^ move).bit_count() == 2 else Fraction(1)
                for move in moves if (state ^ move).bit_count() <= 2
            }
            assert sum(rate * (absorption[target] - absorption[state])
                       for target, rate in rates.items()) == 0
            # Each weight-two state has access to a lower-energy state by
            # non-increasing moves, so the Dirichlet solution is unique.
            connected = {state}
            while all(target.bit_count() == 2 for target in connected):
                updated = connected | {
                    target ^ move for target in connected for move in moves
                    if (target ^ move).bit_count() <= 2
                }
                assert updated != connected
                connected = updated
        assert sum(absorption[state] for state in transient if state & 16) == expected_sum > 1

        transition = []
        for state in range(n):
            row = [Fraction(0)] * n
            for move in moves:
                target = state ^ move
                energy_change = target.bit_count() - state.bit_count()
                odds = q ** energy_change
                rate = odds / (1 + odds) if name == 'Heat bath' else min(Fraction(1), odds)
                row[target] = rate / len(moves)
            row[state] = 1 - sum(row)
            transition.append(row)
        scale = lcm(*(entry.denominator for row in transition for entry in row))
        integer_rows = [[(target, int(entry * scale)) for target, entry in enumerate(row) if entry]
                        for row in transition]

        # Uniformization at time 24 uses a Poisson parameter of 144. Round
        # each nonnegative walk vector coordinate down at every step. The
        # resulting sum is a lower bound before the Poisson normalization.
        poisson = 24 * len(moves)
        unit = 10 ** 25
        walk = [unit] + [0] * (n - 1)
        term = Fraction(1)
        exp_upper = Fraction(1)
        lower = Fraction(0)
        for step in range(1, 301):
            next_walk = [0] * n
            for state, mass in enumerate(walk):
                for target, coefficient in integer_rows[state]:
                    next_walk[target] += coefficient * mass
            walk = [mass // scale for mass in next_walk]
            term *= Fraction(poisson, step)
            exp_upper += term
            lower += term * sum(walk[state] for state in range(n) if state & 16) / unit
        # An upper bound on exp(poisson) uses a geometric series for the
        # positive omitted Taylor terms, whose successive ratios decrease.
        exp_upper += term * Fraction(poisson, 301) / (1 - Fraction(poisson, 302))
        certified_ratio = lower / (exp_upper * q)
        assert certified_ratio > 1
        # Round down in exact arithmetic to preserve the displayed inequality.
        decimal_scale = 10 ** 9
        scaled_lower = (certified_ratio.numerator * decimal_scale) // certified_ratio.denominator
        whole, decimal = divmod(scaled_lower, decimal_scale)
        print(f'{name}: zero-temperature absorption sum {expected_sum}, '
              f'certified cold marginal / q >= {whole}.{decimal:09d} (q=1/10000, t=24)')


if __name__ == '__main__':
    history_test()
    sampler_test('Four-site path', (2, 5, 10, 4), disabled_vertices=0)
    sampler_test('Five-site star with uncovered center', (30, 1, 1, 1, 1), disabled_vertices=1)
    standard_bath_test()
