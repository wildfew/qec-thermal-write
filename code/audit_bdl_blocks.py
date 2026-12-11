"""Exhaust isolated finite parity and cut models of BDL's local rules.

The models exercise the three combinatorial steps in Appendix A. Their
graphs are synthetic and assembled directly from the stated local rules.
"""

from itertools import product


def bit(word, index):
    return (word >> index) & 1


def cut(word, edges):
    """Return the bit mask of graph edges with unequal endpoint values."""
    return sum(
        (bit(word, left) ^ bit(word, right)) << index
        for index, (left, right) in enumerate(edges)
    )


def audit_dual_parity():
    """Use adjacency flips to move a parity to one fixed representative."""
    checked = 0
    for size in range(2, 8):
        columns = tuple(3 << index for index in range(size - 1))
        for syndrome in range(1 << size):
            coarse = syndrome.bit_count() % 2
            residual = syndrome ^ coarse
            correction = 0
            for index in reversed(range(size - 1)):
                if bit(residual, index + 1):
                    correction |= 1 << index
                    residual ^= columns[index]

            lifted = coarse
            for index, column in enumerate(columns):
                if bit(correction, index):
                    lifted ^= column
            assert residual == 0 and lifted == syndrome
            assert coarse <= syndrome.bit_count()
            assert syndrome != 0 or correction == 0
            checked += 1

    print(f"BDL dual parity model, {checked} inputs on paths of 2 to 7 checks")


def audit_face_exports(name, vertices, edges):
    """Apply the center adjustment and the four-region pairing costs."""
    interfaces = {}
    for assignment in range(1 << vertices):
        interfaces.setdefault(cut(assignment, edges), assignment)

    tested = tight = swapped = 0
    for faces in product(range(16), repeat=len(edges)):
        totals = sum((face.bit_count() % 2) << j for j, face in enumerate(faces))
        if totals not in interfaces:
            continue

        center = cut(interfaces[totals], edges)
        first = sum(bit(face, 0) for face in faces)
        second = sum(bit(face, 1) for face in faces)
        chosen_copy = int(second > first)
        swapped += chosen_copy
        export = 0
        for j, face in enumerate(faces):
            corrected = face ^ (bit(center, j) << chosen_copy)
            a0, a1, left, right = (bit(corrected, i) for i in range(4))
            assert (a0 + a1 + left + right) % 2 == 0

            # Pair 00/11 copy leftovers and 00/11 lateral leftovers on
            # their respective sides. Unequal copy parities require one
            # copy-to-lateral crossing.
            cost = 2 * a0 + 2 * left if a0 == a1 else 1
            assert cost <= corrected.bit_count() - (a0 ^ a1)
            export += cost

        weight = sum(face.bit_count() for face in faces)
        assert export <= weight
        assert weight != 0 or (interfaces[totals] == 0 and export == 0)
        tight += (export == weight > 0)
        tested += 1

    assert tested == len(interfaces) * 8 ** len(edges)
    assert tight > 0 and swapped > 0
    print(
        f"BDL replication X model, {name}, "
        f"{tested} legal parity patterns, {tight} nonzero tight cases"
    )


def audit_paired_stars(name, branch_lengths):
    """Enumerate cuts and charge distinct defect edges to occupied terminals."""
    edges = []
    terminals = [[], []]
    branches = [[], []]
    vertices = 2
    for copy, lengths in enumerate(branch_lengths):
        for length in lengths:
            vertex = copy
            branch = []
            for _ in range(length):
                branch.append(len(edges))
                edges.append((vertex, vertices))
                vertex = vertices
                vertices += 1
            terminals[copy].append(vertex)
            branches[copy].append(branch)

    transverse = len(edges)
    edges.extend(zip(*terminals))
    all_ones = (1 << vertices) - 1
    seen = set()
    tight = 0
    for labeling in range(0, 1 << vertices, 2):
        syndrome = cut(labeling, edges)
        assert syndrome not in seen
        seen.add(syndrome)

        pairs = [(bit(labeling, left), bit(labeling, right)) for left, right in zip(*terminals)]
        if pairs.count((1, 1)) > pairs.count((0, 0)):
            labeling ^= all_ones
            pairs = [(1 - left, 1 - right) for left, right in pairs]
        assert cut(labeling, edges) == syndrome
        assert syndrome != 0 or labeling == 0

        exported = sum(left + right for left, right in pairs)
        assert exported <= 2 * len(pairs) - exported
        charged = {
            transverse + k for k, (left, right) in enumerate(pairs) if left != right
        }
        occupied = [k for k, pair in enumerate(pairs) if pair == (1, 1)]
        empty = [k for k, pair in enumerate(pairs) if pair == (0, 0)]
        for one, zero in zip(occupied, empty):
            for copy in range(2):
                path = branches[copy][one] + branches[copy][zero]
                defects = [edge for edge in path if bit(syndrome, edge)]
                assert len(defects) % 2 == 1
                assert defects[0] not in charged
                charged.add(defects[0])

        assert all(bit(syndrome, edge) for edge in charged)
        assert exported == len(charged) <= syndrome.bit_count()
        tight += (exported == syndrome.bit_count() > 0)

    assert len(seen) == 1 << (vertices - 1) and tight > 0
    print(
        f"BDL replication Q model, {name}, "
        f"{len(seen)} distinct cuts, {tight} nonzero tight cases"
    )


if __name__ == "__main__":
    audit_dual_parity()
    audit_face_exports("3-face link path", 4, ((0, 1), (1, 2), (2, 3)))
    audit_face_exports("4-face link cycle", 4, ((0, 1), (1, 2), (2, 3), (3, 0)))
    audit_paired_stars("2 paired branches", ((1, 1), (1, 1)))
    audit_paired_stars("3 subdivided paired branches", ((2, 2, 2), (2, 2, 2)))
    audit_paired_stars("4 paired branches with unequal lengths", ((1, 2, 1, 2), (2, 1, 2, 1)))
