"""Lattice geometry of walks on Z^3: chords, turns, detours, charges and symmetry reduction.

Directions are encoded as integers 0..5: direction d moves along axis d // 2,
in the positive sense if d is even and in the negative sense if d is odd.
"""


def move(point, d):
    out = list(point)
    out[d // 2] += 1 if d % 2 == 0 else -1
    return tuple(out)


def distance(a, b):
    return sum(abs(x - y) for x, y in zip(a, b))


def edge(x, y):
    return frozenset((x, y))


def detour(path, a):
    """The two detour edges of the turn at index a, or the empty set if a is not a turn."""
    x, middle, z = path[a:a + 3]
    w = tuple(b + c - d for b, c, d in zip(x, z, middle))
    if w == middle:
        return frozenset()
    return frozenset((edge(x, w), edge(z, w)))


def new_labels(path, m):
    """Labels (k, t, s) of the last step of `path` for memory m (Section 4 of the paper).

    k is the number of new short chords, t indicates a new turn, and s is the charge,
    counted in half-units of the factor F.
    """
    j = len(path) - 1
    turn = int(j >= 2 and bool(detour(path, j - 2)))
    horizon = 2 * ((m + 2) // 2)
    start = next(i for i in range(max(0, j - 1 - m), j)
                 if j - 1 - i + distance(path[i], path[j - 1]) <= horizon)
    older = [i for i in range(start, j - 1) if distance(path[i], path[j]) == 1]
    full = [i for i in range(max(0, j - 1 - m), j - 1) if distance(path[i], path[j]) == 1]
    if full != older:
        raise AssertionError("the stored part of the walk lost a short chord")

    def payment(i, square, a, b):
        chord = edge(path[i], path[j])
        if chord not in square:
            return 0
        other = edge(path[a], path[b])
        if other not in square or other == chord:
            raise AssertionError("second detour edge assigned incorrectly")
        return 1 if 2 <= abs(a - b) <= m + 1 else 2

    charge = reserve = 0
    for i in older:
        maximal = 2 if j - i + 2 > m + 1 else 1
        charge += payment(i, detour(path, i), i + 2, j)
        charge += maximal if i - 2 < start else payment(i, detour(path, i - 2), i - 2, j)
        charge += payment(i, detour(path, j - 2), j - 2, i)
        reserve = max(reserve, maximal)
    return len(older), turn, charge + reserve


def canonical_word(word):
    """Reduce a direction word modulo the 48 signed permutations of the coordinate axes."""
    seen_axes = {}
    canonical = []
    for direction in word:
        axis, sign = divmod(direction, 2)
        if axis not in seen_axes:
            seen_axes[axis] = (len(seen_axes), sign)
        new_axis, first_sign = seen_axes[axis]
        canonical.append(2 * new_axis + (sign ^ first_sign))
    return tuple(canonical)
