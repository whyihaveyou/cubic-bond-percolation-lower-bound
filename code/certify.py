"""Computer-assisted lower bound for bond percolation on Z^3 (Proposition 5.1 of the paper).

Builds the memory-m transfer matrix of selected geodesics with chords and midpoint groups,
rounds every weight upward to the grid 2^-32, and checks a strict row contraction in exact
integer arithmetic. The default arguments reproduce the theorem: --memory 14 --p 1109/5000.
"""

import argparse
from collections import Counter, defaultdict, deque
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import subprocess
import tempfile

from geometry import canonical_word, detour, distance, edge, move, new_labels


HERE = Path(__file__).resolve().parent
WEIGHT_UNIT = 2**32
EXPECTED = {  # (memory, p0): (states, transitions, maximal row, alpha) as printed in the paper
    (10, Fraction(1103, 5000)): (30499, 135750, 6349,
                                 Fraction(1101999435377273963, 1105875751401422848)),
    (14, Fraction(1109, 5000)): (8428182, 37135157, 2837821,
                                 Fraction(180095019163563839, 180673765015814144)),
}


def upper_weights(p):
    """Upward-rounded integer weights, in the label order expected by row_check.cpp."""
    f = 1 - p**2 / 2
    q = 1 - p
    values = []
    for chords in range(6):
        for half_marks in range(8 * chords + 1):
            for turn in (0, 1):
                exponent = 2 * turn + 8 * chords - half_marks
                square = (WEIGHT_UNIT * p * (q / f**4)**chords)**2 * f**exponent
                value = ceiling_root(square, 2)
                if not (value - 1)**2 < square <= value**2:
                    raise AssertionError("upward-rounded weight failed exact comparison")
                values.append(value)
    if len(values) != 252:
        raise AssertionError("label count changed")
    return values


def ceiling_root(value, order):
    """Smallest nonnegative integer whose `order`-th power is at least the rational `value`."""
    high, low = 1, 0
    while high**order * value.denominator < value.numerator:
        high *= 2
    while low < high:
        mid = (low + high) // 2
        if mid**order * value.denominator >= value.numerator:
            high = mid
        else:
            low = mid + 1
    return low


def check_midpoint_law(p):
    """Lemma 3.2: exact probability P(d, r) of one midpoint group and the recursion (3.2)."""
    q = 1 - p
    f = 1 - p**2 / 2
    # Group d incident bonds. Times with separation two are a subset of
    # consecutive pairs in increasing time order. The largest permissible
    # double-open count gives A_d; all outcomes with >=3 open bonds fail.
    if not 0 < p <= Fraction(1, 4) or not q <= f**4:
        raise ValueError("this certificate uses 0 < p <= 1/4")
    previous = None
    for d in range(2, 7):
        exact = 0
        for mask in range(1 << d):
            open_bonds = [i for i in range(d) if mask >> i & 1]
            count = len(open_bonds)
            chance = p**count * q**(d - count)
            if count <= 1:
                exact += chance
            elif count == 2 and open_bonds[1] == open_bonds[0] + 1:
                exact += chance / 2
        formula = q**d + d * p * q**(d - 1) + (d - 1) * p**2 * q**(d - 2) / 2
        if exact != formula or exact > f**(d - 1):
            raise AssertionError(f"midpoint group with {d} bonds failed")
        if previous is not None:
            difference = (d - 2) * q**(d - 3) * (p - p**2 / 2)**2
            if f * previous - exact != difference:
                raise AssertionError("geometric recurrence failed")
        previous = exact


def check_cube():
    """Check (iii): exact enumeration of the 2x2x2 cube, integrating the random tie-break."""
    vertices = tuple(product(range(2), repeat=3))
    bonds = [(a, b) for a, b in combinations(vertices, 2) if distance(a, b) == 1]
    root = (0, 0, 0)
    p = Fraction(1, 5)
    q, f = 1 - p, 1 - p**2 / 2
    chosen = defaultdict(Fraction)
    expected_size = 0
    for mask in range(1 << len(bonds)):
        adjacent = {v: [] for v in vertices}
        for i, (a, b) in enumerate(bonds):
            if mask >> i & 1:
                adjacent[a].append(b)
                adjacent[b].append(a)
        dist, queue = {root: 0}, deque([root])
        while queue:
            x = queue.popleft()
            for y in adjacent[x]:
                if y not in dist:
                    dist[y] = dist[x] + 1
                    queue.append(y)
        size = bin(mask).count("1")
        chance = p**size * q**(len(bonds) - size)
        expected_size += chance * len(dist)
        # For the path from y back to the root its first step is a uniform
        # predecessor. Parent orders at the distinct vertices are independent.
        routes = [(root, (root,), chance)]
        while routes:
            x, path, prob = routes.pop()
            chosen[path] += prob
            for y in adjacent[x]:
                if dist[y] == dist[x] + 1:
                    parents = sum(dist[z] == dist[x] for z in adjacent[y])
                    routes.append((y, (*path, y), prob / parents))
    if sum(chosen.values()) != expected_size:
        raise AssertionError("parent-tree paths do not reproduce the mean cluster size")

    repeated = long_chords = 0
    for path, probability in chosen.items():
        n = len(path) - 1
        chords = {(i, j): edge(path[i], path[j]) for i, j in combinations(range(n + 1), 2)
                  if j - i > 1 and distance(path[i], path[j]) == 1}
        pairs = [detour(path, i) for i in range(n - 1)]
        outside = defaultdict(set)
        turns = Counter()
        for i, pair in enumerate(pairs):
            if not pair:
                continue
            a, b, c = path[i:i+3]
            mid = tuple(a[j] + c[j] - b[j] for j in range(3))
            if mid not in path:
                outside[mid].update((i, i+2))
                turns[mid] += 1
        raw = p**n * q**len(chords)
        for mid, times in outside.items():
            d, r = len(times), turns[mid]
            if len([i for i in times if i+2 in times]) != r:
                raise AssertionError("a two-step pair was lost")
            raw *= q**d + d*p*q**(d-1) + r*p**2*q**(d-2)/2
        if probability > raw:
            raise AssertionError("cube chosen-path probability exceeds midpoint bound")
        repeated += any(count >= 2 for count in turns.values())
        long_chords += any(j-i > 4 for i, j in chords)
        for memory in (3, 14):
            short = {bond for (i, j), bond in chords.items() if j-i <= memory+1}
            turn_count = sum(bool(pair) for pair in pairs)
            blocked = sum(bool(pair & short) for pair in pairs)
            charge = sum(new_labels(path[:j+1], memory)[2] for j in range(1, n+1))
            if charge < 2 * blocked or charge > 8 * len(short):
                raise AssertionError("overlap charge failed on a cube path")
            local = p**n * q**len(short) * f**(turn_count-blocked)
            if raw > local:
                raise AssertionError("long-chord absorption failed on a cube path")
    if len(chosen) != 112 or not repeated or not long_chords:
        raise AssertionError("cube did not exercise the required geometry")
    print(f"cube_masks={1 << len(bonds)} chosen_paths={len(chosen)} "
          f"repeated_midpoint_paths={repeated} paths_with_span_gt_4={long_chords} "
          f"mean_cluster={expected_size}", flush=True)


def python_rows(memory, weights):
    """Reconstruct the graph from coordinate sets, using unbounded Python integers."""
    horizon = 2 * ((memory + 2) // 2)
    words, indices, rows = [()], {(): 0}, []
    for word in words:
        coords = [(0, 0, 0)]
        for direction in word:
            coords.append(move(coords[-1], direction))
        row = []
        for step in range(6):
            endpoint = move(coords[-1], step)
            if endpoint in coords:
                continue
            path = [*coords, endpoint]
            k, turn, marks = new_labels(path, memory)
            label = 8*k*(k-1) + 2*k + 2*marks + turn
            length = len(word) + 1
            first = next(i for i in range(max(0, length-memory), length+1)
                         if length-i + distance(path[i], endpoint) <= horizon)
            child = canonical_word((*word, step)[first:])
            if child not in indices:
                indices[child] = len(words)
                words.append(child)
            row.append((indices[child], weights[label]))
        rows.append(row)
    unit = 2**30
    h = [unit] * len(rows)
    for _ in range(72):
        out = [sum(h[j]*w for j, w in row) for row in rows]
        largest = max(out)
        h = [1 + unit*y//largest for y in out]
    out = [sum(h[j]*w for j, w in row) for row in rows]
    worst = 0
    for i, y in enumerate(out):
        if y*h[worst] > out[worst]*h[i]:
            worst = i
    if any(y >= WEIGHT_UNIT*x for y, x in zip(out, h)):
        raise AssertionError("Python coordinate graph failed strict contraction")
    print(f"python_states={len(rows)} transitions={sum(map(len, rows))} "
          f"worst={worst} failed_rows=0")
    return len(rows), sum(map(len, rows)), worst, Fraction(out[worst], WEIGHT_UNIT*h[worst])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--memory", type=int, default=14)
    parser.add_argument("--p", type=Fraction, default=Fraction(1109, 5000))
    parser.add_argument("--local-only", action="store_true")
    parser.add_argument("--sanitize", action="store_true",
                        help="enable C++ address, bounds, and undefined-behaviour checks")
    parser.add_argument("--python-rows", action="store_true",
                        help="also recompute all rows with coordinate sets in Python (use memory 10)")
    args = parser.parse_args()
    p = args.p
    check_midpoint_law(p)
    print(f"midpoint_group_masks=124 d=2..6 p={p}", flush=True)
    check_cube()
    if args.local_only:
        return
    weights = upper_weights(p)
    request = "midpoints " + " ".join(map(str, weights)) + "\n"
    with tempfile.TemporaryDirectory() as temp:
        kernel = Path(temp) / "row_check"
        flags = (["-O1", "-fsanitize=address,undefined,bounds", "-fno-sanitize-recover=all"]
                 if args.sanitize else ["-O3"])
        subprocess.run(["c++", "-std=c++17", *flags, "-Wall", "-Wextra", "-Werror",
                        str(HERE / "row_check.cpp"), "-o", str(kernel)],
                       check=True)
        result = subprocess.run([str(kernel), str(args.memory), "--split"], input=request,
                                text=True, check=True, stdout=subprocess.PIPE)
    print(result.stdout, end="")
    row, = [line for line in result.stdout.splitlines() if line.startswith("row_test=")]
    fields = dict(word.split("=") for word in row.split())
    ratio = Fraction(int(fields["numerator"]), int(fields["denominator"]))
    if fields["row_test"] != "midpoints" or int(fields["failed_rows"]) or ratio >= 1:
        raise AssertionError("full strict row contraction failed")
    header = dict(word.split("=") for word in result.stdout.splitlines()[0].split())
    counts = (int(header["states"]), int(header["transitions"]), int(fields["worst"]), ratio)
    if (args.memory, p) in EXPECTED and counts != EXPECTED[args.memory, p]:
        raise AssertionError("state counts or row contraction differ from the paper")
    if args.python_rows and python_rows(args.memory, weights) != counts:
        raise AssertionError("independent Python and C++ graph certificates differ")
    bound = p / ratio
    if bound > Fraction(1, 4):
        raise AssertionError("endpoint outside the proved monotonicity range")
    print(f"alpha={ratio} pc_lower={bound} decimal={float(bound):.15f}")
    mu_gap = bound - 1 / Fraction("4.572140")
    print(f"pc_minus_inverse_mu_lower={mu_gap} decimal={float(mu_gap):.15f}")


if __name__ == "__main__":
    main()
