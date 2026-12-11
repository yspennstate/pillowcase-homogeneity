#!/usr/bin/env python3
"""Check small instances of the area proof using the original torus map."""

from decimal import Decimal, ROUND_HALF_EVEN, localcontext
from itertools import product


def apply(matrix, vector):
    x, y = vector
    (a, b), (c, d) = matrix
    return a * x + b * y, c * x + d * y


def residue(point, denominator):
    return tuple(value % denominator for value in point)


def mod_norm_squared(point, denominator):
    centered = [min(value, denominator - value) for value in point]
    return sum(value * value for value in centered)


def check_branch_grid():
    matrix = ((2, 1), (1, 1))
    denominator = 101
    inverse_radius = 4 * (1 + sum(abs(a) for row in matrix for a in row))
    counts = [0, 0, 0]
    for point in product(range(denominator), repeat=2):
        lifted = tuple((a + denominator // 2) % denominator - denominator // 2 for a in point)
        current = point
        reference_lift = lifted
        for time in range(len(counts)):
            if mod_norm_squared(current, denominator) * inverse_radius**2 > denominator**2:
                break
            assert sum(a * a for a in reference_lift) * inverse_radius**2 <= denominator**2
            assert residue(reference_lift, denominator) == current
            counts[time] += 1
            current = residue(apply(matrix, current), denominator)
            reference_lift = apply(matrix, reference_lift)
    assert all(count > 1 for count in counts)
    assert counts == sorted(counts, reverse=True)
    branch = list(product(range(2), repeat=2))
    fixed = [point for point in branch if residue(apply(matrix, point), 2) == point]
    assert fixed == [(0, 0)]
    print(f"origin grid={denominator}x{denominator} radius=1/{inverse_radius} "
          f"counts n=1,2,3: {counts}; fixed two-torsion points at n=1: {len(fixed)}")


def torus_distance_squared(left, right):
    differences = [a - b for a, b in zip(left, right)]
    return sum((value - value.to_integral_value(rounding=ROUND_HALF_EVEN))**2
               for value in differences)


def check_strips(matrix, denominator, radius, period_multiple=1):
    (a, b), (c, d) = matrix
    assert a * d - b * c == 1
    assert a + d > 2 and b != 0
    trace = Decimal(a + d)
    growth = (trace + (trace * trace - 4).sqrt()) / 2

    def unit_eigenvector(eigenvalue):
        y = eigenvalue - a
        length = (Decimal(b * b) + y * y).sqrt()
        return Decimal(b) / length, y / length

    stable = unit_eigenvector(1 / growth)
    unstable = unit_eigenvector(growth)
    determinant = stable[0] * unstable[1] - stable[1] * unstable[0]
    assert determinant != 0
    p_stable = unstable[1] / (denominator * determinant)
    p_unstable = -stable[1] / (denominator * determinant)
    half_width = min(radius / 8, Decimal(1) / 16)
    assert abs(p_stable) < half_width and 0 < abs(p_unstable) < half_width

    initial = (1, 0)
    raw_orbit = [initial]
    point = residue(apply(matrix, initial), denominator)
    while point != initial:
        assert len(raw_orbit) < min(denominator**2, 256)
        raw_orbit.append(point)
        point = residue(apply(matrix, point), denominator)
    period = len(raw_orbit)
    return_time = period * period_multiple
    contraction = growth**(-return_time)
    while contraction * half_width >= (1 - contraction) * abs(p_unstable):
        return_time += period
        contraction = growth**(-return_time)
    # Leave at least 150 digits after the largest potential forward expansion.
    assert 4 * return_time * growth.adjusted() + 4 * return_time < 850
    orbit = [tuple(Decimal(value) / denominator for value in point) for point in raw_orbit]
    tolerance = Decimal("1e-100")
    checks = 0
    max_squared = Decimal(0)
    for blocks in range(1, 5):
        intervals = []
        for word in product((-1, 1), repeat=blocks):
            def initial_unstable(final):
                for sign in reversed(word):
                    final = (1 - contraction) * sign * p_unstable + contraction * final
                return final

            lower = initial_unstable(-half_width)
            upper = initial_unstable(half_width)
            assert lower >= -half_width and upper <= half_width and lower < upper
            nominal = 2 * half_width * contraction**blocks
            assert abs((upper - lower) / nominal - 1) < tolerance
            intervals.append((lower, upper))
            for s, u in product((-half_width, Decimal(0), half_width),
                                (lower, (lower + upper) / 2, upper)):
                point = tuple(s * va + u * vb for va, vb in zip(stable, unstable))
                for time in range(blocks * return_time + 1):
                    ref = orbit[time % period]
                    minus_ref = tuple(-value for value in ref)
                    distance_squared = min(torus_distance_squared(point, ref),
                                           torus_distance_squared(point, minus_ref))
                    assert distance_squared <= radius**2
                    max_squared = max(max_squared, distance_squared)
                    point = apply(matrix, point)
                    point = tuple(v - v.to_integral_value(rounding=ROUND_HALF_EVEN) for v in point)
                    checks += 1
        intervals.sort()
        assert all(left[1] < right[0] for left, right in zip(intervals, intervals[1:]))
    print(f"A={matrix} denominator={denominator} delta={radius} "
          f"period={period} T={return_time} blocks=1..4 "
          f"sampled_observations={checks} max(distance/delta)={max_squared.sqrt() / radius:.8f}")


def main():
    print("Deterministic enumeration; seed=none; decimal precision=1000; peak budget=32 MiB.")
    check_branch_grid()
    with localcontext() as context:
        context.prec = 1000
        check_strips(((2, 1), (1, 1)), 29, Decimal("0.5"))
        check_strips(((2, 1), (1, 1)), 987, Decimal("0.01"))
        check_strips(((3, 2), (1, 1)), 43, Decimal("0.25"))
        check_strips(((-1, 2), (-3, 5)), 53, Decimal("0.25"))
        check_strips(((962, 31), (31, 1)), 31, Decimal("0.5"))
        check_strips(((962, 31), (31, 1)), 31, Decimal("0.5"), period_multiple=2)
    print("All assertions passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
