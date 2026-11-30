"""Fixed-cohort decoder cost calibration on small supersingular examples."""
from collections import Counter
import csv
from itertools import groupby
import math
import random
import sys

import sympy as sp

from field import arithmetic

P = 10007


def modular_coefficients():
    """Eliminate the genus-zero parameter for degrees 2 and 3."""
    t, u, v = sp.symbols("t u v")
    maps = {
        2: ((t + 16)**3, (t + 256)**3),
        3: ((t + 27)*(t + 3)**3, (t + 27)*(t + 243)**3),
    }
    coefficients = {}
    for ell, (a, b) in maps.items():
        phi = sp.Poly(sp.resultant(a - u*t, b - v*t**ell, t), v, u)
        phi = sp.Poly(phi.as_expr() / phi.LC(), v, u)
        assert phi.degree(v) == ell + 1 and phi.degree(u) == ell + 1
        assert phi.as_expr() == phi.as_expr().xreplace({u: v, v: u}).expand()
        coefficients[ell] = [
            [(
                int(phi.coeff_monomial(v**j * u**i)) % P, 0
            ) for i in range(ell + 2)] for j in range(ell + 2)
        ]
    return coefficients


def decode(inputs, coefficients, batched, indexed):
    zero, one, add, sub, mul, inv, prod, div, gcd, power, trim, counts = arithmetic(P)

    def linear(x):
        return [sub(zero, x), one]

    def horner(poly, x):
        value = zero
        for coefficient in reversed(poly):
            value = add(mul(value, x), coefficient)
        return value

    def tree(points):
        if len(points) == 1:
            return linear(points[0]), None
        mid = len(points) // 2
        left, right = tree(points[:mid]), tree(points[mid:])
        return prod(left[0], right[0]), (left, right)

    def evaluate(poly, node):
        divisor, children = node
        remainder = div(poly, divisor)[1] if len(poly) >= len(divisor) else poly
        if children is None:
            return [remainder[0] if remainder else zero]
        return evaluate(remainder, children[0]) + evaluate(remainder, children[1])

    def exact_div(poly, divisor):
        result, remainder = div(poly, divisor)
        assert not remainder
        return result

    def classes(poly):
        derivative = trim([mul((i, 0), poly[i]) for i in range(1, len(poly))])
        common = gcd(poly, derivative)
        distinct = exact_div(poly, common)
        exponent = 1
        while len(distinct) > 1:
            overlap = gcd(distinct, common)
            component = exact_div(distinct, overlap)
            if len(component) > 1:
                yield exponent, component
            distinct = overlap
            common = exact_div(common, overlap)
            exponent += 1

    def split(poly, seed, path):
        degree = len(poly) - 1
        tape = random.Random(repr((seed, path)))
        for _ in range(1024):
            trial = [(tape.randrange(P), tape.randrange(P)) for _ in range(degree)]
            value = power(trial, (P*P - 1)//2, poly) or [zero]
            value[0] = sub(value[0], one)
            left = gcd(poly, trim(value))
            if degree <= 4*(len(left) - 1) <= 3*degree:
                return left, exact_div(poly, left)
        raise RuntimeError("splitting retry limit reached")

    def roots(poly, seed, path=(), rank=None):
        if len(poly) == 2:
            return [mul(sub(zero, poly[0]), inv(poly[1]))]
        left, right = split(poly, seed, path)
        if rank is None:
            return roots(left, seed, path + (0,)) + roots(right, seed, path + (1,))
        left_size = len(left) - 1
        if rank < left_size:
            return roots(left, seed, path + (0,), rank)
        return roots(right, seed, path + (1,), rank - left_size)

    def select(poly, digit, seed):
        extracted = []
        for exponent, component in classes(poly):
            size = exponent * (len(component) - 1)
            class_seed = (seed, exponent)
            if indexed:
                if digit < size:
                    return roots(component, class_seed, rank=digit//exponent)[0]
                digit -= size
            else:
                for root in roots(component, class_seed):
                    extracted.extend([root] * exponent)
        assert not indexed, "rank outside multiset"
        return sorted(extracted)[digit]

    stages = {"specialization": counts.copy(), "selection": counts.copy()}
    endpoints = [start for start, _ in inputs]
    previous = [None] * len(inputs)
    requests = []
    for index, (_, chain) in enumerate(inputs):
        occurrence = {}
        for ell, digit in chain:
            j = occurrence.get(ell, 0)
            requests.append((ell, j, index, digit))
            occurrence[ell] = j + 1

    for (ell, j), layer in groupby(sorted(requests), key=lambda row: row[:2]):
        layer = list(layer)
        width = ell if batched else 1
        for offset in range(0, len(layer), width):
            block = layer[offset:offset + width]
            points = [endpoints[index] for _, _, index, _ in block]
            counts.clear()
            if batched:
                node = tree(points)
                polys = list(zip(*(evaluate(trim(poly[:]), node) for poly in coefficients[ell])))
            else:
                polys = [[horner(poly, points[0]) for poly in coefficients[ell]]]
            stages["specialization"].update(counts)
            counts.clear()
            for (_, _, index, digit), poly in zip(block, polys):
                poly = list(poly)
                if j:
                    poly = exact_div(poly, linear(previous[index]))
                start, chain = inputs[index]
                step = next(i for i, (prime, _) in enumerate(chain) if prime == ell) + j
                seed = (start, tuple(prime for prime, _ in chain), tuple(chain[:step]))
                endpoint = select(poly, digit, seed)
                previous[index], endpoints[index] = endpoints[index], endpoint
            stages["selection"].update(counts)
    return endpoints, stages


def main():
    coefficients = modular_coefficients()
    rng = random.Random(73921)
    rows = []
    for shape in ("uniform", "mixed"):
        for size in (16, 64, 256):
            inputs = []
            for index in range(size):
                primes = (2, 2, 3, 3) if shape == "uniform" else (2, 2, 3, 3)[:1 + index % 4]
                chain = [(ell, rng.randrange(ell + (j == 0 or primes[j - 1] != ell)))
                         for j, ell in enumerate(primes)]
                inputs.append(((1728, 0), chain))
            _, stages = decode(inputs, coefficients, True, True)
            layers = Counter()
            for _, chain in inputs:
                occurrences = Counter()
                for ell, _ in chain:
                    layers[ell, occurrences[ell]] += 1
                    occurrences[ell] += 1
            proxy = 0.0
            for (ell, _), count in layers.items():
                log_ell = math.log2(ell)
                root = ell * log_ell * max(1, math.log2(log_ell))
                specialization = root * log_ell
                blocks = (count + ell - 1) // ell
                proxy += 3 * (count * math.log2(P) * root + blocks * ell * specialization)
            measured = sum(sum(stage.values()) for stage in stages.values())
            rows.append((shape, size, proxy, measured))

    # Fit on smaller cohorts in log space, then evaluate the held-out sizes.
    training = [math.log(observed / proxy)
                for _, size, proxy, observed in rows if size < 256]
    factor = math.exp(sum(training) / len(training))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["shape", "calls", "split", "proxy", "field_operations",
                     "factor", "fitted_operations", "observed_over_fitted"])
    for shape, size, proxy, observed in rows:
        fitted = factor * proxy
        writer.writerow([shape, size, "fit" if size < 256 else "holdout",
                         f"{proxy:.6f}", observed, f"{factor:.9f}",
                         f"{fitted:.6f}", f"{observed / fitted:.6f}"])


if __name__ == "__main__":
    main()
