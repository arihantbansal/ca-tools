"""Construct covering arrays by assigning erased cells to missing interactions."""

import argparse
import sys
from collections import defaultdict, deque
from dataclasses import dataclass
from itertools import combinations, product
from math import comb


@dataclass(frozen=True)
class Family:
    t: int
    q: int
    dimension: int
    width: int
    alphabets: tuple[int, ...]
    constants: tuple[int, ...] = ()

    def size(self, v):
        d = self.q - v
        targets = len(self.constants) or (d // self.width) * self.q**self.dimension
        return self.q**self.t - d - targets


# One matching works for every listed alphabet and every complete block of erasures.
FAMILIES = (
    Family(3, 27, 1, 2, (25,), tuple(range(2, 13))),
    Family(4, 16, 1, 1, (15,), (3, *range(5, 16))),
    Family(4, 19, 1, 1, (17, 18)),
    Family(4, 23, 1, 1, (20, 21)),
    Family(4, 25, 1, 1, (20, 21, 22, 23, 24)),
    Family(4, 27, 1, 1, (23, 24, 25)),
    Family(4, 29, 1, 2, (24, 25)),
    Family(5, 16, 2, 2, (14,)),
    Family(5, 16, 1, 1, (15,)),
    Family(5, 19, 2, 2, (17,)),
    Family(5, 19, 1, 1, (18,)),
    Family(5, 23, 2, 3, (20,)),
    Family(5, 23, 1, 1, (21, 22)),
    Family(5, 25, 2, 4, (20, 21)),
    Family(5, 25, 1, 2, (22, 23)),
    Family(5, 25, 1, 1, (24,), (3, 4, *range(7, 25))),
    Family(5, 27, 1, 1, (24, 25)),
    Family(6, 13, 3, 1, (12,)),
    Family(6, 16, 3, 2, (14,)),
    Family(6, 16, 2, 1, (15,)),
    Family(6, 19, 2, 1, (18,)),
    Family(6, 23, 2, 1, (20, 21, 22)),
    Family(6, 25, 2, 2, (20, 21, 22, 23)),
    Family(6, 25, 1, 1, (24,)),
    Family(6, 27, 2, 1, (24, 25)),
)


class Field:
    def __init__(self, q):
        # Elements are base-p coefficient vectors. The last number encodes
        # the lower coefficients of the monic modulus in the same convention.
        p, n, tail = {16: (2, 4, 3), 25: (5, 2, 2), 27: (3, 3, 7)}.get(q, (q, 1, 0))
        self.q = q
        self.add = [
            [sum((x // p**i + y // p**i) % p * p**i for i in range(n))
             for y in range(q)] for x in range(q)
        ]
        self.neg = [row.index(0) for row in self.add]

        def multiply(x, y):
            result = 0
            while y:
                for _ in range(y % p):
                    result = self.add[result][x]
                y //= p
                carry, x = divmod(x * p, q)
                for _ in range(carry):
                    x = self.add[x][self.neg[tail]]
            return result

        self.mul = [[multiply(x, y) for y in range(q)] for x in range(q)]
        self.inv = [0] + [row.index(1) for row in self.mul[1:]]

    def evaluate(self, coeffs, x):
        value = 0
        for a in reversed(coeffs):
            value = self.add[a][self.mul[x][value]]
        return value

    def derivative(self, points, y):
        value = 1
        for z in points:
            if z != y:
                value = self.mul[value][self.add[y][self.neg[z]]]
        return value


def groups(field, family):
    """Group finite t-sets by leading coefficients, modulo common scaling."""
    length = family.t - family.dimension - 1
    buckets = defaultdict(list)
    for points in combinations(range(field.q), family.t):
        total = 0
        for x in points:
            total = field.add[total][x]
        if total not in (0, 1):
            continue
        leading = [1] + [0] * length
        for x in points:
            for j in range(length, 0, -1):
                term = field.mul[field.neg[x]][leading[j - 1]]
                leading[j] = field.add[leading[j]][term]
        buckets[tuple(leading[1:])].append(points)
    return buckets


def match(options):
    """Find an injective choice of one allowed slot per demand."""
    owner = {}
    for start in options:
        queue = deque([start])
        previous = {start: None}
        while queue:
            demand = queue.popleft()
            for slot in options[demand]:
                if slot not in owner:
                    while True:
                        owner[slot] = demand
                        if demand == start:
                            break
                        demand, slot = previous[demand]
                    break
                other = owner[slot]
                if other not in previous:
                    previous[other] = (demand, slot)
                    queue.append(other)
            else:
                continue
            break
        else:
            raise ValueError(f"No matching for demand {start}")
    if set(owner.values()) != options.keys() or len(owner) != len(options):
        raise ValueError("Incomplete matching")
    for slot, demand in owner.items():
        if slot not in options[demand]:
            raise ValueError(f"Ineligible slot {slot} for {demand}")
    return owner


def certificate(family, field):
    """Map each matched slot to the derivative needed to repair its cell."""
    result = {}
    count = 0
    for signature, block in groups(field, family).items():
        count += len(block) * (field.q - 1 if signature[0] else 1)
        options = {}
        for points in block:
            for b in family.constants or (None,):
                slots = []
                for y in points:
                    for e in range(family.width):
                        c = None
                        if b is not None:
                            delta = field.add[e][field.neg[b]]
                            c = field.mul[delta][field.inv[field.derivative(points, y)]]
                        slots.append((y, e, c))
                options[points, b] = slots
        for slot, (points, _) in match(options).items():
            result[signature, slot] = field.derivative(points, slot[0])
    if count != comb(field.q, family.t):
        raise ValueError(f"Only {count} finite column sets checked")
    return result


def verify():
    for family in FAMILIES:
        field = Field(family.q)
        certificate(family, field)
        for v in family.alphabets:
            d = field.q - v
            if d < family.width or not 1 <= family.dimension < family.t - 1:
                raise ValueError(f"Invalid degree or erasures for {family}")
            if family.constants and not set(family.constants) <= set(range(d, field.q)):
                raise ValueError(f"Erased target constant for {family}")
            print(f"CA({family.size(v)}; {family.t}, {field.q + 1}, {v}) matching verified")
    verify_small_array()


def verify_small_array():
    """Independently check every interaction affected by the smallest deletion."""
    family = next(f for f in FAMILIES if f.t == 3)
    v, = family.alphabets
    covered = {b - (family.q - v): set() for b in family.constants}
    total = 0
    for row in rows(family, v):
        if len(row) != family.q + 1 or max(row) >= v:
            raise ValueError("Invalid emitted strength-three row")
        total += 1
        for b in set(row[:-1]).intersection(covered):
            columns = (i for i in range(family.q) if row[i] == b)
            covered[b].update(combinations(columns, family.t))
    if total != 19_670 or sum(map(len, covered.values())) != 32_175:
        raise ValueError("Emitted strength-three array has wrong size or missing patterns")


def rows(family, v):
    field = Field(family.q)
    add, mul, neg, inv = field.add, field.mul, field.neg, field.inv
    t, s, width = family.t, family.dimension, family.width
    d = field.q - v
    table = certificate(family, field)

    def repair(coeffs, y, e):
        if not coeffs[-1] or e // width >= d // width:
            return d
        # Subtract the block's common term before forming (X-y)W / c.
        w = list(coeffs)
        if not family.constants:
            w[s] = add[w[s]][neg[e // width + 1]]
        c = w[-1]
        signature = []
        power = 1
        for j in range(t - 1, s, -1):
            term = mul[inv[c]][add[w[j - 1]][mul[neg[y]][w[j]]]]
            if j == t - 1:
                scale = inv[neg[term]] if term else 1
            power = mul[power][scale]
            signature.append(mul[power][term])
        # Scaling y by a multiplies the derivative by a^(t-1).
        for _ in range(s):
            power = mul[power][scale]
        slot = (mul[scale][y], e % width, mul[c][inv[power]] if family.constants else None)
        derivative = table.get((tuple(signature), slot))
        if derivative is None:
            return d
        value = add[e][neg[mul[mul[c][inv[power]]][derivative]]]
        return value if value >= d else d

    for coeffs in product(range(field.q), repeat=t):
        if not any(coeffs[1:]) and (coeffs[0] < d or coeffs[0] in family.constants):
            continue
        if not family.constants and not any(coeffs[s + 1:]) and 1 <= coeffs[s] <= d // width:
            continue
        row = []
        for x in range(field.q):
            value = field.evaluate(coeffs, x)
            if value < d:
                value = repair(coeffs, x, value)
            row.append(value - d)
        row.append(max(0, coeffs[-1] - d))
        yield bytes(row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", nargs=3, type=int, metavar=("T", "K", "V"))
    args = parser.parse_args()
    if args.emit:
        t, k, v = args.emit
        for family in FAMILIES:
            if (t, k) == (family.t, family.q + 1) and v in family.alphabets:
                symbols = [str(i).encode() for i in range(v)]
                for row in rows(family, v):
                    sys.stdout.buffer.write(b" ".join(map(symbols.__getitem__, row)) + b"\n")
                break
        else:
            parser.error("choose one of the arrays listed in claims.csv")
    else:
        verify()
