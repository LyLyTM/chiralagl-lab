"""Exact census of subgroups of AGL(1, F_q) and rotation-generator pairs.

Motivation: arXiv:2612.40429 (Yufeng Shen, submitted 24 Dec 2026) classifies
abstract chiral polytopes whose automorphism group is isomorphic to a
subgroup of AGL(1, F_q).  Only the abstract was read for this lab, so the
arithmetic conditions, the self-duality criterion and the totient counts of
that paper are NOT reproduced here.  Instead this module formalises, from
first principles, the finite objects the abstract talks about:

* every subgroup G <= AGL(1, F_q) for small prime powers q, enumerated
  structurally (additive subspace V = G cap translations, cyclic multiplier
  group H <= F_q^*, and a coset parameter b0), and cross-checked against
  brute-force closure enumeration for q <= 9;
* conjugacy classes of those subgroups inside AGL(1, F_q), and which classes
  meet the "subfield form" F_{p^e'} semidirect H (H <= F_{p^e'}^*) named in
  the abstract;
* "rotation pairs" (x, y) in G in the standard rank-3 sense formalised by
  the lab: x, y generate G, ord(x), ord(y) >= 3, ord(x*y) = 2 and
  <x> cap <y> = {1}.  A pair is called reflexible (lab terminology) when an
  automorphism of G sends (x, y) to (x^-1, y^-1), and chiral otherwise;
  properly / improperly self-dual when an automorphism sends (x, y) to
  (y, x) / only to (y^-1, x^-1).  These are the lab's own formalisations,
  checked by exact homomorphism-extension search, not the paper's criteria.

Everything is exact integer arithmetic; the only dependency is the standard
library.
"""

from __future__ import annotations

import itertools
from collections import Counter
from math import gcd


# --------------------------------------------------------------------------
# Finite fields F_{p^e}, elements encoded as base-p digit integers.
# --------------------------------------------------------------------------

def _digits(x, p, e):
    d = []
    for _ in range(e):
        d.append(x % p)
        x //= p
    return d


def _undigits(d, p):
    x = 0
    for c in reversed(d):
        x = x * p + c
    return x


def _poly_mod_mul(a, b, mod, p):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = (r[i + j] + x * y) % p
    dm = len(mod) - 1
    for k in range(len(r) - 1, dm - 1, -1):
        c = r[k]
        if c:
            for j in range(dm + 1):
                r[k - dm + j] = (r[k - dm + j] - c * mod[j]) % p
    return tuple(r[:dm])


def find_irreducible(p, e):
    """Smallest (by digit code) monic irreducible polynomial of degree e."""
    if e == 1:
        return (0, 1)
    for code in range(p ** e):
        mod = _digits(code, p, e) + [1]
        ok = True
        for deg in range(1, e // 2 + 1):
            for c2 in range(p ** deg):
                f = _digits(c2, p, deg) + [1]
                r = mod[:]
                for k in range(len(r) - 1, deg - 1, -1):
                    c = r[k]
                    if c:
                        for j in range(deg + 1):
                            r[k - deg + j] = (r[k - deg + j] - c * f[j]) % p
                if all(v % p == 0 for v in r[:deg]):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            return tuple(mod)
    raise ValueError("no irreducible polynomial found")


class Field:
    def __init__(self, p, e):
        self.p, self.e, self.q = p, e, p ** e
        self.mod = find_irreducible(p, e)
        q = self.q
        self.add_t = [[0] * q for _ in range(q)]
        self.mul_t = [[0] * q for _ in range(q)]
        for x in range(q):
            dx = _digits(x, p, e)
            for y in range(q):
                dy = _digits(y, p, e)
                self.add_t[x][y] = _undigits([(a + b) % p for a, b in zip(dx, dy)], p)
                self.mul_t[x][y] = _undigits(list(_poly_mod_mul(dx, dy, self.mod, p)), p)
        self.neg_t = [_undigits([(-a) % p for a in _digits(x, p, e)], p) for x in range(q)]
        self.inv_t = [None] * q
        for x in range(1, q):
            for y in range(1, q):
                if self.mul_t[x][y] == 1:
                    self.inv_t[x] = y
                    break
        self.order_t = [None] * q
        for x in range(1, q):
            y, i = 1, 0
            while True:
                y = self.mul_t[y][x]
                i += 1
                if y == 1:
                    break
            self.order_t[x] = i

    def add(self, x, y):
        return self.add_t[x][y]

    def mul(self, x, y):
        return self.mul_t[x][y]

    def neg(self, x):
        return self.neg_t[x]

    def inv(self, x):
        return self.inv_t[x]

    def order(self, x):
        return self.order_t[x]

    def pow(self, x, n):
        y = 1
        for _ in range(n):
            y = self.mul_t[y][x]
        return y

    def subfield(self, ep):
        """The unique subfield with p^ep elements (ep must divide e)."""
        assert self.e % ep == 0
        return frozenset(x for x in range(self.q) if self.pow(x, self.p ** ep) == x)

    def subspaces(self):
        """All F_p-subspaces of (F_q, +), via reduced row echelon bases."""
        p, e = self.p, self.e
        subs = []
        for k in range(e + 1):
            for piv in itertools.combinations(range(e), k):
                free = [(i, j) for i in range(k) for j in range(e)
                        if j not in piv and j > piv[i]]
                for vals in itertools.product(range(p), repeat=len(free)):
                    rows = [[0] * e for _ in range(k)]
                    for i in range(k):
                        rows[i][piv[i]] = 1
                    for (i, j), v in zip(free, vals):
                        rows[i][j] = v
                    V = set()
                    for coeffs in itertools.product(range(p), repeat=k):
                        vec = [sum(coeffs[i] * rows[i][j] for i in range(k)) % p
                               for j in range(e)]
                        V.add(_undigits(vec, p))
                    subs.append(frozenset(V))
        return subs


# --------------------------------------------------------------------------
# AGL(1, F_q): elements (a, b), x |-> a*x + b, indexed by integers.
# Subgroups are Python int bitmasks over element indices.
# --------------------------------------------------------------------------

class AGL:
    def __init__(self, F):
        self.F = F
        q = F.q
        self.els = [(a, b) for a in range(1, q) for b in range(q)]
        self.index = {el: i for i, el in enumerate(self.els)}
        self.n = len(self.els)
        self.identity = self.index[(1, 0)]
        self.mul_t = [[0] * self.n for _ in range(self.n)]
        for i, (a, b) in enumerate(self.els):
            for j, (c, d) in enumerate(self.els):
                self.mul_t[i][j] = self.index[(F.mul(a, c), F.add(F.mul(a, d), b))]
        self.inv_t = []
        for a, b in self.els:
            ai = F.inv(a)
            self.inv_t.append(self.index[(ai, F.neg(F.mul(ai, b)))])
        self.order_t = []
        for i in range(self.n):
            y, k = self.identity, 0
            while True:
                y = self.mul_t[i][y]
                k += 1
                if y == self.identity:
                    break
            self.order_t.append(k)

    def mul(self, i, j):
        return self.mul_t[i][j]

    def inv(self, i):
        return self.inv_t[i]

    def order(self, i):
        return self.order_t[i]

    def mask_of(self, idxs):
        m = 0
        for i in idxs:
            m |= 1 << i
        return m

    def elements_of(self, mask):
        return [i for i in range(self.n) if mask >> i & 1]

    def closure(self, gens):
        """Bitmask of the subgroup generated by element indices gens."""
        gens = list(gens)
        seen = {self.identity}
        frontier = [self.identity]
        steps = gens + [self.inv_t[g] for g in gens]
        while frontier:
            x = frontier.pop()
            for g in steps:
                y = self.mul_t[g][x]
                if y not in seen:
                    seen.add(y)
                    frontier.append(y)
        return self.mask_of(seen)

    def cyclic_mask(self, i):
        seen = set()
        y = self.identity
        for _ in range(self.order_t[i]):
            seen.add(y)
            y = self.mul_t[i][y]
        return self.mask_of(seen)

    def conjugate_mask(self, g, mask):
        gi = self.inv_t[g]
        out = 0
        m = mask
        while m:
            lsb = m & -m
            i = lsb.bit_length() - 1
            out |= 1 << self.mul_t[self.mul_t[g][i]][gi]
            m ^= lsb
        return out

    # -- subgroup enumeration ---------------------------------------------

    def subgroups(self):
        """All subgroups, enumerated structurally.

        A subgroup G is determined by V = {b : (1,b) in G} (an F_p-subspace
        invariant under the multiplier group), the cyclic multiplier group
        H <= F_q^* (unique for each divisor d of q-1), and a coset parameter
        b0 in F_q/V for a chosen generator a0 of H, subject to the norm
        condition (1 + a0 + ... + a0^{d-1}) b0 in V (so that (a0,b0)^d lies
        in the translation part).  Every subgroup arises this way.
        """
        F = self.F
        subs = set()
        divisors = [d for d in range(1, F.q) if (F.q - 1) % d == 0]
        H_of = {}
        for d in divisors:
            H_of[d] = [a for a in range(1, F.q) if F.pow(a, d) == 1]
        for V in F.subspaces():
            for d in divisors:
                if d == 1:
                    subs.add(self.mask_of(self.index[(1, b)] for b in V))
                    continue
                a0 = next(a for a in H_of[d] if F.order(a) == d)
                if any(F.mul(a0, v) not in V for v in V):
                    continue
                seen, reps = set(), []
                for b in range(F.q):
                    cos = frozenset(F.add(b, v) for v in V)
                    if cos not in seen:
                        seen.add(cos)
                        reps.append(b)
                S, term = 0, 1
                for _ in range(d):
                    S = F.add(S, term)
                    term = F.mul(term, a0)
                for b0 in reps:
                    if F.mul(S, b0) not in V:
                        continue
                    idxs = []
                    ai, bi = 1, 0
                    for _ in range(d):
                        for v in V:
                            idxs.append(self.index[(ai, F.add(bi, v))])
                        bi = F.add(F.mul(a0, bi), b0)
                        ai = F.mul(a0, ai)
                    subs.add(self.mask_of(idxs))
        return subs

    def subgroups_bruteforce(self):
        """All subgroups by iterated one-element extension (small q only)."""
        subs = {self.closure([])}
        changed = True
        while changed:
            changed = False
            for G in list(subs):
                for x in range(self.n):
                    if not (G >> x) & 1:
                        H = self.closure(self.elements_of(G) + [x])
                        if H not in subs:
                            subs.add(H)
                            changed = True
        return subs

    def conjugacy_classes(self, subs):
        """Partition subgroups into AGL-conjugacy classes.

        Orbits are walked with generators of AGL (translations by a basis of
        F_q over F_p, multiplication by a primitive element) instead of all
        conjugators.
        """
        F = self.F
        gens = [self.index[(1, F.p ** i)] for i in range(F.e)]
        prim = next((a for a in range(1, F.q) if F.order(a) == F.q - 1), None)
        if prim is not None:
            gens.append(self.index[(prim, 0)])
        unseen = set(subs)
        classes = []
        while unseen:
            G = unseen.pop()
            orbit = {G}
            frontier = [G]
            while frontier:
                cur = frontier.pop()
                for g in gens:
                    nxt = self.conjugate_mask(g, cur)
                    if nxt not in orbit:
                        orbit.add(nxt)
                        frontier.append(nxt)
            unseen -= orbit
            classes.append(orbit)
        return classes

    def translation_part(self, mask):
        return frozenset(b for a, b in (self.els[i] for i in self.elements_of(mask))
                         if a == 1)

    def multiplier_part(self, mask):
        return frozenset(a for a, b in (self.els[i] for i in self.elements_of(mask)))

    def is_subfield_form(self, mask):
        """G == F_{p^e'} semidirect H with H <= F_{p^e'}^* for some e' | e."""
        F = self.F
        V = self.translation_part(mask)
        H = self.multiplier_part(mask)
        for ep in range(1, F.e + 1):
            if F.e % ep:
                continue
            sub = F.subfield(ep)
            if V == sub and H <= sub:
                return mask == self.mask_of(
                    self.index[(a, b)] for a in H for b in sub)
        return False

    # -- rotation pairs ----------------------------------------------------

    def hom_extends(self, G, gens, images):
        """True iff gens |-> images extends to an automorphism of G.

        Walks the Cayley graph of G from the identity along gens and their
        inverses, checking consistency; bijectivity is checked at the end.
        """
        mp = {self.identity: self.identity}
        frontier = [self.identity]
        pairs = list(zip(gens, images)) + \
            list(zip([self.inv_t[g] for g in gens],
                     [self.inv_t[h] for h in images]))
        size = bin(G).count("1")
        while frontier:
            x = frontier.pop()
            for g, h in pairs:
                y = self.mul_t[g][x]
                z = self.mul_t[h][mp[x]]
                if y in mp:
                    if mp[y] != z:
                        return False
                else:
                    mp[y] = z
                    frontier.append(y)
        return len(mp) == size and len(set(mp.values())) == size

    def rotation_pairs(self, G, min_order=3):
        """All lab rotation pairs (x, y) in G, with mirror/duality flags.

        Returns a list of tuples
        (x, y, ord_x, ord_y, reflexible, dual_proper, dual_improper).
        """
        els = self.elements_of(G)
        cyclic = {i: self.cyclic_mask(i) for i in els}
        idmask = 1 << self.identity
        out = []
        for x in els:
            ox = self.order_t[x]
            if ox < min_order:
                continue
            for y in els:
                oy = self.order_t[y]
                if oy < min_order:
                    continue
                if self.order_t[self.mul_t[x][y]] != 2:
                    continue
                if cyclic[x] & cyclic[y] != idmask:
                    continue
                if self.closure([x, y]) != G:
                    continue
                reflexible = self.hom_extends(
                    G, [x, y], [self.inv_t[x], self.inv_t[y]])
                dual_proper = self.hom_extends(G, [x, y], [y, x])
                dual_improper = self.hom_extends(
                    G, [x, y], [self.inv_t[y], self.inv_t[x]])
                out.append((x, y, ox, oy, reflexible, dual_proper, dual_improper))
        return out

    def pair_iso_classes(self, G, pairs):
        """Partition rotation pairs into classes under Aut(G).

        (x, y) ~ (x', y') iff the map x|->x', y|->y' extends to an
        automorphism of G.  Returns a list of lists of pair tuples.
        """
        classes = []
        for pr in pairs:
            placed = False
            for cls in classes:
                rep = cls[0]
                if self.hom_extends(G, [rep[0], rep[1]], [pr[0], pr[1]]):
                    cls.append(pr)
                    placed = True
                    break
            if not placed:
                classes.append([pr])
        return classes


def census(p, e):
    """Subgroup census summary for AGL(1, F_{p^e})."""
    F = Field(p, e)
    A = AGL(F)
    subs = A.subgroups()
    classes = A.conjugacy_classes(subs)
    form_classes = sum(1 for orb in classes
                       if any(A.is_subfield_form(G) for G in orb))
    return {
        "q": F.q, "agl_order": A.n, "subgroups": len(subs),
        "classes": len(classes), "form_classes": form_classes,
        "class_orders": sorted(bin(next(iter(orb))).count("1") for orb in classes),
    }


def pair_census(p, e):
    """Rotation-pair census over conjugacy-class representatives."""
    F = Field(p, e)
    A = AGL(F)
    subs = A.subgroups()
    classes = A.conjugacy_classes(subs)
    rows = []
    for orb in classes:
        G = next(iter(orb))
        pairs = A.rotation_pairs(G)
        if not pairs:
            continue
        iso = A.pair_iso_classes(G, pairs)
        rows.append({
            "q": F.q,
            "group_order": bin(G).count("1"),
            "m": len(A.translation_part(G)),
            "d": len(A.multiplier_part(G)),
            "class_size": len(orb),
            "subfield_form": any(A.is_subfield_form(H) for H in orb),
            "pairs": len(pairs),
            "types": Counter((pr[2], pr[3]) for pr in pairs),
            "chiral_pairs": sum(1 for pr in pairs if not pr[4]),
            "iso_classes": len(iso),
            "chiral_iso": sum(1 for cls in iso if not cls[0][4]),
            "dual_proper_iso": sum(1 for cls in iso if cls[0][5]),
            "dual_improper_only_iso": sum(
                1 for cls in iso if cls[0][6] and not cls[0][5]),
            "non_selfdual_iso": sum(
                1 for cls in iso if not cls[0][5] and not cls[0][6]),
        })
    rows.sort(key=lambda r: r["group_order"])
    return rows


# --------------------------------------------------------------------------
# Closed-form predictions, verified against the exact census.
#
# For a subfield-form group G = F_m semidirect H, |H| = d (m = p^e'), every
# rotation pair has multipliers (a, -a^-1) in odd characteristic and
# (a, a^-1) in characteristic 2, because ord(x*y) = 2 forces the multiplier
# of x*y to be -1 resp. 1.  Automorphisms of G act on H through a power
# a |-> a^k, and the census shows k must be a power of p modulo d (the
# Frobenius action on the subfield); the formulas below encode exactly that
# and are checked pair-by-pair against hom_extends in the tests/benchmark.
# --------------------------------------------------------------------------

def euler_phi(n):
    return sum(1 for i in range(1, n + 1) if gcd(i, n) == 1)


def order_mod(p, d):
    """Multiplicative order of p modulo d (None if not coprime)."""
    if gcd(p, d) != 1:
        return None
    y = 1
    for j in range(1, 10000):
        y = y * p % d
        if y == 1:
            return j
    return None


def _p_powers_mod(p, d):
    vals, y = set(), 1 % d
    for _ in range(order_mod(p, d) or 1):
        vals.add(y)
        y = y * p % d
    return vals


def predicted_flags(p, d):
    """(reflexible, dual_proper, dual_improper) for F_m semidirect C_d.

    Mirror needs a Frobenius power k = p^j with k = -1 (mod d).  Proper
    duality swaps the multipliers a and -a^-1 = a^{d/2-1} (odd p) resp.
    a^-1 (p = 2); improper duality sends a to (-a^-1)^-1 = a^{d/2+1}
    resp. a.  Requires d even when p is odd, d odd when p = 2.
    """
    powers = _p_powers_mod(p, d)
    reflexible = (d - 1) in powers
    if p == 2:
        dual_proper = reflexible
        dual_improper = True
    else:
        dual_proper = (d // 2 - 1) % d in powers
        dual_improper = (d // 2 + 1) % d in powers
    return reflexible, dual_proper, dual_improper


def predicted_iso_classes(p, d):
    """Number of Aut(G)-classes of rotation pairs: phi(d)/ord_p(d),
    doubled when d = 2 (mod 4) because the two orientations then have
    different type (d, d/2) vs (d/2, d) and cannot be isomorphic."""
    base = euler_phi(d) // order_mod(p, d)
    return 2 * base if d % 4 == 2 else base


def multiplier_choices(d, p):
    """#{a in C_d : ord(a) >= 3, ord(second multiplier) >= 3,
    <a, second> = C_d}, where second = -a^-1 (p odd) or a^-1 (p = 2).
    Computed in the abstract cyclic group C_d = <g>, a = g^k."""
    def ord_of(k):
        return d // gcd(d, k % d)
    count = 0
    for k in range(d):
        k2 = (-k) % d if p == 2 else (d // 2 - k) % d
        if ord_of(k) < 3 or ord_of(k2) < 3:
            continue
        if gcd(gcd(d, k), k2) != 1:
            continue
        count += 1
    return count


def predicted_pair_count(m, d, p):
    """Rotation pairs in F_m semidirect C_d: m choices for the translation
    part of x, m-1 for y (the shared-fixed-point choice is excluded), times
    the admissible multipliers."""
    return m * (m - 1) * multiplier_choices(d, p)


def count_pairs_ablation(A, G, min_order=3, prod2=True, inter=True, gen=True):
    """Count pairs under relaxed rotation-pair conditions (no flags)."""
    els = A.elements_of(G)
    cyclic = {i: A.cyclic_mask(i) for i in els}
    idmask = 1 << A.identity
    n = 0
    types = Counter()
    for x in els:
        if A.order_t[x] < min_order:
            continue
        for y in els:
            if A.order_t[y] < min_order:
                continue
            if prod2 and A.order_t[A.mul_t[x][y]] != 2:
                continue
            if inter and cyclic[x] & cyclic[y] != idmask:
                continue
            if gen and A.closure([x, y]) != G:
                continue
            n += 1
            types[(A.order_t[x], A.order_t[y])] += 1
    return n, types
