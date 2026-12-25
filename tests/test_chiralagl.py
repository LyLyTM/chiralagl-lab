import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from chiralagl.core import (
    AGL, Field, census, count_pairs_ablation, euler_phi, multiplier_choices,
    order_mod, pair_census, predicted_flags, predicted_iso_classes,
    predicted_pair_count,
)


class TestField(unittest.TestCase):
    def test_field_axioms_gf9(self):
        F = Field(3, 2)
        for x in range(9):
            self.assertEqual(F.add(x, 0), x)
            self.assertEqual(F.mul(x, 1), x)
            if x:
                self.assertEqual(F.mul(x, F.inv(x)), 1)
        for x in range(9):
            for y in range(9):
                self.assertEqual(F.mul(x, y), F.mul(y, x))
                for z in range(9):
                    self.assertEqual(F.mul(x, F.add(y, z)),
                                     F.add(F.mul(x, y), F.mul(x, z)))

    def test_subfields(self):
        F = Field(2, 4)
        self.assertEqual(len(F.subfield(1)), 2)
        self.assertEqual(len(F.subfield(2)), 4)
        self.assertEqual(len(F.subfield(4)), 16)
        self.assertTrue(F.subfield(2) <= F.subfield(4))

    def test_subspace_counts_gf16(self):
        # Gaussian binomials over F2 in dimension 4: 1, 15, 35, 15, 1.
        F = Field(2, 4)
        from collections import Counter
        counts = Counter(len(V) for V in F.subspaces())
        self.assertEqual(counts, Counter({1: 1, 2: 15, 4: 35, 8: 15, 16: 1}))


class TestSubgroups(unittest.TestCase):
    def test_structural_equals_bruteforce(self):
        for p, e in [(2, 1), (3, 1), (2, 2), (5, 1), (7, 1), (2, 3), (3, 2)]:
            A = AGL(Field(p, e))
            self.assertEqual(A.subgroups(), A.subgroups_bruteforce(), p ** e)

    def test_census_counts(self):
        expected = {4: (10, 5), 8: (25, 6), 9: (48, 10), 13: (72, 12),
                     16: (138, 14), 25: (250, 19), 27: (268, 12),
                     32: (407, 16)}
        for (p, e), (subs, classes) in zip(
                [(2, 2), (2, 3), (3, 2), (13, 1), (2, 4), (5, 2), (3, 3),
                 (2, 5)], expected.values()):
            c = census(p, e)
            self.assertEqual((c["subgroups"], c["classes"]), (subs, classes))

    def test_prime_field_class_formula(self):
        # Prime q: classes are V=0 / V=F_q for each divisor d of q-1,
        # 2*tau(q-1) classes in all.
        for p in [5, 7, 11, 13, 17, 19, 23, 29, 31]:
            tau = sum(1 for d in range(1, p) if (p - 1) % d == 0)
            self.assertEqual(census(p, 1)["classes"], 2 * tau)

    def test_conjugacy_partition(self):
        A = AGL(Field(2, 4))
        subs = A.subgroups()
        classes = A.conjugacy_classes(subs)
        self.assertEqual(sum(len(o) for o in classes), len(subs))
        seen = set()
        for orb in classes:
            self.assertTrue(seen.isdisjoint(orb))
            seen |= orb

    def test_normal_subgroups_are_full_translation(self):
        for p, e in [(5, 1), (2, 3), (3, 2), (2, 4), (3, 3), (2, 5)]:
            F = Field(p, e)
            A = AGL(F)
            for orb in A.conjugacy_classes(A.subgroups()):
                if len(orb) == 1:
                    G = next(iter(orb))
                    self.assertIn(len(A.translation_part(G)), (1, F.q))

    def test_subfield_form_classes(self):
        self.assertEqual(census(2, 4)["form_classes"], 7)
        self.assertEqual(census(2, 5)["form_classes"], 3)
        self.assertEqual(census(3, 2)["form_classes"], 6)

    def test_exotic_classes_q32(self):
        # Five conjugacy classes of order 4 and five of order 8, all pure
        # translation subgroups: additive subspaces of F32 not conjugate
        # under scalar multiplication.
        A = AGL(Field(2, 5))
        from collections import Counter
        orders = Counter(bin(next(iter(o))).count("1")
                         for o in A.conjugacy_classes(A.subgroups()))
        self.assertEqual(orders[4], 5)
        self.assertEqual(orders[8], 5)


class TestRotationPairs(unittest.TestCase):
    def test_only_subfield_form_groups_have_pairs(self):
        for p, e in [(5, 1), (7, 1), (2, 3), (3, 2), (13, 1), (2, 4)]:
            for row in pair_census(p, e):
                self.assertTrue(row["subfield_form"], row)

    def test_pair_groups_q13(self):
        rows = pair_census(13, 1)
        self.assertEqual([(r["m"], r["d"]) for r in rows],
                         [(13, 4), (13, 6), (13, 12)])

    def test_types_by_d_mod_4(self):
        for p, e in [(7, 1), (11, 1), (13, 1), (19, 1)]:
            for row in pair_census(p, e):
                d = row["d"]
                if d % 4 == 2:
                    self.assertEqual(set(row["types"]), {(d, d // 2),
                                                          (d // 2, d)})
                else:
                    self.assertEqual(set(row["types"]), {(d, d)})

    def test_char2_types(self):
        for row in pair_census(2, 4):
            self.assertEqual(set(row["types"]), {(row["d"], row["d"])})

    def test_chiral_criterion(self):
        # Reflexible iff p^j = -1 (mod d) for some j.
        cases = {(2, 3): True, (5, 4): False, (3, 4): True, (3, 8): False,
                 (2, 5): True, (2, 7): False, (2, 15): False,
                 (13, 12): False}
        for (p, d), refl in cases.items():
            self.assertEqual(predicted_flags(p, d)[0], refl, (p, d))

    def test_flags_match_census(self):
        for p, e in [(2, 2), (5, 1), (7, 1), (2, 3), (3, 2), (13, 1),
                     (2, 4), (17, 1)]:
            A = AGL(Field(p, e))
            for orb in A.conjugacy_classes(A.subgroups()):
                G = next(iter(orb))
                pairs = A.rotation_pairs(G)
                if not pairs:
                    continue
                d = len(A.multiplier_part(G))
                for pr in pairs:
                    self.assertEqual(pr[4:], predicted_flags(p, d))

    def test_iso_class_formula(self):
        for p, e in [(2, 2), (5, 1), (7, 1), (2, 3), (3, 2), (11, 1),
                     (13, 1), (2, 4), (17, 1)]:
            for row in pair_census(p, e):
                self.assertEqual(row["iso_classes"],
                                 predicted_iso_classes(p, row["d"]), row)

    def test_iso_formula_values(self):
        self.assertEqual(predicted_iso_classes(2, 15), 2)   # phi=8, ord=4
        self.assertEqual(predicted_iso_classes(2, 7), 2)    # phi=6, ord=3
        self.assertEqual(predicted_iso_classes(19, 18), 12)  # 2*phi(18)
        self.assertEqual(euler_phi(18), 6)
        self.assertEqual(order_mod(2, 15), 4)

    def test_pair_count_formula(self):
        for p, e in [(5, 1), (7, 1), (2, 3), (3, 2), (13, 1), (2, 4)]:
            for row in pair_census(p, e):
                self.assertEqual(row["pairs"], predicted_pair_count(
                    row["m"], row["d"], p), row)

    def test_multiplier_choices(self):
        self.assertEqual(multiplier_choices(4, 5), 2)
        self.assertEqual(multiplier_choices(6, 7), 4)
        self.assertEqual(multiplier_choices(7, 2), 6)
        self.assertEqual(multiplier_choices(12, 13), 4)

    def test_duality_flags(self):
        # q=8, d=7: improperly self-dual only.  q=9, d=8: properly.
        # q=13, d=12: non-self-dual although 4 | d.
        self.assertEqual(predicted_flags(2, 7), (False, False, True))
        self.assertEqual(predicted_flags(3, 8), (False, True, False))
        self.assertEqual(predicted_flags(13, 12), (False, False, False))
        self.assertEqual(predicted_flags(3, 4), (True, True, True))
        # Reflexible but non-self-dual: p=5, d=6 (5 = -1 mod 6).
        self.assertEqual(predicted_flags(5, 6), (True, False, False))

    def test_hom_extends_rejects_bad_map(self):
        A = AGL(Field(5, 1))
        G = A.closure([A.index[(2, 0)], A.index[(1, 1)]])
        x = A.index[(2, 0)]
        # x |-> x, translation |-> x cannot be a homomorphism (orders differ
        # in the image of a commuting pair / not bijective).
        self.assertFalse(A.hom_extends(G, [x, A.index[(1, 1)]], [x, x]))
        self.assertTrue(A.hom_extends(G, [x, A.index[(1, 1)]],
                                      [x, A.index[(1, 1)]]))

    def test_ablation_product_condition_load_bearing(self):
        A = AGL(Field(2, 3))
        G = max(A.subgroups(), key=lambda m: bin(m).count("1"))
        base, _ = count_pairs_ablation(A, G)
        noprod, _ = count_pairs_ablation(A, G, prod2=False)
        nointer, _ = count_pairs_ablation(A, G, inter=False)
        self.assertEqual(base, 336)
        self.assertEqual(noprod, 2016)
        self.assertEqual(nointer, base)

    def test_ablation_generation_q9(self):
        A = AGL(Field(3, 2))
        G = max(A.subgroups(), key=lambda m: bin(m).count("1"))
        base, _ = count_pairs_ablation(A, G)
        nogen, _ = count_pairs_ablation(A, G, gen=False)
        self.assertEqual((base, nogen), (288, 432))

    def test_min_order_two_admits_dihedral(self):
        # F5 semidirect C2 has no rotation pair, but 40 pairs at min_order=2
        # of type (5,2)/(2,5).
        A = AGL(Field(5, 1))
        for orb in A.conjugacy_classes(A.subgroups()):
            G = next(iter(orb))
            if bin(G).count("1") == 10:
                n, types = count_pairs_ablation(A, G, min_order=2)
                self.assertEqual(n, 40)
                self.assertEqual(set(types), {(5, 2), (2, 5)})
                self.assertEqual(A.rotation_pairs(G), [])


if __name__ == "__main__":
    unittest.main()
