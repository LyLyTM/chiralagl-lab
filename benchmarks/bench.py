"""Benchmark / census tables for chiralagl-lab (10 tables).

Run: python3 -m benchmarks.bench
"""

import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from chiralagl.core import (
    AGL, Field, census, count_pairs_ablation, euler_phi, order_mod,
    pair_census, predicted_flags, predicted_iso_classes,
    predicted_pair_count,
)

QS = [(2, 1), (3, 1), (2, 2), (5, 1), (7, 1), (2, 3), (3, 2), (11, 1),
      (13, 1), (2, 4), (17, 1), (19, 1), (23, 1), (5, 2), (3, 3),
      (29, 1), (31, 1), (2, 5)]
PAIR_QS = [(2, 2), (5, 1), (7, 1), (2, 3), (3, 2), (11, 1), (13, 1),
           (2, 4), (17, 1), (19, 1)]


def table1_subgroup_census():
    print("== 1. Subgroup census of AGL(1, F_q) ==")
    print("q  |AGL|  subgroups  conj.classes  subfield-form classes")
    for p, e in QS:
        c = census(p, e)
        print(f"{c['q']:>2} {c['agl_order']:>5} {c['subgroups']:>10} "
              f"{c['classes']:>13} {c['form_classes']:>21}")


def table2_class_orders():
    print("\n== 2. Conjugacy-class orders (one per class) ==")
    for p, e in QS:
        c = census(p, e)
        print(f"q={c['q']:>2}: {c['class_orders']}")


def table3_normal_and_exotic():
    print("\n== 3. Normal subgroups (class size 1) and exotic classes ==")
    print("exotic = no conjugate of subfield form F_{p^e'} semidirect H,")
    print("excluding the trivial group; entries (order, |V|, d, class size)")
    for p, e in [(5, 1), (2, 3), (3, 2), (2, 4), (5, 2), (3, 3), (2, 5)]:
        F = Field(p, e)
        A = AGL(F)
        classes = A.conjugacy_classes(A.subgroups())
        normal = sorted(bin(next(iter(o))).count("1")
                        for o in classes if len(o) == 1)
        exotic = []
        for orb in classes:
            G = next(iter(orb))
            if bin(G).count("1") > 1 and not any(
                    A.is_subfield_form(H) for H in orb):
                exotic.append((bin(G).count("1"),
                               len(A.translation_part(G)),
                               len(A.multiplier_part(G)), len(orb)))
        print(f"q={F.q:>2} normal orders={normal} exotic={sorted(exotic)}")


def table4_pair_census():
    print("\n== 4. Rotation-pair census (conjugacy representatives) ==")
    print("q  m   d  |G|  pairs  types        iso  chiral-iso  dual P/I-only/none")
    for p, e in PAIR_QS:
        for r in pair_census(p, e):
            print(f"{r['q']:>2} {r['m']:>2} {r['d']:>3} {r['group_order']:>4} "
                  f"{r['pairs']:>6}  {dict(r['types'])} {r['iso_classes']:>4} "
                  f"{r['chiral_iso']:>10}  {r['dual_proper_iso']}/"
                  f"{r['dual_improper_only_iso']}/{r['non_selfdual_iso']}")


def table5_formula_verification():
    print("\n== 5. Closed-form predictions vs exact census ==")
    bad = 0
    total = 0
    for p, e in PAIR_QS:
        A = AGL(Field(p, e))
        for orb in A.conjugacy_classes(A.subgroups()):
            G = next(iter(orb))
            pairs = A.rotation_pairs(G)
            if not pairs:
                continue
            total += 1
            d = len(A.multiplier_part(G))
            m = len(A.translation_part(G))
            ok = (all(pr[4:] == predicted_flags(p, d) for pr in pairs)
                  and len(A.pair_iso_classes(G, pairs))
                  == predicted_iso_classes(p, d)
                  and len(pairs) == predicted_pair_count(m, d, p))
            bad += 0 if ok else 1
    print(f"groups with pairs checked: {total}, formula mismatches: {bad}")


def table6_totient():
    print("\n== 6. Iso classes = phi(d)/ord_p(d) (x2 if d = 2 mod 4) ==")
    print("p   d  phi(d)  ord_p(d)  iso")
    for p, d in [(2, 3), (2, 5), (2, 7), (2, 15), (2, 31), (3, 4), (3, 8),
                 (3, 26), (5, 4), (5, 24), (7, 6), (11, 10), (13, 12),
                 (17, 16), (19, 18), (23, 22), (29, 28), (31, 30)]:
        print(f"{p:>2} {d:>3} {euler_phi(d):>7} {order_mod(p, d):>9} "
              f"{predicted_iso_classes(p, d):>4}")


def table7_chiral_duality_grid():
    print("\n== 7. Predicted flags (reflexible, dual-proper, dual-improper) ==")
    print("odd p, d | p^e-1 even; p=2, d odd.  R=reflexible, P/I/N duality")
    for p, ds in [(2, [3, 5, 7, 9, 15, 21, 31, 63]),
                  (3, [4, 8, 10, 20, 26, 40]),
                  (5, [4, 6, 8, 12, 24]),
                  (7, [6, 8, 12, 16, 24, 48]),
                  (13, [4, 6, 12, 14, 28])]:
        cells = []
        for d in ds:
            if (p == 2) == (d % 2 == 0):
                continue
            refl, dp, di = predicted_flags(p, d)
            cells.append(f"d={d}:{'R' if refl else 'C'}"
                         f"{'P' if dp else ('I' if di else 'N')}")
        print(f"p={p:>2} " + "  ".join(cells))


def table8_ablation():
    print("\n== 8. Ablation of the rotation-pair conditions ==")
    print("q  |G|  base  min-ord-2  no-prod-2  no-intersection  no-generation")
    for p, e in [(5, 1), (7, 1), (2, 3), (3, 2), (13, 1)]:
        A = AGL(Field(p, e))
        for orb in A.conjugacy_classes(A.subgroups()):
            G = next(iter(orb))
            base, _ = count_pairs_ablation(A, G)
            if not base:
                continue
            print(f"{p ** e:>2} {bin(G).count('1'):>4} {base:>5} "
                  f"{count_pairs_ablation(A, G, min_order=2)[0]:>10} "
                  f"{count_pairs_ablation(A, G, prod2=False)[0]:>10} "
                  f"{count_pairs_ablation(A, G, inter=False)[0]:>15} "
                  f"{count_pairs_ablation(A, G, gen=False)[0]:>13}")


def table9_multiplier_spectrum():
    print("\n== 9. Multiplier types by d (abstract cyclic group) ==")
    print("d  types (odd p)      types (p=2)   admissible multipliers odd/char2")
    from chiralagl.core import multiplier_choices
    for d in range(3, 25):
        if d % 2 == 0:
            types = (d, d // 2) if d % 4 == 2 else (d, d)
            swap = " (+swap)" if d % 4 == 2 else ""
            print(f"{d:>2}  {types}{swap}   -             "
                  f"{multiplier_choices(d, 3)}/-")
        else:
            print(f"{d:>2}  -                  ({d},{d})        "
                  f"-/{multiplier_choices(d, 2)}")


def table10_subspace_orbits():
    print("\n== 10. Additive-subspace conjugacy classes (pure translations) ==")
    for p, e in [(2, 3), (3, 2), (2, 4), (3, 3), (2, 5)]:
        F = Field(p, e)
        A = AGL(F)
        classes = A.conjugacy_classes(A.subgroups())
        pure = Counter()
        for orb in classes:
            G = next(iter(orb))
            if len(A.multiplier_part(G)) == 1:
                pure[len(A.translation_part(G))] += 1
        subs = Counter(len(V) for V in F.subspaces())
        print(f"q={F.q:>2} subspaces by size {dict(sorted(subs.items()))} "
              f"-> conjugacy classes {dict(sorted(pure.items()))}")


def main():
    t0 = time.time()
    table1_subgroup_census()
    table2_class_orders()
    table3_normal_and_exotic()
    table4_pair_census()
    table5_formula_verification()
    table6_totient()
    table7_chiral_duality_grid()
    table8_ablation()
    table9_multiplier_spectrum()
    table10_subspace_orbits()
    print(f"\ntotal {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
