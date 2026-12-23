import unittest
from fractions import Fraction
from math import factorial

from hmorder.core import (
    abelian_type, affine_line, alternating, arithmetic_mean, census,
    conjugacy_class_count_semidirect, cyclic, dicyclic, dihedral,
    direct_product, elementary_abelian, exponent, gl2, group_order,
    harmonic_mean, heisenberg, involution_share, m_value, pgl2, psl2,
    semidirect_cyclic, sl2, symmetric,
)

THR_A5 = Fraction(1800, 599)
THR_S5 = Fraction(600, 179)


class TestThresholdGroups(unittest.TestCase):
    def test_a5_distribution_and_hm(self):
        self.assertEqual(alternating(5), {1: 1, 2: 15, 3: 20, 5: 24})
        self.assertEqual(harmonic_mean(alternating(5)), THR_A5)
        self.assertEqual(m_value(alternating(5)), Fraction(599, 30))

    def test_s5_distribution_and_hm(self):
        self.assertEqual(symmetric(5),
                         {1: 1, 2: 25, 3: 20, 4: 30, 5: 24, 6: 20})
        self.assertEqual(harmonic_mean(symmetric(5)), THR_S5)

    def test_psl25_matches_a5(self):
        self.assertEqual(psl2(5), alternating(5))

    def test_pgl25_matches_s5(self):
        self.assertEqual(pgl2(5), symmetric(5))

    def test_psl27(self):
        self.assertEqual(psl2(7), {1: 1, 2: 21, 3: 56, 4: 42, 7: 48})
        self.assertEqual(harmonic_mean(psl2(7)), Fraction(1764, 499))

    def test_sl25(self):
        self.assertEqual(sl2(5),
                         {1: 1, 2: 1, 3: 20, 4: 30, 5: 24, 6: 20, 10: 24})
        self.assertEqual(harmonic_mean(sl2(5)), Fraction(600, 131))


class TestFamilies(unittest.TestCase):
    def test_symmetric_orders_sum(self):
        for n in range(3, 9):
            self.assertEqual(group_order(symmetric(n)), factorial(n))
            self.assertEqual(group_order(alternating(n)), factorial(n) // 2)

    def test_cyclic_prime_formula(self):
        for p in (2, 3, 5, 7, 11, 13):
            self.assertEqual(harmonic_mean(cyclic(p)),
                             Fraction(p * p, 2 * p - 1))

    def test_elementary_abelian_limit_formula(self):
        for k in range(1, 9):
            self.assertEqual(
                harmonic_mean(elementary_abelian(3, k)),
                Fraction(3 ** (k + 1), 3 ** k + 2))
            self.assertLess(harmonic_mean(elementary_abelian(3, k)), 3)

    def test_dihedral_d30_d60(self):
        self.assertEqual(harmonic_mean(dihedral(15)), Fraction(20, 7))
        self.assertEqual(harmonic_mean(dihedral(30)), Fraction(40, 13))

    def test_dihedral_is_semidirect(self):
        for m in (3, 5, 8, 15):
            self.assertEqual(dihedral(m),
                             semidirect_cyclic(m, 2, m - 1))

    def test_dicyclic_q8_q12(self):
        self.assertEqual(dicyclic(2), {1: 1, 2: 1, 4: 6})
        self.assertEqual(harmonic_mean(dicyclic(2)), Fraction(8, 3))
        self.assertEqual(harmonic_mean(dicyclic(3)), Fraction(3))

    def test_abelian_type(self):
        self.assertEqual(abelian_type([2, 2]), {1: 1, 2: 3})
        self.assertEqual(harmonic_mean(abelian_type([2, 2])),
                         Fraction(8, 5))

    def test_affine_and_heisenberg_orders(self):
        self.assertEqual(group_order(affine_line(5)), 20)
        self.assertEqual(heisenberg(3), {1: 1, 3: 26})
        self.assertEqual(group_order(heisenberg(5)), 125)

    def test_matrix_group_orders(self):
        self.assertEqual(group_order(gl2(5)), 480)
        self.assertEqual(group_order(sl2(5)), 120)
        self.assertEqual(group_order(psl2(7)), 168)
        self.assertEqual(group_order(pgl2(7)), 336)
        self.assertEqual(group_order(psl2(11)), 660)


class TestProductsAndCensus(unittest.TestCase):
    def test_direct_product_strictly_raises_hm(self):
        bases = [alternating(5), symmetric(4), dicyclic(2), cyclic(6),
                 elementary_abelian(3, 3)]
        for base in bases:
            for k in (2, 3, 4, 5, 6, 7):
                self.assertGreater(
                    harmonic_mean(direct_product(base, cyclic(k))),
                    harmonic_mean(base))

    def test_census_nonsolvable_thresholds(self):
        entries = census()
        nonsolv = [e for e in entries if not e.solvable]
        self.assertTrue(nonsolv)
        for e in nonsolv:
            self.assertGreaterEqual(e.hm, THR_A5, e.name)
            if e.hm != THR_A5:
                self.assertGreaterEqual(e.hm, THR_S5, e.name)

    def test_census_solvable_spectrum_gap(self):
        entries = census()
        for e in entries:
            if e.solvable:
                self.assertFalse(Fraction(3) < e.hm < Fraction(144, 47),
                                 e.name)

    def test_census_divisible_by_15(self):
        entries = census()
        hits = {e.name for e in entries
                if e.solvable and e.order % 15 == 0
                and e.hm <= Fraction(40, 13)}
        self.assertEqual(hits, {"D30", "D60", "C15⋊C2(u=14)",
                                "C30⋊C2(u=29)", "D30xC2"})

    def test_am_ge_hm(self):
        for dist in (alternating(5), symmetric(5), dihedral(30),
                     cyclic(30), sl2(5)):
            self.assertGreaterEqual(arithmetic_mean(dist),
                                    harmonic_mean(dist))

    def test_involution_share_a5(self):
        self.assertEqual(involution_share(alternating(5)),
                         Fraction(255, 599))

    def test_exponent(self):
        self.assertEqual(exponent(alternating(5)), 30)
        self.assertEqual(exponent(symmetric(5)), 60)

    def test_class_counts(self):
        self.assertEqual(conjugacy_class_count_semidirect(15, 2, 14), 9)
        self.assertEqual(conjugacy_class_count_semidirect(3, 4, 2), 6)


if __name__ == "__main__":
    unittest.main()
