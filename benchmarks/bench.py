"""Eight exact tables for the harmonic-mean-of-element-orders lab.

Run: python3 -m benchmarks.bench
"""

from fractions import Fraction

from hmorder.core import (
    alternating, arithmetic_mean, census, conjugacy_class_count_semidirect,
    cyclic, dicyclic, dihedral, direct_product, elementary_abelian,
    exponent, gl2, group_order, harmonic_mean, involution_share, m_value,
    pgl2, psl2, semidirect_cyclic, sl2, symmetric,
)

THR_A5 = Fraction(1800, 599)
THR_S5 = Fraction(600, 179)


def f(x, digits=4):
    return f"{float(x):.{digits}f}"


def table1():
    print("== 1. Threshold groups: exact distributions ==")
    for name, dist in [("A5", alternating(5)), ("S5", symmetric(5)),
                       ("PSL(2,5)", psl2(5)), ("PGL(2,5)", pgl2(5)),
                       ("SL(2,5)", sl2(5)), ("PSL(2,7)", psl2(7)),
                       ("A6", alternating(6))]:
        print(f"{name:9s} |G|={group_order(dist):4d} dist={dist} "
              f"m={m_value(dist)} hm={harmonic_mean(dist)} "
              f"={f(harmonic_mean(dist), 6)}")


def table2(entries):
    print("\n== 2. Census: smallest nonsolvable hm ==")
    nonsolv = sorted((e for e in entries if not e.solvable),
                     key=lambda e: e.hm)
    print(f"census {len(entries)} entries, {len(nonsolv)} nonsolvable")
    for e in nonsolv[:12]:
        print(f"  {e.name:10s} |G|={e.order:5d} hm={e.hm} ={f(e.hm, 6)}")
    below = [e for e in nonsolv if e.hm < THR_A5]
    between = [e for e in nonsolv if THR_A5 < e.hm < THR_S5]
    print(f"below hm(A5): {len(below)}; strictly between hm(A5) and "
          f"hm(S5): {len(between)}")


def table3(entries):
    print("\n== 3. Solvable spectrum near 3 ==")
    solv = sorted((e for e in entries if e.solvable), key=lambda e: e.hm)
    near = [e for e in solv if Fraction(29, 10) < e.hm < Fraction(16, 5)]
    seen = set()
    for e in near:
        if e.hm in seen:
            continue
        seen.add(e.hm)
        print(f"  {e.name:18s} |G|={e.order:5d} hm={e.hm} ={f(e.hm, 6)}")
    print("(C3)^k -> 3 from below:")
    for k in range(2, 10):
        d = elementary_abelian(3, k)
        print(f"  k={k} hm={harmonic_mean(d)} ={f(harmonic_mean(d), 6)}")
    print(f"Q12 hm={harmonic_mean(dicyclic(3))} exactly; "
          f"C3 semidirect C4 hm="
          f"{harmonic_mean(semidirect_cyclic(3, 4, 2))} exactly")


def table4(entries):
    print("\n== 4. Solvable, order divisible by 15, hm <= 40/13 ==")
    hits = [e for e in entries if e.solvable and e.order % 15 == 0
            and e.hm <= Fraction(40, 13)]
    for e in sorted(hits, key=lambda e: e.hm):
        print(f"  {e.name:16s} |G|={e.order:4d} hm={e.hm} ={f(e.hm, 6)}")
    div15 = sorted((e for e in entries if e.order % 15 == 0),
                   key=lambda e: e.hm)
    print("smallest hm among all census groups with 15 | |G|:")
    for e in div15[:8]:
        print(f"  {e.name:16s} |G|={e.order:4d} hm={e.hm} ={f(e.hm, 6)} "
              f"solvable={e.solvable}")


def table5():
    print("\n== 5. Direct products always raise hm (strictly) ==")
    bases = [("A5", alternating(5)), ("S4", symmetric(4)),
             ("Q8", dicyclic(2)), ("C6", cyclic(6)),
             ("(C3)^3", elementary_abelian(3, 3))]
    for name, dist in bases:
        row = " ".join(
            f"xC{k}:{f(harmonic_mean(direct_product(dist, cyclic(k))), 3)}"
            for k in (2, 3, 4, 5, 6, 7))
        print(f"  {name:7s} hm={f(harmonic_mean(dist), 3)}  {row}")


def table6():
    print("\n== 6. Family growth ==")
    print("A_n / S_n:")
    for n in range(5, 11):
        print(f"  n={n} hm(A_n)={f(harmonic_mean(alternating(n)))} "
              f"hm(S_n)={f(harmonic_mean(symmetric(n)))}")
    print("dihedral D_{2m} -> 4:")
    for m in (3, 5, 10, 15, 21, 30, 60, 120, 300, 1000):
        print(f"  D{2 * m:<5d} hm={f(harmonic_mean(dihedral(m)), 6)}")
    print("cyclic C_p = p^2/(2p-1) ~ p/2; C_210:")
    for n in (2, 3, 5, 7, 11, 13, 30, 60, 210):
        print(f"  C{n:<4d} hm={harmonic_mean(cyclic(n))} "
              f"={f(harmonic_mean(cyclic(n)))}")


def table7():
    print("\n== 7. What drives hm: AM/HM, involutions, low orders ==")
    groups = [("A5", alternating(5)), ("S5", symmetric(5)),
              ("A6", alternating(6)), ("PSL(2,7)", psl2(7)),
              ("SL(2,5)", sl2(5)), ("D60", dihedral(30)),
              ("(C3)^6", elementary_abelian(3, 6)),
              ("C30", cyclic(30))]
    for name, dist in groups:
        tot = group_order(dist)
        frac_le3 = Fraction(sum(c for o, c in dist.items() if o <= 3), tot)
        print(f"  {name:8s} hm={f(harmonic_mean(dist), 3)} "
              f"AM={f(arithmetic_mean(dist), 3)} "
              f"AM/HM={f(arithmetic_mean(dist) / harmonic_mean(dist), 3)} "
              f"exp={exponent(dist):3d} "
              f"inv-share-of-m={f(involution_share(dist), 3)} "
              f"frac(o<=3)={f(frac_le3, 3)} E[1/o]={f(m_value(dist) / tot, 4)}")


def table8(entries):
    print("\n== 8. Subgroups/quotients not monotone; integer hm; classes ==")
    for name, dist in [("S5", symmetric(5)), ("quotient C2", cyclic(2)),
                       ("A5", alternating(5)), ("subgroup D10", dihedral(5)),
                       ("subgroup C5", cyclic(5)),
                       ("subgroup A4", alternating(4)),
                       ("SL(2,5)", sl2(5)), ("quotient PSL(2,5)", psl2(5)),
                       ("GL(2,5)", gl2(5)), ("quotient PGL(2,5)", pgl2(5))]:
        print(f"  {name:18s} hm={harmonic_mean(dist)} "
              f"={f(harmonic_mean(dist), 6)}")
    ints = sorted({e.hm for e in entries if e.hm.denominator == 1})
    print(f"integer hm values in census: {[str(h) for h in ints]} "
          f"({sum(1 for e in entries if e.hm.denominator == 1)} entries)")
    for (n, m, u) in [(15, 2, 14), (30, 2, 29), (3, 4, 2), (5, 4, 2),
                      (7, 3, 2)]:
        d = semidirect_cyclic(n, m, u)
        print(f"  C{n} semidirect C{m} (u={u}): classes="
              f"{conjugacy_class_count_semidirect(n, m, u)} "
              f"hm={f(harmonic_mean(d))}")


def main():
    entries = census()
    table1()
    table2(entries)
    table3(entries)
    table4(entries)
    table5()
    table6()
    table7()
    table8(entries)


if __name__ == "__main__":
    main()
