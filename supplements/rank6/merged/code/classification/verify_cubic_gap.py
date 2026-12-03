"""Cubic Perron and complementary spectra in the interval 600 < D <= 1650."""
from verify_cubic_600 import cubic_packets, filter_rows, unit_gram, ceiling


def check():
    packets, info = cubic_packets(1650)
    above = {p: entries for p, entries in packets.items() if not ceiling(p, 600)}
    survivors = filter_rows(above, info)
    assert (len(info), len(above), len(survivors)) == (6341, 1030, 41)
    final = []
    for polynomial, data, conductor, gram, rational, cubic in survivors:
        assert not cubic
        _, inner_products, passes = unit_gram(polynomial, data, conductor, gram)
        if passes:
            final.append((polynomial, conductor, tuple(rational), inner_products))
    assert final == [((792, 15552, 41472), 9,
                      ((3, 4, 24), (3, 6, 8), (4, 4, 8)), [4, 14, 14, 76])]
    print("The only cubic spectrum above 600 through 1650 has trace 792.")


if __name__ == '__main__':
    check()
