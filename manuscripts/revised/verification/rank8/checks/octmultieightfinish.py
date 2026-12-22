"""Two short rational bounds for the last case of the pair (8,24)."""
from fractions import Fraction as Q
from octmultieightangle import minimum, upper_energy

# In the second row there is no subtraction of a Gram bound.
rows = (
    (258,76,123,8,61,119,77,90,71,216,99,72,-38,-7,16,-50,-10,5,0),
    (1346,2000,0,429,71,109,75,91,77,192,95,0,0,0,0,0,0,0,0),
)


def certificates():
    endpoints = (Q(115, 1000), Q(1, 8), Q(1, 7))
    for j, row in enumerate(rows):
        a = [Q(k, 100) for k in row]
        floor = minimum((4, -4, 8, 8), a)
        for z in endpoints[j:j+2]:
            gap = floor-8*(a[2]*z+a[3]*upper_energy(z))
            assert gap > Q(1, 100)


def run():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    certificates()
    print("Conductor 120. Both energy intervals exclude row four at (8,24).")


if __name__ == '__main__':
    run()
