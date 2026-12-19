"""Even categories at index 4+sqrt(2), both sides of the same connection."""
from ast import literal_eval
from pathlib import Path
from subprocess import run as execute, PIPE
from pusilverend import coefficients, silver_record


def run():
    gp = Path(__file__).with_suffix(".gp").read_text(encoding="utf8")
    for p, w in ((1000183, 450569), (1000199, 100043)):
        source = gp.replace("1000183", str(p)).replace("450569", str(w))
        proc = execute(["gp", "-fq", "-s", "384M"], input=source,
                       stdout=PIPE, stderr=PIPE, text=True, check=True)
        assert not proc.stderr, proc.stderr
        out = proc.stdout.splitlines()
        assert len(out) == 6 and out[0] == "biunitary" and out[5] == "S1 S5 ok"
        for j, n in enumerate((1, 5)):
            expected = ([14,38,50,110,146,158,170,170],
                        [14,50,98,98,110,110,146,230])[j]
            assert literal_eval(out[1+2*j]) == expected+[28,84,252,140,140,84]
            T = literal_eval(out[2+2*j])
            C = tuple(z for M in T for v in M for z in v)
            assert C == tuple(coefficients(silver_record(n)))
        print("S1 and S5: basis selection", p, w, "both closures and 1024 products verified")


if __name__ == "__main__":
    run()
