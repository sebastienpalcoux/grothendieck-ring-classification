"""S4 from signed cups and an operator on paths of length two."""
from ast import literal_eval
from pathlib import Path
from subprocess import run as execute, PIPE
from pusilverend import coefficients, silver_record


def run():
    gp = Path(__file__).with_suffix(".gp").read_text(encoding="utf8")
    C = tuple(coefficients(silver_record(4)))
    M = tuple(C[128+i]-C[192+i] for i in range(64))
    for p, w in ((1000273, 284781), (1000393, 180137)):
        src = gp.replace("1000273", str(p)).replace("284781", str(w))
        proc = execute(["gp", "-fq", "-s", "512M"], input=src,
                       stdout=PIPE, stderr=PIPE, text=True, check=True)
        assert not proc.stderr, proc.stderr
        out = proc.stdout.splitlines()
        assert len(out) == 6 and out[0] == "Q ok" and out[5] == "S4 ok"
        assert tuple(literal_eval(out[1].replace(";", ","))) == M
        assert out[2] == "unitary and dual"
        assert literal_eval(out[3]) == [8,28,56,56,64,64,84,132]*2
        T = literal_eval(out[4])
        assert tuple(z for Y in T for v in Y for z in v) == C
        print("S4: basis selection", p, w, "89 seeds, duality, closure and 512 coefficients verified")


if __name__ == "__main__":
    run()
