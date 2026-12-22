"""A moving dimension pair at the two long-pair tests at (5,12),(8,5)."""
from functools import partial
import json
from pathlib import Path
import quarticlong60
import quarticlong85
from quarticlongcuts import Cone


def problems():
    """Run the same two lists of inequalities, widening the dimension orbit.

    Supply a factory for the moving version in both list generators. Each
    frame below constructs its own inequalities from scratch.
    """
    factory=partial(Cone,moving=True)
    assert quarticlong60.Cone is quarticlong85.Cone is Cone
    quarticlong60.Cone=quarticlong85.Cone=factory
    try:
        for label,block in [('5,12',quarticlong60),('8,5',quarticlong85)]:
            for name,K in block.problems():
                assert K.q[K.axes[1]] and K.q[K.axes[2]]
                yield label+' '+name,K
    finally:
        quarticlong60.Cone=quarticlong85.Cone=Cone


def run():
    if not __debug__:raise SystemExit("Enable assertions")
    certs=json.loads(Path(__file__).with_suffix('.json').read_text())
    counts={}
    for (name,K),cert in zip(problems(),certs,strict=True):
        assert K.verify(cert)
        counts[name]=counts.get(name,0)+1
    print("Moving dimension certificates",len(certs),sorted(counts.items()))


if __name__=='__main__':
    run()
