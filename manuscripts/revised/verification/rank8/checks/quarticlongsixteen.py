"""An eight and a sixteen on the signed side and two ordinary sixteens."""
from quarticlonggrid import grid,extend,F,Path,json
from quarticlongrational import make

def cases(z,detail=False):
    for b in ([(1,1),(1,3)] if detail else [None]):
        K,o=make(10,(8,8,16,16),b)
        grid(K,z)
        yield K

def run():
    if not __debug__:raise SystemExit('Enable assertions')
    data=iter(json.loads(Path(__file__).with_suffix('.json').read_text()))
    counts=[0]*4
    def verify(z):
        for w in extend(z):
            if len(w)==4 and (4-w[0]-w[2])%4!=2:continue
            c=next(data)
            if c is not None:
                K,=cases(w)
                assert K.verify(c),w
                counts[len(z)//2]+=1
            elif len(w)<6:verify(w)
            else:
                for K in cases(w,True):
                    assert K.verify(next(data)),w
                    counts[3]+=1
    verify(())
    assert next(data,False) is False
    print('Two ordinary sixteens',counts,sum(counts))

if __name__=='__main__':run()
