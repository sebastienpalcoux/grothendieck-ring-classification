"""Optional search for certificates, using NumPy and SciPy."""
import json
from pathlib import Path
import quarticinvolutionfarther as check
from quarticlong_find import Finder


def run():
    result=[]
    for name,K in check.problems():
        cert=Finder(K).cert(90)
        if not cert:raise ArithmeticError((name,K.data[:3]))
        result.append(cert)
    Path(check.__file__).with_suffix('.json').write_text(
        json.dumps(result,separators=(',',':'))+'\n')
    check.run()


if __name__=='__main__':
    run()
