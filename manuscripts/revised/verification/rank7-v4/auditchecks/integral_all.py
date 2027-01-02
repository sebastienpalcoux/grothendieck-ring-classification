"""Run the integral and strictly weakly integral audit, including the old endpoints."""
if not __debug__:raise RuntimeError("Assertions required")
import integral_moments as m
import restrictions as r
import weak as w
import integral_delta as prev
def run():
    tables=m.run(m.start())
    m.final(list(m.recover(tables)))
    r.run_subrings(tables)
    w.exercise()
    prev.exercise()
if __name__=='__main__':run()
