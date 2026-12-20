"""Use the independent 9-row trace auditor on the 396-atom clock family."""
import importlib.util
from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from research import pair_routing_clock as c


def coefficients():
    # Fresh module namespace. Do not change the audit for the 395-atom case.
    path=Path(__file__).with_name('routing_review.py')
    spec=importlib.util.spec_from_file_location('_clock_spectrum_audit',path)
    rr=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rr)
    changed,_=c.support()
    rr.DELTA={T:rr.DELTA.get(T,0)for T in changed}
    for T in ((0,1,3),(4,5,7)):
        assert rr.DELTA[T]==F(1,60)
        for updated in (False,True):
            def moment(hard):
                return sum(p for (w,m),p in c.table(hard).items()
                           if all((c.final(w,m)if updated else w)[i] for i in T))
            assert moment(True)-moment(False)==F(1,60)
    data=rr.trace_words(396)
    assert (len(data[0]),len(data[2]))==(1512,560)
    # The original audit uses 395 atoms in its trace normalization.
    # Multiplying every coordinate by b decreases each rank-one row
    # product by b^2, hence the ninth-power trace by b^18.
    b=1
    for scale,radius in ((1,0),(1,1),(100,1)):
        if scale!=b:
            assert b==1
            rr.GEO.pos=[tuple(v*scale for v in x)for x in rr.GEO.pos]
            rr.GEO.side*=scale
            b=scale
        a,g=rr.evaluate(data,radius)
        factor=F(395,396)*b**18
        A,B=(tuple(x*factor for x in u)for u in (a,g))
        yield F(radius,scale),A,B,rr.plus(A,B)


class ClockSpectrum(unittest.TestCase):
    def test_enclosures(self):
        for r,a,b,c0 in coefficients():
            print('per-coordinate microangstrom',r,'angle',tuple(map(float,a)),
                  'bond',tuple(map(float,b)),'total',tuple(map(float,c0)))
            self.assertGreater(c0[0],F('8.8e-32'))
            self.assertLess(c0[1],F('1.4e-30'))
            if r==0:
                self.assertEqual(c0[0],c0[1])
                self.assertTrue(F('7.37093473e-31')<c0[0]<F('7.37093474e-31'))
                self.assertTrue(F('195.95937')< -a[0]/b[0] <F('195.95938'))
            if r==F(1,100):
                self.assertGreater(a[0],0)
                self.assertLess(b[1],0)
                print('positive zero ratio in',float(-a[0]/b[0]),float(-a[1]/b[1]))


if __name__=='__main__':
    unittest.main()
