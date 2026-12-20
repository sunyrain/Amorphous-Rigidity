"""Audit selected graph counts in Thapa et al., JNCS 601 (2023) 121998.

The data are reported graph statistics rather than atomic coordinates.
Different meanings of "chain" are treated as separate conditional inputs.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import ceil, floor
from collections import Counter

@dataclass(frozen=True)
class Report:
    ge: int
    se: int
    gg: int
    cs: Q
    es: Q
    trials: tuple
    mean: Q

    @property
    def N(self):
        return self.ge+self.se

    @property
    def components(self):
        return 2*self.ge-self.gg

    def budgets(self, C, E):
        B = C+2*E
        reported = sum(m*r for r,m in enumerate(self.trials,4))
        internal = self.se-2*self.components+B
        return dict(single=B, max_internal=internal, reported=reported,
                    excess=reported-internal,
                    other_chains=self.components-B-sum(self.trials),
                    other_internal=internal-reported+2*sum(self.trials))

    def mean_deficits(self):
        # Treat half a last unit inclusively. Total degree must be even.
        k = Q(1,200)
        return [4*self.ge+2*self.se-z for z in range(
            ceil((self.mean-k)*self.N),floor((self.mean+k)*self.N)+1) if z%2 == 0]

    def candidate_pairs(self,places=3):
        h = Q(1,2*10**places)
        return tuple(list(range(ceil((a-h)*self.ge),floor((a+h)*self.ge)+1))
                     for a in (self.cs,self.es))

    def complete_lengths(self, C, E):
        """When j is the full Ge-to-Ge length, return realized 1D extrema."""
        b = self.budgets(C,E)
        k = b['other_chains']
        r = b['other_internal']
        if not (0 <= r <= k):
            raise ValueError('examples here require 0 <= remaining units <= slots')
        base = {1:b['single'],4:self.trials[0],5:self.trials[1],6:self.trials[2]}
        shortest = Counter(base)
        shortest.update({2:k-r,3:r})
        longest = Counter(base)
        if r >= 5 and k >= 1:
            longest.update({2:k-1,2+r:1})
        else:
            longest = shortest.copy()
        return shortest, longest


G4 = Report(80,320,0,Q('0.750'),Q('0.125'),(13,8,3),Q('2.38'))
G3 = Report(96,288,14,Q('1.030'),Q('0.135'),(9,6,1),Q('2.50'))


def chain_modes(N):
    return sum(max(0,j-5)*c for j,c in N.items())


def windows(N,j):
    # r is the number of Se positions between Ge. Each endpoint has a Ge
    # neighbor and is excluded from a window of non-Ge-bonded atoms.
    return sum(max(0,r-1-j)*count for r,count in N.items())


def sufficient_histogram_g4(C=60,E=10):
    # If the three reported counts are sliding windows of interior Se sites.
    b = G4.budgets(C,E)
    h5 = G4.trials[1]-G4.trials[2]
    h4 = G4.trials[0]-G4.trials[1]-h5
    c = Counter({1:b['single'], 6:h4, 7:h5-1, 7+G4.trials[2]:1})
    remainder = b['max_internal']-sum(max(r-2,0)*v for r,v in c.items())
    c[3] = remainder
    c[2] = G4.components-sum(c.values())
    return c


def main():
    for name,report,C,E in [('GeSe4',G4,60,10), ('GeSe3',G3,99,13)]:
        print(name,'candidate normalized-count integer pairs:',report.candidate_pairs())
        print('  calculations use', C,E,'as CS, ES pair totals')
        print('  mean-based total degree deficit:',report.mean_deficits())
        ledger = report.budgets(C,E)
        print('  ',ledger)
        print('  if full length: extreme histograms and pure-chain dimensions')
        for row in report.complete_lengths(C,E):
            print('  ',dict(sorted(row.items())), chain_modes(row))
        a,b,c = report.trials
        print('  if windows: first differences',a-b,b-c,'convex?',a-2*b+c>=0)
    print('one G4 window-count example',dict(sorted(sufficient_histogram_g4().items())))
    try:
        from .bath_diagnostics import read_data, es_extrema, A, sinc, reciprocal
    except ImportError:
        from bath_diagnostics import read_data, es_extrema, A, sinc, reciprocal
    curves = read_data()
    I = reciprocal(curves['S4_GeGe'],4)[0]
    print('G4 ES if pairs=10: cutoff, average, rms',es_extrema(curves['g4_GeGe'],.0625))
    print('G4 required spectral correction',.25*sinc(.16*A)**4-I)


if __name__ == '__main__':
    main()
