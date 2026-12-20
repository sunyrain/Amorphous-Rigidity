"""Conditional, per-atom chain statistics for Inui et al. JNCS 683 (2026).

Inputs are the four nominal compositions and a 20% theory reference.
There are no digitized or inferred experimental peak heights or speeds.
"""
from fractions import Fraction as Q
from math import sqrt

GE,SE = Q(72630,1000),Q(78971,1000)
samples = ((5,True),(15,False),(20,None),(25,False),(33,False))

def estimate(x,ge=GE,se=SE):
    """No Ge-Ge, no rings made only of Se, ideal 4/2 and geometric chains."""
    if not 0<x<=Q(1,3):
        raise ValueError('use 0<x<=1/3')
    p = 2*x/(1-x)
    q = 1-p
    n6 = 2*x*p*q**5
    n7 = 2*x*p*q**6
    over7 = 2*x*q**7
    u6 = (1-x)*q**5
    # ell=6,7, and sum_{ell>=8} (ell-4)n_ell
    effective = (4*n6+8*n7)/3+over7*(4+q/p)
    total = x*ge+(1-x)*se
    loss = se*effective/total
    f0 = max(0,1-5*x)
    return dict(p=p,mean=1/p,q=q,n6min=max(0,1-11*x),fmin=f0,
                chain=u6,other_min=max(0,f0-u6),stress_min=max(0,5*x-1+u6),
                active_se=2*x*q**5*(4+q/p),mass_se=effective,
                mass_fraction=loss,max_relative_speed=float(loss)/(sqrt(1-float(loss))*(1+sqrt(1-float(loss)))) if f0<=u6 else None,
                compatible=f0<=u6)

def minimum_chain_density(x,ratio):
    """Necessary number only when chain-local zero modes explain all mass loss."""
    if ratio<1:raise ValueError
    return Q(3,4)*(x*GE+(1-x)*SE)/SE*(1-1/(ratio*ratio))

def coherent(F,alpha,rho_m,delta):
    r = rho_m-delta
    return F*F/rho_m,(F-alpha*delta)**2/r,alpha*alpha*delta


def main():
    print('u6, f, stress: number / atom. Conditional mass bound is orientation-averaged.')
    for pct,positive in samples:
        x=Q(pct,100)
        data=estimate(x)
        print(pct,'reported positive dispersion',positive)
        print('  ',{k:f'{float(z):.8g}' for k,z in data.items()
                   if z is not None and k not in ('compatible','q')})
        if not data['compatible']:
            print('  mass-only speed prediction inadmissible if assuming only pure-chain zero modes')
    print('illustrative 10% increase, required soft fraction',float(1-Q(10,11)**2))
    print('minimum required u6 for a 10% increase at 20% Ge',float(minimum_chain_density(Q(1,5),Q(11,10))))


if __name__=='__main__':
    main()
