"""One-site acceptance test for a Gibbs Pauli field on a rotated patch."""
from math import exp, log


def kl(x, y):
    return x*log(x/y)+(1-x)*log((1-x)/(1-y))


def certificate(d=127, shots_per_site=100000, threshold=160,
                p=.001, marginal_cap=.002, strength=1.):
    x = threshold/shots_per_site
    if not 0 < p < x < marginal_cap < 1 or d<3 or d%2==0 or strength<0:
        raise ValueError("Require an odd patch and p < count fraction < marginal bound")
    a = marginal_cap*exp(2*strength)
    u = a/(1-marginal_cap+a)
    z = 6*(u*(1-u))**.5
    upper = min(1.,4*d*d*z**d/(3*(1-z))) if u < .5 and z < 1 else 1.
    return dict(conditional_cap=u, path_factor=z,
                null_rejection_upper=min(1.,d*d*exp(-shots_per_site*kl(x,p))),
                false_acceptance_upper=exp(-shots_per_site*kl(x,marginal_cap)),
                block_upper_if_accepted=upper, total_site_probes=d*d*shots_per_site)


if __name__=="__main__":
    row = certificate()
    assert row["null_rejection_upper"] < .004
    assert row["false_acceptance_upper"] < .01351
    assert row["block_upper_if_accepted"] < 5.31e-14
    print(row)
