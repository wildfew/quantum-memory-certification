"""Independent checks of simultaneous measurements, polynomial tails and tables."""
import csv
from io import StringIO
from fractions import Fraction as F
import itertools
from pathlib import Path
import json
from random import Random
import unittest

import numpy as np
from scipy.stats import beta, binom

import parallel_audit as a


class ParallelTests(unittest.TestCase):
    def test_averaged_effects_on_coherent_inputs(self):
        # Average sign-labelled product preparations and output readouts
        # explicitly, without diagonalizing the persistent environment.
        ident=np.eye(2)
        x=np.array([[0,1],[1,0]])
        z=np.diag([1,-1])
        y=1j*x@z
        phi=np.array([1,0,0,1])/np.sqrt(2)
        labels=[np.kron(ident,p)@phi for p in [ident,x,y,z]]
        for axis,bad in [(z,[1,2]),(x,[2,3])]:
            effects=[]
            for bit in range(2):
                e=sum(np.kron((ident+s*axis.T)/2,(ident+(-1)**bit*s*axis)/2) for s in [1,-1])
                effects.append(e)
                b=sum(np.outer(v,v.conj()) for j,v in enumerate(labels) if (j in bad)==bit)
                np.testing.assert_allclose(e,b,atol=1e-14)
            np.testing.assert_allclose(sum(effects),np.eye(4),atol=1e-14)
            coeff=np.arange(1,17)+1j*np.arange(16)[::-1]
            coeff/=np.linalg.norm(coeff)
            psi=sum(c*np.kron(u,v) for c,(u,v) in zip(coeff,itertools.product(labels,repeat=2)))
            obs=psi.conj()@np.kron(*effects)@psi
            diag=sum(abs(coeff[i*4+j])**2 for i,j in itertools.product(range(4),repeat=2)
                     if i not in bad and j in bad)
            self.assertAlmostEqual(obs.real,diag)

    def test_enumerate_weight_distribution(self):
        probes=(a.Probe(0,"cnot",(0,1),(1,2),(0,1,6,7)),
                a.Probe(1,"cnot",(2,3),(3,),(0,24)),
                a.Probe(2,"idle",(4,),(1,),(0,1)))
        design=a.SectorDesign("X",4,5,5,probes)
        p=F(1,100)
        probs=[(1-12*p/15,4*p/15,4*p/15,4*p/15),(1-8*p/15,8*p/15),(1-2*p/3,2*p/3)]
        tail=mean=fourth=F(0)
        for i,j,k in itertools.product(range(4),range(2),range(2)):
            prob=probs[0][i]*probs[1][j]*probs[2][k]
            v=(0,1,6,7)[i]
            s=v.bit_count()+2*j+k
            tail+=prob*(s>=4)
            mean+=prob*(v^(24*j)^k).bit_count()
            fourth+=prob*s*(s-1)*(s-2)*(s-3)/24
        self.assertEqual(a.exact_additive_tail(design,p),tail)
        self.assertEqual(a.exact_additive_quartic(design,p)[0],fourth)
        self.assertAlmostEqual(a.xor_weight_mean(design,p),float(mean))

    def test_plan_score_and_bad_settings(self):
        designs=[a.sector_design(a.GROSS,1,s) for s in "XZ"]
        stream=StringIO()
        a.plan(designs,2,Random(91),stream)
        rows=list(csv.reader(StringIO(stream.getvalue())))
        def scored():
            out=StringIO()
            csv.writer(out).writerows(r+["observed" if i==0 else "0"] for i,r in enumerate(rows))
            out.seek(0)
            return a.score(designs,2,.05,out)
        self.assertEqual(scored()["events"],0)
        rows[1][5]="Y"
        with self.assertRaises(ValueError):
            scored()
        rows.pop(1)
        with self.assertRaises(ValueError):
            scored()

    def test_table2(self):
        here=Path(__file__).parent
        result=json.loads((here/"parallel_audit_exact.json").read_text())
        for row in result["cases"]:
            n,t=row["data_qubits"],row["noisy_cycles"]
            self.assertEqual(row["readouts_X_Z"],[10*n*t]*2)
            self.assertEqual(row["two_wire_parities_X_Z"],[n*t//2]*2)
            q=row["exact_additive_pooled_theta_upper"]
            count=int(binom.ppf(.95,100000,q))
            self.assertEqual(count,row["exact_additive_planning_count_quantile"])
            bound=2*beta.ppf(.95,count+1,100000-count)
            self.assertAlmostEqual(bound,row["exact_additive_planning_block_cap"],places=8)
            self.assertLessEqual(2*q,row["best_additive_quartic_block_population_cap"]+1e-12)
