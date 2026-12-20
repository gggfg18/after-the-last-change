import unittest,random,json,math as m
from pathlib import Path
import frontier as ft
from design import mul,KL,path,transition,optimize,catalog,project
from limits import bracket,verify

class Clocks(unittest.TestCase):
    def test_lifetime(self):
        from lifetime import limits
        from fractions import Fraction as Q
        info=limits(m.log(247),3,.91,1.9)
        self.assertTrue(3.24<info['count_ratio_upper']<3.25)
        self.assertTrue(.288153<info['critical_age_unrestricted_budget_s']<.288154)
        self.assertEqual(limits(0,1,.91,1.9)['count_ratio_upper'],0.)
        self.assertGreater(Q(bracket(2,Q(2188153,288153))[0]),Q('.82'))
        self.assertLess(Q(bracket(2,Q(2188154,288154))[1]),Q('.82'))
    def test_choose(self):
        from choose import choose
        for b,flag in [(1.8,'excluded_by_certified_budget'),(2.5,'unresolved'),(3.1,'certified_nominal_design')]:
            self.assertEqual(choose(.1,2,.91,3,b)['verdict'],flag)
        self.assertEqual(choose(.1,2,.91,2,80)['verdict'],'insufficient_states')
    def test_window(self):
        from window import window
        self.assertFalse(window([1,3],[3,5],.51)['possible'])
        self.assertFalse(window([1,2],[3,5],.9,.1)['possible'])
        self.assertEqual(window([.09,.11],[1.99,2.01],.91,.01)['states'],3)
        self.assertEqual(window([.09,.11],[1.99,2.01],.5,.01)['states'],1)
        self.assertGreater(window([1,1],[1.1,1.1],.91,.01)['states'],793)
    def test_examples(self):
        for ratio,n in [(20,3),(2,17),(1.1,793),(1.01,72626)]:
            self.assertEqual(ft.min_states(1,ratio,.91),n)
            v=verify(str(ratio),'0.91',n)
            self.assertLess(v[1],v[2])
        with self.assertRaises(ArithmeticError):verify('1.1','.91',792)
        self.assertEqual(ft.min_states(1,2,.5),1)
    def test_near_limit(self):
        with self.assertRaises(ArithmeticError):ft.min_states(1,2,.625)
        with self.assertRaises(ArithmeticError):ft.finite_cost(2,1,2,.625)
        for x in (-2,0,1,1e-220):
            with self.assertRaises(ValueError):ft.report(x,1,.8)
        self.assertFalse(ft.finite_cost(2,.1,2,.91)['possible'])
    def test_binary(self):
        for u in (.0003,.05,.3,1,1.575,2,6,12,26):
            v,b,p,q=ft.binary(u)
            self.assertAlmostEqual(p-q,v,10)
            self.assertAlmostEqual(KL([p,1-p],[q,1-q]),b,10)
            self.assertAlmostEqual(ft.inverse(v)[0],b,10)
        for v in [.55,.75,.895]:
            z=ft.finite_cost(2,.1,2,v)
            self.assertAlmostEqual((z['mu'][0]-z['pi'][0])*ft.gap(1,.1,2),2*v-1,10)
    def test_multiply_time(self):
        ref=ft.report(1,1.5,.8)
        for k in [1e-140,1e-6,100,1e140]:
            z=ft.report(k,1.5*k,.8)
            self.assertAlmostEqual(ref['open_ceiling'],z['open_ceiling'],10)
            self.assertAlmostEqual(ref['lower_B_any_n'],z['lower_B_any_n'],10)
            self.assertAlmostEqual(ref['lower_max_exit_per_s'],k*z['lower_max_exit_per_s'],10)
    def test_uniformization(self):
        pi,L=path([3,.5,4,.1])
        S,T,H=(transition(L,t) for t in [.1,1.9,2.])
        for x,y in zip(sum(mul(S,T),[]),sum(H,[])):self.assertAlmostEqual(x,y,13)
        self.assertAlmostEqual((1+H[0][2]-S[0][2])/2,.95447303383285,13)
        for x,y in zip(mul([pi],H)[0],pi):self.assertAlmostEqual(x,y,13)
    def test_constructive_upper(self):
        for s,l,p in [(.1,2,.96),(.1,2,.99),(1,2,.8)]:
            n=ft.min_states(s,l,p)
            info=ft.finite_cost(n,s,l,p)
            u,d=info['up_rate'],info['down_rate']
            L=[[0.]*n for _ in range(n)]
            for j in range(n-1): L[j][j+1]=u;L[j+1][j]=d
            for j in range(n):L[j][j]=-sum(L[j])
            v=(1+transition(L,l)[0][-1]-transition(L,s)[0][-1])/2
            self.assertTrue(p<info['guaranteed_accuracy_by_coupling']<v<info['open_supremum'])
    def test_noisy_prior(self):
        p,L=path([3,.5,4,.1])
        r=optimize(p,L,[.1,1,2],[.25,.25,.5],.49)
        self.assertEqual(r['B'],0.)
        self.assertIsNone(optimize(p,L,[1,2],[.5,.5],.51,[[1],[1],[1]]))
        self.assertEqual(project([.3,.7],[.1,.2],.2)['mu'],[0,1])
        with self.assertRaises(ValueError):optimize([.5,.5],[[-1,1],[2,-2]],[1,2],[.5,.5],.6)
    def test_catalog(self):
        doc=json.loads(Path(__file__).with_name('devices.json').read_text())
        f=catalog(doc)
        self.assertEqual(f['best_in_catalog']['name'],'low-initial-cost')
        for a in f['all']:
            z=a['optimum'];self.assertAlmostEqual(z['score'],.91,10)
            self.assertGreaterEqual(z['B'],ft.finite_cost(3,.1,2,.91)['necessary_B'])
            self.assertAlmostEqual(KL(z['mu'],a['pi']),z['B'],12)
        self.assertAlmostEqual(f['best_in_catalog']['optimum']['B'],3.006193415284,9)
    def test_joint_resource_bounds(self):
        rng=random.Random(8898)
        for _ in range(120):
            rates=[10**rng.uniform(-1,1) for j in range(4)]
            pi,L=path(rates); m0=[rng.random()**3 for i in range(3)]
            mu=[x/sum(m0) for x in m0]
            s=.3; l=s*10**rng.uniform(.01,1.4)
            def marginal(t):return mul([mu],transition(L,t))[0]
            v=sum(abs(x-y) for x,y in zip(marginal(l),marginal(s)))/2
            if v<1e-8:continue
            bound=ft.finite_cost(3,s,l,(1+v)/2)
            self.assertTrue(bound['possible'])
            self.assertLessEqual(bound['necessary_B'],KL(mu,pi)+1e-10)
            self.assertLessEqual(ft.common_bounds(s,l,v)['lower_max_exit_per_s'],max(-L[i][i] for i in range(3))+1e-10)

if __name__=='__main__':unittest.main()
