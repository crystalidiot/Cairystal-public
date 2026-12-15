"""Synthetic controls for provisional local carbon-chain screening."""
import unittest
import numpy as np
import chain_axis_trial as ct
from working_decision import route


class AxisTests(unittest.TestCase):
    def setUp(self):
        self.names=list('ABCDE')
        self.xyz={k:np.array([x,0.,0.]) for k,x in zip(self.names,[0.,1.5,2.83,4.35,5.85])}
        self.graph={k:{n for j,n in enumerate(self.names) if abs(i-j)==1}
                    for i,k in enumerate(self.names)}
        self.atoms={k:dict(element='C',cartesian_tensor=np.diag([.02,.02,.2 if k in 'BC' else .02]))
                    for k in self.names}

    def plans(self,periodic=()):
        return list(ct.options(self.atoms,self.graph,set(periodic),self.xyz))

    def test_sign_and_centroid(self):
        [p]=self.plans()
        self.assertEqual(p['sites'],['B','C'])
        p['axes']['C']=[0.,0.,-1.]
        results=list(ct.placements(p,self.xyz))
        self.assertEqual(len(results),2)
        for score,signs,(a,b) in results:
            for k in p['sites']:
                np.testing.assert_allclose(.55*a[k]+.45*b[k],self.xyz[k],atol=1e-10)

    def test_extension_requires_broadening_and_short_edge(self):
        self.atoms['D']['cartesian_tensor']=np.diag([.02,.2,.02])
        self.assertEqual(len(self.plans()),1)
        self.xyz['D'][0]=4.18
        self.assertEqual([p['sites'] for p in self.plans()],[list('BC'),list('BCD')])

    def test_exclusions(self):
        for k in 'ABCD':
            self.assertEqual(self.plans(k),[])
        self.atoms['B']['element']='N'
        self.assertFalse(self.plans())
        self.atoms['B']['element']='C'
        self.graph['E'].add('A')
        self.graph['A'].add('E')
        self.assertFalse(self.plans())

    def test_incoherent_and_long(self):
        axes={k:(.2,np.array([0.,0.,1.])) for k in 'BC'}
        axes['C']=(.2,np.array([1.,0.,0.]))
        self.assertFalse(list(ct.coherent_paths(self.graph,axes)))
        graph={k:{k-1,k+1} for k in range(7)}
        self.assertFalse(list(ct.coherent_paths(graph,dict.fromkeys(graph,axes['B']))))

    def test_part_sof_and_h(self):
        text='TITL test\nCELL .71073 10 10 10 90 90 90\nSFAC C H\nUNIT 20 0\nFVAR 1\n'+''.join(
            k+' 1 .1 .2 .3 11 .02\n' for k in self.names)+'HKLF 4\nEND\n'
        [p]=self.plans()
        p['branches']=[{k:[.1,.2,z] for k in 'BC'} for z in (.3,.4)]
        output,links=ct.instructions(text,p,{k:'C'+str(i+1) for i,k in enumerate(self.names)},
                                     {'B':23,'E':137},4)
        rows=ct.records(output)
        self.assertIn(['UNIT','20','20'],rows)
        self.assertEqual([r[1] for r in rows if r[0]=='PART'],['1','2','0'])
        self.assertEqual(sum(r[0]=='SADI' for r in rows),5)
        for t,sof in zip(links['B'],('21','-21')):
            self.assertIn(['HFIX','23',t],rows)
            self.assertEqual(next(r[5] for r in rows if r[0]==t),sof)

    def test_eligible(self):
        m=dict(isotropic_nonH_atoms=0,NPD_atoms=0,R1_observed=.12,last_abs_max_shift_esd=.01)
        c=dict(initial_review=dict(sha256='x'),hydrogen_sites=0,atom_sites=18,metrics=m)
        self.assertTrue(ct.eligible(c))
        self.assertFalse(ct.eligible(dict(c,hydrogen_sites=2)))
        self.assertFalse(ct.eligible(dict(c,initial_review=None)))
        for r in [.18,float('nan'),.08,None]:
            self.assertFalse(ct.eligible(dict(c,metrics=dict(m,R1_observed=r))))

    def test_fit_alone_insufficient(self):
        m=dict(unique=3200,observed=2000,NPD_atoms=0,isotropic_nonH_atoms=0,
               R1_observed=.08,wR2=.18,GooF=1.2,last_abs_max_shift_esd=.004)
        control=dict(metrics=dict(m,R1_observed=.09,wR2=.20),dmin=-.2,dmax=.25)
        g=dict(separation_A={'B':.75},bonds_A=[[1.54],[1.49]],possible_CH2=[])
        row=dict(metrics=m,dmin=-.2,dmax=.3,geometry=g,fraction=dict(value=.6,su=.01),
                 occupancy_ok=True,flags=[])
        self.assertIsNone(ct.rejection(row,control))
        for update in [dict(metrics=dict(m,observed=1999)),dict(geometry=dict(g,bonds_A=[[1.16]])),
                       dict(fraction=dict(value=.9,su=.01)),dict(dmax=.48),dict(branch_CH2=['B']),
                       dict(metrics=dict(m,NPD_atoms=1)),dict(occupancy_ok=False)]:
            self.assertTrue(ct.rejection(dict(row,**update),control))

    def test_never_final(self):
        d=dict(issues=['partial_chain'],split_check={'primary':.61})
        probe=dict(kind='chain_axes',candidate='folder',decision=d)
        for deliver in (True,False):
            self.assertEqual(route(probe,{'deliver':deliver}),'review_chain_split')
        d['issues']=[]
        self.assertEqual(route(probe,{}),'inspect_trial')
