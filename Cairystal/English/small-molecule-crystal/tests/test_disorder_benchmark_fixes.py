from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from haloform_primary import halogen, handoff
from native_resources import decision
from site_adp_control import unstable_tips
from site_fragment_fit import diverse_starts
from customer_status import next_step
from host_copy_review import compare


class DisorderBenchmarkTests(unittest.TestCase):
    def test_thread_cap_bounds_auto_only_and_obeys_memory(self):
        machine={'logical_processors':16,'available_ram_bytes':12*1024**3}
        with patch.dict('os.environ',{'OMP_NUM_THREADS':'2,4'}):
            self.assertEqual(decision(snapshot=machine)['effective']['threads'],2)
            self.assertEqual(decision(threads=4,snapshot=machine)['effective']['threads'],4)
            self.assertEqual(decision(snapshot=dict(machine,available_ram_bytes=100000))['effective']['threads'],1)

    def test_unknown_guest_or_multiple_pockets_does_not_select_one(self):
        self.assertIsNone(halogen('possibly toluene or chloroform'))
        self.assertEqual(halogen('CHBr3'),'Br')
        with tempfile.TemporaryDirectory() as folder:
            self.assertIsNone(handoff(Path(folder),[{'possible_sites':[{},{}]}],'CHCl3',None))
            self.assertIsNone(handoff(Path(folder),[{}],None,None))
            self.assertEqual(list(Path(folder).iterdir()),[])

    def test_only_localized_recurrent_terminal_adp_can_trigger_iso(self):
        def lines(params):
            return '\n'.join('Mean shift/esd = 0.1 Maximum = -1.1 for '+s for s in params)
        self.assertEqual(unstable_tips(lines(['U13 C2B^b']*3+['x C1A']),{'C2B'}),{'C2B'})
        self.assertEqual(unstable_tips(lines(['x C2B^b','U12 C2B^b','U12 C3A','U11 C3A']),{'C2B'}),set())

    def test_map_diversity_preserves_greedy_distinct_seeds(self):
        rng=np.random.default_rng(12)
        original=rng.normal(size=(8,4,3));poses=np.repeat(original,6,axis=0)+rng.normal(0,.07,(48,4,3))
        scores=rng.normal(size=48)
        chosen=[]
        for j in np.argsort(-scores):
            if not any(np.sqrt(np.mean((poses[j]-p)**2))<.11 for p in chosen):chosen.append(poses[j])
            if len(chosen)==16:break
        np.testing.assert_array_equal(diverse_starts(poses,scores),chosen)

    def test_orientations_handoff_points_to_already_refined_models(self):
        self.assertEqual(next_step('whole_orientation_review')['action'],'review_refined_orientations')
        from workflow_observability import record_wait
        self.assertEqual(record_wait({},{'category':'whole_orientation_review'})['reason_code'],'disorder_model')

    def test_repeated_hosts_flag_discordant_types_without_assigning_them(self):
        graph={prefix+str(i):set() for prefix in 'AB' for i in range(8)}
        lengths={}
        for prefix in 'AB':
            for i in range(7):
                a,b=prefix+str(i),prefix+str(i+1)
                graph[a].add(b);graph[b].add(a);lengths[(a,b)]=1.43
        elements=dict.fromkeys(graph,'C')
        self.assertEqual(compare(graph,elements,lengths),[])
        elements['A3']='N'
        record=compare(graph,elements,lengths)[0]
        self.assertEqual(record['atoms_per_component'],8)
        self.assertEqual(len(record['discordant_roles']),1)
        self.assertIn('A3',record['discordant_roles'][0]['sites'][0])
