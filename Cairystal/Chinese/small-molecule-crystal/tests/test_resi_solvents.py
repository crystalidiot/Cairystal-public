"""Residue-local identifiers, solvent placement and hydrogen-inventory regression tests."""
import json
import tempfile
import unittest
from pathlib import Path

from audit_occupancy import audit
from crystal_runtime import records
from residue_sites import atom_records, identity, scope
from resi_solvents import ASSETS, H_COUNTS, LIB, block, gemmi, insert_fragment, prepare, template
from routine_finish import model_signature

BASE = """TITL invented geometry for a software test
CELL .71073 24 25 26 81 89 109
ZERR 1 .001 .001 .001 .01 .01 .01
LATT -1
SFAC C H N O S Cl
UNIT 1 0 0 0 0 0
L.S. 4
FVAR 1 .55
C9 1 .85 .84 .81 11 .03
"""
END = 'HKLF 4\nEND\n'


class Residues(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.source = Path(folder.name) / 'host.res'
        self.sample = Path(folder.name) / 'working.res'
        self.source.write_text(BASE + END)

    def write_sample(self, insert):
        self.sample.write_text(BASE + insert + END)
        return self.sample

    def test_catalog_topology_and_hydrogen_counts(self):
        original = json.loads((ASSETS / 'common_disorder_solvents.json').read_text('utf-8'))['solvents']
        totals = dict(methanol=4, ethanol=6, diethyl_ether=10, thf=8, acetonitrile=3,
                      dichloromethane=2, chloroform=1, acetone=6, dmf=7, dmso=6, toluene=8, hexane=14)
        totals.update(ethyl_acetate=8, methyl_acetate=6, gamma_butyrolactone=6,
                      propan_1_ol=8, propan_2_ol=8, butan_1_ol=10, tert_butanol=10, ethylene_glycol=6,
                      dimethylacetamide=9, n_methyl_2_pyrrolidone=9, diethylformamide=11, pyridine=5,
                      benzene=6, chlorobenzene=5, ortho_dichlorobenzene=4, ortho_xylene=10, meta_xylene=10,
                      para_xylene=10, dioxane_1_4=8, dimethoxyethane_1_2=10, methyl_tert_butyl_ether=12,
                      pentane=12, heptane=16, cyclohexane=12, dichloroethane_1_2=4, butan_2_one=8)
        self.assertEqual(len({item['residue_class'] for item in LIB.values()}),len(totals))
        self.assertEqual(set(original), set(LIB))
        self.assertEqual(set(LIB), set(totals))
        for name, spec in LIB.items():
            with self.subTest(name=name):
                def edges(pairs):
                    return {tuple(sorted(pair)) for pair in pairs}
                self.assertEqual(edges(spec['bonds']), edges(original[name]['bonds']))
                self.assertEqual([a['element'] for a in spec['atoms']], original[name]['elements'])
                placed = block(self.source, name, 9, origin=[.31, .46, .57])
                self.assertTrue(placed.rstrip().endswith('RESI 0'))
                self.sample.write_text(insert_fragment(self.source,placed,9))
                path=self.sample
                self.assertEqual(audit(path,gemmi)['unit_discrepancies'],{})
                _, plan = prepare(path, hydroxyl=True)
                self.assertEqual(sum(H_COUNTS[v] for v in plan['added'].values()), totals[name])
                self.assertTrue(all(k.endswith('_9') for k in plan['added']))
                sites = atom_records(records(path.read_text()))
                measured = [sites[identity(a['label'],9)]['xyz'] for a in spec['atoms']]
                self.assertEqual(block(self.source, spec['residue_class'], 9, points=measured), placed)

    def test_mapping_and_duplicate_scopes(self):
        placed = block(self.source,'二氯甲烷',1,origin=[.31,.46,.57],part=-3,sof=10.5)
        placed += block(self.source,'DCM',2,origin=[.64,.61,.51],part=2,sof=-21)
        path = self.write_sample(placed)
        native,plan = prepare(path)
        self.assertEqual(plan['added'],{'C1_1':23,'C1_2':23})
        self.assertIn('HFIX 23 C1_2',native)
        account = audit(path,gemmi)
        self.assertEqual(len([a for a in account['atoms'] if a['label']=='C1']),2)
        with self.assertRaisesRegex(ValueError,'nonzero RESI'):block(path,'THF',2,origin=[.34,.36,.38])
        with self.assertRaisesRegex(ValueError,'Duplicate'):atom_records(records(BASE+placed+placed+END))
        with self.assertRaisesRegex(ValueError,'Conflicting classes'):
            atom_records(records(BASE+placed+'RESI 2 THF\nO3 4 .1 .3 .5 11 .04\n'+END))

    def test_paired_output_controls_for_a_working_ins(self):
        fragment=block(self.source,'EtOAc',7,origin=[.3,.4,.5])
        for initial in ['', 'LIST 6\n', 'ACTA 48\nLIST 4\n']:
            model=self.write_sample(initial+fragment)
            source=model.read_bytes()
            prepared,plan=prepare(model,paired_output=True)
            rows=records(prepared)
            self.assertEqual([r for r in rows if r[0]=='LIST'],[['LIST','4']])
            self.assertEqual([r for r in rows if r[0]=='ACTA'],[['ACTA','48']] if 'ACTA' in initial else [['ACTA']])
            self.assertEqual(plan['output_controls']['added_ACTA'],'ACTA' not in initial)
            self.assertEqual(model.read_bytes(),source)
        model.write_text(model.read_text().replace('L.S. 4','L.S. 0'))
        self.assertIn(['L.S.','0'],records(prepare(model)[0]))
        self.assertIn(['L.S.','10'],records(prepare(model,paired_output=True)[0]))

    def test_aliases_and_atomic_scopes(self):
        self.assertEqual(scope(['thf','4']),(4,'THF'))
        with self.assertRaises(ValueError):scope(['THF'])
        with self.assertRaises(ValueError):scope(['1','2'])
        self.assertIs(template('正己烷'),template('HEXN'))
        with self.assertRaises(ValueError):template('unassigned')

    def test_solvent_names_and_isomers(self):
        from common_disorder import normalize_solvents
        for name, alias in [('ethyl_acetate','EtOAc'),('dimethylacetamide','N,N-二甲基乙酰胺'),
                            ('dioxane_1_4','1,4-dioxane'),('dichloroethane_1_2','1,2-二氯乙烷'),
                            ('n_methyl_2_pyrrolidone','NMP'),('diethylformamide','DEF')]:
            self.assertIs(template(alias),LIB[name])
            self.assertEqual(normalize_solvents([alias]),{name})
        for ambiguous in ['二甲苯','xylene','石油醚','DME']:
            with self.assertRaises(ValueError):template(ambiguous)
        from collections import deque
        for name,expected in [('邻二甲苯',3),('间二甲苯',4),('对二甲苯',5)]:
            item=template(name);graph={i:set() for i in range(len(item['atoms']))}
            for i,j in item['bonds']:graph[i].add(j);graph[j].add(i)
            ends=[i for i,atom in enumerate(item['atoms']) if atom['H']==3]
            self.assertEqual(len(ends),2)
            queue=deque([(ends[0],0)]);seen={ends[0]}
            while queue:
                vertex,distance=queue.popleft()
                if vertex==ends[1]:break
                for neighbor in graph[vertex]-seen:
                    seen.add(neighbor);queue.append((neighbor,distance+1))
            self.assertEqual(distance,expected)

    def test_bad_map_missing_fvar_and_geometric_disagreement(self):
        with self.assertRaisesRegex(ValueError,'FVAR'):block(self.source,'THF',2,origin=[.3,.4,.5],sof=91)
        with self.assertRaisesRegex(ValueError,'bond'):block(self.source,'DCM',2,points=[[.1,.2,.3]]*3)
        with self.assertRaises(ValueError):block(self.source,'THF',2)
        placed=block(self.source,'DCM',7,origin=[.3,.4,.5])
        p=self.write_sample(placed)
        with self.assertRaisesRegex(ValueError,'element mismatch'):
            prepare(p,[dict(number=7,solvent='DCM',labels=['C1','CL1','CL2'])])

    def test_existing_hydrogens_and_water_are_distinct(self):
        methanol=block(self.source,'MEOH',1,origin=[.3,.4,.5])
        with self.assertRaisesRegex(ValueError,'hydroxyl'):prepare(self.write_sample(methanol))
        with self.assertRaisesRegex(ValueError,'Unknown solvent'):template('water')
        dcm=block(self.source,'DCM',2,origin=[.3,.4,.5])
        rows=dcm.splitlines()
        pos=next(i for i,r in enumerate(rows) if r.startswith('C1 '))+1
        rows[pos:pos]=['AFIX 23','H1A 2 .3 .42 .51 11 -.04','H1B 2 .32 .4 .53 11 -.04','AFIX 0']
        _,plan=prepare(self.write_sample('\n'.join(rows)+'\n'))
        self.assertEqual(plan['added'],{})
        rows.pop(pos+2)
        with self.assertRaisesRegex(ValueError,'Partial hydrogen'):prepare(self.write_sample('\n'.join(rows)+'\n'))

    def test_scoped_model_signature_includes_atom_membership(self):
        a='RESI 1 DCM\nC1 1 .12 .1 .1 11 .04\nRESI 2 DCM\nC2 1 .22 .1 .1 11 .04\n'
        b='RESI 1 DCM\nC1 1 .12 .1 .1 11 .04\nC2 1 .22 .1 .1 11 .04\nRESI 2 DCM\n'
        self.assertNotEqual(model_signature(BASE+a+END), model_signature(BASE+b+END))


if __name__=='__main__':unittest.main()

