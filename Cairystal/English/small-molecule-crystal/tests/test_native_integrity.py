import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from atom_labels import sort_cif
from crystal_runtime import sha
from routine_finish import movement_review
from shelx_input_preflight import prepare_native_input, render_records, validate_native_input
from solver_fallback import header
from validation_route import validate_delivery_cache

HEADER='CELL .71073 10 10 10 90 90 90\nZERR 1 1.25e-4 .001 .001 .01 .01 .01\nLATT -1\nSFAC C H\nUNIT 1 2\n'
CH2='C1 1 .51 .51 .51 11 .02\nAFIX 23\nH1A 2 .59 .51 .51 11 -1.2\nH1B 2 .47 .57 .51 11 -1.2\nAFIX 0\n'
def model(group):
    return HEADER+'FVAR 1\n'+group+'HKLF 4\nEND\n'
GATE={'review_reasons':[], 'execution_complete':True, 'metrics':{'unique':10,'R1_observed':.04}}
def swap(group):
    return group.replace('.59 .51','@swap@').replace('.47 .57','.59 .51').replace('@swap@','.47 .57')

class NativeSyntax(unittest.TestCase):
    def test_only_active_numbers_and_explicit_generators(self):
        source=model(CH2.split('AFIX')[0]+'HFIX 23 C1\n')+'REM 2E-4\n'
        fixed,details=prepare_native_input(source)
        self.assertIn('0.000125',fixed)
        self.assertEqual(details['relocated_hfix_lines'],[8])
        self.assertLess(fixed.index('HFIX 23 C1'),fixed.index('C1 1 .51'))
        self.assertTrue(fixed.endswith('REM 2E-4\n'))
        self.assertEqual(prepare_native_input(fixed)[0],fixed)
        validate_native_input(fixed)

    def test_resi_wildcard_and_competing_generators_not_moved(self):
        for group in ['RESI 1 SOL\n'+CH2+'HFIX 23 C1\n',CH2+'HFIX 23 C*\n',CH2+'HFIX 23 C1\nHFIX 43 C1\n']:
            with self.subTest(group=group),self.assertRaisesRegex(ValueError,'HFIX'):
                prepare_native_input(model(group))

    def test_exponent_continuation_and_newlines(self):
        source='TITL 3E-5\r\n'+model(CH2).replace('1.25e-4 .001','1.25D-4 =\n   8e-5 ! keep 1e-9').replace('\n','\r\n')
        fixed,_=prepare_native_input(source)
        self.assertIn('0.000125 =\r\n   0.00008 ! keep 1e-9',fixed)
        self.assertEqual(source.count('\r\n'),fixed.count('\r\n'))
        self.assertEqual(render_records([['WGHT','1.23456789E-6']]),'WGHT 0.00000123456789\n')
        self.assertEqual(header(HEADER+'HKLF 4\n')['unit'],[1,2])

    def test_decimal_expansion_wraps_only_the_working_record(self):
        from crystal_runtime import records
        source=HEADER.replace('1.25e-4 .001 .001 .01 .01 .01',' '.join(['1.23e-17']*6))+'HKLF 4\n'
        fixed,_=prepare_native_input(source)
        self.assertTrue(all(len(line)<=80 for line in fixed.splitlines()))
        self.assertEqual(records(fixed)[1][2:],['0.0000000000000000123']*6)
        validate_native_input(fixed)

class HydrogenIdentity(unittest.TestCase):
    def compare(self,before,after,unit='1 2'):
        with tempfile.TemporaryDirectory() as tmp:
            b,a=Path(tmp)/'before.res',Path(tmp)/'after.res'
            b.write_text(model(before).replace('UNIT 1 2','UNIT '+unit),'ascii')
            a.write_text(model(after).replace('UNIT 1 2','UNIT '+unit),'ascii')
            return movement_review(b,a,GATE,GATE)

    def test_permutation_is_local_and_audited(self):
        review=self.compare(CH2,swap(CH2))
        self.assertGreater(review['max_label_shift_A'],1.)
        self.assertEqual(review['max_cartesian_shift_A'],0.)
        self.assertEqual(review['equivalent_h_permutations'][0]['before_to_after'],{'H1A':'H1B','H1B':'H1A'})

    def test_no_real_motion_is_forgiven(self):
        with self.assertRaisesRegex(ValueError,'shifted'):
            self.compare(CH2,swap(CH2).replace('.47 .57','.49 .57'))

    def test_boundaries_retain_individual_identity(self):
        for group in [CH2.replace('AFIX 23','AFIX 3'), CH2.replace('C1 1','N1 1').replace('AFIX 23','AFIX 0'),
                      CH2+'DFIX .97 C1 H1A\n',CH2.replace('-1.2','-1.5',1),
                      CH2.replace('AFIX 23','PART 1\nAFIX 23')]:
            with self.subTest(group=group),self.assertRaises(ValueError):
                self.compare(group,swap(group))

    def test_sof_and_heavy_atom_are_still_checked(self):
        for edit in [swap(CH2).replace('.51 .51 .51','.53 .51 .51'), swap(CH2).replace('11 -1.2','10.5 -1.2',1)]:
            with self.subTest(edit=edit),self.assertRaises(ValueError):
                self.compare(CH2,edit)

    def test_no_permutation_across_two_carbon_atoms_or_residues(self):
        second=CH2.replace('C1 ','C2 ').replace('H1','H2').replace('.51 .51 .51','.31 .51 .51').replace('.59 .51','.39 .51').replace('.47 .57','.27 .57')
        for model_text in (CH2+second, 'RESI 1 SOL\n'+CH2+'RESI 2 SOL\n'+second.replace('C2 ','C1 ').replace('H2','H1')):
            cross=model_text.replace('.59 .51','@x@').replace('.39 .51','.59 .51').replace('@x@','.39 .51')
            with self.subTest(model_text=model_text),self.assertRaisesRegex(ValueError,'shifted'):
                self.compare(model_text,cross,'2 4')

    def test_methyl_complete_group_and_group_specific_restraint(self):
        methyl=CH2.replace('AFIX 23','AFIX 137').replace('AFIX 0','H1C 2 .49 .43 .51 11 -1.2\nAFIX 0')
        self.assertEqual(self.compare(methyl,swap(methyl),'1 3')['equivalent_h_permutations'][0]['afix'],137)
        scoped='RESI 1 SOL\n'+CH2+'DFIX .97 C1_1 H1A_1\n'
        with self.assertRaises(ValueError):self.compare(scoped,swap(scoped))

class DeliveryIntegrity(unittest.TestCase):
    def test_noop_sort_preserves_comments_and_crlf(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'m.cif'
            raw=b'# sample\r\ndata_x\r\nloop_\r\n_atom_site_label\r\n_atom_site_type_symbol\r\nC1 C\r\n# between rows\r\nH1 H\r\n'
            path.write_bytes(raw)
            sort_cif(path)
            self.assertEqual(path.read_bytes(),raw)

    def test_only_audited_derivation_can_rerun(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            cache,old,new=[root/x for x in ('cache','old','new')]
            for p in (cache,old,new):p.mkdir()
            for p in (old,new):
                (p/'m.fcf').write_bytes(b'fcf')
                (p/'m.cif').write_bytes(b'input')
            initial={e:sha(old/('m.'+e)) for e in ('cif','fcf')}
            (cache/'local_validation.json').write_text(json.dumps({'input_sha256':initial}))
            (new/'m.cif').write_bytes(b'# credit\ninput')
            final=dict(initial,cif=sha(new/'m.cif'))
            def fresh(_,__,destination,*args):
                destination.mkdir()
                return {'input_sha256':final}
            with patch('validation_route.reuse_local') as reuse,patch('validation_route.validate_local',side_effect=fresh) as run:
                validate_delivery_cache(cache,old,new,root/'checked','m','platon',20,initial,final['cif'])
                self.assertEqual(reuse.call_args.args[1],old)
                self.assertEqual(run.call_args.args[1],new)
            for target in ('cif','fcf'):
                keep=(new/('m.'+target)).read_bytes()
                (new/('m.'+target)).write_bytes(b'changed after final preparation')
                with self.subTest(target=target),self.assertRaisesRegex(ValueError,'authenticated'):
                    validate_delivery_cache(cache,old,new,root/'no','m','platon',20,initial,final['cif'])
                (new/('m.'+target)).write_bytes(keep)
            (cache/'local_validation.json').write_text(json.dumps({'input_sha256':dict(initial,cif='unrelated')}))
            with self.assertRaisesRegex(ValueError,'hash differs'):
                validate_delivery_cache(cache,old,new,root/'no','m','platon',20,initial,final['cif'])
