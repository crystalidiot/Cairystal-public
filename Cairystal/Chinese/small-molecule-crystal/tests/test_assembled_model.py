import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import gemmi
from assembled_model import assembled_ins, image_code, layout, nearest, require_saved, rotate_adp


def pair(path,atoms,bonds,ops=('x,y,z',),cell=(10,10,10,90,90,90)):
    res=['CELL .71073 '+' '.join(map(str,cell)),'LATT -1','SFAC C H O','UNIT 1 1 1','FVAR 1']
    cif=['data_test','loop_','_space_group_symop_id','_space_group_symop_operation_xyz',
         *[f"{i} '{v}'" for i,v in enumerate(ops,1)],'loop_','_atom_site_label','_atom_site_fract_x','_atom_site_fract_y','_atom_site_fract_z']
    for a in atoms:
        res.append(a)
        parts=a.split()
        if len(parts)>=7:cif.append(' '.join([parts[0],*parts[2:5]]))
    if bonds:
        cif.extend(['loop_','_geom_bond_atom_site_label_1','_geom_bond_atom_site_label_2','_geom_bond_distance','_geom_bond_site_symmetry_2',*bonds])
    (path/'model.res').write_text('\n'.join([*res,'HKLF 4','END'])+'\n')
    (path/'model.cif').write_text('\n'.join(cif)+'\n')
    return path/'model.cif',path/'model.res'

class SavedAssembly(unittest.TestCase):
    def test_crossing_cell_face_moves_riding_h_and_retains_part(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)
            atoms=['C1 1 .92 .1 .1 11 .03','PART 1','C2 1 .07 .1 .1 21 .03','AFIX 43','H2 2 .12 .17 .1 21 -1.2','AFIX 0','PART 0']
            cif,res=pair(p,atoms,['C1 C2 1.5 1_655'])
            planned=layout(cif,res)
            self.assertEqual(planned[-1]['moved_sites'],2)
            self.assertEqual(planned[3]['C2'].triplet(),planned[3]['H2'].triplet())
            self.assertIn('1.07000000',assembled_ins(*planned[:4]))
            with self.assertRaisesRegex(ValueError,'requires assembly'):require_saved(p,'model')
            pair(p,[r.replace('.07 .1','1.07 .1').replace('.12 .17','1.12 .17') for r in atoms],['C1 C2 1.5 .'])
            self.assertEqual(require_saved(p,'model')['status'],'assembled')

    def test_separate_ions_pack_without_creating_bonds(self):
        with TemporaryDirectory() as tmp:
            args=pair(Path(tmp),['C1 1 .1 .1 .1 11 .03','O1 3 2.6 .1 .1 11 .03'],[])
            proof=layout(*args)[-1]
            self.assertEqual((proof['components'],proof['moved_sites']),(2,1))

    def test_periodic_and_special_site_closures_do_not_duplicate_atoms(self):
        for cell,ops,code,length in [((1.5,8,9,90,90,90),['x,y,z'],'1_655','1.5'),
                                      ((10,10,10,90,90,90),['x,y,z','-x,-y,-z'],'2','1.50')]:
            with self.subTest(code=code),TemporaryDirectory() as tmp:
                args=pair(Path(tmp),['C1 1 .075 0 0 11 .03'],['C1 C1 '+length+' '+code],ops,cell)
                proof=layout(*args)[-1]
                self.assertEqual((proof['moved_sites'],proof['independent_sites'],proof['symmetry_continuation_bonds']),(0,1,1))

    def test_wrong_saved_image_and_bad_symmetry_are_rejected(self):
        with TemporaryDirectory() as tmp:
            cif,res=pair(Path(tmp),['C1 1 .1 .1 .1 11 .03','C2 1 .25 .1 .1 11 .03'],['C1 C2 1.5 .'])
            old=cif.read_text()
            cif.write_text(old.replace('C2 .25','C2 1.25'))
            with self.assertRaisesRegex(ValueError,'representatives differ'):layout(cif,res)
            cif.write_text(old.replace('1.5 .','1.5 9_555'))
            with self.assertRaisesRegex(ValueError,'symmetry code'):layout(cif,res)

    def test_relative_eqiv_is_composed_without_wrapping(self):
        self.assertEqual(image_code('7_465',{'7':gemmi.Op('x+1/2,-y,z')}).triplet(),'x-1/2,-y+1,z')

    def test_oblique_cell_nearest_image_is_metric(self):
        cell=gemmi.UnitCell(10,10,9,90,90,25)
        op,d=nearest(cell,[gemmi.Op()],(.49,.49,0),(0,0,0))
        self.assertLess(d,2.3)
        self.assertNotEqual(op.triplet(),'x,y,z')

    def test_nonorthogonal_tensor_preserves_debye_waller_exponent(self):
        cell=gemmi.UnitCell(7,7,11,90,90,120)
        op=gemmi.Op('-y,x-y,z')
        u=[.024,.047,.036,.004,.005,.003]
        new=rotate_adp(u,op,cell)
        def quadratic(vals,h):
            a,b,c=[n*r for n,r in zip(h,cell.reciprocal().parameters[:3])]
            return sum(x*y for x,y in zip(vals,[a*a,b*b,c*c,2*b*c,2*a*c,2*a*b]))
        for h in ((1,0,0),(0,1,0),(2,-1,3)):
            self.assertAlmostEqual(quadratic(new,h),quadratic(u,op.apply_to_hkl(h)),places=12)
