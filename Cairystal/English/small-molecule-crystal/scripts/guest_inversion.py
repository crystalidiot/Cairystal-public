"""Find all-carbon half chains whose middle bond crosses an inversion centre."""
import itertools
import math
import numpy as np
import gemmi
from guest_paths import atom_row, carbon_names, edited_text, image_near


def find(m):
    inv=[op for op in m.ops if np.array_equal(np.asarray(op.rot),-np.eye(3)*op.DEN)]
    if not inv:return []
    eligible={k for k in m.heavy if m.atoms[k]['element'].upper()=='C' and m.atoms[k]['part']==0
              and m.atoms[k]['residue']=='0' and m.atoms[k]['encoded_sof']==11
              and m.atoms[k]['cartesian_tensor'] is not None and len(m.h[k]) in (2,3)
              and all(h['afix'] in (23,33,137) for h in m.h[k])}
    sites=[];seen=set()
    for mid in sorted(k for k in eligible if len(m.h[k])==2):
        for op in inv:
            mate=image_near(m.cell,m.at[mid],op.apply_to_xyz(m.at[mid]))
            crossing=m.length(mate,m.at[mid])
            if not 1.12<crossing<1.75:continue
            translation=mate+m.at[mid]
            chain=[mid];xyz=[m.at[mid]]
            while len(chain)<=5:
                near=[(k,image_near(m.cell,xyz[-1],m.at[k])) for k in eligible-set(chain)]
                opts=[(k,p) for k,p in near if 1.13<m.length(p,xyz[-1])<1.78]
                if len(opts)!=1:break
                k,p=opts[0];chain.append(k);xyz.append(p)
                if len(m.h[k])==3:break
            if not 2<=len(chain)<=5 or len(m.h[chain[-1]])!=3 or tuple(chain) in seen:continue
            # Check every symmetry mate for further covalent neighbours. This excludes
            # substituents of a host, a ring, a metal contact and a crossing into another guest.
            full=np.array(xyz[::-1]+[translation-v for v in xyz])
            isolated=True
            for i,(k,x) in enumerate(zip(chain,xyz)):
                neighbours=[]
                for other in m.heavy:
                    limit=gemmi.Element(m.atoms[other]['element']).covalent_r+.76+.20
                    for sym in m.ops:
                        y=image_near(m.cell,x,sym.apply_to_xyz(m.at[other]))
                        if .65<m.length(y,x)<limit and not any(m.length(y,z)<.03 for z in neighbours):neighbours.append(y)
                if len(neighbours)!=4-len(m.h[k]):
                    isolated=False;break
            if not isolated:continue
            bonds=np.linalg.norm(np.diff(full,axis=0)@m.cart.T,axis=1)
            eig=np.array([np.linalg.eigvalsh(m.atoms[k]['cartesian_tensor']) for k in chain])
            if min(eig[:,0])<=0 or max(eig[:,2]-eig[:,0])<.065 or min(bonds)>=1.45 and max(bonds)<=1.60:continue
            seen.add(tuple(chain))
            sites.append(dict(kind='inversion',key=('inversion',*chain),names=chain,xyz=xyz,translation=translation,
              evidence=dict(route='inversion_centred_alkane',independent_labels=chain,full_carbons=len(full),
                inversion=op.triplet(),translation=translation.tolist(),baseline_lengths_A=bonds.tolist(),
                h_counts=[len(m.h[k]) for k in chain],max_ADP_spread_A2=float(max(eig[:,2]-eig[:,0])))))
    return sites


def geometry_score(cart):
    lengths=np.linalg.norm(np.diff(cart,axis=0),axis=1)
    spans=np.linalg.norm(cart[2:]-cart[:-2],axis=1)
    return float(np.sum(((lengths-1.52)/.07)**2)+np.sum(((spans-2.52)/.16)**2))


def plans(m,s):
    keys=s['names'];n=len(keys);center=m.cart @ (s['translation']/2)
    half=np.array([m.cart@p-center for p in reversed(s['xyz'])])
    axes=[]
    for k in reversed(keys):
        ev,vec=np.linalg.eigh(m.atoms[k]['cartesian_tensor'])
        axes.append(vec[:,-1]*math.sqrt(max(.01,ev[-1]-ev[0])))
    axes=np.array(axes);inv=np.linalg.inv(m.cart)
    idx=m.parsed['sfac'].index(next(x for x in m.parsed['sfac'] if x.upper()=='C'))+1
    names=carbon_names(m,2*n)
    used={abs(a['part']) for a in m.atoms.values() if a['part'] is not None}
    ids=[x for x in range(1,100) if x not in used][:2]
    if len(ids)!=2:return
    fv=[r for r in m.rows if r[0].upper()=='FVAR']
    if len(fv)!=1 or len(fv[0])>9:return
    def frac(coords):return [(inv@(p+center)).tolist() for p in coords]
    def both(x):return np.concatenate([x,-x[::-1]])
    def controls(labs,eq=None):
        text=list(labs)
        if eq:text += [labs[-1]+eq,labs[-2]+eq]
        d=[['DFIX','1.52','.025',a,b] for a,b in zip(text,text[1:])]
        if eq:d=d[:-1]  # the last length is a repeat of its symmetry mate
        a=[['DANG','2.52','.05',x,y] for x,y in zip(text,text[2:])]
        if eq:a=a[:-1]
        h=[['HFIX','137',labs[0]],['HFIX','23',*labs[1:]]] if eq else [
           ['HFIX','137',labs[0],labs[-1]],['HFIX','23',*labs[1:-1]]]
        return d+a,h
    signs=list(itertools.product((-1,1),repeat=n))
    shifts=[axes*np.asarray(u)[:,None]*scale for u in signs for scale in (.70,1.10)]
    # Compare two physically different hypotheses. The first has two internally
    # centrosymmetric conformers with complementary populations. In the second,
    # one complete general-position molecule and its inversion image each have 1/2.
    options=[(geometry_score(both(half+d))+geometry_score(both(half-d)),d) for d in shifts]
    disp=min(options,key=lambda x:x[0])[1]
    existing={r[1].upper() for r in m.rows if r[0].upper()=='EQIV'}
    eq=next(('$'+str(i) for i in range(1,100) if '$'+str(i) not in existing),None)
    if eq is None:return
    expr=','.join('-'+axis+(f'{q:+d}' if q else '') if abs(v-round(v))<1e-6
                  else f'-{axis}{v:+.6f}' for axis,v in zip('xyz',s['translation']) for q in [round(v)])
    cards=[['EQIV',eq,expr]];added=[];atoms=[];branches=[]
    for j,coords in enumerate((half+disp,half-disp)):
        labs=names[j*n:(j+1)*n];loc,other=controls(labs,'_'+eq);added.extend(loc)
        cards+=loc+other+[['SIMU','.04','.08','1.8',*labs]]
        atoms.append(['PART',str(ids[j])])
        for lab,x in zip(labs,frac(coords)):atoms.append(atom_row(lab,idx,x,(1 if j==0 else -1)*(10*len(fv[0])+1),.08))
        branches.append(dict(names=labs,inversion_translation=s['translation'].tolist()))
    atoms.append(['PART','0'])
    yield dict(name='two_centred_conformers',rows=edited_text(m,remove=keys,insert=atoms,controls=cards,extra_fvar=.6),
               branches=branches,release=added,evidence=s['evidence'])
    if s.get('grid') is not None:
        from guest_fourier import inversion_halves
        poses=inversion_halves(m,s,s['grid'])
        if len(poses)==2:
            moved=[];common=[]
            for j,points in enumerate(poses):
                group=names[j*n:(j+1)*n]
                moved.append(['PART',str(ids[j])])
                for k,x in zip(group,frac(points)):
                    moved.append(atom_row(k,idx,x,(1 if j==0 else -1)*(10*len(fv[0])+1),.08))
            moved.append(['PART','0'])
            # Corresponding Uiso values can be constrained across alternatives in
            # a low-occupancy, strongly correlated region. This is a separate trial.
            for a,b in zip(names[:n],names[n:]):common.append(['EADP',a,b])
            yield dict(name='omit_map_centred_pair',rows=edited_text(m,remove=keys,insert=moved,
                 controls=cards+common,extra_fvar=.62),branches=branches,release=added,
                 evidence=dict(**s['evidence'],coordinates_from='current guest-omit Fourier',
                               matched_Uiso=True))
    def whole(d):return np.concatenate([half+d,(-half+d)[::-1]])
    d=min(shifts,key=lambda u:geometry_score(whole(u)))
    loc,other=controls(names)
    atoms=[['PART',str(-ids[0])],*[atom_row(lab,idx,x,10.5,.08) for lab,x in zip(names,frac(whole(d)))],['PART','0']]
    yield dict(name='inversion_related_orientations',rows=edited_text(m,remove=keys,insert=atoms,
              controls=loc+other+[['SIMU','.04','.08','1.8',*names]]),branches=[dict(names=names)],
              release=loc,evidence=s['evidence'])
    if s.get('grid') is not None:
        from guest_fourier import asymmetric_paths
        for i,path in enumerate(asymmetric_paths(m,s,s['grid']),1):
            atoms=[['PART',str(-ids[0])],*[atom_row(k,idx,inv@p,10.5,.08) for k,p in zip(names,path)],['PART','0']]
            yield dict(name='whole_guest_map_'+str(i),rows=edited_text(m,remove=keys,insert=atoms,controls=loc+other),
                 branches=[dict(names=names)],release=loc,evidence=dict(**s['evidence'],
                    coordinates_from='entire path independently traced in the observed guest-omit Fourier'))
