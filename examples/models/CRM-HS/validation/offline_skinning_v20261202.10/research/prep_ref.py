from setup import *
from wing_round import compile_cap,evaluate
from review_c0 import eval_data
from review_pylon_caps import shell
if not (work/'wing_cap').exists():compile_cap(work,'g++')
reference_samples(faces,bounds,Path('/tmp/p27work'),seed=20261203,density=160,filename='new_reference.npz',keys=('pylon',)); print('fresh',len(np.load('/tmp/p27work/new_reference.npz')['pylon_points']),flush=True)
w=np.linspace(0,4,521);d=load(run/'data/wing.json');n=len(d['sections'])+1;g=evaluate(d,np.linspace(0,n,n*40+1),w,exe,work/'wing_cap');np.save('/tmp/p27work/wing_dense.npy',g);print('wing dense',g.shape,flush=True)
d=load(run/'data/nacelle.json');g=eval_data(d,np.linspace(0,len(d['sections'])-1,(len(d['sections'])-1)*40+1),w);np.save('/tmp/p27work/nacelle_dense.npy',g);print('nacelle dense',g.shape,flush=True)
