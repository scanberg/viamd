import numpy as np,sys
from scipy.ndimage import gaussian_filter
d,refn=sys.argv[1:3]; W,H=np.fromfile(d+'/geo.meta',dtype=np.int32,count=2); z=np.fromfile(d+'/geo.depth',dtype=np.float32).reshape(H,W)<1
L=lambda n:np.fromfile(f'{d}/{n}.vis',dtype=np.float32).reshape(H,W,2)
n2=np.fromfile(d+"/geo.normal",dtype=np.float32).reshape(H,W,2)*4-2; q=(n2**2).sum(-1); s_=np.sqrt(np.maximum(1-q/4,0)); ld=np.frombuffer(open(d+"/geo.meta","rb").read(),np.float32,3,144); lit=z&((n2[...,0]*s_*ld[0]+n2[...,1]*s_*ld[1]+(1-q/2)*ld[2])>.1)
r=L(refn); cam=np.fromfile(d+'/geo.cam',dtype=np.float32)
hp=lambda a:np.where(z,a-gaussian_filter(a*z,3)/np.maximum(gaussian_filter(z.astype(np.float32),3),1e-3),0)
for n in sys.argv[3:]:
    if np.abs(np.fromfile(f'{d}/{n}.cam',dtype=np.float32)-cam).max()>1e-4: print(n,'CAMERA MISMATCH'); continue
    v=L(n); print('%-9s'%n,'  |  '.join('%s rms %.3f bias %+.3f fine-corr %.3f'%(('AO','shadow')[k],np.sqrt(((v-r)[...,k][(z,lit)[k]]**2).mean()),(v-r)[...,k][(z,lit)[k]].mean(),np.corrcoef(hp(v[...,k])[(z,lit)[k]],hp(r[...,k])[(z,lit)[k]])[0,1]) for k in(0,1)))
