import numpy as np,sys
from scipy.ndimage import gaussian_filter
d=sys.argv[1]; ref=np.fromfile(d+'/ref.bin',dtype=np.float32); w,h,st=ref[:3].view(np.int32); r=ref[4:].reshape(h,w,4)
import struct
W,H=np.fromfile(d+'/geo.meta',dtype=np.int32,count=2); ok=r[...,3]>0; lit=ok&(r[...,2]>.1)
def hp(a,m):
    f=m.astype(np.float32); return np.where(m,a-gaussian_filter(a*f,3)/np.maximum(gaussian_filter(f,3),1e-3),0)
print('%-14s AO: rms  bias  corr  fine-corr | shadow: rms  bias  corr  fine-corr'%'')
cam=np.fromfile(d+'/geo.cam',dtype=np.float32)
for n in sys.argv[2:]:
    if np.abs(np.fromfile(f'{d}/{n}.cam',dtype=np.float32)-cam).max()>1e-4: print(n,'CAMERA MISMATCH'); continue
    v=np.fromfile(f'{d}/{n}.vis',dtype=np.float32).reshape(H,W,2)[::st,::st]; o=[]
    for k,m in((0,ok),(1,lit)):
        a=v[...,k];b=r[...,k];e=(a-b)[m]; o.append('%.3f %+.3f %.3f %.3f'%(np.sqrt((e**2).mean()),e.mean(),np.corrcoef(a[m],b[m])[0,1],np.corrcoef(hp(a,m)[m],hp(b,m)[m])[0,1]))
    print('%-14s    '%n,o[0],'      |        ',o[1])
