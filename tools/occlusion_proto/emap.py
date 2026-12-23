import numpy as np,sys
d,ref,n,out=sys.argv[1:5]; g=[x for x in ('geo','geo2') if __import__('os').path.exists(f'{d}/{x}.meta')][0]
W,H=np.fromfile(f'{d}/{g}.meta',dtype=np.int32,count=2); z=np.fromfile(f'{d}/{g}.depth',dtype=np.float32).reshape(H,W); m=z<1
def v(n):
    a=np.fromfile(f'{d}/{n}.vis',dtype=np.uint8 if __import__('os').path.getsize(f'{d}/{n}.vis')==W*H*2 else np.float32).reshape(H,W,-1).astype(np.float32); return a[...,:2]/(255 if a.max()>2 else 1)
e=v(n)-v(ref); e[~m]=0
for c,nm in ((0,'AO'),(1,'shadow')):
    s=e[...,c]**2; t=np.sort(s[m])[::-1]; print(nm,'rms %.4f; the worst 1%% of pixels carry %.0f%% of it, the worst 5%% %.0f%%; median |e| %.4f'%(np.sqrt(s[m].mean()),100*t[:len(t)//100].sum()/t.sum(),100*t[:len(t)//20].sum()/t.sum(),np.median(np.abs(e[...,c][m]))))
i=np.unravel_index(np.argsort((e**2).sum(2).ravel())[::-1][:20000],(H,W)); print('worst at x',np.percentile(i[1],[5,50,95]),'y',np.percentile(i[0],[5,50,95]))
im=np.full((H,W,3),255,np.float32); im[m]=128; im[...,0]+=e[...,0]*1500*m; im[...,2]+=e[...,1]*1500*m
im=np.clip(im,0,255).astype(np.uint8)[::-1]; open(out,'wb').write(b'P6 %d %d 255\n'%(W,H)+im.tobytes())
