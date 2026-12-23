// Ray traced visibilities over spheres at every STEP-th pixel: ref in out step nrays
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <thread>
#include <atomic>
#include <algorithm>
#include <string>
struct V{float x,y,z;}; static V operator+(V a,V b){return{a.x+b.x,a.y+b.y,a.z+b.z};} static V operator-(V a,V b){return{a.x-b.x,a.y-b.y,a.z-b.z};} static V operator*(V a,float s){return{a.x*s,a.y*s,a.z*s};} static float dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;} static V norm(V a){return a*(1/sqrtf(dot(a,a)));} static V cross(V a,V b){return{a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
static float vdc(unsigned i,unsigned b){float f=1,r=0;while(i){f/=b;r+=f*(i%b);i/=b;}return r;}
int main(int c,char**v){ std::string b=v[1]; int step=atoi(v[3]),nr=atoi(v[4]); FILE*f=fopen((b+".meta").c_str(),"rb"); int h[4]; fread(h,4,4,f); float iv[16],ip[16],L[3],rad; fread(iv,4,16,f);fread(ip,4,16,f);fread(L,4,3,f);fread(&rad,4,1,f); std::vector<float>at(h[2]*4); fread(at.data(),4,at.size(),f); fclose(f);
 int W=h[0],H=h[1]; std::vector<float>D(W*H),N(W*H*2); f=fopen((b+".depth").c_str(),"rb");fread(D.data(),4,D.size(),f);fclose(f); f=fopen((b+".normal").c_str(),"rb");fread(N.data(),4,N.size(),f);fclose(f);
 V lo{1e9f,1e9f,1e9f},hi{-1e9f,-1e9f,-1e9f}; for(int i=0;i<h[2];++i){float*a=&at[i*4]; lo={std::min(lo.x,a[0]-a[3]),std::min(lo.y,a[1]-a[3]),std::min(lo.z,a[2]-a[3])}; hi={std::max(hi.x,a[0]+a[3]),std::max(hi.y,a[1]+a[3]),std::max(hi.z,a[2]+a[3])};}
 float cs=2.5f; int gx=(hi.x-lo.x)/cs+1,gy=(hi.y-lo.y)/cs+1,gz=(hi.z-lo.z)/cs+1; std::vector<std::vector<int>>G(gx*gy*gz);
 for(int i=0;i<h[2];++i){float*a=&at[i*4]; auto cl=[&](float q,int n){return std::max(0,std::min(n-1,(int)(q/cs)));}; for(int z=cl(a[2]-a[3]-lo.z,gz);z<=cl(a[2]+a[3]-lo.z,gz);++z)for(int y=cl(a[1]-a[3]-lo.y,gy);y<=cl(a[1]+a[3]-lo.y,gy);++y)for(int x=cl(a[0]-a[3]-lo.x,gx);x<=cl(a[0]+a[3]-lo.x,gx);++x)G[(z*gy+y)*gx+x].push_back(i);}
 auto hit=[&](V o,V d){ V p=o-lo; int x=p.x/cs,y=p.y/cs,z=p.z/cs; float big=1e30f; int sx=d.x>0?1:-1,sy=d.y>0?1:-1,sz=d.z>0?1:-1; float ix=fabsf(d.x)>1e-9f?1/d.x:big,iy=fabsf(d.y)>1e-9f?1/d.y:big,iz=fabsf(d.z)>1e-9f?1/d.z:big; float tx=fabsf(((x+(d.x>0))*cs-p.x)*ix),ty=fabsf(((y+(d.y>0))*cs-p.y)*iy),tz=fabsf(((z+(d.z>0))*cs-p.z)*iz),dx=fabsf(cs*ix),dy=fabsf(cs*iy),dz=fabsf(cs*iz);
  while(x>=0&&y>=0&&z>=0&&x<gx&&y<gy&&z<gz){ for(int i:G[(z*gy+y)*gx+x]){float*a=&at[i*4]; V q={a[0]-o.x,a[1]-o.y,a[2]-o.z}; float t=dot(q,d); if(t<=0)continue; if(dot(q,q)-t*t<a[3]*a[3]*0.9999f){return true;}} if(tx<ty&&tx<tz){x+=sx;tx+=dx;}else if(ty<tz){y+=sy;ty+=dy;}else{z+=sz;tz+=dz;} } return false; };
 int w=(W+step-1)/step,hh=(H+step-1)/step; std::vector<float>O(w*hh*4,-1.f); std::atomic<int>row{0}; std::vector<std::thread>T;
 for(unsigned t=0;t<std::thread::hardware_concurrency()-2;++t)T.emplace_back([&]{int y;while((y=row++)<hh)for(int x=0;x<w;++x){int X=x*step,Y=y*step; float d=D[Y*W+X]; if(d>=1)continue; float nd[4]={(X+.5f)/W*2-1,(Y+.5f)/H*2-1,d*2-1,1},e[4]; for(int r=0;r<4;++r)e[r]=ip[r]*nd[0]+ip[4+r]*nd[1]+ip[8+r]*nd[2]+ip[12+r]; V q{e[0]/e[3],e[1]/e[3],e[2]/e[3]}; auto m=[&](V a,float s){return V{iv[0]*a.x+iv[4]*a.y+iv[8]*a.z+iv[12]*s,iv[1]*a.x+iv[5]*a.y+iv[9]*a.z+iv[13]*s,iv[2]*a.x+iv[6]*a.y+iv[10]*a.z+iv[14]*s};};
  V P=m(q,1); float ex=N[(Y*W+X)*2]*4-2,ey=N[(Y*W+X)*2+1]*4-2,g=ex*ex+ey*ey,s=sqrtf(std::max(0.f,1-g/4)); V n=norm(m({ex*s,ey*s,1-g/2},0)); V l=norm(m({L[0],L[1],L[2]},0)); P=P+n*0.02f;
  V tt=norm(cross(n,fabsf(n.y)<.9f?V{0,1,0}:V{1,0,0})),bb=cross(n,tt),lt=norm(cross(l,fabsf(l.y)<.9f?V{0,1,0}:V{1,0,0})),lb=cross(l,lt); int a=0,k=0; float rot=vdc(y*w+x+1,2);
  for(int i=0;i<nr;++i){float u=(i+.5f)/nr,ph=6.2831853f*(vdc(i+1,2)+rot); float r=sqrtf(u); V d1=tt*(r*cosf(ph))+bb*(r*sinf(ph))+n*sqrtf(1-u); a+=!hit(P,d1); float th=r*rad; V d2=norm(l*cosf(th)+(lt*cosf(ph)+lb*sinf(ph))*sinf(th)); if(dot(d2,n)>0)k+=!hit(P,d2);}
  float*o=&O[(y*w+x)*4]; o[0]=(float)a/nr;o[1]=(float)k/nr;o[2]=dot(n,l);o[3]=1; }}); for(auto&t:T)t.join();
 f=fopen(v[2],"wb"); int hd[4]={w,hh,step,0}; fwrite(hd,4,4,f); fwrite(O.data(),4,O.size(),f); fclose(f); }
