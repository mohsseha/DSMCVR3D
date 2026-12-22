import java.util.*;
public class Ptr {
  static double[] y,x,z,cx,cy,cz,w,Y,X,V,Z,W; static int K,N; static int[][] list; static int[] cnt;
  static double sink;
  // old way: arrays stay put, each cell gets a list of particle numbers
  static void movePointers(double dt){ Arrays.fill(cnt,0); int n=K*N; for(int i=0;i<n;i++){double h=y[i]+cy[i]*dt; if(h<0)h+=K; else if(h>=K)h-=K; y[i]=h; int c=(int)h; list[c][cnt[c]++]=i;} }
  static double usePointers(){ double a=0,b=0,c=0,d=0; for(int k=0;k<K;k++){int[] l=list[k];int m=cnt[k]; for(int j=0;j<m;j++){int i=l[j]; double q=w[i];a+=q*cx[i];b+=q*cy[i];c+=q*cz[i];d+=q;}} return a+b+c+d; }
  // new way: five doubles copied into the stretch of the new cell
  static int[] e; static int cap;
  static void moveData(double dt){ for(int k=0;k<K;k++)e[k]=k*cap; for(int k=0;k<K;k++){int lo=k*cap,hi=lo+cnt[k]; for(int i=lo;i<hi;i++){double v=cy[i],h=y[i]+v*dt; if(h<0)h+=K; else if(h>=K)h-=K; int p=e[(int)h]++; Y[p]=h;X[p]=cx[i];V[p]=v;Z[p]=cz[i];W[p]=w[i];}}
    for(int k=0;k<K;k++)cnt[k]=e[k]-k*cap; double[] t; t=y;y=Y;Y=t;t=cx;cx=X;X=t;t=cy;cy=V;V=t;t=cz;cz=Z;Z=t;t=w;w=W;W=t; }
  static double useData(){ double a=0,b=0,c=0,d=0; for(int k=0;k<K;k++){int lo=k*cap,hi=lo+cnt[k]; for(int i=lo;i<hi;i++){double q=w[i];a+=q*cx[i];b+=q*cy[i];c+=q*cz[i];d+=q;}} return a+b+c+d; }
  // random pairs inside a cell: relative speed
  static long s=12345; static int r(int m){s^=s<<13;s^=s>>>7;s^=s<<17;return (int)(((s>>>33)*(long)m)>>>31);}
  static double pairs(boolean ptr,int per){double t=0;for(int k=0;k<K;k++){int m=cnt[k],lo=k*cap;int[] l=ptr?list[k]:null;for(int j=0;j<per;j++){int a=r(m),b=r(m);if(ptr){a=l[a];b=l[b];}else{a+=lo;b+=lo;}double u=cx[a]-cx[b],v=cy[a]-cy[b],q=cz[a]-cz[b];t+=(u*u+v*v+q*q)*w[a]*w[b];}}return t;}
  public static void main(String[] a){ K=Integer.parseInt(a[0]);N=Integer.parseInt(a[1]);boolean ptr=a[2].equals("ptr"); Random g=new Random(1); int n=K*N; cap=(int)(N+8*Math.sqrt(N)+8); int len=K*cap;
    y=new double[len];cx=new double[len];cy=new double[len];cz=new double[len];w=new double[len]; cnt=new int[K]; e=new int[K]; list=new int[K][cap];
    if(!ptr){Y=new double[len];X=new double[len];V=new double[len];Z=new double[len];W=new double[len];}
    for(int k=0;k<K;k++)for(int j=0;j<N;j++){int i=ptr?k*N+j:k*cap+j;y[i]=k+g.nextDouble();cx[i]=g.nextGaussian();cy[i]=g.nextGaussian();cz[i]=g.nextGaussian();w[i]=1;}
    Arrays.fill(cnt,N); double dt=0.63; int rep=Math.max(20,(int)(3e8/n/4)); List<double[]> res=new ArrayList<>();
    for(int s=0;s<rep;s++){ long t0=System.nanoTime(); if(ptr)movePointers(dt);else moveData(dt); long t1=System.nanoTime(); sink+=ptr?usePointers():useData(); long t2=System.nanoTime(); int per=N/2+1; sink+=pairs(ptr,per); long t3=System.nanoTime(); if(s>rep/2)res.add(new double[]{(t1-t0)/(double)n,(t2-t1)/(double)n,(t3-t2)/(double)(per*K)}); }
    double[] m=new double[3]; for(int q=0;q<3;q++){final int Q=q;double[] v=res.stream().mapToDouble(x->x[Q]).sorted().toArray();m[q]=v[v.length/2];}
    System.out.printf("%d cells x %d  %-4s  move %.2f ns/particle   one pass over all cells %.2f ns/particle   random pair %.1f ns   (%b)%n",K,N,a[2],m[0],m[1],m[2],sink==0.1); }
}
