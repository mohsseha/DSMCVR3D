import java.util.*;
public class Nb { // 96 neighbour tests per search: through scattered particle numbers, or side by side. Plain scalar code in both.
  static double ptr(double[] x,double[] y,double[] z,double[] w,int[] l,int lo,int i,double e2){double a=x[i],b=y[i],c=z[i],s=0;int n=0;for(int j=lo;j<lo+96;j++){int p=l[j];double u=x[p]-a,v=y[p]-b,q=z[p]-c;if(u*u+v*v+q*q<e2){s+=w[p];n++;}}return s/n;}
  static double dat(double[] x,double[] y,double[] z,double[] w,int lo,int i,double e2){double a=x[i],b=y[i],c=z[i],s=0;int n=0;for(int p=lo;p<lo+96;p++){double u=x[p]-a,v=y[p]-b,q=z[p]-c;if(u*u+v*v+q*q<e2){s+=w[p];n++;}}return s/n;}
  public static void main(String[] a){int N=Integer.parseInt(a[0]);Random g=new Random(2);double[] x=new double[N],y=new double[N],z=new double[N],w=new double[N];for(int i=0;i<N;i++){x[i]=g.nextGaussian();y[i]=g.nextGaussian();z[i]=g.nextGaussian();w[i]=1;}
    int L=N/96;int[] l=new int[L*96];for(int j=0;j<l.length;j++)l[j]=g.nextInt(N);
    for(int k=0;k<2;k++){double best=1e9,sink=0;for(int r=0;r<60;r++){long t=System.nanoTime();for(int q=0;q<L;q++){int lo=((int)((q*7919L)%L))*96;sink+=k==0?ptr(x,y,z,w,l,lo,l[lo],0.5):dat(x,y,z,w,lo,lo,0.5);}best=Math.min(best,(System.nanoTime()-t)/(double)L);}System.out.printf("%d particles %s: %.0f ns per search of 96 tests%s%n",N,k==0?"pointers":"side by side",best,sink==.1?"!":"");}}}
