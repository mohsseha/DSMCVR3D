import java.lang.management.*;
import java.util.*;
import java.util.function.*;
import jdk.incubator.vector.*;

/** Small single-thread microbenchmarks behind the cost floor in PROFILE.md.
 *  Every line: name, best and median thread-CPU ns per item over REPS timed repeats.
 *  Run: java --add-modules jdk.incubator.vector -cp <classes> Micro [name filter] */
public class Micro {
	static final VectorSpecies<Double> D=DoubleVector.SPECIES_128; static final VectorSpecies<Float> F=FloatVector.SPECIES_128;
	static final VectorSpecies<Long> L=LongVector.SPECIES_128; static final VectorSpecies<Integer> I=IntVector.SPECIES_128;
	static final int N=3000,REPS=15; static double sink; static String filter="";
	static final ThreadMXBean MX=ManagementFactory.getThreadMXBean();

	/** body does `items` items per call and returns a value that depends on all of them */
	static void bench(String name,double items,DoubleSupplier body){
		if(!name.contains(filter))return;
		long t=System.nanoTime();int calls=0;
		while(System.nanoTime()-t<600_000_000L){sink+=body.getAsDouble();calls++;}   // warm-up
		int per=Math.max(1,calls/12);
		double[] r=new double[REPS];
		for(int k=0;k<REPS;k++){long a=MX.getCurrentThreadCpuTime();for(int i=0;i<per;i++)sink+=body.getAsDouble();r[k]=(MX.getCurrentThreadCpuTime()-a)/(per*items);}
		Arrays.sort(r);
		System.out.printf("%-46s best %8.3f  median %8.3f ns/item%n",name,r[0],r[REPS/2]);
	}

	// ---- random numbers
	static long s0=0x9E3779B97F4A7C15L,s1=0xD1B54A32D192ED03L;                       // xoroshiro128+ state
	static long next(){final long a=s0;long b=s1;final long r=a+b;b^=a;s0=Long.rotateLeft(a,24)^b^(b<<16);s1=Long.rotateLeft(b,37);return r;}
	static double u(){return (next()>>>11)*0x1.0p-53;}
	static final class Rng{long a=0x9E3779B97F4A7C15L,b=0xD1B54A32D192ED03L;long next(){final long x=a;long y=b;final long r=x+y;y^=x;a=Long.rotateLeft(x,24)^y^(y<<16);b=Long.rotateLeft(y,37);return r;}double u(){return (next()>>>11)*0x1.0p-53;}}

	// ---- data: velocities in units of the most probable speed
	static double[] cx=new double[N],cy=new double[N],cz=new double[N],w=new double[N],y=new double[N],q=new double[N];
	static float[] fx=new float[N],fy=new float[N],fz=new float[N],fw=new float[N],fyy=new float[N],fq=new float[N];
	static void init(){Random r=new Random(1);for(int i=0;i<N;i++){cx[i]=r.nextGaussian()*Math.sqrt(.5);cy[i]=r.nextGaussian()*Math.sqrt(.5);cz[i]=r.nextGaussian()*Math.sqrt(.5);w[i]=1+.1*r.nextGaussian();y[i]=r.nextDouble();
		fx[i]=(float)cx[i];fy[i]=(float)cy[i];fz[i]=(float)cz[i];fw[i]=(float)w[i];fyy[i]=(float)y[i];}}

	// ---- old formulas
	static double sq(double x){return x*x;}
	static double nfmb(double cx,double cy,double cz,double ux,double uy,double uz,double n0,double mass,double T0){
		return (1.2376694183279517e33*Math.pow(mass,1.5)*n0)/(Math.exp((3.6214818480827467e22*mass*(sq(cx-ux)+sq(cy-uy)+sq(cz-uz)))/T0)*Math.pow(T0,1.5));}
	static double nfmbNoPow(double cx,double cy,double cz,double ux,double uy,double uz,double pre,double mass,double T0){
		return pre/Math.exp((3.6214818480827467e22*mass*(sq(cx-ux)+sq(cy-uy)+sq(cz-uz)))/T0);}
	static double cheapErf(double z){final double a=0.1400122886866665f,z2=z*z,az2=a*z2;double ans=1.0-Math.exp(-z2*((1.273239544735162+az2)/(1+az2)));return z>=0?Math.sqrt(ans):-Math.sqrt(ans);}
	static int cellIndex(double x){return (int)(7*(0.5*(1+cheapErf(x/280/Math.sqrt(2)))));}

	// ---- exp(x) as 2^n * polynomial; double: Taylor to degree 12, float: degree 6
	static final double LN2H=0.693147180369123816490,LN2L=1.90821492927058770002e-10,LOG2E=1.4426950408889634,MAGIC=6755399441055744.0;
	static final double[] C=new double[13];static{double f=1;for(int i=0;i<13;i++){C[i]=1/f;f*=i+1;}}
	static final double C2=C[2],C3=C[3],C4=C[4],C5=C[5],C6=C[6],C7=C[7],C8=C[8],C9=C[9],C10=C[10],C11=C[11],C12=C[12];
	static double expS(double x){double t=x*LOG2E+MAGIC,n=t-MAGIC;long e=Double.doubleToRawLongBits(t);double r=Math.fma(-n,LN2L,Math.fma(-n,LN2H,x));
		double p=Math.fma(C12,r,C11);p=Math.fma(p,r,C10);p=Math.fma(p,r,C9);p=Math.fma(p,r,C8);p=Math.fma(p,r,C7);p=Math.fma(p,r,C6);p=Math.fma(p,r,C5);p=Math.fma(p,r,C4);p=Math.fma(p,r,C3);p=Math.fma(p,r,C2);p=Math.fma(p,r,1);p=Math.fma(p,r,1);
		return Double.longBitsToDouble(Double.doubleToRawLongBits(p)+(e<<52));}
	static DoubleVector expV(DoubleVector x){DoubleVector t=x.mul(LOG2E).add(MAGIC),n=t.sub(MAGIC);DoubleVector r=n.fma(DoubleVector.broadcast(D,-LN2H),x);r=n.fma(DoubleVector.broadcast(D,-LN2L),r);
		DoubleVector p=r.fma(DoubleVector.broadcast(D,C12),DoubleVector.broadcast(D,C11));p=p.fma(r,DoubleVector.broadcast(D,C10));p=p.fma(r,DoubleVector.broadcast(D,C9));p=p.fma(r,DoubleVector.broadcast(D,C8));p=p.fma(r,DoubleVector.broadcast(D,C7));p=p.fma(r,DoubleVector.broadcast(D,C6));p=p.fma(r,DoubleVector.broadcast(D,C5));p=p.fma(r,DoubleVector.broadcast(D,C4));p=p.fma(r,DoubleVector.broadcast(D,C3));p=p.fma(r,DoubleVector.broadcast(D,C2));p=p.fma(r,DoubleVector.broadcast(D,1));p=p.fma(r,DoubleVector.broadcast(D,1));
		return p.reinterpretAsLongs().add(t.reinterpretAsLongs().lanewise(VectorOperators.LSHL,52)).reinterpretAsDoubles();}
	static FloatVector expVF(FloatVector x){final float M=12582912f;FloatVector t=x.mul(1.4426950408889634f).add(M),n=t.sub(M);FloatVector r=n.fma(FloatVector.broadcast(F,-0.693359375f),x);r=n.fma(FloatVector.broadcast(F,2.12194440e-4f),r);
		FloatVector p=r.fma(FloatVector.broadcast(F,1f/720),FloatVector.broadcast(F,1f/120));p=p.fma(r,FloatVector.broadcast(F,1f/24));p=p.fma(r,FloatVector.broadcast(F,1f/6));p=p.fma(r,FloatVector.broadcast(F,.5f));p=p.fma(r,FloatVector.broadcast(F,1f));p=p.fma(r,FloatVector.broadcast(F,1f));
		return p.reinterpretAsInts().add(t.reinterpretAsInts().lanewise(VectorOperators.LSHL,23)).reinterpretAsFloats();}

	/** uniform grid over |c|<2.4 (outer cells take the rest); rows along z are contiguous, so a search reads a few runs of memory */
	static final class GridNN{final int n,g;final double eps,h;final double[] x,y,z,w,X,Y,Z,W;final int[] st,k;long tests,rows,calls;double found;
		GridNN(int n,int g,double eps){this.n=n;this.g=g;this.eps=eps;h=g/4.8;x=new double[n];y=new double[n];z=new double[n];w=new double[n];X=new double[n+2];Y=new double[n+2];Z=new double[n+2];W=new double[n+2];st=new int[g*g*g+2];k=new int[n];
			Random r=new Random(9);for(int i=0;i<n;i++){x[i]=r.nextGaussian()*Math.sqrt(.5);y[i]=r.nextGaussian()*Math.sqrt(.5);z[i]=r.nextGaussian()*Math.sqrt(.5);w[i]=1+.1*r.nextGaussian();}build();}
		int b(double c){int i=(int)((c+2.4)*h);return i<0?0:i>=g?g-1:i;}
		double build(){Arrays.fill(st,0);for(int i=0;i<n;i++){int q=(b(x[i])*g+b(y[i]))*g+b(z[i]);k[i]=q;st[q+2]++;}for(int q=1;q<st.length;q++)st[q]+=st[q-1];
			for(int i=0;i<n;i++){int p=st[k[i]+1]++;X[p]=x[i];Y[p]=y[i];Z[p]=z[i];W[p]=w[i];}return X[3];}
		double search(int j){final double a=x[j],bb=y[j],c=z[j],e2=eps*eps;final int k0=b(c-eps),k1=b(c+eps),i1=b(a+eps),j1=b(bb+eps);
			DoubleVector A=DoubleVector.broadcast(D,a),B=DoubleVector.broadcast(D,bb),Cc=DoubleVector.broadcast(D,c),s=DoubleVector.zero(D),m1=s,o=DoubleVector.broadcast(D,1);double ts=0,tn=0;int t=0,rr=0;
			for(int i=b(a-eps);i<=i1;i++)for(int jj=b(bb-eps);jj<=j1;jj++){int row=(i*g+jj)*g,q=st[row+k0],e=st[row+k1+1];t+=e-q;rr++;
				for(;q<e-1;q+=2){DoubleVector dx=DoubleVector.fromArray(D,X,q).sub(A),dy=DoubleVector.fromArray(D,Y,q).sub(B),dz=DoubleVector.fromArray(D,Z,q).sub(Cc);VectorMask<Double> m=dx.fma(dx,dy.fma(dy,dz.mul(dz))).compare(VectorOperators.LT,e2);s=s.add(DoubleVector.fromArray(D,W,q),m);m1=m1.add(o,m);}
				if(q<e){double dx=X[q]-a,dy=Y[q]-bb,dz=Z[q]-c;if(dx*dx+dy*dy+dz*dz<e2){ts+=W[q];tn++;}}}
			tn+=m1.reduceLanes(VectorOperators.ADD);tests+=t;rows+=rr;calls++;found+=tn;return (ts+s.reduceLanes(VectorOperators.ADD))/tn;}
	}

	/** throw-away plain DSMC step (double, scalar except the moments), only to test that the separate costs add up; not a validated solver */
	static final class Plain{final int M,K,NC;final double dt,Ly,im,cf;double[] y,x,v,z,y2,x2,v2,z2;final int[] st;final int[] key;final double[] carry,mom;final Rng r=new Rng();double g2;boolean has;long coll,cand;
		Plain(int cells,int nc,double kn,double rel){K=cells;NC=nc;M=cells*nc;Ly=1/kn;dt=rel/1.12838;im=1/36.;cf=6*rel/(2*Math.sqrt(2)*1.12838);y=new double[M];x=new double[M];v=new double[M];z=new double[M];y2=new double[M];x2=new double[M];v2=new double[M];z2=new double[M];st=new int[K+1];key=new int[M];carry=new double[K];mom=new double[K*6];
			for(int i=0;i<M;i++){y[i]=r.u()*Ly;x[i]=g();v[i]=g();z[i]=g();}}
		double g(){if(has){has=false;return g2;}double a,b,q;do{a=2*r.u()-1;b=2*r.u()-1;q=a*a+b*b;}while(q>=1||q==0);double m=Math.sqrt(-Math.log(q)/q);g2=b*m;has=true;return a*m;}
		double step(){final double w=K/Ly;Arrays.fill(st,0);
			for(int i=0;i<M;i++){double t=y[i]+v[i]*dt;if(t<0||t>=Ly){double rem=t<0?t/v[i]:(t-Ly)/v[i],s=t<0?1:-1;x[i]=g()-.1*s;z[i]=g();v[i]=s*Math.sqrt(-Math.log(1-r.u()));t=(t<0?0:Ly*(1-1e-15))+v[i]*rem;}y[i]=t;int k=(int)(t*w);key[i]=k;st[k+1]++;}
			for(int k=0;k<K;k++)st[k+1]+=st[k];
			for(int i=0;i<M;i++){int q=st[key[i]]++;y2[q]=y[i];x2[q]=x[i];v2[q]=v[i];z2[q]=z[i];}
			double[] t=y;y=y2;y2=t;t=x;x=x2;x2=t;t=v;v=v2;v2=t;t=z;z=z2;z2=t;
			for(int k=0,lo=0;k<K;k++){int hi=st[k],n=hi-lo;DoubleVector a=DoubleVector.zero(D),b=a,c=a,d=a,e=a,f=a;int i=lo;for(;i<hi-1;i+=2){DoubleVector X=DoubleVector.fromArray(D,x,i),V=DoubleVector.fromArray(D,v,i),Z=DoubleVector.fromArray(D,z,i),q=X.mul(X).add(V.mul(V)).add(Z.mul(Z));a=a.add(X);b=b.add(V);c=c.add(Z);d=d.add(q);e=V.fma(X,e);f=V.fma(q,f);}
				mom[6*k]+=a.reduceLanes(VectorOperators.ADD);mom[6*k+1]+=b.reduceLanes(VectorOperators.ADD);mom[6*k+2]+=c.reduceLanes(VectorOperators.ADD);mom[6*k+3]+=d.reduceLanes(VectorOperators.ADD);mom[6*k+4]+=e.reduceLanes(VectorOperators.ADD);mom[6*k+5]+=f.reduceLanes(VectorOperators.ADD);
				double ex=cf*n*(double)n/NC+carry[k];int cd=(int)ex;carry[k]=ex-cd;cand+=cd;
				for(int q=0;q<cd;q++){long l=r.next();int A=lo+(int)(((l>>>32)*n)>>>32),B=lo+(int)(((l&0xffffffffL)*n)>>>32);double dx=x[A]-x[B],dy=v[A]-v[B],dz=z[A]-z[B],vv=dx*dx+dy*dy+dz*dz,u=r.u();
					if(u*u<vv*im){coll++;double a1,a2,ss;do{long h=r.next();a1=(int)(h>>32)*0x1p-31;a2=(int)h*0x1p-31;ss=a1*a1+a2*a2;}while(ss>=1);double h=.5*Math.sqrt(vv),ff=2*Math.sqrt(1-ss)*h,x3=(1-2*ss)*h,y3=a1*ff,z3=a2*ff,mx=.5*(x[A]+x[B]),my=.5*(v[A]+v[B]),mz=.5*(z[A]+z[B]);
						x[A]=mx+x3;v[A]=my+y3;z[A]=mz+z3;x[B]=mx-x3;v[B]=my-y3;z[B]=mz-z3;}}
				lo=hi;}
			return mom[0];}
	}

	public static void main(String[] a){
		if(a.length>0)filter=a[0];
		init();
		final double[] C0={300.,5e-26,1.4e17,3.,1.,0.,1.41e17,301.,407.0356691986588};   // T, mass, n and a slightly different cell state, in SI
		final double S=C0[8];
		bench("exp.Math.exp",N,()->{double s=0;for(int i=0;i<N;i++)s+=Math.exp(cx[i]);return s;});
		bench("exp.Math.pow(T,1.5)",N,()->{double s=0;for(int i=0;i<N;i++)s+=Math.pow(300+cx[i],1.5);return s;});
		bench("exp.Math.pow(mass,1.5)",N,()->{double s=0;for(int i=0;i<N;i++)s+=Math.pow(5e-26*(1+w[i]),1.5);return s;});
		bench("exp.Math.log",N,()->{double s=0;for(int i=0;i<N;i++)s+=Math.log(w[i]);return s;});
		bench("exp.Math.sin+cos",N,()->{double s=0;for(int i=0;i<N;i++){double p=6.28*y[i];s+=Math.sin(p)+Math.cos(p);}return s;});
		bench("exp.poly scalar double",N,()->{double s=0;for(int i=0;i<N;i++)s+=expS(cx[i]);return s;});
		bench("exp.poly vector double",N,()->{DoubleVector s=DoubleVector.zero(D);for(int i=0;i<N;i+=2)s=s.add(expV(DoubleVector.fromArray(D,cx,i)));return s.reduceLanes(VectorOperators.ADD);});
		bench("exp.poly vector float",N,()->{FloatVector s=FloatVector.zero(F);for(int i=0;i<N;i+=4)s=s.add(expVF(FloatVector.fromArray(F,fx,i)));return s.reduceLanes(VectorOperators.ADD);});
		bench("ref.old formula, one conversion",N,()->{for(int i=0;i<N;i++)q[i]=w[i]*nfmb(S*cx[i],S*cy[i],S*cz[i],C0[3],C0[4],C0[5],C0[6],C0[1],C0[7])/nfmb(S*cx[i],S*cy[i],S*cz[i],0,0,0,C0[2],C0[1],C0[0]);return q[7];});
		bench("ref.old formula without the pow calls",N,()->{final double p1=1.2376694183279517e33*Math.pow(C0[1],1.5)*C0[6]/Math.pow(C0[7],1.5),p2=1.2376694183279517e33*Math.pow(C0[1],1.5)*C0[2]/Math.pow(C0[0],1.5);
			for(int i=0;i<N;i++)q[i]=w[i]*nfmbNoPow(S*cx[i],S*cy[i],S*cz[i],C0[3],C0[4],C0[5],p1,C0[1],C0[7])/nfmbNoPow(S*cx[i],S*cy[i],S*cz[i],0,0,0,p2,C0[1],C0[0]);return q[7];});
		final double al=.007,bx=.02,by=.003,bz=.001,g=.0033;
		bench("ref.merged, one Math.exp",N,()->{for(int i=0;i<N;i++){double x=cx[i],yy=cy[i],z=cz[i];q[i]=w[i]*Math.exp(al+x*(bx+g*x)+yy*(by+g*yy)+z*(bz+g*z));}return q[7];});
		bench("ref.merged, poly vector double",N,()->{for(int i=0;i<N;i+=2){DoubleVector x=DoubleVector.fromArray(D,cx,i),yy=DoubleVector.fromArray(D,cy,i),z=DoubleVector.fromArray(D,cz,i),G=DoubleVector.broadcast(D,g);
			expV(x.mul(x.fma(G,DoubleVector.broadcast(D,bx))).add(yy.mul(yy.fma(G,DoubleVector.broadcast(D,by)))).add(z.mul(z.fma(G,DoubleVector.broadcast(D,bz)))).add(al)).mul(DoubleVector.fromArray(D,w,i)).intoArray(q,i);}return q[7];});
		bench("ref.merged, poly vector float",N,()->{for(int i=0;i<N;i+=4){FloatVector x=FloatVector.fromArray(F,fx,i),yy=FloatVector.fromArray(F,fy,i),z=FloatVector.fromArray(F,fz,i),G=FloatVector.broadcast(F,(float)g);
			expVF(x.mul(x.fma(G,FloatVector.broadcast(F,(float)bx))).add(yy.mul(yy.fma(G,FloatVector.broadcast(F,(float)by)))).add(z.mul(z.fma(G,FloatVector.broadcast(F,(float)bz)))).add((float)al)).mul(FloatVector.fromArray(F,fw,i)).intoArray(fq,i);}return fq[7];});
		bench("grid.old cellIndex, three components",N,()->{long s=0;for(int i=0;i<N;i++)s+=cellIndex(S*cx[i])+cellIndex(S*cy[i])+cellIndex(S*cz[i]);return s;});

		final Random jr=new Random(3);final Rng r=new Rng();
		bench("rng.java.util.Random.nextDouble",N,()->{double s=0;for(int i=0;i<N;i++)s+=jr.nextDouble();return s;});
		bench("rng.java.util.Random.nextInt(n)",N,()->{double s=0;for(int i=0;i<N;i++)s+=jr.nextInt(N);return s;});
		bench("rng.java.util.Random.nextGaussian",N,()->{double s=0;for(int i=0;i<N;i++)s+=jr.nextGaussian();return s;});
		bench("rng.xoroshiro128+ double",N,()->{double s=0;for(int i=0;i<N;i++)s+=r.u();return s;});
		bench("rng.xoroshiro128+ int below n (multiply-high)",N,()->{long s=0;for(int i=0;i<N;i++)s+=((r.next()>>>32)*N)>>>32;return s;});
		bench("rng.xoroshiro128+ polar gaussian",N,()->{double s=0;for(int i=0;i<N;i+=2){double u1,u2,z;do{u1=2*r.u()-1;u2=2*r.u()-1;z=u1*u1+u2*u2;}while(z>=1||z==0);double m=Math.sqrt(-2*Math.log(z)/z);s+=u1*m+u2*m;}return s;});

		// ---- linear passes over one cell of 3,000 particles
		final double dt=.0089,Ly=1;
		bench("pass.move scalar double (y+=cy*dt, wall test)",N,()->{int h=0;for(int i=0;i<N;i++){double t=y[i]+cy[i]*dt;if(t<0||t>=Ly){h++;t=.5;}y[i]=t;}return h;});
		bench("pass.move vector double",N,()->{int h=0;for(int i=0;i<N;i+=2){DoubleVector t=DoubleVector.fromArray(D,cy,i).fma(DoubleVector.broadcast(D,dt*1e-9),DoubleVector.fromArray(D,y,i));VectorMask<Double> m=t.compare(VectorOperators.LT,0).or(t.compare(VectorOperators.GE,Ly));if(m.anyTrue())h++;t.intoArray(y,i);}return h;});
		bench("pass.move vector float",N,()->{int h=0;for(int i=0;i<N;i+=4){FloatVector t=FloatVector.fromArray(F,fy,i).fma(FloatVector.broadcast(F,(float)(dt*1e-9)),FloatVector.fromArray(F,fyy,i));VectorMask<Float> m=t.compare(VectorOperators.LT,0).or(t.compare(VectorOperators.GE,1f));if(m.anyTrue())h++;t.intoArray(fyy,i);}return h;});
		bench("pass.5 difference moments scalar double",N,()->{double s0=0,s1=0,s2=0,s3=0,s4=0;for(int i=0;i<N;i++){double d=1-w[i],x=cx[i],yy=cy[i],z=cz[i];s0+=d;s1+=d*x;s2+=d*yy;s3+=d*z;s4+=d*(x*x+yy*yy+z*z);}return s0+s1+s2+s3+s4;});
		bench("pass.5 difference moments vector double",N,()->{DoubleVector s0=DoubleVector.zero(D),s1=s0,s2=s0,s3=s0,s4=s0;for(int i=0;i<N;i+=2){DoubleVector d=DoubleVector.broadcast(D,1).sub(DoubleVector.fromArray(D,w,i)),x=DoubleVector.fromArray(D,cx,i),yy=DoubleVector.fromArray(D,cy,i),z=DoubleVector.fromArray(D,cz,i);
			s0=s0.add(d);s1=d.fma(x,s1);s2=d.fma(yy,s2);s3=d.fma(z,s3);s4=d.fma(x.mul(x).add(yy.mul(yy)).add(z.mul(z)),s4);}return s0.add(s1).add(s2).add(s3).add(s4).reduceLanes(VectorOperators.ADD);});
		bench("pass.5 difference moments vector float",N,()->{FloatVector s0=FloatVector.zero(F),s1=s0,s2=s0,s3=s0,s4=s0;for(int i=0;i<N;i+=4){FloatVector d=FloatVector.broadcast(F,1).sub(FloatVector.fromArray(F,fw,i)),x=FloatVector.fromArray(F,fx,i),yy=FloatVector.fromArray(F,fy,i),z=FloatVector.fromArray(F,fz,i);
			s0=s0.add(d);s1=d.fma(x,s1);s2=d.fma(yy,s2);s3=d.fma(z,s3);s4=d.fma(x.mul(x).add(yy.mul(yy)).add(z.mul(z)),s4);}return s0.add(s1).add(s2).add(s3).add(s4).reduceLanes(VectorOperators.ADD);});
		bench("pass.16 output moments vector double",N,()->{DoubleVector o=DoubleVector.zero(D),a0=o,a1=o,a2=o,a3=o,a4=o,a5=o,a6=o,b1=o,b2=o,b3=o,b4=o,b5=o,b6=o,v=o;for(int i=0;i<N;i+=2){DoubleVector W=DoubleVector.fromArray(D,w,i),d=DoubleVector.broadcast(D,1).sub(W),x=DoubleVector.fromArray(D,cx,i),yy=DoubleVector.fromArray(D,cy,i),z=DoubleVector.fromArray(D,cz,i);
			DoubleVector c2=x.mul(x).add(yy.mul(yy)).add(z.mul(z)),xy=x.mul(yy),yc=yy.mul(c2);a0=a0.add(d);a1=d.fma(x,a1);a2=d.fma(yy,a2);a3=d.fma(z,a3);a4=d.fma(c2,a4);a5=d.fma(xy,a5);a6=d.fma(yc,a6);b1=b1.add(x);b2=b2.add(yy);b3=b3.add(z);b4=b4.add(c2);b5=b5.add(xy);b6=b6.add(yc);v=W.fma(W,v);}
			return a0.add(a1).add(a2).add(a3).add(a4).add(a5).add(a6).add(b1).add(b2).add(b3).add(b4).add(b5).add(b6).add(v).reduceLanes(VectorOperators.ADD);});

		// ---- counting sort of 5 arrays into space cells (10 cells x 3,000)
		final int M=30000,K=10;final double[][] in=new double[5][M],out=new double[5][M];final float[][] fin=new float[5][M],fout=new float[5][M];final short[] key=new short[M];final int[] st=new int[K+1];
		Random q0=new Random(5);for(int i=0;i<M;i++){for(int c=1;c<5;c++)fin[c][i]=(float)(in[c][i]=q0.nextGaussian());in[0][i]=Math.min(.999999,Math.max(0,(i+3000*q0.nextGaussian())/M));fin[0][i]=(float)in[0][i];}
		bench("sort.counting sort, 5 double arrays",M,()->{Arrays.fill(st,0);double[] yy=in[0];for(int i=0;i<M;i++){int k=(int)(yy[i]*K);key[i]=(short)k;st[k+1]++;}for(int k=0;k<K;k++)st[k+1]+=st[k];
			double[] a0=in[0],a1=in[1],a2=in[2],a3=in[3],a4=in[4],b0=out[0],b1=out[1],b2=out[2],b3=out[3],b4=out[4];for(int i=0;i<M;i++){int p=st[key[i]]++;b0[p]=a0[i];b1[p]=a1[i];b2[p]=a2[i];b3[p]=a3[i];b4[p]=a4[i];}return b0[5];});
		bench("sort.counting sort, 5 float arrays",M,()->{Arrays.fill(st,0);float[] yy=fin[0];for(int i=0;i<M;i++){int k=(int)(yy[i]*K);key[i]=(short)k;st[k+1]++;}for(int k=0;k<K;k++)st[k+1]+=st[k];
			float[] a0=fin[0],a1=fin[1],a2=fin[2],a3=fin[3],a4=fin[4],b0=fout[0],b1=fout[1],b2=fout[2],b3=fout[3],b4=fout[4];for(int i=0;i<M;i++){int p=st[key[i]]++;b0[p]=a0[i];b1[p]=a1[i];b2[p]=a2[i];b3[p]=a3[i];b4[p]=a4[i];}return b0[5];});

		// ---- neighbour search: full scan of a cell, counting and summing weights inside the ball
		for(int n:new int[]{100,3000}){final double e2=n==100?.727*.727:.234*.234;final int[] c={0};
			bench("nn.full scan vector double, n="+n+" per search",1,()->{int j=c[0]=(c[0]+7)%n;DoubleVector X=DoubleVector.broadcast(D,cx[j]),Y=DoubleVector.broadcast(D,cy[j]),Z=DoubleVector.broadcast(D,cz[j]),s=DoubleVector.zero(D),k=s,o=DoubleVector.broadcast(D,1);
				for(int i=0;i<n;i+=2){DoubleVector x=DoubleVector.fromArray(D,cx,i).sub(X),yy=DoubleVector.fromArray(D,cy,i).sub(Y),z=DoubleVector.fromArray(D,cz,i).sub(Z);VectorMask<Double> m=x.fma(x,yy.fma(yy,z.mul(z))).compare(VectorOperators.LT,e2);s=s.add(DoubleVector.fromArray(D,w,i),m);k=k.add(o,m);}
				return s.reduceLanes(VectorOperators.ADD)/k.reduceLanes(VectorOperators.ADD);});
			bench("nn.full scan vector float, n="+n+" per search",1,()->{int j=c[0]=(c[0]+7)%n;FloatVector X=FloatVector.broadcast(F,fx[j]),Y=FloatVector.broadcast(F,fy[j]),Z=FloatVector.broadcast(F,fz[j]),s=FloatVector.zero(F),k=s,o=FloatVector.broadcast(F,1);
				for(int i=0;i<n;i+=4){FloatVector x=FloatVector.fromArray(F,fx,i).sub(X),yy=FloatVector.fromArray(F,fy,i).sub(Y),z=FloatVector.fromArray(F,fz,i).sub(Z);VectorMask<Float> m=x.fma(x,yy.fma(yy,z.mul(z))).compare(VectorOperators.LT,(float)e2);s=s.add(FloatVector.fromArray(F,fw,i),m);k=k.add(o,m);}
				return s.reduceLanes(VectorOperators.ADD)/k.reduceLanes(VectorOperators.ADD);});}
		// ---- velocity grid by counting sort with a cheap uniform-in-c index, particle numbers plus copies of c and w
		final int G=8;final int[] gs=new int[G*G*G+1];final double[][] gc=new double[4][N];final int[] gk=new int[N];
		bench("grid.build by counting sort (4 double arrays)",N,()->{Arrays.fill(gs,0);for(int i=0;i<N;i++){int ix=(int)Math.max(0,Math.min(7,4+cx[i]*3)),iy=(int)Math.max(0,Math.min(7,4+cy[i]*3)),iz=(int)Math.max(0,Math.min(7,4+cz[i]*3));int k=(ix*G+iy)*G+iz;gk[i]=k;gs[k+1]++;}
			for(int k=0;k<G*G*G;k++)gs[k+1]+=gs[k];double[] a0=gc[0],a1=gc[1],a2=gc[2],a3=gc[3];for(int i=0;i<N;i++){int p=gs[gk[i]]++;a0[p]=cx[i];a1[p]=cy[i];a2[p]=cz[i];a3[p]=w[i];}return a0[9];});

		// ---- neighbour search in a velocity grid whose particles are stored in grid order (copies of c and w)
		for(int n:new int[]{3000,7500})for(int gr:new int[]{8,12,16,24}){final GridNN nn=new GridNN(n,gr,Math.pow(10/(.26*n),1/3.));final int[] c={0};
			bench("nn.grid "+gr+"^3 build, n="+n+" per particle",n,()->nn.build());
			bench("nn.grid "+gr+"^3 vector double, n="+n+" per search",1,()->nn.search(c[0]=(c[0]+7)%n));
			System.out.printf("  grid %d n %d: tests per search %.1f rows %.1f neighbours %.2f%n",gr,n,nn.tests/(double)nn.calls,nn.rows/(double)nn.calls,nn.found/(double)nn.calls);}

		// ---- plain collision loop: candidates at the plain-DSMC acceptance (MX = 6 most probable speeds)
		final int cand=3000;final double[] px=cx.clone(),py=cy.clone(),pz=cz.clone();final float[] gx=fx.clone(),gy=fy.clone(),gz=fz.clone();final long[] col={0,0};
		bench("collide.plain DSMC double, per candidate",cand,()->{final double im=1/36.;long nc=0;for(int k=0;k<cand;k++){long z=r.next();int i=(int)(((z>>>32)*N)>>>32),j=(int)(((z&0xffffffffL)*N)>>>32);double dx=px[i]-px[j],dy=py[i]-py[j],dz=pz[i]-pz[j],v2=dx*dx+dy*dy+dz*dz,v=r.u();
			if(v*v<v2*im){nc++;double a1,a2,s;do{long t=r.next();a1=(int)(t>>32)*0x1p-31;a2=(int)t*0x1p-31;s=a1*a1+a2*a2;}while(s>=1);double h=.5*Math.sqrt(v2),f=2*Math.sqrt(1-s)*h,ex=(1-2*s)*h,ey=a1*f,ez=a2*f,mx=.5*(px[i]+px[j]),my=.5*(py[i]+py[j]),mz=.5*(pz[i]+pz[j]);
				px[i]=mx+ex;py[i]=my+ey;pz[i]=mz+ez;px[j]=mx-ex;py[j]=my-ey;pz[j]=mz-ez;}}col[0]+=nc;col[1]+=cand;return nc;});
		if(col[1]>0)System.out.printf("  accepted fraction %.3f%n",col[0]/(double)col[1]);
		bench("collide.rejected candidate only, double",cand,()->{final double im=1e-12;long nc=0;for(int k=0;k<cand;k++){long z=r.next();int i=(int)(((z>>>32)*N)>>>32),j=(int)(((z&0xffffffffL)*N)>>>32);double dx=px[i]-px[j],dy=py[i]-py[j],dz=pz[i]-pz[j],v2=dx*dx+dy*dy+dz*dz,v=r.u();if(v*v<v2*im)nc++;}return nc;});
		bench("collide.rejected with weight update, double",cand,()->{final double im=1/20.;double[] ww=w;long nc=0;for(int k=0;k<cand;k++){long z=r.next();int i=(int)(((z>>>32)*N)>>>32),j=(int)(((z&0xffffffffL)*N)>>>32);double dx=px[i]-px[j],dy=py[i]-py[j],dz=pz[i]-pz[j],v=Math.sqrt(dx*dx+dy*dy+dz*dz),p=v*im,wi=ww[i],wj=ww[j];
			if(Math.max(1,Math.max(wi,wj))*v>1e9)nc++;if(r.u()*1e-9<p-1){nc++;continue;}double o=1/(1-p);ww[i]=1+1e-3*(wi*(1-p*wj)*o-1);ww[j]=1+1e-3*(wj*(1-p*wi)*o-1);}return nc;});
		// ---- all parts of a plain step together, with the cell counts and collision rates of the four cases
		Object[][] cs={{"kn10",10,3000,10.,.01},{"kn1",24,100,1.,1/24.},{"kn0.1",20,3000,.1,.5},{"transient",60,7500,.1,1/6.}};
		for(Object[] c:cs){final Plain q=new Plain((Integer)c[1],(Integer)c[2],(Double)c[3],(Double)c[4]);bench("composite.plain DSMC step, "+c[0]+", per particle",q.M,q::step);if(q.cand>0)System.out.printf("  accepted fraction %.3f%n",q.coll/(double)q.cand);}
		System.out.println("sink "+sink);
	}
}
