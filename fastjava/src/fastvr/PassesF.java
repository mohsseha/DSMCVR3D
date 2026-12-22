package fastvr;

import jdk.incubator.vector.*;
import static jdk.incubator.vector.VectorOperators.*;
import static fastvr.FastMath.*;

/**
 * The loops of Passes in single precision, four particles at a time. Like Passes they must not be inlined into their
 * callers (see the start scripts). Slots after the last particle of a cell may be read, and are filled so that they do not
 * count (see SimF.pad).
 */
final class PassesF {
	static final VectorSpecies<Float> F=FloatVector.SPECIES_128;
	static final VectorSpecies<Integer> I=IntVector.SPECIES_128;
	/** sums with d=1-a*w */
	static void moments(float[] cx,float[] cy,float[] cz,float[] w,int lo,int n,float a,double[] m) {
		FloatVector z=FloatVector.zero(F),s0=z,s1=z,s2=z,s3=z,s4=z,s5=z,s6=z,s7=z,one=c(1f),A=c(-a);
		for (int i=lo;i<lo+n;i+=4) {
			FloatVector x=FloatVector.fromArray(F,cx,i),v=FloatVector.fromArray(F,cy,i),u=FloatVector.fromArray(F,cz,i);
			FloatVector d=FloatVector.fromArray(F,w,i).fma(A,one),q=x.fma(x,v.fma(v,u.mul(u))),dx=d.mul(x),dv=d.mul(v);
			s0=s0.add(d);s1=s1.add(dx);s2=s2.add(dv);s3=d.fma(u,s3);s4=d.fma(q,s4);s5=dv.fma(v,s5);s6=dx.fma(v,s6);s7=dv.fma(q,s7);
		}
		m[0]=sum(s0);m[1]=sum(s1);m[2]=sum(s2);m[3]=sum(s3);m[4]=sum(s4);m[5]=sum(s5);m[6]=sum(s6);m[7]=sum(s7);
	}
	/** om[i] = a w g(c), g = f_local/f_global */
	static void toLocal(float[] cx,float[] cy,float[] cz,float[] w,int lo,int n,float a,float al,float bx,float by,float bz,float ga,float[] om) {
		final FloatVector A=c(a),X=c(bx),Y=c(by),Z=c(bz),G=c(ga),L=c(al);
		for (int i=0;i<n;i+=4) {
			FloatVector x=FloatVector.fromArray(F,cx,lo+i),v=FloatVector.fromArray(F,cy,lo+i),u=FloatVector.fromArray(F,cz,lo+i);
			FloatVector q=x.fma(G,X).fma(x,v.fma(G,Y).fma(v,u.fma(G,Z).fma(u,L)));
			exp(q).mul(FloatVector.fromArray(F,w,lo+i).mul(A)).intoArray(om,i);
		}
	}
	/** w[lo+i] = om[i]/g(c); returns the sum of (result - 1), which keeps far more digits than the sum of the results */
	static double toGlobal(float[] cx,float[] cy,float[] cz,float[] om,int lo,int n,float al,float bx,float by,float bz,float ga,float[] w) {
		final FloatVector X=c(-bx),Y=c(-by),Z=c(-bz),G=c(-ga),L=c(-al);
		FloatVector s=FloatVector.zero(F);
		int i=0;
		for (;i<n-3;i+=4) {
			FloatVector x=FloatVector.fromArray(F,cx,lo+i),v=FloatVector.fromArray(F,cy,lo+i),u=FloatVector.fromArray(F,cz,lo+i);
			FloatVector q=x.fma(G,X).fma(x,v.fma(G,Y).fma(v,u.fma(G,Z).fma(u,L)));
			FloatVector r=exp(q).mul(FloatVector.fromArray(F,om,i));
			r.intoArray(w,lo+i);s=s.add(r.sub(1));
		}
		double t=sum(s);
		for (;i<n;i++) {
			double x=cx[lo+i],v=cy[lo+i],u=cz[lo+i];
			t+=(w[lo+i]=(float)(om[i]*FastMath.exp(-(al+x*(bx+ga*x)+v*(by+ga*v)+u*(bz+ga*u)))))-1.0;
		}
		return t;
	}

	/** free flight for one step: each particle goes to the next free slot e[b] of its new cell b; its weight is multiplied by f */
	static void fly(int lo,int n,float dt,float f,float[] y,float[] cx,float[] cy,float[] cz,float[] w,float[] Y,float[] X,float[] V,float[] Z,float[] W,int[] at,int[] e) {
		for (int i=lo;i<lo+n;i++) {
			float v=cy[i],h=y[i]+v*dt;
			int p=e[at[(int)h]]++;
			Y[p]=h;X[p]=cx[i];V[p]=v;Z[p]=cz[i];W[p]=w[i]*f;
		}
	}
	/**
	 * Hands n particles that have finished their flight (heights h, velocities x, v, z, weights w times f) to the ordered engine:
	 * appended to its arrays from index k on, and put into the chain of their velocity bin.
	 */
	static void keep(int n,double[] h,double[] x,double[] v,double[] z,double[] w,double f,int k,float[] xy,float[] xx,float[] xv,float[] xz,float[] xw,int[] next,int[] head,byte[] binX,byte[] binY) {
		for (int i=0;i<n;i++,k++) {
			final float vx=(float)x[i],vv=(float)v[i];
			final int b=binX[OrderedCollider.index(vx)]*OrderedCollider.NY+binY[OrderedCollider.index(vv)];
			xy[k]=(float)h[i];xx[k]=vx;xv[k]=vv;xz[k]=(float)z[i];xw[k]=(float)(w[i]*f);
			next[k]=head[b];head[b]=k;
		}
	}
	/** puts the particles of one chain, starting with number i, into the next free slots of their cells */
	static void placeChain(int i,int[] next,float[] xy,float[] xx,float[] xv,float[] xz,float[] xw,float[] Y,float[] X,float[] V,float[] Z,float[] W,int[] at,int[] e) {
		for (;i>=0;i=next[i]) {
			final int p=e[at[(int)xy[i]]]++;
			Y[p]=xy[i];X[p]=xx[i];V[p]=xv[i];Z[p]=xz[i];W[p]=xw[i];
		}
	}
	/** free flight of velocity bin b in all cells; f[k] = factor for the weights of cell k */
	static void flyBin(int b,int bins,int K,int[] seg,float[] f,float dt,float[] y,float[] cx,float[] cy,float[] cz,float[] w,float[] Y,float[] X,float[] V,float[] Z,float[] W,int[] at,int[] e) {
		for (int k=0;k<K;k++) {
			final int to=seg[k*bins+b+1];
			final float g=f[k];
			for (int i=seg[k*bins+b];i<to;i++) {
				float v=cy[i],h=y[i]+v*dt;
				int p=e[at[(int)h]]++;
				Y[p]=h;X[p]=cx[i];V[p]=v;Z[p]=cz[i];W[p]=w[i]*g;
			}
		}
	}
	/** adds the slots from ... to-1 whose particles leave the channel in this step to hit, from index m on; returns the new m */
	static int wallHits(float[] y,float[] cy,int from,int to,float dt,float low,float high,int[] hit,int m) {
		for (int i=from;i<to;i++) {float h=y[i]+cy[i]*dt;if (h<low||h>=high) hit[m++]=i;}
		return m;
	}


	// ---------------------------------------------------------------- collisions

	/** V[4i], V[4i+1], V[4i+2] = velocity of particle i of the cell; V[4i+3] stays 0 */
	static void interleave(float[] cx,float[] cy,float[] cz,int lo,int n,float[] V) {
		for (int i=0;i<n;i++) {V[4*i]=cx[lo+i];V[4*i+1]=cy[lo+i];V[4*i+2]=cz[lo+i];}
	}
	/** as Passes.velocities */
	static long velocities(long[] r,int at,int m,int n,double mx,float[] V,int[] pair,float[] prob,int c,int first,
			int[] hits,int h,float[] vx,float[] vy,float[] vz,int nv,double[] ex,double[] ey,double[] ez,int d) {
		final float mx2=(float)(mx*mx*0x1p-106);
		final int h0=h;
		int i=0;
		for (;i<m;i++) {
			final long q=r[at+2*i];
			final int a=(int)(((q>>>32)*n)>>>32),b=(int)(((q&0xffffffffL)*n)>>>32);
			final FloatVector s=FloatVector.fromArray(F,V,4*a).sub(FloatVector.fromArray(F,V,4*b));
			final float v2=s.mul(s).reduceLanes(ADD),u=r[at+2*i+1]>>>11;
			pair[c+i]=a<<16|b;prob[c+i]=v2;
			if (u*mx2*u<v2) {                       // u/2^53 < v/MX
				if (v2>=mx*mx) break;
				final double f=0.5*Math.sqrt(v2),gx=0.5*((double)V[4*a]+V[4*b]),gy=0.5*((double)V[4*a+1]+V[4*b+1]),gz=0.5*((double)V[4*a+2]+V[4*b+2]),x=f*ex[d],y=f*ey[d],z=f*ez[d];
				vx[nv]=V[4*a]=(float)(gx+x);vy[nv]=V[4*a+1]=(float)(gy+y);vz[nv]=V[4*a+2]=(float)(gz+z);
				vx[nv+1]=V[4*b]=(float)(gx-x);vy[nv+1]=V[4*b+1]=(float)(gy-y);vz[nv+1]=V[4*b+2]=(float)(gz-z);
				nv+=2;d++;hits[h++]=first+i;
			}
		}
		final FloatVector I1=c((float)(1/mx));
		for (int j=c;j<c+i;j+=4) FloatVector.fromArray(F,prob,j).lanewise(SQRT).mul(I1).intoArray(prob,j);
		return (long)i<<32|(h-h0);
	}
	static double relativeSpeed(float[] cx,float[] cy,float[] cz,int a,int b) {
		final double x=(double)cx[a]-cx[b],y=(double)cy[a]-cy[b],z=(double)cz[a]-cz[b];
		return Math.sqrt(x*x+y*y+z*z);
	}
	/** as Passes.reject */
	static int reject(int[] pair,float[] prob,int c,int stop,int[] place,float[] W) {
		for (;c<stop;c++) {
			final int ab=pair[c],a=place[ab>>>16],b=place[ab&0xffff];
			final float p=-prob[c],wa=W[a],wb=W[b],fa=Math.fma(wb,p,1f),fb=Math.fma(wa,p,1f),f=1/(1+p);
			if (fa<0||fb<0) break;
			W[a]=wa*fa*f;W[b]=wb*fb*f;
		}
		return c;
	}
	/** as Passes.scanRejections */
	static int scanRejections(long[] r,int at,int i,int m,int lo,int n,double mx,float[] cx,float[] cy,float[] cz,float[] om,float[] w,double[] change) {
		final float imx=(float)(1/mx),top=(float)mx;
		double sum=change[0];
		for (;i<m;i++) {
			final long q=r[at+2*i];
			final int a=(int)(((q>>>32)*n)>>>32),b=(int)(((q&0xffffffffL)*n)>>>32),pa=lo+a,pb=lo+b;
			final float dx=cx[pa]-cx[pb],dy=cy[pa]-cy[pb],dz=cz[pa]-cz[pb],v=(float)Math.sqrt(dx*dx+dy*dy+dz*dz),wa=om[a],wb=om[b],p=v*imx;
			if ((float)(r[at+2*i+1]>>>11)*0x1p-53f<p||v>=top||wa*v>=top||wb*v>=top) break;
			// (1-w p)/(1-p) = 1 + (1-w) p/(1-p), in this form without loss of digits
			final float f=p/(1-p),fa=(1-wb)*f,fb=(1-wa)*f;
			om[a]=wa+wa*fa;om[b]=wb+wb*fb;
			if (a!=b) {
				final float ga=w[pa]*fa,gb=w[pb]*fb;
				sum+=ga+gb;
				w[pa]+=ga;w[pb]+=gb;
			}
		}
		change[0]=sum;
		return i;
	}
	/** as Passes.scanMean */
	static float scanMean(float[] cx,float[] cy,float[] cz,float[] om,int lo,int n,int i,float e2) {
		final FloatVector A=c(cx[lo+i]),B=c(cy[lo+i]),C=c(cz[lo+i]),E=c(-e2);
		FloatVector sum=FloatVector.zero(F);
		IntVector num=IntVector.zero(I);
		for (int j=0;j<n;j+=4) {
			final int k=lo+j&0xffffff;
			FloatVector x=FloatVector.fromArray(F,cx,k).sub(A),y=FloatVector.fromArray(F,cy,k).sub(B),z=FloatVector.fromArray(F,cz,k).sub(C);
			IntVector in=x.fma(x,y.fma(y,z.fma(z,E))).reinterpretAsInts().lanewise(ASHR,31);
			sum=sum.add(FloatVector.fromArray(F,om,j).reinterpretAsInts().and(in).reinterpretAsFloats());num=num.add(in);
		}
		return -(sum.lane(0)+sum.lane(1)+sum.lane(2)+sum.lane(3))/(num.lane(0)+num.lane(1)+num.lane(2)+num.lane(3));
	}
	/** as Passes.orderedRejections */
	static int orderedRejections(long[] r,int at,int i,int m,int lo,int n,double mx,float[] cx,float[] cy,float[] cz,float[] w,double a0,double al,double bx,double by,double bz,double ga,double[] change) {
		final double imx=1/mx;
		double sum=change[0];
		for (;i<m;i++) {
			final long q=r[at+2*i];
			final int pa=lo+(int)(((q>>>32)*n)>>>32),pb=lo+(int)(((q&0xffffffffL)*n)>>>32);
			final float dx=cx[pa]-cx[pb],dy=cy[pa]-cy[pb],dz=cz[pa]-cz[pb];
			final double x=cx[pa],y=cy[pa],z=cz[pa],x2=cx[pb],y2=cy[pb],z2=cz[pb],v=Math.sqrt(dx*dx+dy*dy+dz*dz),p=v*imx;
			if ((r[at+2*i+1]>>>11)*0x1p-53<p) break;
			final double wa=a0*FastMath.exp(al+x*(bx+ga*x)+y*(by+ga*y)+z*(bz+ga*z))*w[pa],wb=a0*FastMath.exp(al+x2*(bx+ga*x2)+y2*(by+ga*y2)+z2*(bz+ga*z2))*w[pb];
			if (v>mx||wa*v>mx||wb*v>mx) break;
			if (pa!=pb) {
				final double f=p/(1-p),fa=(1-wb)*f,fb=(1-wa)*f;
				sum+=w[pa]*fa+w[pb]*fb;
				w[pa]+=(float)(w[pa]*fa);w[pb]+=(float)(w[pb]*fb);
			}
		}
		change[0]=sum;
		return i;
	}
	/** as Passes.ballHits */
	static int ballHits(float[] cx,float[] cy,float[] cz,int from,int to,float x0,float y0,float z0,float e2,int[] hit,int m) {
		final FloatVector A=c(x0),B=c(y0),C=c(z0),E=c(-e2);
		int j=from;
		for (;j<to-3;j+=4) {
			FloatVector x=FloatVector.fromArray(F,cx,j).sub(A),y=FloatVector.fromArray(F,cy,j).sub(B),z=FloatVector.fromArray(F,cz,j).sub(C);
			LongVector in=x.fma(x,y.fma(y,z.fma(z,E))).reinterpretAsLongs();       // two sign bits per lane
			long p=in.lane(0),q=in.lane(1);
			hit[m]=j;m+=(int)(p>>>31)&1;
			hit[m]=j+1;m+=(int)(p>>>63);
			hit[m]=j+2;m+=(int)(q>>>31)&1;
			hit[m]=j+3;m+=(int)(q>>>63);
		}
		for (;j<to;j++) {
			final float x=cx[j]-x0,y=cy[j]-y0,z=cz[j]-z0;
			hit[m]=j;
			if (x*x+y*y+z*z<e2) m++;
		}
		return m;
	}

	// ---------------------------------------------------------------- velocity grid of GridColliderF

	/** as Passes.keys */
	static void keys(float[] vx,float[] vy,float[] vz,int from,int m,float sc,int g,float sz,int gz,int H,int len,int origin,int[] key,int first,char[] count) {
		final FloatVector S=c(sc),SZ=c(sz),R=c(MAGICF),TOP=c((float)g),LOW=c((float)-g),TZ=c((float)gz),LZ=c((float)-gz),A=c((float)H*len),B=c((float)len),O=c(origin+MAGICF);
		final IntVector low=IntVector.broadcast(I,0x3fffff);
		for (int i=0;i<m;i+=4) {
			FloatVector a=FloatVector.fromArray(F,vx,from+i).fma(S,R).sub(R).max(LOW).min(TOP),b=FloatVector.fromArray(F,vy,from+i).fma(S,R).sub(R).max(LOW).min(TOP),d=FloatVector.fromArray(F,vz,from+i).fma(SZ,R).sub(R).max(LZ).min(TZ);
			a.fma(A,b.fma(B,d.add(O))).reinterpretAsInts().and(low).intoArray(key,first+i);
		}
		for (int i=0;i<m;i++) count[key[first+i]]++;
	}
	/** where the weight of slot p is in the array of the grid: slots go in fours x0-x3 y0-y3 z0-z3 w0-w3, one cache line each */
	static int place(int p) {return 4*p-3*(p&3)+GridColliderF.W;}
	static void scatter(float[] cx,float[] cy,float[] cz,float[] w,int lo,int n,int[] key,char[] table,float[] P,int[] place) {
		for (int i=0;i<n;i++) {
			final int p=table[key[i]]++,q=4*p-3*(p&3)+GridColliderF.W;
			P[q-12]=cx[lo+i];P[q-8]=cy[lo+i];P[q-4]=cz[lo+i];P[q]=w[i];place[i]=q;
		}
	}
	static void scatterUnborn(float[] vy,float[] vz,int m,int[] key,int first,char[] table,float[] P,int[] place) {
		for (int i=0;i<m;i++) {
			final int p=table[key[first+i]]++,q=4*p-3*(p&3)+GridColliderF.W;
			P[q-12]=GridColliderF.FAR;P[q-8]=vy[i];P[q-4]=vz[i];place[i]=q;
		}
	}
	private static final IntVector FOUR=IntVector.fromArray(I,new int[]{0,16,32,48},0),FOUR2=FOUR.add(64);
	/** as Passes.ballMean, a block of four slots being one vector for each component */
	static float ballMean(float[] P,char[] table,int home,int[] around,int PZ,float e2,int s,int[] blocks) {
		int m=0;
		for (int r=0;r<9;r++) {
			final int e=home+around[r],p=table[e-PZ-1]&-4,q=4*p+GridColliderF.W-12,nb=table[e+PZ]-p+3>>2;
			final IntVector v=IntVector.broadcast(I,q);
			v.add(FOUR).intoArray(blocks,m);v.add(FOUR2).intoArray(blocks,m+4);
			if (nb>8) for (int t=8;t<nb;t++) blocks[m+t]=q+16*t;
			m+=nb;
		}
		final FloatVector A=c(P[s-12]),B=c(P[s-8]),C=c(P[s-4]),E=c(-e2);
		FloatVector sum=FloatVector.zero(F);
		IntVector num=IntVector.zero(I);
		for (int t=0;t<m;t++) {
			final int q=blocks[t]&0xffffff;            // see Passes.ballMean
			FloatVector x=FloatVector.fromArray(F,P,q).sub(A),y=FloatVector.fromArray(F,P,q+4).sub(B),z=FloatVector.fromArray(F,P,q+8).sub(C);
			IntVector in=x.fma(x,y.fma(y,z.fma(z,E))).reinterpretAsInts().lanewise(ASHR,31);
			sum=sum.add(FloatVector.fromArray(F,P,q+12).reinterpretAsInts().and(in).reinterpretAsFloats());num=num.add(in);
		}
		return -(sum.lane(0)+sum.lane(1)+sum.lane(2)+sum.lane(3))/(num.lane(0)+num.lane(1)+num.lane(2)+num.lane(3));
	}
}
