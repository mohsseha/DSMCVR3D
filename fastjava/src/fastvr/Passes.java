package fastvr;

import jdk.incubator.vector.*;
import static jdk.incubator.vector.VectorOperators.*;

/**
 * The loops over all particles of one cell, in double precision.
 * They must not be inlined into their callers: the JIT compiler then fails to keep the vectors in registers and
 * allocates them on the heap (measured: 10 times slower). The start scripts therefore pass
 * -XX:CompileCommand=dontinline,fastvr.Passes*::*
 */
final class Passes {
	static final VectorSpecies<Double> D=DoubleVector.SPECIES_128;
	static final VectorSpecies<Long> L=LongVector.SPECIES_128;
	static final VectorSpecies<Integer> I=IntVector.SPECIES_128;


	/** sums with d=1-a*w */
	static void moments(double[] cx,double[] cy,double[] cz,double[] w,int lo,int n,double a,double[] m) {
		DoubleVector z=DoubleVector.zero(D),s0=z,s1=z,s2=z,s3=z,s4=z,s5=z,s6=z,s7=z,one=DoubleVector.broadcast(D,1),A=DoubleVector.broadcast(D,-a);
		int i=lo;
		for (;i<lo+n-1;i+=2) {
			DoubleVector x=DoubleVector.fromArray(D,cx,i),v=DoubleVector.fromArray(D,cy,i),c=DoubleVector.fromArray(D,cz,i);
			DoubleVector d=DoubleVector.fromArray(D,w,i).fma(A,one),q=x.fma(x,v.fma(v,c.mul(c))),dx=d.mul(x),dv=d.mul(v);
			s0=s0.add(d);s1=s1.add(dx);s2=s2.add(dv);s3=d.fma(c,s3);s4=d.fma(q,s4);s5=dv.fma(v,s5);s6=dx.fma(v,s6);s7=dv.fma(q,s7);
		}
		m[0]=s0.reduceLanes(ADD);m[1]=s1.reduceLanes(ADD);m[2]=s2.reduceLanes(ADD);m[3]=s3.reduceLanes(ADD);
		m[4]=s4.reduceLanes(ADD);m[5]=s5.reduceLanes(ADD);m[6]=s6.reduceLanes(ADD);m[7]=s7.reduceLanes(ADD);
		if (i<lo+n) addOne(cx[i],cy[i],cz[i],1-a*w[i],m);
	}
	private static void addOne(double x,double v,double c,double d,double[] m) {
		double q=x*x+v*v+c*c;
		m[0]+=d;m[1]+=d*x;m[2]+=d*v;m[3]+=d*c;m[4]+=d*q;m[5]+=d*v*v;m[6]+=d*x*v;m[7]+=d*v*q;
	}

	/** om[i] = a w g(c), g = f_local/f_global */
	static void toLocal(double[] cx,double[] cy,double[] cz,double[] w,int lo,int n,double a,double al,double bx,double by,double bz,double ga,double[] om) {
		final DoubleVector A=DoubleVector.broadcast(D,a),X=DoubleVector.broadcast(D,bx),Y=DoubleVector.broadcast(D,by),Z=DoubleVector.broadcast(D,bz),G=DoubleVector.broadcast(D,ga),L=DoubleVector.broadcast(D,al);
		for (int i=0;i<n;i+=2) {
			DoubleVector x=DoubleVector.fromArray(D,cx,lo+i),v=DoubleVector.fromArray(D,cy,lo+i),c=DoubleVector.fromArray(D,cz,lo+i);
			DoubleVector q=x.fma(G,X).fma(x,v.fma(G,Y).fma(v,c.fma(G,Z).fma(c,L)));
			FastMath.exp(q).mul(DoubleVector.fromArray(D,w,lo+i).mul(A)).intoArray(om,i);
		}
	}
	/** w[lo+i] = om[i]/g(c); returns the sum of the results */
	static double toGlobal(double[] cx,double[] cy,double[] cz,double[] om,int lo,int n,double al,double bx,double by,double bz,double ga,double[] w) {
		final DoubleVector X=DoubleVector.broadcast(D,-bx),Y=DoubleVector.broadcast(D,-by),Z=DoubleVector.broadcast(D,-bz),G=DoubleVector.broadcast(D,-ga),L=DoubleVector.broadcast(D,-al);
		DoubleVector s=DoubleVector.zero(D);
		int i=0;
		for (;i<n-1;i+=2) {
			DoubleVector x=DoubleVector.fromArray(D,cx,lo+i),v=DoubleVector.fromArray(D,cy,lo+i),c=DoubleVector.fromArray(D,cz,lo+i);
			DoubleVector q=x.fma(G,X).fma(x,v.fma(G,Y).fma(v,c.fma(G,Z).fma(c,L)));
			DoubleVector r=FastMath.exp(q).mul(DoubleVector.fromArray(D,om,i));
			r.intoArray(w,lo+i);s=s.add(r);
		}
		double sum=s.reduceLanes(ADD);
		if (i<n) {
			double x=cx[lo+i],v=cy[lo+i],c=cz[lo+i];
			sum+=w[lo+i]=om[i]*FastMath.exp(-(al+x*(bx+ga*x)+v*(by+ga*v)+c*(bz+ga*c)));
		}
		return sum;
	}

	/** free flight for one step: each particle goes to the next free slot e[b] of its new cell b; its weight is multiplied by f */
	static void fly(int lo,int n,double dt,double f,double[] y,double[] cx,double[] cy,double[] cz,double[] w,double[] Y,double[] X,double[] V,double[] Z,double[] W,int[] at,int[] e) {
		for (int i=lo;i<lo+n;i++) {
			double v=cy[i],h=y[i]+v*dt;
			int p=e[at[(int)h]]++;
			Y[p]=h;X[p]=cx[i];V[p]=v;Z[p]=cz[i];W[p]=w[i]*f;
		}
	}
	// ---------------------------------------------------------------- particles ordered by velocity bin (OrderedCollider)

	/**
	 * As scanRejections, but with global weights only; the local ones are w g(c), g = a0 exp(al + b.c + ga c^2), computed as they
	 * are needed.
	 */
	static int orderedRejections(long[] r,int at,int i,int m,int lo,int n,double mx,double[] cx,double[] cy,double[] cz,double[] w,double a0,double al,double bx,double by,double bz,double ga,double[] change) {
		final double imx=1/mx;
		double sum=change[0];
		for (;i<m;i++) {
			final long q=r[at+2*i];
			final int pa=lo+(int)(((q>>>32)*n)>>>32),pb=lo+(int)(((q&0xffffffffL)*n)>>>32);
			final double x=cx[pa],y=cy[pa],z=cz[pa],x2=cx[pb],y2=cy[pb],z2=cz[pb],dx=x-x2,dy=y-y2,dz=z-z2,v=Math.sqrt(dx*dx+dy*dy+dz*dz),p=v*imx;
			if ((r[at+2*i+1]>>>11)*0x1p-53<p) break;
			final double wa=a0*FastMath.exp(al+x*(bx+ga*x)+y*(by+ga*y)+z*(bz+ga*z))*w[pa],wb=a0*FastMath.exp(al+x2*(bx+ga*x2)+y2*(by+ga*y2)+z2*(bz+ga*z2))*w[pb];
			if (v>mx||wa*v>mx||wb*v>mx) break;
			if (pa!=pb) {
				final double f=p/(1-p),fa=(1-wb)*f,fb=(1-wa)*f;          // (1-w p)/(1-p) - 1
				sum+=w[pa]*fa+w[pb]*fb;
				w[pa]+=w[pa]*fa;w[pb]+=w[pb]*fb;
			}
		}
		change[0]=sum;
		return i;
	}

	/** all bits set for the first k of four numbers, k = 0 ... 3 */
	private static final long[] FIRST={0,0,0,0, -1,0,0,0, -1,-1,0,0, -1,-1,-1,0};
	/**
	 * Looks for velocities closer than sqrt(e2) to (x0,y0,z0) in slots from ... to-1, four at a time. Blocks that contain one are
	 * added to block (first slot) and mask (four numbers, negative for a neighbour), from index m on. Returns the new m.
	 */
	static int ballBlocks(double[] cx,double[] cy,double[] cz,int from,int to,double x0,double y0,double z0,double e2,int[] block,double[] mask,int m) {
		final DoubleVector A=DoubleVector.broadcast(D,x0),B=DoubleVector.broadcast(D,y0),C=DoubleVector.broadcast(D,z0),E=DoubleVector.broadcast(D,-e2);
		int j=from;
		for (;j<to-3;j+=4) {
			DoubleVector x=DoubleVector.fromArray(D,cx,j).sub(A),y=DoubleVector.fromArray(D,cy,j).sub(B),z=DoubleVector.fromArray(D,cz,j).sub(C);
			final DoubleVector p=x.fma(x,y.fma(y,z.fma(z,E)));
			x=DoubleVector.fromArray(D,cx,j+2).sub(A);y=DoubleVector.fromArray(D,cy,j+2).sub(B);z=DoubleVector.fromArray(D,cz,j+2).sub(C);
			final DoubleVector q=x.fma(x,y.fma(y,z.fma(z,E)));
			p.intoArray(mask,4*m);q.intoArray(mask,4*m+2);block[m]=j;
			final LongVector o=p.reinterpretAsLongs().or(q.reinterpretAsLongs());
			m+=(int)((o.lane(0)|o.lane(1))>>>63);
		}
		// the last 0 to 3 slots: as above, with the others masked out
		final int k=4*(to-j);
		DoubleVector x=DoubleVector.fromArray(D,cx,j).sub(A),y=DoubleVector.fromArray(D,cy,j).sub(B),z=DoubleVector.fromArray(D,cz,j).sub(C);
		final LongVector p=x.fma(x,y.fma(y,z.fma(z,E))).reinterpretAsLongs().and(LongVector.fromArray(L,FIRST,k));
		x=DoubleVector.fromArray(D,cx,j+2).sub(A);y=DoubleVector.fromArray(D,cy,j+2).sub(B);z=DoubleVector.fromArray(D,cz,j+2).sub(C);
		final LongVector q=x.fma(x,y.fma(y,z.fma(z,E))).reinterpretAsLongs().and(LongVector.fromArray(L,FIRST,k+2));
		p.reinterpretAsDoubles().intoArray(mask,4*m);q.reinterpretAsDoubles().intoArray(mask,4*m+2);block[m]=j;
		final LongVector o=p.or(q);
		return m+(int)((o.lane(0)|o.lane(1))>>>63);
	}
	/** the neighbours themselves from the m blocks of ballBlocks into hit; returns their number */
	static int neighbours(int[] block,double[] mask,int m,int[] hit) {
		int n=0;
		for (int i=0;i<m;i++) {
			final int j=block[i];
			hit[n]=j;n+=(int)(Double.doubleToRawLongBits(mask[4*i])>>>63);
			hit[n]=j+1;n+=(int)(Double.doubleToRawLongBits(mask[4*i+1])>>>63);
			hit[n]=j+2;n+=(int)(Double.doubleToRawLongBits(mask[4*i+2])>>>63);
			hit[n]=j+3;n+=(int)(Double.doubleToRawLongBits(mask[4*i+3])>>>63);
		}
		return n;
	}

	/** adds the slots from ... to-1 whose particles leave the channel in this step to hit, from index m on; returns the new m */
	static int wallHits(double[] y,double[] cy,int from,int to,double dt,double low,double high,int[] hit,int m) {
		for (int i=from;i<to;i++) {double h=y[i]+cy[i]*dt;if (h<low||h>=high) hit[m++]=i;}
		return m;
	}

	/**
	 * Hands n particles that have finished their flight (heights h, velocities x, v, z, weights w times f) to the ordered engine:
	 * appended to its arrays from index k on, and put into the chain of their velocity bin.
	 */
	static void keep(int n,double[] h,double[] x,double[] v,double[] z,double[] w,double f,int k,double[] xy,double[] xx,double[] xv,double[] xz,double[] xw,int[] next,int[] head,byte[] binX,byte[] binY) {
		for (int i=0;i<n;i++,k++) {
			final double vx=x[i],vv=v[i];
			final int b=binX[OrderedCollider.index(vx)]*OrderedCollider.NY+binY[OrderedCollider.index(vv)];
			xy[k]=h[i];xx[k]=vx;xv[k]=vv;xz[k]=z[i];xw[k]=w[i]*f;
			next[k]=head[b];head[b]=k;
		}
	}
	/** puts the particles of one chain, starting with number i, into the next free slots of their cells */
	static void placeChain(int i,int[] next,double[] xy,double[] xx,double[] xv,double[] xz,double[] xw,double[] Y,double[] X,double[] V,double[] Z,double[] W,int[] at,int[] e) {
		for (;i>=0;i=next[i]) {
			final int p=e[at[(int)xy[i]]]++;
			Y[p]=xy[i];X[p]=xx[i];V[p]=xv[i];Z[p]=xz[i];W[p]=xw[i];
		}
	}
	/** free flight of velocity bin b in all cells; f[k] = factor for the weights of cell k */
	static void flyBin(int b,int bins,int K,int[] seg,double[] f,double dt,double[] y,double[] cx,double[] cy,double[] cz,double[] w,double[] Y,double[] X,double[] V,double[] Z,double[] W,int[] at,int[] e) {
		for (int k=0;k<K;k++) {
			final int to=seg[k*bins+b+1];
			final double g=f[k];
			for (int i=seg[k*bins+b];i<to;i++) {
				double v=cy[i],h=y[i]+v*dt;
				int p=e[at[(int)h]]++;
				Y[p]=h;X[p]=cx[i];V[p]=v;Z[p]=cz[i];W[p]=w[i]*g;
			}
		}
	}

	private static final long ONE=Double.doubleToRawLongBits(1.0);
	/**
	 * Points (y,z) on the unit circle from the low 32 bits of the random numbers r[p] ... r[p+n-1]; with x not null, points on the
	 * unit sphere, with x from the high 32 bits. No rejection: 30 bits give an angle in (-45, 45) degrees, one bit reflects the
	 * point in the y axis, one exchanges y and z. Together these cover the circle uniformly.
	 */
	static void circle(long[] r,int p,int n,double[] y,double[] z,int at) {
		final LongVector one=LongVector.broadcast(L,ONE),sign=LongVector.broadcast(L,Long.MIN_VALUE);
		final DoubleVector mid=DoubleVector.broadcast(D,1.5-0x1p-31),quarter=DoubleVector.broadcast(D,Math.PI/2);
		for (int i=0;i<n;i+=2) {
			final LongVector b=LongVector.fromArray(L,r,p+i);
			// bits 0-29 as a number in [1,2), centred
			final DoubleVector a=b.lanewise(LSHL,34).lanewise(LSHR,12).or(one).reinterpretAsDoubles().sub(mid).mul(quarter),q=a.mul(a);
			final LongVector c=FastMath.cos(q).reinterpretAsLongs().lanewise(XOR,b.lanewise(LSHL,32).and(sign)),s=FastMath.sin(a,q).reinterpretAsLongs();
			final LongVector t=c.lanewise(XOR,s).and(b.lanewise(LSHL,33).lanewise(ASHR,63));
			c.lanewise(XOR,t).reinterpretAsDoubles().intoArray(y,at+i);
			s.lanewise(XOR,t).reinterpretAsDoubles().intoArray(z,at+i);
		}
	}
	/** makes points on the unit sphere of points (y,z) on the circle, with x = 1-2u, u from the high 32 bits of the same random numbers */
	static void sphere(long[] r,int p,int n,double[] x,double[] y,double[] z,int at) {
		final LongVector one=LongVector.broadcast(L,ONE);
		final DoubleVector mid=DoubleVector.broadcast(D,1.5-0x1p-33);
		for (int i=0;i<n;i+=2) {
			final DoubleVector h=LongVector.fromArray(L,r,p+i).lanewise(LSHR,32).lanewise(LSHL,20).or(one).reinterpretAsDoubles().sub(mid);    // u - 1/2
			final DoubleVector f=h.mul(h).neg().add(0.25).lanewise(SQRT).mul(2);
			h.mul(-2).intoArray(x,at+i);
			DoubleVector.fromArray(D,y,at+i).mul(f).intoArray(y,at+i);
			DoubleVector.fromArray(D,z,at+i).mul(f).intoArray(z,at+i);
		}
	}

	/** V[4i], V[4i+1], V[4i+2] = velocity of particle i of the cell; V[4i+3] stays 0 */
	static void interleave(double[] cx,double[] cy,double[] cz,int lo,int n,double[] V) {
		for (int i=0;i<n;i++) {V[4*i]=cx[lo+i];V[4*i+1]=cy[lo+i];V[4*i+2]=cz[lo+i];}
	}

	/**
	 * Collisions of the velocities alone: candidates 0 ... m-1 with random numbers r[at], ... in a cell of n particles with
	 * velocities V. Writes both particles and p=v/MX of every candidate to pair, prob (from index c), the numbers of the
	 * colliding ones to hits (from h) and the new velocities to vx, vy, vz (from nv). Stops before a pair with v > MX.
	 * Returns (candidates done) x 2^32 + collisions.
	 */
	static long velocities(long[] r,int at,int m,int n,double mx,double[] V,int[] pair,double[] prob,int c,int first,
			int[] hits,int h,double[] vx,double[] vy,double[] vz,int nv,double[] ex,double[] ey,double[] ez,int d) {
		final double mx2=mx*mx*0x1p-106;
		final int h0=h;
		int i=0;
		for (;i<m;i++) {
			final long q=r[at+2*i];
			final int a=(int)(((q>>>32)*n)>>>32),b=(int)(((q&0xffffffffL)*n)>>>32);
			final DoubleVector s=DoubleVector.fromArray(D,V,4*a).sub(DoubleVector.fromArray(D,V,4*b)),t=DoubleVector.fromArray(D,V,4*a+2).sub(DoubleVector.fromArray(D,V,4*b+2));
			final double v2=t.fma(t,s.mul(s)).reduceLanes(ADD),u=r[at+2*i+1]>>>11;
			pair[c+i]=a<<16|b;prob[c+i]=v2;
			if (u*u*mx2<v2) {                       // u/2^53 < v/MX
				if (v2>mx*mx) break;
				final double f=0.5*Math.sqrt(v2),gx=0.5*(V[4*a]+V[4*b]),gy=0.5*(V[4*a+1]+V[4*b+1]),gz=0.5*(V[4*a+2]+V[4*b+2]),x=f*ex[d],y=f*ey[d],z=f*ez[d];
				vx[nv]=V[4*a]=gx+x;vy[nv]=V[4*a+1]=gy+y;vz[nv]=V[4*a+2]=gz+z;
				vx[nv+1]=V[4*b]=gx-x;vy[nv+1]=V[4*b+1]=gy-y;vz[nv+1]=V[4*b+2]=gz-z;
				nv+=2;d++;hits[h++]=first+i;
			}
		}
		// v^2 -> v/MX
		final DoubleVector I1=DoubleVector.broadcast(D,1/mx);
		for (int j=c;j<c+i;j+=2) DoubleVector.fromArray(D,prob,j).lanewise(SQRT).mul(I1).intoArray(prob,j);
		return (long)i<<32|(h-h0);
	}

	/** points (a,b) of the unit circle times sqrt(e), e exponential with mean 1: normal numbers with variance 1/2 (Box and Muller) */
	static void normals(int n,double[] a,double[] b,double[] e) {
		for (int i=0;i<n;i+=2) {
			final DoubleVector f=DoubleVector.fromArray(D,e,i).lanewise(SQRT);
			DoubleVector.fromArray(D,a,i).mul(f).intoArray(a,i);
			DoubleVector.fromArray(D,b,i).mul(f).intoArray(b,i);
		}
	}
	/** m exponential numbers with mean 1 into e[j] ... */
	static void exponentials(long[] r,int m,double[] e,int j) {
		final LongVector one=LongVector.broadcast(L,ONE);
		final DoubleVector two=DoubleVector.broadcast(D,2);
		for (int i=0;i<m;i+=2) {
			// 52 random bits as a number in [1,2), then 2 - it is uniform on (0,1]
			DoubleVector u=two.sub(LongVector.fromArray(L,r,i).lanewise(LSHR,12).or(one).reinterpretAsDoubles());
			FastMath.log(u).neg().intoArray(e,j+i);
		}
	}
	/**
	 * New velocities, heights and weights of n particles re-emitted at height yw by a wall with speed u and temperature th; side
	 * = +1 for the bottom, -1 for the top. In: the random numbers of Rng.wall in x, z, e1, v; heights h at which the particles
	 * would have arrived without the wall, from h[lo] on, with normal velocities cy. Out: x, v, z, height in y, weight in w.
	 * Returns the sum of the weights.
	 */
	static double wall(int n,double yw,double side,double u,double th,double[] h,double[] cy,int lo,double[] x,double[] v,double[] z,double[] e1,double[] y,double[] w) {
		final double root=Math.sqrt(th);
		final DoubleVector R=DoubleVector.broadcast(D,root),U=DoubleVector.broadcast(D,u),S=DoubleVector.broadcast(D,side*root),Y=DoubleVector.broadcast(D,yw),A=DoubleVector.broadcast(D,1-th),B=DoubleVector.broadcast(D,-2*u),C=DoubleVector.broadcast(D,u*u);
		for (int i=0;i<n;i+=2) {
			DoubleVector c=DoubleVector.fromArray(D,x,i).fma(R,U),e=DoubleVector.fromArray(D,v,i),t=e.lanewise(SQRT).mul(S);
			// f_global/f_wall sqrt(th) = th^2 exp(|c-u|^2/th - |c|^2), and |c|^2 = |c-u|^2 + 2 u cx - u^2
			FastMath.exp(e.add(DoubleVector.fromArray(D,e1,i)).fma(A,c.fma(B,C))).mul(th*th).intoArray(w,i);
			// the time left is (distance beyond the wall)/(old normal velocity)
			t.fma(DoubleVector.fromArray(D,h,lo+i).sub(Y).div(DoubleVector.fromArray(D,cy,lo+i)),Y).intoArray(y,i);
			c.intoArray(x,i);t.intoArray(v,i);
			DoubleVector.fromArray(D,z,i).mul(R).intoArray(z,i);
		}
		double sum=0;
		for (int i=0;i<n;i++) sum+=w[i];
		return sum;
	}

	static double relativeSpeed(double[] cx,double[] cy,double[] cz,int a,int b) {
		final double x=cx[a]-cx[b],y=cy[a]-cy[b],z=cz[a]-cz[b];
		return Math.sqrt(x*x+y*y+z*z);
	}
	/**
	 * Weight changes of the rejected candidates c ... stop-1; the weight of particle i is W[place[i]]. Returns stop, or earlier the first candidate with
	 * max(w_A,w_B) v > MX, which is not done.
	 */
	static int reject(int[] pair,double[] prob,int c,int stop,int[] place,double[] W) {
		for (;c<stop;c++) {
			final int ab=pair[c],a=place[ab>>>16],b=place[ab&0xffff];
			final double p=-prob[c],wa=W[a],wb=W[b],fa=Math.fma(wb,p,1),fb=Math.fma(wa,p,1),f=1/(1+p);
			if (fa<0||fb<0) break;
			W[a]=wa*fa*f;W[b]=wb*fb*f;
		}
		return c;
	}

	// ---------------------------------------------------------------- velocity grid of GridCollider

	private static final double MAGIC=6755399441055744.0;      // 1.5 x 2^52: adding it rounds to an integer, which is then in the low bits
	/**
	 * Position in the grid table of the m velocities from "from" on, into key[first] ..., and how many there are at each.
	 * Column = v/eps rounded to an integer, limited to -g ... g; pieces in cz likewise with eps/PZ and -gz ... gz.
	 * So two velocities closer than eps are at most one column and PZ pieces apart.
	 */
	static void keys(double[] vx,double[] vy,double[] vz,int from,int m,double sc,int g,double sz,int gz,int H,int len,int origin,long[] key,int first,char[] count) {
		final DoubleVector S=DoubleVector.broadcast(D,sc),SZ=DoubleVector.broadcast(D,sz),R=DoubleVector.broadcast(D,MAGIC),TOP=DoubleVector.broadcast(D,g),LOW=DoubleVector.broadcast(D,-g),TZ=DoubleVector.broadcast(D,gz),LZ=DoubleVector.broadcast(D,-gz);
		final DoubleVector A=DoubleVector.broadcast(D,(double)H*len),B=DoubleVector.broadcast(D,len),O=DoubleVector.broadcast(D,origin+MAGIC);
		for (int i=0;i<m;i+=2) {
			DoubleVector a=DoubleVector.fromArray(D,vx,from+i).fma(S,R).sub(R).max(LOW).min(TOP),b=DoubleVector.fromArray(D,vy,from+i).fma(S,R).sub(R).max(LOW).min(TOP),c=DoubleVector.fromArray(D,vz,from+i).fma(SZ,R).sub(R).max(LZ).min(TZ);
			a.fma(A,b.fma(B,c.add(O))).reinterpretAsLongs().intoArray(key,first+i);
		}
		for (int i=0;i<m;i++) count[(int)key[first+i]]++;
	}

	/** where the weight of slot p is in the array of the grid: slots go in pairs x0 x1 y0 y1 z0 z1 w0 w1, one cache line each */
	static int place(int p) {return 4*p-3*(p&1)+GridCollider.W;}

	/** the n velocities from lo on and their weights into their slots of the grid array P; place[i] = where the weight of particle i is */
	static void scatter(double[] cx,double[] cy,double[] cz,double[] w,int lo,int n,long[] key,char[] table,double[] P,int[] place) {
		for (int i=0;i<n;i++) {
			final int p=table[(int)key[i]]++,q=4*p-3*(p&1)+GridCollider.W;
			P[q-6]=cx[lo+i];P[q-4]=cy[lo+i];P[q-2]=cz[lo+i];P[q]=w[i];place[i]=q;
		}
	}
	/** slots for m velocities that do not exist yet */
	static void scatterUnborn(double[] vy,double[] vz,int m,long[] key,int first,char[] table,double[] P,int[] place) {
		for (int i=0;i<m;i++) {
			final int p=table[(int)key[first+i]]++,q=4*p-3*(p&1)+GridCollider.W;
			P[q-6]=GridCollider.FAR;P[q-4]=vy[i];P[q-2]=vz[i];place[i]=q;
		}
	}

	/**
	 * Small cells: candidates i ... m-1 (random numbers from r[at] on) as long as they are rejected and do not raise MX. Returns the
	 * first that is not done, or m. Updates local weights om and global weights w; change[0] collects the change of the sum of w.
	 */
	static int scanRejections(long[] r,int at,int i,int m,int lo,int n,double mx,double[] cx,double[] cy,double[] cz,double[] om,double[] w,double[] change) {
		final double imx=1/mx;
		double sum=change[0];
		for (;i<m;i++) {
			final long q=r[at+2*i];
			final int a=(int)(((q>>>32)*n)>>>32),b=(int)(((q&0xffffffffL)*n)>>>32),pa=lo+a,pb=lo+b;
			final double dx=cx[pa]-cx[pb],dy=cy[pa]-cy[pb],dz=cz[pa]-cz[pb],v=Math.sqrt(dx*dx+dy*dy+dz*dz),wa=om[a],wb=om[b],p=v*imx;
			if ((r[at+2*i+1]>>>11)*0x1p-53<p||v>mx||wa*v>mx||wb*v>mx) break;
			final double f=1/(1-p),fa=(1-wb*p)*f,fb=(1-wa*p)*f;
			om[a]=wa*fa;om[b]=wb*fb;
			if (a!=b) {
				final double ga=w[pa],gb=w[pb];
				sum+=ga*(fa-1)+gb*(fb-1);
				w[pa]=ga*fa;w[pb]=gb*fb;
			}
		}
		change[0]=sum;
		return i;
	}

	/**
	 * Mean of om over the particles of a small cell (slots lo ... lo+n-1, weights om[0] ...) closer than sqrt(e2) to particle i,
	 * itself included. The three slots after the last particle must be far away.
	 */
	static double scanMean(double[] cx,double[] cy,double[] cz,double[] om,int lo,int n,int i,double e2) {
		final DoubleVector A=DoubleVector.broadcast(D,cx[lo+i]),B=DoubleVector.broadcast(D,cy[lo+i]),C=DoubleVector.broadcast(D,cz[lo+i]),E=DoubleVector.broadcast(D,-e2);
		DoubleVector sum=DoubleVector.zero(D),sum2=sum;
		LongVector num=LongVector.zero(L),num2=num;
		for (int j=0;j<n;j+=4) {
			final int k=lo+j&0xffffff;                          // see ballMean
			DoubleVector x=DoubleVector.fromArray(D,cx,k).sub(A),y=DoubleVector.fromArray(D,cy,k).sub(B),z=DoubleVector.fromArray(D,cz,k).sub(C);
			LongVector in=x.fma(x,y.fma(y,z.fma(z,E))).reinterpretAsLongs().lanewise(ASHR,63);
			sum=sum.add(DoubleVector.fromArray(D,om,j).reinterpretAsLongs().and(in).reinterpretAsDoubles());num=num.add(in);
			x=DoubleVector.fromArray(D,cx,k+2).sub(A);y=DoubleVector.fromArray(D,cy,k+2).sub(B);z=DoubleVector.fromArray(D,cz,k+2).sub(C);
			in=x.fma(x,y.fma(y,z.fma(z,E))).reinterpretAsLongs().lanewise(ASHR,63);
			sum2=sum2.add(DoubleVector.fromArray(D,om,j+2).reinterpretAsLongs().and(in).reinterpretAsDoubles());num2=num2.add(in);
		}
		sum=sum.add(sum2);num=num.add(num2);
		return -(sum.lane(0)+sum.lane(1))/(num.lane(0)+num.lane(1));
	}

	private static final IntVector FOUR=IntVector.fromArray(I,new int[]{0,16,32,48},0),FOUR2=FOUR.add(64);
	/**
	 * Mean weight of the velocities closer than sqrt(e2) to the one whose weight is at P[s] and whose table position is home.
	 * First the list of blocks of four slots to look at, then one loop over them: like this there is one unpredictable
	 * branch per search instead of one per column. A block may contain up to one slot before and three after the wanted
	 * stretch; those are empty or too far in cz. The sign bit of |c-c0|^2-e2, spread over the word, selects weights and counts.
	 */
	static double ballMean(double[] P,char[] table,int home,int[] around,int PZ,double e2,int s,int[] blocks) {
		int m=0;
		for (int r=0;r<9;r++) {
			final int e=home+around[r],p=table[e-PZ-1]&-2,q=4*p+GridCollider.W-6,nb=table[e+PZ]-p+3>>2;
			final IntVector v=IntVector.broadcast(I,q);
			v.add(FOUR).intoArray(blocks,m);v.add(FOUR2).intoArray(blocks,m+4);
			if (nb>8) for (int t=8;t<nb;t++) blocks[m+t]=q+16*t;
			m+=nb;
		}
		final DoubleVector A=DoubleVector.broadcast(D,P[s-6]),B=DoubleVector.broadcast(D,P[s-4]),C=DoubleVector.broadcast(D,P[s-2]),E=DoubleVector.broadcast(D,-e2);
		DoubleVector sum=DoubleVector.zero(D),sum2=sum;
		LongVector num=LongVector.zero(L),num2=num;
		for (int t=0;t<m;t++) {
			final int q=blocks[t]&0xffffff;            // the mask tells the compiler that q+14 cannot overflow, which saves two instructions per load
			DoubleVector x=DoubleVector.fromArray(D,P,q).sub(A),y=DoubleVector.fromArray(D,P,q+2).sub(B),z=DoubleVector.fromArray(D,P,q+4).sub(C);
			LongVector in=x.fma(x,y.fma(y,z.fma(z,E))).reinterpretAsLongs().lanewise(ASHR,63);
			sum=sum.add(DoubleVector.fromArray(D,P,q+6).reinterpretAsLongs().and(in).reinterpretAsDoubles());num=num.add(in);
			x=DoubleVector.fromArray(D,P,q+8).sub(A);y=DoubleVector.fromArray(D,P,q+10).sub(B);z=DoubleVector.fromArray(D,P,q+12).sub(C);
			in=x.fma(x,y.fma(y,z.fma(z,E))).reinterpretAsLongs().lanewise(ASHR,63);
			sum2=sum2.add(DoubleVector.fromArray(D,P,q+14).reinterpretAsLongs().and(in).reinterpretAsDoubles());num2=num2.add(in);
		}
		sum=sum.add(sum2);num=num.add(num2);
		return -(sum.lane(0)+sum.lane(1))/(num.lane(0)+num.lane(1));
	}
}
