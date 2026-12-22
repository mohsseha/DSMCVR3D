package fastvr;

import jdk.incubator.vector.*;
import static jdk.incubator.vector.VectorOperators.*;

/**
 * The loops over particles of the plain DSMC mode, in both precisions. A particle is a record of four numbers, cx, cy, cz and
 * height: two vectors in double, one in single precision. Like Passes they must not be inlined into their callers.
 */
final class PassesP {
	static final VectorSpecies<Double> D=DoubleVector.SPECIES_128;
	static final VectorSpecies<Long> L=LongVector.SPECIES_128;
	static final VectorSpecies<Float> F=FloatVector.SPECIES_128;
	static final VectorSpecies<Integer> I=IntVector.SPECIES_128;

	/**
	 * Sums of 1, cx, cy, cz, c^2, cy^2, cx cy, cy c^2 over records lo ... lo+n-1. Two particles at a time (four in single
	 * precision), each with sums of its own: the additions would otherwise wait for each other. The sums that contain the
	 * height are not used. Up to one (three) records after the last must be zero.
	 */
	static void moments(double[] R,int lo,int n,double[] m) {
		DoubleVector z=DoubleVector.zero(D),s1=z,s2=z,q1=z,q2=z,f1=z,g1=z,g2=z,S1=z,S2=z,Q1=z,Q2=z,F1=z,G1=z,G2=z;
		for (int i=lo;i<lo+n;i+=2) {
			final int r=4*i&0x3ffffff;
			DoubleVector a=DoubleVector.fromArray(D,R,r),b=DoubleVector.fromArray(D,R,r+2),v=DoubleVector.broadcast(D,R[r+1]),aa=a.mul(a),bb=b.mul(b);
			s1=s1.add(a);s2=s2.add(b);q1=q1.add(aa);q2=q2.add(bb);f1=a.fma(v,f1);g1=aa.fma(v,g1);g2=bb.fma(v,g2);
			a=DoubleVector.fromArray(D,R,r+4);b=DoubleVector.fromArray(D,R,r+6);v=DoubleVector.broadcast(D,R[r+5]);aa=a.mul(a);bb=b.mul(b);
			S1=S1.add(a);S2=S2.add(b);Q1=Q1.add(aa);Q2=Q2.add(bb);F1=a.fma(v,F1);G1=aa.fma(v,G1);G2=bb.fma(v,G2);
		}
		s1=s1.add(S1);s2=s2.add(S2);q1=q1.add(Q1);q2=q2.add(Q2);f1=f1.add(F1);g1=g1.add(G1);g2=g2.add(G2);
		m[0]=n;m[1]=s1.lane(0);m[2]=s1.lane(1);m[3]=s2.lane(0);
		m[4]=q1.lane(0)+q1.lane(1)+q2.lane(0);m[5]=q1.lane(1);m[6]=f1.lane(0);m[7]=g1.lane(0)+g1.lane(1)+g2.lane(0);
	}
	static void moments(float[] R,int lo,int n,double[] m) {
		FloatVector z=FloatVector.zero(F),s=z,q=z,f=z,g=z,s1=z,q1=z,f1=z,g1=z,s2=z,q2=z,f2=z,g2=z,s3=z,q3=z,f3=z,g3=z;
		for (int i=lo;i<lo+n;i+=4) {
			final int r=4*i&0x3ffffff;
			FloatVector a=FloatVector.fromArray(F,R,r),v=FloatVector.broadcast(F,R[r+1]),aa=a.mul(a);
			s=s.add(a);q=q.add(aa);f=a.fma(v,f);g=aa.fma(v,g);
			a=FloatVector.fromArray(F,R,r+4);v=FloatVector.broadcast(F,R[r+5]);aa=a.mul(a);
			s1=s1.add(a);q1=q1.add(aa);f1=a.fma(v,f1);g1=aa.fma(v,g1);
			a=FloatVector.fromArray(F,R,r+8);v=FloatVector.broadcast(F,R[r+9]);aa=a.mul(a);
			s2=s2.add(a);q2=q2.add(aa);f2=a.fma(v,f2);g2=aa.fma(v,g2);
			a=FloatVector.fromArray(F,R,r+12);v=FloatVector.broadcast(F,R[r+13]);aa=a.mul(a);
			s3=s3.add(a);q3=q3.add(aa);f3=a.fma(v,f3);g3=aa.fma(v,g3);
		}
		s=s.add(s1).add(s2.add(s3));q=q.add(q1).add(q2.add(q3));f=f.add(f1).add(f2.add(f3));g=g.add(g1).add(g2.add(g3));
		m[0]=n;m[1]=s.lane(0);m[2]=s.lane(1);m[3]=s.lane(2);
		m[4]=(double)q.lane(0)+q.lane(1)+q.lane(2);m[5]=q.lane(1);m[6]=f.lane(0);m[7]=(double)g.lane(0)+g.lane(1)+g.lane(2);
	}

	/** free flight for one step: each particle goes to the next free slot e[b] of its new cell b */
	static void fly(int lo,int n,double dt,double[] R,double[] R2,int[] at,int[] e) {
		for (int i=lo;i<lo+n;i++) {
			final int r=4*i;
			final double h=R[r+3]+R[r+1]*dt;
			final int q=4*(e[at[(int)h]]++);
			DoubleVector.fromArray(D,R,r).intoArray(R2,q);
			R2[q+2]=R[r+2];R2[q+3]=h;
		}
	}
	static void fly(int lo,int n,float dt,float[] R,float[] R2,int[] at,int[] e) {
		for (int i=lo;i<lo+n;i++) {
			final int r=4*i;
			final float h=R[r+3]+R[r+1]*dt;
			final int q=4*(e[at[(int)h]]++);
			FloatVector.fromArray(F,R,r).intoArray(R2,q);
			R2[q+3]=h;
		}
	}

	/** direction records from three arrays */
	static void records(double[] x,double[] y,double[] z,int from,int to,double[] E) {
		for (int i=from;i<to;i++) {E[4*i]=x[i];E[4*i+1]=y[i];E[4*i+2]=z[i];}
	}
	static void records(double[] x,double[] y,double[] z,int from,int to,float[] E) {
		for (int i=from;i<to;i++) {E[4*i]=(float)x[i];E[4*i+1]=(float)y[i];E[4*i+2]=(float)z[i];}
	}

	/**
	 * Candidates i ... m-1 of a cell (random numbers from r[at] on, particles lo ... lo+n-1); new velocities at once, directions
	 * from record d of E on, whose fourth number is 0. One candidate in four collides at the start value of MX, which no
	 * branch predictor can guess. So every candidate computes its collision, and a mask decides whether it is added.
	 * Stops before a pair with v > MX. Returns (index of the next candidate) x 2^32 + collisions.
	 */
	static long collisions(long[] r,int at,int i,int m,int lo,int n,double mx,double[] R,double[] E,int d) {
		final double top=mx*mx,mx2=top*0x1p-106;
		final DoubleVector half=DoubleVector.broadcast(D,-0.5);
		final double[] keep=KEEP;
		final DoubleVector notHeight=DoubleVector.fromArray(D,keep,0);
		final int d0=d;
		for (;i<m;i++) {
			final long q=r[at+2*i];
			final int a=lo+(int)(((q>>>32)*n)>>>32)&0xffffff,b=lo+(int)(((q&0xffffffffL)*n)>>>32)&0xffffff,e=d&0xffff;
			final DoubleVector a1=DoubleVector.fromArray(D,R,4*a),a2=DoubleVector.fromArray(D,R,4*a+2),b1=DoubleVector.fromArray(D,R,4*b),b2=DoubleVector.fromArray(D,R,4*b+2);
			final DoubleVector s=a1.sub(b1),t=a2.sub(b2).mul(notHeight);
			final double v2=t.fma(t,s.mul(s)).reduceLanes(ADD),u=r[at+2*i+1]>>>11;
			if (v2>top) break;
			final long hit=Double.doubleToRawLongBits(u*u*mx2-v2)>>63;                   // -1 if u/2^53 < v/MX
			final DoubleVector h=DoubleVector.broadcast(D,0.5*Math.sqrt(v2));
			final LongVector k=LongVector.broadcast(L,hit);
			// change of the velocity of a: half the new relative velocity minus half the old one
			final DoubleVector x=DoubleVector.fromArray(D,E,4*e).fma(h,s.mul(half)).reinterpretAsLongs().and(k).reinterpretAsDoubles();
			final DoubleVector y=DoubleVector.fromArray(D,E,4*e+2).fma(h,t.mul(half)).reinterpretAsLongs().and(k).reinterpretAsDoubles();
			a1.add(x).intoArray(R,4*a);a2.add(y).intoArray(R,4*a+2);
			b1.sub(x).intoArray(R,4*b);b2.sub(y).intoArray(R,4*b+2);
			d-=(int)hit;
		}
		return (long)i<<32|(d-d0);
	}
	private static final double[] KEEP={1,0};
	private static final float[] KEEPF={1,1,1,0};

	static long collisions(long[] r,int at,int i,int m,int lo,int n,double mx,float[] R,float[] E,int d) {
		final float top=(float)(mx*mx),mx2=(float)(mx*mx*0x1p-106);
		final FloatVector notHeight=FloatVector.fromArray(F,KEEPF,0);
		final int d0=d;
		for (;i<m;i++) {
			final long q=r[at+2*i];
			final int a=lo+(int)(((q>>>32)*n)>>>32)&0xffffff,b=lo+(int)(((q&0xffffffffL)*n)>>>32)&0xffffff,e=d&0xffff;
			final FloatVector a1=FloatVector.fromArray(F,R,4*a),b1=FloatVector.fromArray(F,R,4*b),s=a1.sub(b1).mul(notHeight);
			final float v2=s.mul(s).reduceLanes(ADD),u=r[at+2*i+1]>>>11;
			if (v2>=top) break;
			final int hit=Float.floatToRawIntBits(u*mx2*u-v2)>>31;
			final FloatVector x=FloatVector.fromArray(F,E,4*e).fma(FloatVector.broadcast(F,0.5f*(float)Math.sqrt(v2)),s.mul(-0.5f)).reinterpretAsInts().and(IntVector.broadcast(I,hit)).reinterpretAsFloats();
			a1.add(x).intoArray(R,4*a);
			b1.sub(x).intoArray(R,4*b);
			d-=hit;
		}
		return (long)i<<32|(d-d0);
	}
}
