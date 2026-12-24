package fastvr;

import jdk.incubator.vector.*;
import static jdk.incubator.vector.VectorOperators.*;

/*
 * The coefficients of ln, sin and cos and the way ln is put together are those of fdlibm, whose notice is:
 *
 * Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
 * Developed at SunSoft, a Sun Microsystems, Inc. business.
 * Permission to use, copy, modify, and distribute this software is freely granted, provided that this notice is preserved.
 */

/** exp as 2^n times a polynomial in the remainder (relative error below 5e-16 for |x| < 700), natural logarithm, sine and cosine */
final class FastMath {
	private static final VectorSpecies<Double> D=DoubleVector.SPECIES_128;
	private static final double LN2H=0.693147180369123816490,LN2L=1.90821492927058770002e-10,LOG2E=1.4426950408889634,MAGIC=6755399441055744.0;
	private static final double C3=1/6.,C4=1/24.,C5=1/120.,C6=1/720.,C7=1/5040.,C8=1/40320.,C9=1/362880.,C10=1/3628800.,C11=1/39916800.,C12=1/479001600.;

	static double exp(double x) {
		double t=x*LOG2E+MAGIC,n=t-MAGIC;
		double r=Math.fma(-n,LN2L,Math.fma(-n,LN2H,x));
		double p=Math.fma(C12,r,C11);
		p=Math.fma(p,r,C10);p=Math.fma(p,r,C9);p=Math.fma(p,r,C8);p=Math.fma(p,r,C7);p=Math.fma(p,r,C6);p=Math.fma(p,r,C5);
		p=Math.fma(p,r,C4);p=Math.fma(p,r,C3);p=Math.fma(p,r,0.5);p=Math.fma(p,r,1);p=Math.fma(p,r,1);
		return Double.longBitsToDouble(Double.doubleToRawLongBits(p)+(Double.doubleToRawLongBits(t)<<52));
	}
	static DoubleVector c(double x) {return DoubleVector.broadcast(D,x);}
	static DoubleVector exp(DoubleVector x) {
		DoubleVector t=x.fma(c(LOG2E),c(MAGIC)),n=t.sub(MAGIC);
		DoubleVector r=n.fma(c(-LN2L),n.fma(c(-LN2H),x));
		DoubleVector p=r.fma(c(C12),c(C11));
		p=p.fma(r,c(C10));p=p.fma(r,c(C9));p=p.fma(r,c(C8));p=p.fma(r,c(C7));p=p.fma(r,c(C6));p=p.fma(r,c(C5));
		p=p.fma(r,c(C4));p=p.fma(r,c(C3));p=p.fma(r,c(0.5));p=p.fma(r,c(1.0));p=p.fma(r,c(1.0));
		return p.reinterpretAsLongs().add(t.reinterpretAsLongs().lanewise(LSHL,52)).reinterpretAsDoubles();
	}

	private static final VectorSpecies<Long> L=LongVector.SPECIES_128;
	private static final long ROOT_HALF=0x3FE6A09E667F3BCDL;
	private static final double L1=6.666666666666735130e-01,L2=3.999999999940941908e-01,L3=2.857142874366239149e-01,L4=2.222219843214978396e-01,L5=1.818357216161805012e-01,L6=1.531383769920937332e-01,L7=1.479819860511658591e-01;
	/** ln(x) for normal positive x: x = 2^e m with m between sqrt(1/2) and sqrt(2), ln m by the polynomial of fdlibm; relative error below 5e-16 */
	static DoubleVector log(DoubleVector x) {
		LongVector b=x.reinterpretAsLongs(),e=b.sub(ROOT_HALF).lanewise(ASHR,52);
		DoubleVector f=b.sub(e.lanewise(LSHL,52)).reinterpretAsDoubles().sub(1);
		DoubleVector k=e.add(Double.doubleToRawLongBits(MAGIC)).reinterpretAsDoubles().sub(MAGIC);      // e as a double
		DoubleVector s=f.div(f.add(2)),z=s.mul(s),h=f.mul(f).mul(0.5);
		DoubleVector p=z.fma(c(L7),c(L6));
		p=p.fma(z,c(L5));p=p.fma(z,c(L4));p=p.fma(z,c(L3));p=p.fma(z,c(L2));p=p.fma(z,c(L1)).mul(z);
		// k ln2 - ((h - (s (h + R) + k ln2_low)) - f)
		return k.mul(LN2H).sub(h.sub(s.mul(h.add(p)).add(k.mul(LN2L))).sub(f));
	}

	/** sin(x) and cos(x) for |x| <= pi/4, polynomials of fdlibm; z = x^2 */
	static DoubleVector sin(DoubleVector x,DoubleVector z) {
		DoubleVector p=z.fma(c(1.58969099521155010221e-10),c(-2.50507602534068634195e-08));
		p=p.fma(z,c(2.75573137070700676789e-06));p=p.fma(z,c(-1.98412698298579493134e-04));p=p.fma(z,c(8.33333333332248946124e-03));p=p.fma(z,c(-1.66666666666666324348e-01));
		return p.mul(z).fma(x,x);
	}
	static DoubleVector cos(DoubleVector z) {
		DoubleVector p=z.fma(c(-1.13596475577881948265e-11),c(2.08757232129817482790e-09));
		p=p.fma(z,c(-2.75573143513906633035e-07));p=p.fma(z,c(2.48015872894767294178e-05));p=p.fma(z,c(-1.38888888888741095749e-03));p=p.fma(z,c(4.16666666666666019037e-02));p=p.fma(z,c(-0.5));
		return p.fma(z,c(1.0));
	}

	// ---------------------------------------------------------------- single precision
	private static final VectorSpecies<Float> F=FloatVector.SPECIES_128;
	/** 1.5 x 2^23: adding it rounds to an integer, which is then in the low bits */
	static final float MAGICF=12582912f;
	static FloatVector c(float x) {return FloatVector.broadcast(F,x);}
	/** exp, relative error below 1e-7 (coefficients of Cephes' expf); x is limited to -87 ... 87, the range of the numbers */
	static FloatVector exp(FloatVector x) {
		x=x.max(c(-87f)).min(c(87f));
		FloatVector t=x.fma(c(1.44269504088896341f),c(MAGICF)),n=t.sub(MAGICF);
		FloatVector r=n.fma(c(2.12194440e-4f),n.fma(c(-0.693359375f),x));
		FloatVector p=r.fma(c(1.9875691500E-4f),c(1.3981999507E-3f));
		p=p.fma(r,c(8.3333456066E-3f));p=p.fma(r,c(4.1665795894E-2f));p=p.fma(r,c(1.6666665459E-1f));p=p.fma(r,c(5.0000001201E-1f));p=p.fma(r,c(1f));p=p.fma(r,c(1f));
		return p.reinterpretAsInts().add(t.reinterpretAsInts().lanewise(LSHL,23)).reinterpretAsFloats();
	}
	/** sum of the four numbers, in double */
	static double sum(FloatVector v) {return (double)v.lane(0)+v.lane(1)+v.lane(2)+v.lane(3);}
}
