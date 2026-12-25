package fastvr;

import java.util.random.RandomGenerator;
import jdk.incubator.vector.*;
import static jdk.incubator.vector.VectorOperators.*;

/**
 * Random numbers of one replica: four interleaved xoshiro256+ generators (Blackman and Vigna 2021, period 2^256-1),
 * computed two at a time with vector instructions. The "+" variant is the authors' choice for floating-point numbers: all
 * bits but the lowest few pass every test, and those few only ever enter here as the last bits of a 32 or 53 bit fraction.
 *
 * Streams. The 16 state words are 16 consecutive outputs of SplitMix64 started from the replica's seed
 * (first replica's seed + replica number). SplitMix64 is a bijection of a counter, so different seeds give
 * different states, and the states are scattered over the 2^256 points of the period as if drawn at random.
 * A run of 1000 replicas with 2^45 numbers each covers a fraction of about 2^-190 of the period; the chance
 * that any two of its 4000 sequences overlap is below 2^-180. Nothing else is shared between replicas, so
 * results do not depend on the number of threads.
 */
public class Rng implements RandomGenerator {
	static final VectorSpecies<Long> L=LongVector.SPECIES_128;
	/** buffer size, in 64-bit numbers */
	static final int N=1024;
	/** true in tests only: the numbers for a candidate then depend on its index alone, so that they can be read twice */
	public final boolean replay;
	final long[] buf=new long[N+8];
	/** numbers for directions: apart from buf, so that drawing them cannot overwrite candidate numbers still in use */
	private final long[] dirBuf=new long[N+8];
	private int pos=N;
	private final long[] s=new long[16];

	public Rng(long seed) {this(seed,false);}
	protected Rng(long seed,boolean replay) {
		this.replay=replay;
		long x=mix(seed);
		for (int i=0;i<16;i++) s[i]=mix(x+=0x9E3779B97F4A7C15L);
	}
	/** output function of SplitMix64 */
	static long mix(long z) {
		z=(z^(z>>>30))*0xBF58476D1CE4E5B9L;
		z=(z^(z>>>27))*0x94D049BB133111EBL;
		return z^(z>>>31);
	}

	/** n fresh 64-bit numbers into b (n is rounded up to a multiple of 4) */
	final void fill(long[] b,int n) {
		LongVector a0=LongVector.fromArray(L,s,0),b0=LongVector.fromArray(L,s,2),c0=LongVector.fromArray(L,s,4),d0=LongVector.fromArray(L,s,6);
		LongVector a1=LongVector.fromArray(L,s,8),b1=LongVector.fromArray(L,s,10),c1=LongVector.fromArray(L,s,12),d1=LongVector.fromArray(L,s,14);
		for (int i=0;i<n;i+=4) {
			LongVector t=a0.add(d0),u=a1.add(d1);
			t.intoArray(b,i);u.intoArray(b,i+2);
			t=b0.lanewise(LSHL,17);u=b1.lanewise(LSHL,17);
			c0=c0.lanewise(XOR,a0);c1=c1.lanewise(XOR,a1);
			d0=d0.lanewise(XOR,b0);d1=d1.lanewise(XOR,b1);
			b0=b0.lanewise(XOR,c0);b1=b1.lanewise(XOR,c1);
			a0=a0.lanewise(XOR,d0);a1=a1.lanewise(XOR,d1);
			c0=c0.lanewise(XOR,t);c1=c1.lanewise(XOR,u);
			d0=d0.lanewise(LSHL,45).or(d0.lanewise(LSHR,19));d1=d1.lanewise(LSHL,45).or(d1.lanewise(LSHR,19));
		}
		a0.intoArray(s,0);b0.intoArray(s,2);c0.intoArray(s,4);d0.intoArray(s,6);
		a1.intoArray(s,8);b1.intoArray(s,10);c1.intoArray(s,12);d1.intoArray(s,14);
	}

	/** everything on which the coming numbers depend; dirBuf is filled anew before each use */
	final void state(Io io) throws java.io.IOException {
		io.a(s,0,s.length);
		pos=io.i(pos);
		io.a(buf,pos,N);
	}

	/** position in {@link #buf} of n numbers that nobody has used; n at most N */
	final int take(int n) {
		if (pos+n>N) {fill(buf,N);pos=0;}
		int p=pos;pos=p+n;
		return p;
	}
	/**
	 * Numbers for the collision candidates first .. first+count-1 of the present cell and step, two per
	 * candidate, at the returned position of {@link #buf}: the pair (32 bits each) and the acceptance test.
	 * They stay valid until the next call of candidates, nextLong or a method built on it.
	 */
	public int candidates(int first,int count) {return take(2*count);}

	/** count unit vectors, uniform on the sphere, into x[at] ...; they are for the collisions first, first+1, ... of this cell and step. The arrays need room for one more */
	public void directions(double[] x,double[] y,double[] z,int at,int first,int count) {
		for (int j=0;j<count;j+=N) {
			int m=Math.min(N,count-j);
			fill(dirBuf,m);
			Passes.circle(dirBuf,0,m,y,z,at+j);
			Passes.sphere(dirBuf,0,m,x,y,z,at+j);
		}
	}

	@Override public final long nextLong() {
		if (pos==N) {fill(buf,N);pos=0;}
		return buf[pos++];
	}
	@Override public final double nextDouble() {return (nextLong()>>>11)*0x1p-53;}

	/**
	 * What n particles draw at a wall (0 bottom, 1 top): a[i], b[i] normal with variance 1/2 (tangential velocities), e1[i] =
	 * a^2+b^2, and e2[i] exponential with mean 1 (square of the normal velocity). The arrays need room for 4 more numbers.
	 */
	public void wall(int wall,int n,double[] a,double[] b,double[] e1,double[] e2) {
		for (int j=0;j<n;j+=N) {
			int m=Math.min(N,n-j);
			fill(dirBuf,m);Passes.circle(dirBuf,0,m,a,b,j);
			fill(dirBuf,m);Passes.exponentials(dirBuf,m,e1,j);
			fill(dirBuf,m);Passes.exponentials(dirBuf,m,e2,j);
		}
		Passes.normals(n,a,b,e1);
	}
}
