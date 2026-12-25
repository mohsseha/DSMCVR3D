package fastvr;

import java.util.Arrays;

/**
 * One replica of the one-dimensional channel flow, variance-reduced or plain DSMC: what
 * the double-precision versions (Sim, PlainSim) and the single-precision variants (SimF, PlainSimF) have in common.
 *
 * Particles are stored by cell: cell k owns the slots start(k) .. end[k]-1 of the arrays y, cx, cy, cz, w. A step
 * goes through the cells once. For each cell it samples, collides, and then flies its particles for the next step,
 * appending them to the slots of their new cells in a second set of arrays. Particles that cross a wall go to one
 * of two extra "wall cells" and are re-emitted from there after all others have moved. So every particle is read
 * once and written once per step and there is no separate sort.
 *
 * Units: velocity in reference most probable speeds, length in cell heights, time in steps, density and
 * temperature in reference values. y runs from SHIFT (bottom wall) to SHIFT+K (top wall).
 * w is the weight relative to the global reference Maxwellian.
 */
abstract class Replica {
	static final int SHIFT=16;
	/** sums kept per cell: of d, d cx, d cy, d cz, d c^2, d cy^2, d cx cy, d cy c^2, with d=1-w (variance-reduced) or d=1 (plain) */
	static final int M=8;
	/** height of a slot whose particle has been taken out: it "flies" to cell K+2, whose contents are ignored (only the ordered engine does that) */
	static final float NOWHERE=1.5f;

	final boolean vr;
	/** cells, nominal particles per cell, room for particles per cell */
	final int K,N0,cap;
	final double dt,eps,candFactor,wallSpeed,thTop,thBot;
	Rng rng;
	int[] end,end2;
	/** destination cell of a particle at height y is cellAt[(int)y]; K = bottom wall, K+1 = top wall, K+2 = nowhere. Heights reach SHIFT cells beyond the walls */
	final int[] cellAt;
	/** bound on (weight x relative speed) and fraction of a candidate carried over, per cell. Both survive a restart from equilibrium, as in the old code */
	final double[] mx,carry;
	/** total weight at the last sampling */
	double sumW;
	/** the sums of the present cell and step */
	final double[] m=new double[M];
	/** ratio of the local Maxwellian of the present cell to the global one: exp(al + b.c + ga c^2) */
	double al,bx,by,bz,ga;
	/** factor still to be applied to all weights w (global rescale of the old code; 1 up to rounding) */
	double scale=1;
	long candidates,collisions;
	/** null: start from equilibrium */
	final InitialState initial;
	/** if not null: every ensemble starts from the particles of this replica of an earlier run */
	ParticleFile from;int fromReplica;
	/** for tests: called before the collisions of a cell, and before the walls */
	java.util.function.IntConsumer onCell;
	Runnable onWalls;
	/** for tests: the slots from which the wall hits of the last flight came, bottom wall first, top wall from cap on (only if ordered) */
	final int[] arrival,hits=new int[2];

	Replica(CaseFile c,boolean vr) {
		this.vr=vr;K=c.cells;N0=c.perCell;initial=c.initial;
		// the variance of f_global/f_initial is infinite there
		if (vr&&initial!=null&&!(initial.coldest()>0.5)) throw new IllegalArgumentException("the initial state is too cold for weights: its temperature must be above half the reference temperature");
		// no particle there could carry the weight that says that the gas is missing
		if (vr&&initial!=null&&initial.thinnest()==0) throw new IllegalArgumentException("the initial state has a cell without gas: weights cannot describe that, only plain DSMC can");
		dt=c.dt();eps=c.eps();candFactor=c.candidateFactor();wallSpeed=c.wall;thTop=c.tTop/c.tRef;thBot=c.tBot/c.tRef;
		// The fastest particles there are, 5.5 times the most probable speed, must stay within the SHIFT cells beyond a wall
		final double far=dt*(5.5*Math.sqrt(Math.max(initial==null?1:Math.max(1,initial.hottest()),Math.max(thTop,thBot)))+(initial==null?0:initial.drift()));
		if (far>SHIFT-1) throw new IllegalArgumentException(String.format(java.util.Locale.ROOT,"the time step is too long for these cells: the most probable speed covers %.1f cell heights in a step. Use a shorter step or fewer cells",dt));
		final double most=N0*(initial==null?1:Math.max(1,initial.densest()));
		cap=4*(int)(0.275*most+3*Math.sqrt(most)+8);
		// the loops in Passes* mask their indices with 24 bits
		if ((K+3)*(double)cap+8>1<<24) throw new IllegalArgumentException("too many particles for one replica: "+K+" cells of "+N0+". The limit is about 14 million");
		end=new int[K+3];end2=new int[K+3];
		cellAt=new int[K+2*SHIFT];
		final boolean ordered=vr&&engine(c).equals("ordered");
		for (int i=0;i<cellAt.length;i++) cellAt[i]=ordered&&i==(int)NOWHERE?K+2:i<SHIFT?K:i<SHIFT+K?i-SHIFT:K+1;
		mx=new double[K];carry=new double[K];
		arrival=new int[2*cap];
	}
	static Replica create(CaseFile c,boolean vr,boolean single) {return vr?single?new SimF(c):new Sim(c):single?new PlainSimF(c):new PlainSim(c);}
	/** size of the particle arrays */
	final int slots() {return (K+3)*cap+8;}
	final int start(int cell) {return cell*cap;}
	/**
	 * The way to collide a cell: -Dfastvr.engine=scan|ordered|grid, or by default what is fastest. With r collisions per
	 * particle and step a scan costs about 2r (20 + 0.55 n) ns per particle, the grid 9 + 2r (35 + 4 neighbours), of which 9
	 * are for the sort, and the ordered engine 3 + 2r 270 if cells are large (measured, LOG.md entry 15).
	 */
	static String engine(CaseFile c) {
		final String e=System.getProperty("fastvr.engine");
		if (e!=null) return e;
		final double r=0.5*c.relDt;
		return c.perCell<27+7.3*c.neighbours+8.2/r?"scan":r<0.01&&c.perCell>=1500?"ordered":"grid";
	}

	/** forget everything and start a new replica */
	void newReplica(Rng r) {
		rng=r;Arrays.fill(mx,6.0);Arrays.fill(carry,0);candidates=collisions=0;
		for (int b=0;b<K+3;b++) end[b]=start(b);
		collider().reset();
	}
	abstract Collider collider();
	/** the particles of the start, and the flight of the first step */
	final void begin() {
		if (from!=null) {
			try {from.load(fromReplica,this);} catch (java.io.IOException e) {throw new java.io.UncheckedIOException(e);}
			for (int k=0;k<K;k++) for (int p=start(k);p<end[k];p++) if (!(Math.abs(get(2,p))*dt<SHIFT-1)) throw new IllegalArgumentException("the particles to start from are too fast for this time step: one would fly "+Math.abs(get(2,p))*dt+" cell heights in a step");
			return;                                       // they have already flown
		}
		for (int b=0;b<K+3;b++) end[b]=start(b);
		noWeights();
		final double s=Math.sqrt(0.5);
		final double[] p={0,0,0,0,1};
		double total=0;
		for (int i=0;i<K*N0;i++) {
			if (initial!=null) initial.draw(rng,p);
			else {p[0]=rng.nextDouble()*K;p[1]=s*rng.nextGaussian();p[2]=s*rng.nextGaussian();p[3]=s*rng.nextGaussian();}
			put(end[(int)p[0]]++,SHIFT+p[0],p[1],p[2],p[3],p[4]);
			total+=p[4];
		}
		checkFull(end);
		sumW=total;
		order();
		firstFlight();
	}
	/** all weights 1, also in empty slots */
	abstract void noWeights();
	/** particle in slot p: height, velocity, weight */
	abstract void put(int p,double y,double cx,double cy,double cz,double w);
	/** 0 height, 1-3 velocity, 4 weight of the particle in slot p */
	abstract double get(int what,int p);
	/** after new particles have been put into the slots: brings them into the order that the engine wants */
	void order() {}
	abstract void firstFlight();

	/** The gas between two steps: all particles, and what each cell remembers. Independent of engine and precision (a float is kept exactly) */
	final void particles(Io io) throws java.io.IOException {
		gas(io);
		if (io.reading()) order();
	}
	private void gas(Io io) throws java.io.IOException {
		if (io.reading()) noWeights();
		for (int k=0;k<K;k++) {
			final int lo=start(k),n=io.i(end[k]-lo);
			if (n<0||n>cap-4) throw new IllegalArgumentException("cell "+k+" would start with "+n+" particles, there is room for "+(cap-4));
			end[k]=lo+n;
			for (int p=lo;p<lo+n;p++) put(p,io.d(get(0,p)),io.d(get(1,p)),io.d(get(2,p)),io.d(get(3,p)),io.d(get(4,p)));
		}
		io.a(mx,0,K);io.a(carry,0,K);sumW=io.d(sumW);
	}
	/** All that the coming steps depend on: written between two steps and read into another Replica of the same case, that one goes on as this one would have */
	final void state(Io io) throws java.io.IOException {
		gas(io);
		candidates=io.l(candidates);collisions=io.l(collisions);
		rng.state(io);
		collider().state(io);
	}
	/** One step: sample (adding to sums[off...], if not null), collide, and unless this is the last step fly on to the next sampling point */
	abstract void step(double[] sums,int off,boolean last);

	/** density, velocity and temperature from this step's sums m, and from them ln(f_local/f_global) = al + b.c + ga c^2 */
	final void cellState(int lo,int n) {
		final double nh=1+m[0]/N0;
		// Some huge weights make the estimated density negative. The old code goes on with that; the results are then worthless.
		if (!(nh>0)) throw diverged("a cell's density is estimated as "+nh+" of the reference");
		final double g=1/(N0*nh),ux=m[1]*g,uy=m[2]*g,uz=m[3]*g,u2=ux*ux+uy*uy+uz*uz;
		double t=-2/3.*u2+1/nh+2/3.*m[4]*g;
		if (t<0) t=plainTemperature(lo,n);          // as Cell.T() does
		al=Math.log(nh/(t*Math.sqrt(t)))-u2/t;
		bx=2*ux/t;by=2*uy/t;bz=2*uz/t;ga=1-1/t;
		// A few very large weights can make the estimate of t tiny. Above 0.06 no velocity up to 6.5 can leave the range of exp (e^708);
		// below, make sure, also for the velocities after a collision. The old code gets w = 0/0 there.
		if (t<0.06&&largestExponent(lo,n)>350) throw diverged("a cell's temperature is estimated as "+t+" of the reference");
	}
	abstract double plainTemperature(int lo,int n);
	/** largest |ln(f_local/f_global)| of the particles in the cell */
	abstract double largestExponent(int lo,int n);
	/** g(c) = f_local/f_global in the present cell, and 1/g(c) */
	final double ratio(double x,double v,double c) {return FastMath.exp(al+x*(bx+ga*x)+v*(by+ga*v)+c*(bz+ga*c));}
	final double inverseRatio(double x,double v,double c) {return FastMath.exp(-(al+x*(bx+ga*x)+v*(by+ga*v)+c*(bz+ga*c)));}

	final void beginFlight() {for (int b=0;b<K+3;b++) end2[b]=start(b);}
	final void checkFull(int[] e) {
		for (int b=0;b<K+2;b++) if (e[b]>start(b)+cap-4) throw new IllegalStateException("cell "+b+" received "+(e[b]-start(b))+" particles, room for "+(cap-4));
	}
	/** Averages over few particles let large weights grow without limit now and then. The old code then stops with "w is NaN". */
	static final class Diverged extends IllegalStateException {Diverged(String s) {super(s);}}
	static Diverged diverged(String where) {return new Diverged("the weights have diverged: "+where+". More particles or neighbours make this rarer");}
	final void checkWeights(double sum) {if (!(Math.abs(sum)<=Double.MAX_VALUE)) throw diverged("their sum is "+sum);}
}
