package fastvr;

/**
 * Collisions of one cell. The rules are those of the old code (Cell.collideUsingKDE):
 *
 * Candidates: n^2 F MX + carry-over, truncated; a candidate is two independent draws among the n particles.
 * MX is a bound on max(1, w_A, w_B) v. A pair above it raises it to 1.1 times its own value, the number of candidates
 * is computed again (adding the carry-over that the first computation left), and the pair is tested against the new MX.
 * The new number can be one smaller if there are fewer than about ten candidates. The pair itself is finished all the same.
 * A pair collides with probability p = v/MX. Then both weights become the product of the mean weights in the balls of
 * radius eps around the two old velocities. Otherwise w_A is multiplied by (1-w_B p)/(1-p) and w_B by (1-w_A p)/(1-p).
 * Weights are those relative to the local Maxwellian.
 */
abstract class Collider {
	/** candidates handled per refill of random numbers */
	static final int CHUNK=256;
	private final Replica r;
	/** present cell: collision-rate bound, candidates per unit of it, and number of candidates */
	double mx,cf;
	int cand;
	/** unit vectors for the directions after a collision, drawn in advance: numbers dir ... DIRS-1 are unused */
	private static final int DIRS=2*CHUNK;
	final double[] ex=new double[DIRS+2],ey=new double[DIRS+2],ez=new double[DIRS+2];
	int dir=DIRS;

	Collider(Replica r) {this.r=r;}
	/** forget everything left from an earlier replica */
	void reset() {dir=DIRS;}
	/** what is left from one step to the next: directions drawn but not used. More in those that have more */
	void state(Io io) throws java.io.IOException {
		dir=io.i(dir);
		io.a(ex,dir,DIRS);io.a(ey,dir,DIRS);io.a(ez,dir,DIRS);
	}
	/** Collide the n particles from slot lo on, all in cell k. Changes the velocities in s, and s.om. */
	abstract void collide(int k,int lo,int n);
	/** true if collide also updates the global weights s.w and leaves the change of their sum in weightChange */
	boolean keepsGlobalWeights() {return false;}
	double weightChange;
	/** and the largest global weights (sum of the two) that came out of a collision in between */
	double largest;

	final void begin(int k,int n) {
		mx=r.mx[k];cf=r.candFactor*n*n;
		countCandidates(k);
	}
	/** Cell.calculateCandidatesIncludingCarryOver */
	final void countCandidates(int k) {
		double exact=cf*mx+r.carry[k];
		cand=(int)exact;r.carry[k]=exact-cand;
	}
	/** candidate c has max(1, w_A, w_B) v = seen > MX */
	final void raiseBound(int k,double seen,int c) {
		mx=1.1*seen;countCandidates(k);
		if (cand<=c) cand=c+1;                          // the old code tests its number of candidates only before the next pair
		if (cand==Integer.MAX_VALUE) throw Replica.diverged("cell "+k+", MX = "+mx);
	}
	final void end(int k) {r.mx[k]=mx;r.candidates+=cand;}

	/** makes sure that at least CHUNK directions are available from index dir on; event = number of the next collision of this cell and step. True if ex, ey, ez have changed */
	final boolean drawDirections(int event) {
		if (r.rng.replay) dir=DIRS;
		if (DIRS-dir>=CHUNK) return false;
		int left=DIRS-dir;
		System.arraycopy(ex,dir,ex,0,left);System.arraycopy(ey,dir,ey,0,left);System.arraycopy(ez,dir,ez,0,left);
		r.rng.directions(ex,ey,ez,left,event,DIRS-left);
		dir=0;
		return true;
	}
}
