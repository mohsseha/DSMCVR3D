package fastvr;

import java.util.Arrays;

/**
 * One replica of the variance-reduced method in single precision (option --precision single): a labelled approximation, not the main version. Positions,
 * velocities and weights are float; sums over particles are taken of small differences and accumulated in double, and the
 * global rescale of the weights, which is without effect in double precision, removes the drift of their sum.
 */
final class SimF extends Replica {
	float[] y,cx,cy,cz,w,y2,cx2,cy2,cz2,w2;
	/** weights of the present cell relative to its local Maxwellian */
	float[] om;
	private double[] tx,ty,tz,tw,tyy,te,th,tv;
	private final Collider collider;
	/** the collider, if the particles are kept ordered by velocity bin */
	private final OrderedColliderF ordered;

	SimF(CaseFile c) {
		super(c,true);
		final int len=slots();
		y=new float[len];cx=new float[len];cy=new float[len];cz=new float[len];
		y2=new float[len];cx2=new float[len];cy2=new float[len];cz2=new float[len];
		w=new float[len];w2=new float[len];
		om=new float[cap+8];
		tx=new double[cap];ty=new double[cap];tz=new double[cap];tw=new double[cap];tyy=new double[cap];te=new double[cap];th=new double[cap];tv=new double[cap];
		collider=switch (engine(c)) {
			case "scan" -> new ScanColliderF(this);
			case "ordered" -> new OrderedColliderF(this);
			case "grid" -> new GridColliderF(this);
			default -> throw new IllegalArgumentException("no engine "+engine(c));
		};
		ordered=collider instanceof OrderedColliderF o?o:null;
	}
	@Override Collider collider() {return collider;}

	@Override void noWeights() {Arrays.fill(w,1);}
	@Override void put(int p,double h,double x,double v,double z,double weight) {y[p]=(float)h;cx[p]=(float)x;cy[p]=(float)v;cz[p]=(float)z;w[p]=(float)weight;}
	@Override double get(int what,int p) {return (what==0?y:what==1?cx:what==2?cy:what==3?cz:w)[p];}
	@Override void order() {if (ordered!=null) ordered.order();}
	@Override void firstFlight() {
		if (ordered!=null) {
			for (int k=0;k<K;k++) ordered.setFactor(k,1);
			ordered.flight();
			return;
		}
		beginFlight();
		for (int k=0;k<K;k++) fly(k,1);
		endFlight();
	}

	@Override void step(double[] sums,int off,boolean last) {
		// The old code rescales all weights so that their sum is again the number of particles (Gas.sort). Walls and
		// collisions conserve the sum, so a differs from 1 by rounding only.
		final double a=K*(double)N0/sumW;
		double total=0;
		if (ordered==null) beginFlight();
		Prof.start();
		for (int k=0;k<K;k++) {
			final int lo=start(k),n=end[k]-lo;
			double f=1;
			pad(lo+n,0,(float)(1/a));
			PassesF.moments(cx,cy,cz,w,lo,n,(float)a,m);
			pad(lo+n,1e15f,0);
			if (sums!=null) for (int j=0;j<M;j++) sums[off+M*k+j]+=m[j];
			if (onCell!=null) onCell.accept(k);
			Prof.lap(0);
			final double sum=n-m[0];                  // sum of the weights
			total+=sum;
			if (n>0) f=collideWeighted(k,lo,n,a,sum);
			if (ordered!=null) ordered.setFactor(k,f); else if (!last) fly(k,f);
			Prof.lap(6);
		}
		sumW=total;checkWeights(total);
		if (!last) if (ordered!=null) ordered.flight(); else endFlight();
		Prof.lap(7);
	}

	/**
	 * Collisions of one cell with weights relative to its local Maxwellian. Leaves the new global weights in w, still to be
	 * multiplied by the returned factor, which contains a and restores the cell's sum of weights.
	 */
	private double collideWeighted(int k,int lo,int n,double a,double sum) {
		cellState(lo,n);
		scale=a;
		if (ordered==null) PassesF.toLocal(cx,cy,cz,w,lo,n,(float)a,(float)al,(float)bx,(float)by,(float)bz,(float)ga,om);
		Prof.lap(1);
		collider.collide(k,lo,n);
		if (collider.keepsGlobalWeights()) {
			double now=sum+a*collider.weightChange;
			// When weights run away, one particle can hold nearly all the weight of its cell and lose it in a collision. The two terms
			// then cancel and leave rounding errors only. Millions of candidates add up such errors too. So this is for cells in which little
			// has happened, nearly all of them; in the others add up the weights.
			if (!(now>0.5*sum&&a*collider.largest<sum&&collider.cand<=2*n)) {
				now=0;
				for (int i=lo;i<lo+n;i++) now+=w[i];
				now*=a;
			}
			return a*sum/now;
		}
		Prof.lap(8);
		final double now=n+PassesF.toGlobal(cx,cy,cz,om,lo,n,(float)al,(float)bx,(float)by,(float)bz,(float)ga,w);
		Prof.lap(5);
		return sum/now;
	}
	/** the three slots after the last particle of a cell: velocity 0 and weight 1/a add nothing to the sums; far out they are nobody's neighbour */
	private void pad(int p,float x,float weight) {
		for (int i=p;i<p+3;i++) {cx[i]=x;cy[i]=0;cz[i]=0;w[i]=weight;}
	}
	@Override double largestExponent(int lo,int n) {
		double e=0;
		for (int i=lo;i<lo+n;i++) e=Math.max(e,Math.abs(al+cx[i]*(bx+ga*cx[i])+cy[i]*(by+ga*cy[i])+cz[i]*(bz+ga*cz[i])));
		return e;
	}
	@Override double plainTemperature(int lo,int n) {
		double sx=0,sy=0,sz=0,s2=0;
		for (int i=lo;i<lo+n;i++) {sx+=cx[i];sy+=cy[i];sz+=cz[i];s2+=cx[i]*cx[i]+cy[i]*cy[i]+cz[i]*cz[i];}
		return 2/3.*(s2/n-(sx*sx+sy*sy+sz*sz)/((double)n*n));
	}

	// ---------------------------------------------------------------- free flight and walls

	/** move the particles of cell k by one step into the slots of their new cells; their weights are multiplied by f */
	private void fly(int k,double f) {
		final int lo=start(k),n=end[k]-lo;
		PassesF.fly(lo,n,(float)dt,(float)f,y,cx,cy,cz,w,y2,cx2,cy2,cz2,w2,cellAt,end2);
	}
	/** walls, then exchange of the two sets of arrays */
	private void endFlight() {
		checkFull(end2);
		walls(null);
		checkFull(end2);
		exchange();
	}
	/** re-emits all particles in the wall cells; if ordered they are handed to it, otherwise put into their cells */
	void walls(OrderedColliderF to) {
		if (onWalls!=null) onWalls.run();
		// A re-emitted particle that crosses the whole channel in the rest of the step arrives at the other wall, hence the loop
		while (end2[K]>start(K)||end2[K+1]>start(K+1)) {
			wall(K,SHIFT,1,-wallSpeed,thBot,to);
			wall(K+1,SHIFT+K,-1,wallSpeed,thTop,to);
		}
	}
	void exchange() {
		float[] t=y;y=y2;y2=t;t=cx;cx=cx2;cx2=t;t=cy;cy=cy2;cy2=t;t=cz;cz=cz2;cz2=t;t=w;w=w2;w2=t;
		int[] e=end;end=end2;end2=e;
	}
	/**
	 * Diffuse re-emission of all particles in wall cell b, for the rest of their step (Gas.step). The weight becomes
	 * f_global/f_wall x sqrt(T_wall), times one factor per wall and step that makes their sum equal to the sum with
	 * which they arrived.
	 */
	private void wall(int b,double yw,int side,double u,double th,OrderedColliderF to) {
		final int lo=start(b),n=end2[b]-lo;
		end2[b]=lo;
		if (n==0) return;
		if (n+4>tx.length) {int m=n+n/4+4;tx=new double[m];ty=new double[m];tz=new double[m];tw=new double[m];tyy=new double[m];te=new double[m];this.th=new double[m];tv=new double[m];}
		rng.wall(side>0?0:1,n,tx,tz,te,ty);
		double in=0;
		for (int i=lo;i<lo+n;i++) in+=w2[i];
		for (int i=0;i<n;i++) {this.th[i]=y2[lo+i];tv[i]=cy2[lo+i];}
		final double out=Passes.wall(n,yw,side,u,th,this.th,tv,0,tx,ty,tz,te,tyy,tw);
		if (side<0) {
			final double inside=Math.nextDown((float)yw);     // the height just below the top wall belongs to the last cell
			for (int i=0;i<n;i++) tyy[i]=Math.min(tyy[i],inside);
		}
		final double f=in/out;
		if (to!=null) {
			boolean across=false;                             // does any particle reach the other wall in the rest of its step?
			for (int i=0;i<n;i++) across|=cellAt[(int)(float)tyy[i]]>=K;
			if (!across) {to.keep(n,tyy,tx,ty,tz,tw,f);return;}
		}
		for (int i=0;i<n;i++) {
			final float h=(float)tyy[i];
			final int cell=cellAt[(int)h];
			if (to!=null&&cell<K) {to.keep(h,(float)tx[i],(float)ty[i],(float)tz[i],(float)(tw[i]*f));continue;}
			int p=end2[cell]++;
			y2[p]=h;cx2[p]=(float)tx[i];cy2[p]=(float)ty[i];cz2[p]=(float)tz[i];
			w2[p]=(float)(tw[i]*f);
		}
	}
}
