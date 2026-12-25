package fastvr;

import java.util.Arrays;

/** One replica of the variance-reduced method in double precision; see Replica. */
final class Sim extends Replica {
	double[] y,cx,cy,cz,w,y2,cx2,cy2,cz2,w2;
	/** weights of the present cell relative to its local Maxwellian */
	double[] om;
	private double[] tx,ty,tz,tw,tyy,te;
	private final Collider collider;
	/** the collider, if the particles are kept ordered by velocity bin */
	private final OrderedCollider ordered;

	Sim(CaseFile c) {
		super(c,true);
		final int len=slots();
		y=new double[len];cx=new double[len];cy=new double[len];cz=new double[len];
		y2=new double[len];cx2=new double[len];cy2=new double[len];cz2=new double[len];
		w=new double[len];w2=new double[len];
		om=new double[cap+8];
		tx=new double[cap];ty=new double[cap];tz=new double[cap];tw=new double[cap];tyy=new double[cap];te=new double[cap];
		collider=switch (engine(c)) {
			case "scan" -> new ScanCollider(this);
			case "ordered" -> new OrderedCollider(this);
			case "grid" -> new GridCollider(this);
			default -> throw new IllegalArgumentException("no engine "+engine(c));
		};
		ordered=collider instanceof OrderedCollider o?o:null;
	}
	@Override Collider collider() {return collider;}

	@Override void noWeights() {Arrays.fill(w,1);}
	@Override void put(int p,double h,double x,double v,double z,double weight) {y[p]=h;cx[p]=x;cy[p]=v;cz[p]=z;w[p]=weight;}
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
			Passes.moments(cx,cy,cz,w,lo,n,a,m);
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
		if (ordered==null) Passes.toLocal(cx,cy,cz,w,lo,n,a,al,bx,by,bz,ga,om);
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
		final double now=Passes.toGlobal(cx,cy,cz,om,lo,n,al,bx,by,bz,ga,w);
		Prof.lap(5);
		return sum/now;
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
		Passes.fly(lo,n,dt,f,y,cx,cy,cz,w,y2,cx2,cy2,cz2,w2,cellAt,end2);
	}
	/** walls, then exchange of the two sets of arrays */
	private void endFlight() {
		checkFull(end2);
		walls(null);
		checkFull(end2);
		exchange();
	}
	/** re-emits all particles in the wall cells; if ordered they are handed to it, otherwise put into their cells */
	void walls(OrderedCollider to) {
		if (onWalls!=null) onWalls.run();
		// A re-emitted particle that crosses the whole channel in the rest of the step arrives at the other wall, hence the loop
		while (end2[K]>start(K)||end2[K+1]>start(K+1)) {
			wall(K,SHIFT,1,-wallSpeed,thBot,to);
			wall(K+1,SHIFT+K,-1,wallSpeed,thTop,to);
		}
	}
	void exchange() {
		double[] t=y;y=y2;y2=t;t=cx;cx=cx2;cx2=t;t=cy;cy=cy2;cy2=t;t=cz;cz=cz2;cz2=t;t=w;w=w2;w2=t;
		int[] e=end;end=end2;end2=e;
	}
	/**
	 * Diffuse re-emission of all particles in wall cell b, for the rest of their step (Gas.step). The weight becomes
	 * f_global/f_wall x sqrt(T_wall), times one factor per wall and step that makes their sum equal to the sum with
	 * which they arrived.
	 */
	private void wall(int b,double yw,int side,double u,double th,OrderedCollider to) {
		final int lo=start(b),n=end2[b]-lo;
		end2[b]=lo;
		if (n==0) return;
		if (n+4>tx.length) {int m=n+n/4+4;tx=new double[m];ty=new double[m];tz=new double[m];tw=new double[m];tyy=new double[m];te=new double[m];}
		rng.wall(side>0?0:1,n,tx,tz,te,ty);
		double in=0;
		for (int i=lo;i<lo+n;i++) in+=w2[i];
		final double out=Passes.wall(n,yw,side,u,th,y2,cy2,lo,tx,ty,tz,te,tyy,tw);
		if (side<0) {
			final double inside=Math.nextDown(yw);            // the height just below the top wall belongs to the last cell
			for (int i=0;i<n;i++) tyy[i]=Math.min(tyy[i],inside);
		}
		final double f=in/out;
		if (to!=null) {
			boolean across=false;                             // does any particle reach the other wall in the rest of its step?
			for (int i=0;i<n;i++) across|=cellAt[(int)tyy[i]]>=K;
			if (!across) {to.keep(n,tyy,tx,ty,tz,tw,f);return;}
		}
		for (int i=0;i<n;i++) {
			final int cell=cellAt[(int)tyy[i]];
			if (to!=null&&cell<K) {to.keep(tyy[i],tx[i],ty[i],tz[i],tw[i]*f);continue;}
			int p=end2[cell]++;
			y2[p]=tyy[i];cx2[p]=tx[i];cy2[p]=ty[i];cz2[p]=tz[i];
			w2[p]=tw[i]*f;
		}
	}
}
