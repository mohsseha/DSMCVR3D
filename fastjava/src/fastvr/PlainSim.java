package fastvr;

/**
 * One replica of plain DSMC in double precision; see Replica for the course of a step. Plain DSMC needs only the velocity
 * and the height of a particle, kept as one record cx, cy, cz, h: particle p of the arrays is R[4p] ... R[4p+3].
 */
final class PlainSim extends Replica {
	double[] R,R2;
	private double[] tx,ty,tz,tw,tyy,te,th,tv;
	private final PlainCollider collider;

	/** collisions of plain DSMC: Collider's rules with all weights 1 */
	private static final class PlainCollider extends Collider {
		final PlainSim s;
		/** the unused directions as records of four numbers */
		final double[] E=new double[4*ex.length];
		PlainCollider(PlainSim s) {super(s);this.s=s;}
		@Override void state(Io io) throws java.io.IOException {super.state(io);PassesP.records(ex,ey,ez,0,ex.length-2,E);}

		@Override void collide(int k,int lo,int n) {
			final long[] r=s.rng.buf;
			begin(k,n);
			int events=0;
			for (int c=0;c<cand;) {
				if (drawDirections(events)) PassesP.records(ex,ey,ez,0,ex.length-2,E);
				int m=Math.min(CHUNK,cand-c);
				final int at=s.rng.candidates(c,m);
				for (int i=0;i<m;) {
					final long done=PassesP.collisions(r,at,i,m,lo,n,mx,s.R,E,dir);
					events+=(int)done;dir+=(int)done;
					i=(int)(done>>>32);
					if (i<m) {raiseBound(k,s.relativeSpeed(r[at+2*i],lo,n),c+i);m=Math.min(m,cand-c);}      // candidate i has v > MX; it is then tested against the new MX
				}
				c+=m;
			}
			s.collisions+=events;
			end(k);
		}
	}

	PlainSim(CaseFile c) {
		super(c,false);
		R=new double[4*slots()];R2=new double[4*slots()];
		collider=new PlainCollider(this);
		room(cap);
	}
	@Override Collider collider() {return collider;}
	private void room(int n) {tx=new double[n];ty=new double[n];tz=new double[n];tw=new double[n];tyy=new double[n];te=new double[n];th=new double[n];tv=new double[n];}
	/** relative speed of the pair chosen by random number q */
	private double relativeSpeed(long q,int lo,int n) {
		final int a=4*(lo+(int)(((q>>>32)*n)>>>32)),b=4*(lo+(int)(((q&0xffffffffL)*n)>>>32));
		final double x=R[a]-R[b],y=R[a+1]-R[b+1],z=R[a+2]-R[b+2];
		return Math.sqrt(x*x+y*y+z*z);
	}

	@Override void noWeights() {}
	@Override void put(int p,double h,double x,double v,double z,double weight) {R[4*p]=x;R[4*p+1]=v;R[4*p+2]=z;R[4*p+3]=h;}
	@Override double get(int what,int p) {return what==4?1:R[4*p+(what==0?3:what-1)];}
	@Override void firstFlight() {
		beginFlight();
		for (int k=0;k<K;k++) PassesP.fly(start(k),end[k]-start(k),dt,R,R2,cellAt,end2);
		endFlight();
	}

	@Override void step(double[] sums,int off,boolean last) {
		beginFlight();
		Prof.start();
		for (int k=0;k<K;k++) {
			final int lo=start(k),n=end[k]-lo;
			for (int i=4*(lo+n);i<4*(lo+n)+4;i++) R[i]=0;
			PassesP.moments(R,lo,n,m);
			if (sums!=null) for (int j=0;j<M;j++) sums[off+M*k+j]+=m[j];
			if (onCell!=null) onCell.accept(k);
			Prof.lap(0);
			collider.collide(k,lo,n);
			Prof.lap(8);
			if (!last) PassesP.fly(lo,n,dt,R,R2,cellAt,end2);
			Prof.lap(6);
		}
		if (!last) endFlight();
		Prof.lap(7);
	}

	private void endFlight() {
		checkFull(end2);
		if (onWalls!=null) onWalls.run();
		while (end2[K]>start(K)||end2[K+1]>start(K+1)) {
			wall(K,SHIFT,1,-wallSpeed,thBot);
			wall(K+1,SHIFT+K,-1,wallSpeed,thTop);
		}
		checkFull(end2);
		double[] t=R;R=R2;R2=t;
		int[] e=end;end=end2;end2=e;
	}
	/** diffuse re-emission of all particles in wall cell b, for the rest of their step */
	private void wall(int b,double yw,int side,double u,double t) {
		final int lo=start(b),n=end2[b]-lo;
		end2[b]=lo;
		if (n==0) return;
		if (n+4>tx.length) room(n+n/4+4);
		rng.wall(side>0?0:1,n,tx,tz,te,ty);
		for (int i=0;i<n;i++) {th[i]=R2[4*(lo+i)+3];tv[i]=R2[4*(lo+i)+1];}
		Passes.wall(n,yw,side,u,t,th,tv,0,tx,ty,tz,te,tyy,tw);
		final double inside=side<0?Math.nextDown(yw):Double.MAX_VALUE;            // the height just below the top wall belongs to the last cell
		for (int i=0;i<n;i++) {
			final double h=Math.min(tyy[i],inside);
			final int p=4*(end2[cellAt[(int)h]]++);
			R2[p]=tx[i];R2[p+1]=ty[i];R2[p+2]=tz[i];R2[p+3]=h;
		}
	}
	@Override double plainTemperature(int lo,int n) {throw new IllegalStateException();}
	@Override double largestExponent(int lo,int n) {throw new IllegalStateException();}
}
