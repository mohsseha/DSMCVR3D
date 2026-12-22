package fastvr;

/**
 * Variance-reduced collisions for large cells.
 *
 * Which pairs collide, and with what new velocities, does not depend on the weights, except when the bound MX grows
 * (some tens of times per cell in a whole run). So the work is done in batches of three phases:
 *   1. run the collisions of the velocities alone and write down every candidate pair;
 *   2. sort all velocities of the batch, those at its start and all that will arise in it, into a velocity grid.
 *      Velocities that do not exist yet are kept out of reach (at FAR);
 *   3. go through the candidates again in the same order and update the weights. At a collision the two old
 *      velocities are moved to FAR and the two new ones appear.
 * The weights therefore see exactly the state they would see if everything were done candidate by candidate.
 * If a weight makes MX grow in phase 3, the later collisions of the batch are dropped and a new batch starts there.
 */
final class GridCollider extends Collider {
	private final Sim s;
	static final double FAR=1e30;
	/** index of the first weight in the array P */
	static final int W=12;
	/**
	 * Velocity grid: columns of width eps in cx and cy, cut into pieces of eps/PZ in cz, 2g+1 columns per axis; the outermost
	 * ones extend to infinity. Neighbours closer than eps are then in the 3 x 3 columns around a particle and at most PZ
	 * pieces above or below it. A border of empty columns and pieces makes the index arithmetic free of tests.
	 */
	private final int g,PZ,gz;
	/** entries of table per column, columns per axis including the border, table position of a velocity 0 */
	private final int len,H,origin;
	/** table[c*len+i] = end of piece i of column c, as a slot number */
	private final char[] table,count;
	/** offsets in the table of the 3 x 3 columns */
	private final int[] around=new int[9];
	/** present velocities of the particles during phase 1, four numbers each, the last one 0 */
	private final double[] V;
	/** the new velocities of the batch, two per collision, and the places of their weights in P */
	private final int room;
	private final double[] vx,vy,vz;
	private final int[] born;
	/** table position of the present velocity of particle i, and from key[n] on those of the new velocities */
	private final long[] key;
	/** all velocities in grid order with the present weights: pairs of slots x0 x1 y0 y1 z0 z1 w0 w1 */
	private final double[] P;
	/** particle -> place of its weight in P */
	private final int[] place;
	private final int[] blocks=new int[8192];
	/** candidates of the batch: both particles, v/MX; and which of them collide */
	private int[] pair=new int[1024],hits;
	private double[] prob=new double[1024];
	private int nHits,events;
	private boolean pending;private long forced;
	private final double eps2;

	GridCollider(Sim s) {
		super(s);this.s=s;
		final double eps=s.eps*(1+1e-12);
		eps2=s.eps*s.eps;
		PZ=2;
		g=(int)Math.ceil(1.6/eps);gz=g*PZ;             // beyond 1.6 most probable speeds there are few particles
		H=2*g+3;len=2*gz+2*PZ+2;origin=((g+1)*H+g+1)*len+PZ+1+gz;
		table=new char[H*H*len];count=new char[table.length];
		for (int a=0;a<9;a++) around[a]=((a/3-1)*H+a%3-1)*len;
		V=new double[4*s.cap+8];
		// slot numbers must fit into 16 bits; if that leaves less room for new velocities than needed, a cell is done in several batches
		final int border=4*H*H+16;
		room=Math.min(s.cap,65535-s.cap-border)&-2;
		if (room<s.cap/8) throw new IllegalArgumentException("too many particles per cell for the velocity grid: "+s.N0);
		vx=new double[room+8];vy=new double[room+8];vz=new double[room+8];born=new int[room+8];key=new long[s.cap+room+8];
		final int slots=s.cap+room+border;
		P=new double[4*slots+W+8];
		place=new int[s.cap+8];hits=new int[room/2+8];
	}

	@Override void collide(int k,int lo,int n) {
		begin(k,n);
		events=0;pending=false;
		for (int c=0;c<cand;) {
			if (pending) {                              // a pair that may raise MX: decide now, all weights are up to date
				int a=(int)(((forced>>>32)*n)>>>32),b=(int)(((forced&0xffffffffL)*n)>>>32),pa=lo+a,pb=lo+b;
				double dx=s.cx[pa]-s.cx[pb],dy=s.cy[pa]-s.cy[pb],dz=s.cz[pa]-s.cz[pb];
				double seen=Math.max(1,Math.max(s.om[a],s.om[b]))*Math.sqrt(dx*dx+dy*dy+dz*dz);
				raiseBound(k,Math.max(seen,mx),c);          // the bound must grow even if rounding makes seen = MX, or the pair would come back for ever
			}
			int c1=velocities(lo,n,c);
			Prof.lap(2);
			sort(lo,n,2*nHits);
			Prof.lap(3);
			c=weights(lo,n,c,c1);
			Prof.lap(4);
		}
		s.collisions+=events;
		end(k);
	}

	/** Phase 1. Candidates c0 ... of the cell, as far as possible; returns the first one not done. */
	private int velocities(int lo,int n,int c0) {
		final long[] r=s.rng.buf;
		if (pair.length<cand-c0+2) {pair=new int[(cand-c0)*5/4+2];prob=new double[pair.length];}
		Passes.interleave(s.cx,s.cy,s.cz,lo,n,V);
		int c=c0,h=0;
		while (c<cand) {
			final int m=Math.min(Math.min(CHUNK,cand-c),room/2-h);
			if (m==0) break;                            // no room for more velocities: the rest in another batch
			drawDirections(events+h);
			final int at=s.rng.candidates(c,m);
			if (pending) {r[at]=forced;pending=false;}
			final long done=Passes.velocities(r,at,m,n,mx,V,pair,prob,c-c0,c,hits,h,vx,vy,vz,2*h,ex,ey,ez,dir);
			final int i=(int)(done>>>32);
			h+=(int)done;dir+=(int)done;c+=i;
			if (i<m) {pending=true;forced=r[at+2*i];break;}
		}
		nHits=h;
		return c;
	}

	/** Phase 2. Counting sort of the cell's n velocities and the m that will arise into the grid. */
	private void sort(int lo,int n,int m) {
		final double sc=Math.sqrt(1/eps2)/(1+1e-12);
		Passes.keys(s.cx,s.cy,s.cz,lo,n,sc,g,sc*PZ,gz,H,len,origin,key,0,count);
		Passes.keys(vx,vy,vz,0,m,sc,g,sc*PZ,gz,H,len,origin,key,n,count);
		final char[] table=this.table,count=this.count;
		final double[] P=this.P;
		int q=0;
		for (int a=1;a<H-1;a++) for (int b=1;b<H-1;b++) {
			final int row=(a*H+b)*len;
			for (int j=row;j<row+len;j++) {int k=count[j];count[j]=0;table[j]=(char)q;q+=k;}
			for (int j=q;j<q+3;j++) P[Passes.place(j)-6]=FAR;      // a search reads up to three slots past the end of a column
			q+=3;
		}
		Passes.scatter(s.cx,s.cy,s.cz,s.om,lo,n,key,table,P,place);
		Passes.scatterUnborn(vy,vz,m,key,n,table,P,born);
	}

	/**
	 * Phase 3. Returns the first candidate not done: c1, or an earlier one with max(w_A,w_B) v > MX. In that case the later
	 * collisions of the batch never happened; their velocities are forgotten, and the next batch starts with the same pair.
	 */
	private int weights(int lo,int n,int c0,int c1) {
		final double[] P=this.P,prob=this.prob;
		final int[] pair=this.pair,hits=this.hits,place=this.place,born=this.born;
		final long[] key=this.key;
		int c=c0,e=0;
		while (true) {
			final int stop=e<nHits?hits[e]:c1;
			c=c0+Passes.reject(pair,prob,c-c0,stop-c0,place,P);
			if (c<stop||e==nHits) break;
			final int ab=pair[c-c0],a=ab>>>16,b=ab&0xffff,pa=place[a],pb=place[b];
			if (Math.max(P[pa],P[pb])*prob[c-c0]>1) break;
			final double both=Passes.ballMean(P,table,(int)key[a],around,PZ,eps2,pa,blocks)*Passes.ballMean(P,table,(int)key[b],around,PZ,eps2,pb,blocks);
			P[pa-6]=FAR;P[pb-6]=FAR;
			final int na=born[2*e],nb=born[2*e+1];
			P[na-6]=vx[2*e];P[nb-6]=vx[2*e+1];P[na]=both;P[nb]=both;
			place[a]=na;place[b]=nb;key[a]=key[n+2*e];key[b]=key[n+2*e+1];
			c++;e++;
		}
		events+=e;
		if (c<c1) {
			final long ab=pair[c-c0],a=ab>>>16,b=ab&0xffff;
			forced=((a<<32)+n-1)/n<<32|((b<<32)+n-1)/n;      // random numbers that give this pair again
			pending=true;
		}
		// new velocities (in order, so that the last one counts) and weights back to the particles
		for (int i=0;i<e;i++) {
			final int ab=pair[hits[i]-c0],a=lo+(ab>>>16),b=lo+(ab&0xffff);
			s.cx[a]=vx[2*i];s.cy[a]=vy[2*i];s.cz[a]=vz[2*i];
			s.cx[b]=vx[2*i+1];s.cy[b]=vy[2*i+1];s.cz[b]=vz[2*i+1];
		}
		final double[] om=s.om;
		for (int i=0;i<n;i++) om[i]=P[place[i]];
		return c;
	}
}
