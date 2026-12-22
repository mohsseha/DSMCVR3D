package fastvr;

/** GridCollider in single precision; the grid array holds groups of four slots x0-x3 y0-y3 z0-z3 w0-w3. */
final class GridColliderF extends Collider {
	private final SimF s;
	static final float FAR=1e15f;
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
	private final float[] V;
	/** the new velocities of the batch, two per collision, and the places of their weights in P */
	private final int room;
	private final float[] vx,vy,vz;
	private final int[] born;
	/** table position of the present velocity of particle i, and from key[n] on those of the new velocities */
	private final int[] key;
	/** all velocities in grid order with the present weights: see place in PassesF */
	private final float[] P;
	/** particle -> place of its weight in P */
	private final int[] place;
	private final int[] blocks=new int[8192];
	/** candidates of the batch: both particles, v/MX; and which of them collide */
	private int[] pair=new int[1024],hits;
	private float[] prob=new float[1024];
	private int nHits,events;
	private boolean pending;private long forced;
	private final double eps2;

	GridColliderF(SimF s) {
		super(s);this.s=s;
		final double eps=s.eps*(1+1e-12);
		eps2=s.eps*s.eps;
		PZ=2;
		g=(int)Math.ceil(1.6/eps);gz=g*PZ;             // beyond 1.6 most probable speeds there are few particles
		H=2*g+3;len=2*gz+2*PZ+2;origin=((g+1)*H+g+1)*len+PZ+1+gz;
		table=new char[H*H*len];count=new char[table.length];
		for (int a=0;a<9;a++) around[a]=((a/3-1)*H+a%3-1)*len;
		V=new float[4*s.cap+8];
		// slot numbers must fit into 16 bits; if that leaves less room for new velocities than needed, a cell is done in several batches
		final int border=4*H*H+16;
		room=Math.min(s.cap,65535-s.cap-border)&-2;
		if (room<s.cap/8) throw new IllegalArgumentException("too many particles per cell for the velocity grid: "+s.N0);
		vx=new float[room+8];vy=new float[room+8];vz=new float[room+8];born=new int[room+8];key=new int[s.cap+room+8];
		final int slots=s.cap+room+border;
		P=new float[4*slots+W+16];
		place=new int[s.cap+8];hits=new int[room/2+8];
	}

	@Override void collide(int k,int lo,int n) {
		begin(k,n);
		events=0;pending=false;
		for (int c=0;c<cand;) {
			if (pending) {                              // a pair that may raise MX: decide now, all weights are up to date
				int a=(int)(((forced>>>32)*n)>>>32),b=(int)(((forced&0xffffffffL)*n)>>>32),pa=lo+a,pb=lo+b;
				double seen=Math.max(1,Math.max(s.om[a],s.om[b]))*PassesF.relativeSpeed(s.cx,s.cy,s.cz,pa,pb);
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
		if (pair.length<cand-c0+4) {pair=new int[(cand-c0)*5/4+4];prob=new float[pair.length];}
		PassesF.interleave(s.cx,s.cy,s.cz,lo,n,V);
		int c=c0,h=0;
		while (c<cand) {
			final int m=Math.min(Math.min(CHUNK,cand-c),room/2-h);
			if (m==0) break;                            // no room for more velocities: the rest in another batch
			drawDirections(events+h);
			final int at=s.rng.candidates(c,m);
			if (pending) {r[at]=forced;pending=false;}
			final long done=PassesF.velocities(r,at,m,n,mx,V,pair,prob,c-c0,c,hits,h,vx,vy,vz,2*h,ex,ey,ez,dir);
			final int i=(int)(done>>>32);
			h+=(int)done;dir+=(int)done;c+=i;
			if (i<m) {pending=true;forced=r[at+2*i];break;}
		}
		nHits=h;
		return c;
	}

	/** Phase 2. Counting sort of the cell's n velocities and the m that will arise into the grid. */
	private void sort(int lo,int n,int m) {
		final float sc=(float)(Math.sqrt(1/eps2)/(1+1e-5));      // the margin is larger than the rounding errors
		PassesF.keys(s.cx,s.cy,s.cz,lo,n,sc,g,sc*PZ,gz,H,len,origin,key,0,count);
		PassesF.keys(vx,vy,vz,0,m,sc,g,sc*PZ,gz,H,len,origin,key,n,count);
		final char[] table=this.table,count=this.count;
		final float[] P=this.P;
		int q=0;
		for (int a=1;a<H-1;a++) for (int b=1;b<H-1;b++) {
			final int row=(a*H+b)*len;
			for (int j=row;j<row+len;j++) {int k=count[j];count[j]=0;table[j]=(char)q;q+=k;}
			for (int j=q;j<q+3;j++) P[PassesF.place(j)-12]=FAR;      // a search reads up to three slots past the end of a column
			q+=3;
		}
		PassesF.scatter(s.cx,s.cy,s.cz,s.om,lo,n,key,table,P,place);
		PassesF.scatterUnborn(vy,vz,m,key,n,table,P,born);
	}

	/**
	 * Phase 3. Returns the first candidate not done: c1, or an earlier one with max(w_A,w_B) v > MX. In that case the later
	 * collisions of the batch never happened; their velocities are forgotten, and the next batch starts with the same pair.
	 */
	private int weights(int lo,int n,int c0,int c1) {
		final float[] P=this.P,prob=this.prob;
		final int[] pair=this.pair,hits=this.hits,place=this.place,born=this.born;
		final int[] key=this.key;
		int c=c0,e=0;
		while (true) {
			final int stop=e<nHits?hits[e]:c1;
			c=c0+PassesF.reject(pair,prob,c-c0,stop-c0,place,P);
			if (c<stop||e==nHits) break;
			final int ab=pair[c-c0],a=ab>>>16,b=ab&0xffff,pa=place[a],pb=place[b];
			if (Math.max(P[pa],P[pb])*prob[c-c0]>1) break;
			final float both=PassesF.ballMean(P,table,key[a],around,PZ,(float)eps2,pa,blocks)*PassesF.ballMean(P,table,key[b],around,PZ,(float)eps2,pb,blocks);
			P[pa-12]=FAR;P[pb-12]=FAR;
			final int na=born[2*e],nb=born[2*e+1];
			P[na-12]=vx[2*e];P[nb-12]=vx[2*e+1];P[na]=both;P[nb]=both;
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
		final float[] om=s.om;
		for (int i=0;i<n;i++) om[i]=P[place[i]];
		return c;
	}
}
