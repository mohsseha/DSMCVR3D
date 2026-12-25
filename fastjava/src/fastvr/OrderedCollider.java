package fastvr;

import java.util.Arrays;

/**
 * Variance-reduced collisions for large cells with few collisions per step, where sorting a cell into a velocity grid
 * would cost far more than the few searches in it.
 *
 * The particles of every cell are kept ordered by velocity bin (NX bins in cx, NY in cy, equally filled). That costs
 * almost nothing: the flight goes through the bins, and for each bin through all cells, so particles arrive in every
 * cell already in the order of the bins. Only the particles that get a new velocity, by a collision or at a wall, have
 * to be taken out before the flight and added to their new bin.
 *
 * Weights stay relative to the global reference; the ratio to the local one is computed only for the particles used.
 */
final class OrderedCollider extends Collider {
	private final Sim s;
	static final int NX=12,NY=12,NV=NX*NY;
	/** bin of velocity c along one axis: bin[(int)((c+RANGE)*FINE)] */
	private static final int RANGE=4,FINE=64;
	static final byte[] binX=equalBins(NX),binY=equalBins(NY);
	/** upper and lower limit of cy in bin iy */
	static final double[] loY=new double[NY],hiY=new double[NY];
	static {
		Arrays.fill(loY,Double.NEGATIVE_INFINITY);Arrays.fill(hiY,Double.POSITIVE_INFINITY);
		for (int i=1;i<binY.length;i++) if (binY[i]!=binY[i-1]) for (int b=binY[i-1];b<binY[i];b++) {hiY[b]=(double)i/FINE-RANGE;loY[b+1]=hiY[b];}
	}
	private static byte[] equalBins(int n) {
		int m=2*RANGE*FINE;
		double[] sum=new double[m+1];
		for (int i=0;i<m;i++) {double c=(i+0.5)/FINE-RANGE;sum[i+1]=sum[i]+Math.exp(-c*c);}
		byte[] b=new byte[m];
		for (int i=0;i<m;i++) b[i]=(byte)Math.min(n-1,(int)(n*0.5*(sum[i]+sum[i+1])/sum[m]));
		return b;
	}
	static int index(double c) {return Math.max(0,Math.min(2*RANGE*FINE-1,(int)((c+RANGE)*FINE)));}
	static int bin(double cx,double cy) {return binX[index(cx)]*NY+binY[index(cy)];}

	private final double eps,eps2;
	/** bin b of cell k is in slots seg[k*(NV+1)+b] ... seg[k*(NV+1)+b+1]-1 */
	private int[] seg,seg2;
	/** slots of the particles with a new velocity in this step, those of cell k from first[k] on, and their present bins */
	private int[] moved=new int[256];
	private final int[] first;
	private int nMoved;
	/** change of the sum of the global weights in the present cell and step */
	private final double[] change=new double[1];
	private final byte[] isMoved;
	private final int[] hit,block;
	private final double[] mask;
	/** bins of cell k from which a particle can reach a wall in one step, as stretches look[k][0] ... look[k][1]-1, look[k][2] ... */
	private final int[][] look;
	private final double[] factor;
	/** particles taken out of the order: position after the flight, velocity, weight; chained by bin */
	private double[] xy=new double[1024],xx=new double[1024],xv=new double[1024],xz=new double[1024],xw=new double[1024];
	private int[] next=new int[1024];
	private final int[] head=new int[NV];
	private int nx;

	OrderedCollider(Sim s) {
		super(s);this.s=s;
		eps=s.eps*(1+1e-12);eps2=s.eps*s.eps;
		seg=new int[s.K*(NV+1)];seg2=new int[seg.length];first=new int[s.K+1];
		isMoved=new byte[s.y.length];hit=new int[s.cap+8];block=new int[s.cap/4+NX+8];mask=new double[4*block.length];look=look(s.K,s.dt);factor=new double[s.K];
	}
	static int[][] look(int K,double dt) {
		final int[][] look=new int[K][];
		for (int k=0;k<K;k++) {
			final int[] r=new int[NV+2];
			int n=0;
			boolean open=false;
			for (int b=0;b<=NV;b++) {
				// lowest and highest position that the slowest and the fastest particle of the bin can reach from cell k
				// (with a margin for rounding in single precision)
				final boolean need=b<NV&&(loY[b%NY]*dt+k<1e-3||hiY[b%NY]*dt+k+1>K-1e-3);
				if (need!=open) {r[n++]=b;open=need;}
			}
			look[k]=Arrays.copyOf(r,n);
		}
		return look;
	}
	@Override boolean keepsGlobalWeights() {return true;}

	/** puts the particles of all cells in the order of the bins (at the start of a run) */
	void order() {
		final int[] at=new int[NV+1];
		for (int k=0;k<s.K;k++) {
			final int lo=s.start(k),hi=s.end[k];
			Arrays.fill(at,0);
			for (int i=lo;i<hi;i++) at[bin(s.cx[i],s.cy[i])+1]++;
			at[0]=lo;
			for (int b=0;b<NV;b++) at[b+1]+=at[b];
			System.arraycopy(at,0,seg,k*(NV+1),NV+1);
			for (int i=lo;i<hi;i++) {
				int p=at[bin(s.cx[i],s.cy[i])]++;
				s.y2[p]=s.y[i];s.cx2[p]=s.cx[i];s.cy2[p]=s.cy[i];s.cz2[p]=s.cz[i];s.w2[p]=s.w[i];
			}
		}
		System.arraycopy(s.end,0,s.end2,0,s.end.length);
		s.exchange();
		nMoved=0;Arrays.fill(first,0);Arrays.fill(isMoved,(byte)0);
	}

	/** the limits of the bins. Between two steps no particle is out of order */
	@Override void state(Io io) throws java.io.IOException {
		super.state(io);
		io.a(seg,0,seg.length);
		if (io.reading()) {nMoved=0;Arrays.fill(first,0);Arrays.fill(isMoved,(byte)0);}
	}

	@Override void collide(int k,int lo,int n) {
		final double[] cx=s.cx,cy=s.cy,cz=s.cz,w=s.w;
		final long[] r=s.rng.buf;
		final double a0=s.scale;
		begin(k,n);
		first[k]=nMoved;
		double imx=1/mx;
		change[0]=0;largest=0;
		int events=0;
		for (int c=0;c<cand;) {
			drawDirections(events);
			final int c0=c,at=s.rng.candidates(c,Math.min(CHUNK,cand-c));
			int c1=Math.min(c+CHUNK,cand);
			// runs of rejections in a kernel; what follows is for the pairs that collide or raise MX
			for (;(c=c0+Passes.orderedRejections(r,at,c-c0,c1-c0,lo,n,mx,cx,cy,cz,w,a0,s.al,s.bx,s.by,s.bz,s.ga,change))<c1;c++) {
				final long q=r[at+2*(c-c0)];
				final int pa=lo+(int)(((q>>>32)*n)>>>32),pb=lo+(int)(((q&0xffffffffL)*n)>>>32);
				final double dx=cx[pa]-cx[pb],dy=cy[pa]-cy[pb],dz=cz[pa]-cz[pb],v=Math.sqrt(dx*dx+dy*dy+dz*dz);
				final double ga=a0*s.ratio(cx[pa],cy[pa],cz[pa]),gb=a0*s.ratio(cx[pb],cy[pb],cz[pb]),wa=ga*w[pa],wb=gb*w[pb];
				final double seen=Math.max(1,Math.max(wa,wb))*v;
				if (seen>mx) {raiseBound(k,seen,c);imx=1/mx;if (cand<c1) c1=cand;}
				final double p=v*imx;
				if ((r[at+2*(c-c0)+1]>>>11)*0x1p-53<p) {
					final double both=mean(k,pa)*mean(k,pb)*a0*a0;
					final int d=dir++;events++;
					final double h=0.5*v,gx=0.5*(cx[pa]+cx[pb]),gy=0.5*(cy[pa]+cy[pb]),gz=0.5*(cz[pa]+cz[pb]),x=h*ex[d],y=h*ey[d],z=h*ez[d];
					cx[pa]=gx+x;cy[pa]=gy+y;cz[pa]=gz+z;
					cx[pb]=gx-x;cy[pb]=gy-y;cz[pb]=gz-z;
					final double na=both/a0*s.inverseRatio(cx[pa],cy[pa],cz[pa]),nb=both/a0*s.inverseRatio(cx[pb],cy[pb],cz[pb]);
					change[0]+=na-w[pa]+nb-w[pb];largest=Math.max(largest,na+nb);
					w[pa]=na;w[pb]=nb;
					if (isMoved[pa]==0) remember(pa);
					if (isMoved[pb]==0) remember(pb);
				} else if (pa!=pb) {
					final double f=p/(1-p),fa=(1-wb)*f,fb=(1-wa)*f;          // (1-w p)/(1-p) - 1
					change[0]+=w[pa]*fa+w[pb]*fb;
					w[pa]+=w[pa]*fa;w[pb]+=w[pb]*fb;
				}
			}
		}
		weightChange=change[0];
		s.collisions+=events;
		end(k);
	}
	private void remember(int p) {
		if (nMoved==moved.length) moved=Arrays.copyOf(moved,2*nMoved);
		moved[nMoved++]=p;isMoved[p]=1;
	}

	/** mean of (local weight)/scale of the particles of cell k closer than eps to the one in slot p */
	private double mean(int k,int p) {
		final double x=s.cx[p],y=s.cy[p],z=s.cz[p];
		final int x0=binX[index(x-eps)],x1=binX[index(x+eps)],y0=binY[index(y-eps)],y1=binY[index(y+eps)],base=k*(NV+1);
		int m=0;
		for (int b=x0;b<=x1;b++) m=Passes.ballBlocks(s.cx,s.cy,s.cz,seg[base+b*NY+y0],seg[base+b*NY+y1+1],x,y,z,eps2,block,mask,m);
		m=Passes.neighbours(block,mask,m,hit);
		// particles that collided earlier in this step are still stored in their old bin: some of them were not looked at above
		for (int i=first[k];i<nMoved;i++) {
			final int q=moved[i];
			final double dx=s.cx[q]-x,dy=s.cy[q]-y,dz=s.cz[q]-z;
			if (dx*dx+dy*dy+dz*dz<eps2) {
				boolean seen=false;
				for (int b=x0;b<=x1;b++) seen|=q>=seg[base+b*NY+y0]&&q<seg[base+b*NY+y1+1];
				if (!seen) hit[m++]=q;
			}
		}
		double sum=0;
		for (int i=0;i<m;i++) {final int q=hit[i];sum+=s.w[q]*s.ratio(s.cx[q],s.cy[q],s.cz[q]);}
		return sum/m;
	}

	/** set the factor by which the weights of cell k must be multiplied in the flight */
	void setFactor(int k,double f) {factor[k]=f;}

	/**
	 * Free flight of all particles for one step, with walls. First the particles that must be taken out of the order: those
	 * with new velocities and those that will hit a wall. What they leave behind is sent to a cell that is thrown away.
	 */
	void flight() {
		final double[] y=s.y,cx=s.cx,cy=s.cy,cz=s.cz,w=s.w;
		final int K=s.K,bottom=K,top=K+1;
		final double dt=s.dt,low=Replica.SHIFT,high=Replica.SHIFT+K;
		first[K]=nMoved;
		nx=0;Arrays.fill(head,-1);
		s.beginFlight();
		for (int k=0;k<K;k++) {
			final double f=factor[k];
			int m=0;
			for (int i=0;i<look[k].length;i+=2) m=Passes.wallHits(y,cy,seg[k*(NV+1)+look[k][i]],seg[k*(NV+1)+look[k][i+1]],dt,low,high,hit,m);
			for (int i=0;i<m;i++) {
				final int p=hit[i];
				if (isMoved[p]!=0) continue;              // see below
				final double h=y[p]+cy[p]*dt;
				toWall(h<low?bottom:top,p,h,f);
				y[p]=Replica.NOWHERE;cy[p]=0;
			}
			for (int i=first[k];i<first[k+1];i++) {
				final int p=moved[i];
				isMoved[p]=0;
				final double h=y[p]+cy[p]*dt;
				if (h<low||h>=high) toWall(h<low?bottom:top,p,h,f); else keep(h,cx[p],cy[p],cz[p],w[p]*f);
				y[p]=Replica.NOWHERE;cy[p]=0;
			}
		}
		nMoved=0;
		s.checkFull(s.end2);                      // too many arrivals at a wall for their slots?
		s.walls(this);
		// now everybody else, bin by bin
		final int trash=K+2;
		for (int b=0;b<NV;b++) {
			Passes.flyBin(b,NV+1,K,seg,factor,dt,y,cx,cy,cz,w,s.y2,s.cx2,s.cy2,s.cz2,s.w2,s.cellAt,s.end2);
			s.end2[trash]=s.start(trash);
			Passes.placeChain(head[b],next,xy,xx,xv,xz,xw,s.y2,s.cx2,s.cy2,s.cz2,s.w2,s.cellAt,s.end2);
			for (int k=0;k<K;k++) seg2[k*(NV+1)+b+1]=s.end2[k];
		}
		for (int k=0;k<K;k++) seg2[k*(NV+1)]=s.start(k);
		if (s.end2[bottom]>s.start(bottom)||s.end2[top]>s.start(top)) throw new IllegalStateException("a particle escaped through a wall");
		int[] t=seg;seg=seg2;seg2=t;
		s.checkFull(s.end2);
		s.exchange();
	}
	private void toWall(int wall,int p,double h,double f) {
		final int q=s.end2[wall]++;
		s.y2[q]=h;s.cy2[q]=s.cy[p];s.w2[q]=s.w[p]*f;s.arrival[q-s.start(wall)+(wall-s.K)*s.cap]=p;
	}
	private void room(int n) {
		if (nx+n<=next.length) return;
		final int m=2*(nx+n);
		xy=Arrays.copyOf(xy,m);xx=Arrays.copyOf(xx,m);xv=Arrays.copyOf(xv,m);xz=Arrays.copyOf(xz,m);xw=Arrays.copyOf(xw,m);next=Arrays.copyOf(next,m);
	}
	/** n particles that have finished their flight, to be placed in their new bins; weights w f */
	void keep(int n,double[] h,double[] x,double[] v,double[] z,double[] w,double f) {
		room(n);
		Passes.keep(n,h,x,v,z,w,f,nx,xy,xx,xv,xz,xw,next,head,binX,binY);
		nx+=n;
	}
	/** a particle that has finished its flight at height h, to be placed in its new bin */
	void keep(double h,double x,double v,double z,double weight) {
		room(1);
		final int b=bin(x,v);
		xy[nx]=h;xx[nx]=x;xv[nx]=v;xz[nx]=z;xw[nx]=weight;
		next[nx]=head[b];head[b]=nx++;
	}
}
