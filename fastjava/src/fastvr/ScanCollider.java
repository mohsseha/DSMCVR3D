package fastvr;

/**
 * Variance-reduced collisions for small cells: candidate by candidate, neighbours found by testing all particles of the cell.
 * Most particles of a cell are not touched in a step, so their global weights stay as they are; those of the others are
 * kept up to date along with the local ones (a rejection multiplies both by the same factor).
 */
final class ScanCollider extends Collider {
	private final Sim s;
	private final double eps2;
	/** change of the sum of the global weights in this cell and step */
	private final double[] change=new double[1];

	ScanCollider(Sim s) {super(s);this.s=s;eps2=s.eps*s.eps;}

	@Override void collide(int k,int lo,int n) {
		final double[] cx=s.cx,cy=s.cy,cz=s.cz,om=s.om,w=s.w;
		final long[] r=s.rng.buf;
		begin(k,n);
		cx[lo+n]=cx[lo+n+1]=cx[lo+n+2]=1e30;            // for scanMean
		double imx=1/mx;
		int events=0;
		change[0]=0;largest=0;
		for (int c=0;c<cand;) {
			final int c0=c,at=s.rng.candidates(c,Math.min(CHUNK,cand-c));
			int c1=Math.min(c+CHUNK,cand);
			drawDirections(events);
			// runs of rejections in a kernel; what follows is for the pairs that collide or raise MX
			for (;(c=c0+Passes.scanRejections(r,at,c-c0,c1-c0,lo,n,mx,cx,cy,cz,om,w,change))<c1;c++) {
				final long q=r[at+2*(c-c0)];
				final int a=(int)(((q>>>32)*n)>>>32),b=(int)(((q&0xffffffffL)*n)>>>32),pa=lo+a,pb=lo+b;
				final double dx=cx[pa]-cx[pb],dy=cy[pa]-cy[pb],dz=cz[pa]-cz[pb],v=Math.sqrt(dx*dx+dy*dy+dz*dz),wa=om[a],wb=om[b];
				final double seen=Math.max(1,Math.max(wa,wb))*v;
				if (seen>mx) {raiseBound(k,seen,c);imx=1/mx;if (cand<c1) c1=cand;}
				final double p=v*imx;
				if ((r[at+2*(c-c0)+1]>>>11)*0x1p-53<p) {
					final double both=Passes.scanMean(cx,cy,cz,om,lo,n,a,eps2)*Passes.scanMean(cx,cy,cz,om,lo,n,b,eps2);
					final int d=dir++;events++;
					final double h=0.5*v,gx=0.5*(cx[pa]+cx[pb]),gy=0.5*(cy[pa]+cy[pb]),gz=0.5*(cz[pa]+cz[pb]),x=h*ex[d],y=h*ey[d],z=h*ez[d];
					cx[pa]=gx+x;cy[pa]=gy+y;cz[pa]=gz+z;
					cx[pb]=gx-x;cy[pb]=gy-y;cz[pb]=gz-z;
					om[a]=both;om[b]=both;
					final double g=both/s.scale,na=g*s.inverseRatio(cx[pa],cy[pa],cz[pa]),nb=g*s.inverseRatio(cx[pb],cy[pb],cz[pb]);
					change[0]+=na-w[pa]+nb-w[pb];largest=Math.max(largest,na+nb);
					w[pa]=na;w[pb]=nb;
				} else {
					final double f=1/(1-p),fa=(1-wb*p)*f,fb=(1-wa*p)*f;
					om[a]=wa*fa;om[b]=wb*fb;
					if (a!=b) {
						final double ga=w[pa],gb=w[pb];
						change[0]+=ga*(fa-1)+gb*(fb-1);
						w[pa]=ga*fa;w[pb]=gb*fb;
					}
				}
			}
		}
		weightChange=change[0];
		s.collisions+=events;
		end(k);
	}

	@Override boolean keepsGlobalWeights() {return true;}
}
