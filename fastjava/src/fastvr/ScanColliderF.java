package fastvr;

/** ScanCollider in single precision. */
final class ScanColliderF extends Collider {
	private final SimF s;
	private final float eps2;
	/** change of the sum of the global weights in this cell and step */
	private final double[] change=new double[1];

	ScanColliderF(SimF s) {super(s);this.s=s;eps2=(float)(s.eps*s.eps);}

	@Override void collide(int k,int lo,int n) {
		final float[] cx=s.cx,cy=s.cy,cz=s.cz,om=s.om,w=s.w;
		final long[] r=s.rng.buf;
		begin(k,n);
		float imx=(float)(1/mx);
		int events=0;
		change[0]=0;largest=0;
		for (int c=0;c<cand;) {
			drawDirections(events);
			final int c0=c,at=s.rng.candidates(c,Math.min(CHUNK,cand-c));
			int c1=Math.min(c+CHUNK,cand);
			// runs of rejections in a kernel; what follows is for the pairs that collide or raise MX
			for (;(c=c0+PassesF.scanRejections(r,at,c-c0,c1-c0,lo,n,mx,cx,cy,cz,om,w,change))<c1;c++) {
				final long q=r[at+2*(c-c0)];
				final int a=(int)(((q>>>32)*n)>>>32),b=(int)(((q&0xffffffffL)*n)>>>32),pa=lo+a,pb=lo+b;
				final float dx=cx[pa]-cx[pb],dy=cy[pa]-cy[pb],dz=cz[pa]-cz[pb],v=(float)Math.sqrt(dx*dx+dy*dy+dz*dz),wa=om[a],wb=om[b];
				final float seen=Math.max(1,Math.max(wa,wb))*v;
				if (seen>mx) {raiseBound(k,seen,c);imx=(float)(1/mx);if (cand<c1) c1=cand;}
				final float p=v*imx;
				if ((float)(r[at+2*(c-c0)+1]>>>11)*0x1p-53f<p) {
					final float both=PassesF.scanMean(cx,cy,cz,om,lo,n,a,eps2)*PassesF.scanMean(cx,cy,cz,om,lo,n,b,eps2);
					final int d=dir++;events++;
					final double h=0.5*v,gx=0.5*((double)cx[pa]+cx[pb]),gy=0.5*((double)cy[pa]+cy[pb]),gz=0.5*((double)cz[pa]+cz[pb]),x=h*ex[d],y=h*ey[d],z=h*ez[d];
					cx[pa]=(float)(gx+x);cy[pa]=(float)(gy+y);cz[pa]=(float)(gz+z);
					cx[pb]=(float)(gx-x);cy[pb]=(float)(gy-y);cz[pb]=(float)(gz-z);
					om[a]=both;om[b]=both;
					final double g=both/s.scale;
					final float na=(float)(g*s.inverseRatio(cx[pa],cy[pa],cz[pa])),nb=(float)(g*s.inverseRatio(cx[pb],cy[pb],cz[pb]));
					change[0]+=(double)na-w[pa]+nb-w[pb];largest=Math.max(largest,na+nb);
					w[pa]=na;w[pb]=nb;
				} else {
					// (1-w p)/(1-p) = 1 + (1-w) p/(1-p), in this form without loss of digits
					final float f=p/(1-p),fa=(1-wb)*f,fb=(1-wa)*f;
					om[a]=wa+wa*fa;om[b]=wb+wb*fb;
					if (a!=b) {
						final float ga=w[pa]*fa,gb=w[pb]*fb;
						change[0]+=ga+gb;
						w[pa]+=ga;w[pb]+=gb;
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
