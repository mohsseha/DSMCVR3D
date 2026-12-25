package fastvr;

/**
 * A start away from equilibrium, "initial_state" in the case file: in every cell a Maxwellian with its own density, velocity and
 * temperature, or two of them that stream against each other along the walls (the relaxation problem of the 2008 paper).
 * A particle drawn from it has the weight f_global/f_initial. Units as in Replica.
 */
final class InitialState {
	/** per cell: density over its mean, velocity along the walls and across, temperature; and the speed of the two streams */
	final double[] n,ux,uy,t;
	final double stream;
	/** below[k] = sum of the densities of the cells below cell k */
	private final double[] below;

	InitialState(double[] density,double[] ux,double[] uy,double[] t,double stream) {
		final int K=density.length;
		this.ux=ux;this.uy=uy;this.t=t;this.stream=stream;
		double sum=0;
		for (double x:density) {if (!(x>=0)) throw new IllegalArgumentException("case file: a density of the initial state is negative");sum+=x;}
		if (!(sum>0)) throw new IllegalArgumentException("case file: the density of the initial state is zero everywhere");
		for (double x:t) if (!(x>0)) throw new IllegalArgumentException("case file: the temperatures of the initial state must be positive");
		n=new double[K];below=new double[K+1];
		for (int k=0;k<K;k++) {n[k]=density[k]*(K/sum);below[k+1]=below[k]+n[k];}
	}
	@Override public String toString() {return "density "+java.util.Arrays.toString(n)+", velocity "+java.util.Arrays.toString(ux)+" "+java.util.Arrays.toString(uy)+", temperature "+java.util.Arrays.toString(t)+", streams "+stream;}
	double thinnest() {double m=n[0];for (double x:n) m=Math.min(m,x);return m;}
	double hottest() {double m=t[0];for (double x:t) m=Math.max(m,x);return m;}
	/** fastest drift across the channel */
	double drift() {double m=0;for (double x:uy) m=Math.max(m,Math.abs(x));return m;}
	double densest() {double m=0;for (double x:n) m=Math.max(m,x);return m;}
	double coldest() {double m=t[0];for (double x:t) m=Math.min(m,x);return m;}

	/** one particle: p = height above the bottom wall, velocity x, y, z, weight */
	void draw(Rng r,double[] p) {
		final int K=n.length;
		final double at=r.nextDouble()*below[K];
		int k=0;
		while (k<K-1&&at>=below[k+1]) k++;
		while (n[k]==0) k--;                              // only by rounding at the very end
		p[0]=Math.min(k+(at-below[k])/n[k],Math.nextDown(k+1.0));
		final double s=Math.sqrt(0.5*t[k]),a=s*r.nextGaussian(),b=s*r.nextGaussian(),c=s*r.nextGaussian(),u=stream==0?0:r.nextDouble()<0.5?-stream:stream;
		p[1]=ux[k]+u+a;p[2]=uy[k]+b;p[3]=c;
		p[4]=weight(k,p[1],p[2],c);
	}
	/** f_global/f_initial in cell k. The exponents are combined first, so that none can leave the range of exp */
	double weight(int k,double x,double y,double z) {
		final double dx=x-ux[k],dy=y-uy[k],T=t[k],rest=(dy*dy+z*z)/T-(x*x+y*y+z*z),up=dx-stream,down=dx+stream;
		final double f=T*Math.sqrt(T)/n[k];
		if (stream==0) return f*Math.exp(rest+dx*dx/T);
		return 2*f/(Math.exp(-rest-up*up/T)+Math.exp(-rest-down*down/T));
	}
}
