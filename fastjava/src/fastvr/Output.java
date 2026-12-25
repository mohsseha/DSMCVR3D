package fastvr;

/** From accumulated sums to density, velocity, temperature and heat flux in SI units. */
final class Output {
	static final String[] NAMES={"density","velocity_x","velocity_y","temperature","heat_flux_y"};
	/** further columns of --moments: temperature of the motion across the channel alone (K), and the xy element of the pressure tensor (Pa) */
	static final String[] MORE={"temperature_y","pressure_xy"};

	/**
	 * Ratios of the accumulated sums, as Cell.n0(), ux(), uy(), T(), qy() form them (exact division in the velocity); then those of MORE.
	 * s holds the Replica.M sums of one cell over all samples.
	 */
	static double[] fields(CaseFile c,boolean vr,double[] s,int at,double samples) {
		final double f=1/(samples*c.perCell),d0=s[at]*f,dx=s[at+1]*f,dy=s[at+2]*f,dz=s[at+3]*f,d2=s[at+4]*f,dyy=s[at+5]*f,dxy=s[at+6]*f,dq=s[at+7]*f;
		final double base=vr?1:0;                     // the part of f carried by the reference Maxwellian
		final double n=base+d0,ux=dx/n,uy=dy/n,uz=dz/n;
		final double t=(base+2/3.*d2)/n-2/3.*(ux*ux+uy*uy+uz*uz);
		final double q=dq+2*ux*uy*dx+(ux*ux+3*uy*uy)*dy-uy*d2-2*ux*dxy-2*uy*dyy-uy*(ux*ux+uy*uy)*(d0+base)-base*2.5*uy;
		final double v=c.mostProbableSpeed();
		final double ty=2*((base/2+dyy)/n-uy*uy),pxy=dxy-n*ux*uy;
		return new double[]{n*c.n0,ux*v,uy*v,t*c.tRef,q*0.5*c.mass*c.n0*v*v*v,ty*c.tRef,pxy*c.mass*c.n0*v*v};
	}
}
