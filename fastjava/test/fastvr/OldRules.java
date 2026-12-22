package fastvr;

import java.util.*;
import static java.lang.Math.*;

/**
 * The rules of the old code (edu/mit/husain/DSMCVR3D: Gas.java, Cell.java, GaussianNNEngine.java, myUtils.java),
 * written out directly from it in SI units, without looking at speed: same formulas, one particle at a time, brute-force
 * neighbours. The random draws are given by the caller. Only the velocity division is exact, as in the reference runs.
 */
final class OldRules {
	interface Draws {
		int[] pair(int candidate,int n);
		double uniform(int candidate);
		/** unit vector for collision number i of this cell and step */
		double[] direction(int i);
		/** standard normal x, z and nextBiased() for hit number i of a wall (0 bottom, 1 top) */
		double[] wall(int wall,int i);
	}
	static final double k=1.3806503e-23,CBAR=1.12838;
	final int cells,pkPerCell,PKS_EPS;
	final double n0Ref,TRef,mass,dia,mfp,mpvRef,wallSpeed,dt,Ly,dy,volume,neff,TTop,TBot;
	final boolean regular;
	double[] MX,carryOver;
	int[] collisions;
	double SigmaW0,SigmaWLastStep;
	/** particles: {y, cx, cy, cz, w} */
	List<double[]> pk=new ArrayList<>();

	OldRules(CaseFile c,boolean regular) {
		this.regular=regular;
		cells=c.cells;pkPerCell=c.perCell;PKS_EPS=c.neighbours;n0Ref=c.n0;TRef=c.tRef;mass=c.mass;dia=4e-10;TTop=c.tTop;TBot=c.tBot;
		mfp=1.0/(sqrt(2.0)*PI*dia*dia*n0Ref);
		mpvRef=sqrt(2*k*TRef/mass);
		wallSpeed=mpvRef*c.wall;
		dt=c.relDt*mfp/(CBAR*mpvRef);
		Ly=mfp/c.kn;dy=Ly/cells;
		volume=mfp*mfp*dy;                                    // cellx=cellz=1, NormalizedLx=NormalizedLz=1
		neff=mfp*mfp*Ly*n0Ref/(pkPerCell*cells);
		MX=new double[cells];Arrays.fill(MX,6.0*mpvRef);
		carryOver=new double[cells];collisions=new int[cells];
		SigmaW0=SigmaWLastStep=(double)pkPerCell*cells;
	}
	double eps() {return mpvRef*pow(PKS_EPS/(0.26*pkPerCell),1.0/3.0);}
	static double sq(double x) {return x*x;}

	static double nfmb(double cx,double cy,double cz,double ux,double uy,double uz,double n0,double mass,double T0) {
		return (1.2376694183279517e33*pow(mass,1.5)*n0)/(exp((3.6214818480827467e22*mass*(sq(cx-ux)+sq(cy-uy)+sq(cz-uz)))/T0)*pow(T0,1.5));
	}

	/** Gas.move with Gas.step: top and bottom give, in order of arrival number, which particle is hit number i */
	void move(Draws r,List<double[]> bottomHits,List<double[]> topHits) {
		double SigmaWinTop=0,SigmaWinBottom=0;
		IdentityHashMap<double[],Integer> top=new IdentityHashMap<>(),bottom=new IdentityHashMap<>();
		for (int i=0;i<topHits.size();i++) top.put(topHits.get(i),i);
		for (int i=0;i<bottomHits.size();i++) bottom.put(bottomHits.get(i),i);
		int nt=0,nb=0;
		double mpvTop=sqrt(2*k*TTop/mass),mpvBottom=sqrt(2*k*TBot/mass);
		for (double[] p:pk) {
			double left=dt;
			while (true) {
				double y0=p[0],cy=p[2];
				if (cy>0) {
					double tw=(Ly-y0)/cy;
					if (left>tw) {
						double[] d=r.wall(1,top.get(p));nt++;
						double cx=mpvTop/sqrt(2.)*d[0]+wallSpeed,cz=mpvTop/sqrt(2.)*d[1];
						cy=-mpvTop*d[2];
						SigmaWinTop+=p[4];
						p[4]=(nfmb(cx,cy,cz,0,0,0,1.0,mass,TRef)/nfmb(cx,cy,cz,wallSpeed,0,0,1.0,mass,TTop))*sqrt(TTop/TRef);
						p[0]=Ly-1.e-12;p[1]=cx;p[2]=cy;p[3]=cz;
						left-=tw;continue;
					}
				} else {
					double tw=-y0/cy;
					if (left>tw) {
						double[] d=r.wall(0,bottom.get(p));nb++;
						double cx=mpvBottom/sqrt(2.)*d[0]-wallSpeed,cz=mpvBottom/sqrt(2.)*d[1];
						cy=mpvBottom*d[2];
						SigmaWinBottom+=p[4];
						p[4]=(nfmb(cx,cy,cz,0,0,0,1.0,mass,TRef)/nfmb(cx,cy,cz,-wallSpeed,0,0,1.0,mass,TBot))*sqrt(TBot/TRef);
						p[0]=1.e-12;p[1]=cx;p[2]=cy;p[3]=cz;
						left-=tw;continue;
					}
				}
				p[0]=y0+cy*left;
				break;
			}
		}
		if (nt!=topHits.size()||nb!=bottomHits.size()) throw new AssertionError("wall hits: old rules "+nb+", "+nt+"; new code "+bottomHits.size()+", "+topHits.size());
		if (!regular) {makeWtSum(topHits,SigmaWinTop);makeWtSum(bottomHits,SigmaWinBottom);}
	}
	static double sumW(List<double[]> l) {double s=0;for (double[] p:l) s+=p[4];return s;}
	static void makeWtSum(List<double[]> l,double target) {if (l.isEmpty()) return;double f=target/sumW(l);for (double[] p:l) p[4]*=f;}

	/** Gas.sort: global rescale, cells */
	List<List<double[]>> sort() {
		double a=SigmaW0/SigmaWLastStep;
		SigmaWLastStep=0;
		List<List<double[]>> cell=new ArrayList<>();
		for (int i=0;i<cells;i++) cell.add(new ArrayList<>());
		for (double[] p:pk) {
			SigmaWLastStep+=(p[4]*=a);
			cell.get((int)(p[0]/dy)).add(p);
			if (regular) p[4]=1;
		}
		return cell;
	}

	/** the moments of one cell and one step, as Sums.addpk collects them: count, w, then x y z xy x2 y2 z2 yx2 yy2 yz2, plain and weighted */
	static double[][] sums(List<double[]> cell) {
		double[][] s=new double[2][11];
		for (double[] p:cell) for (int e=0;e<2;e++) {
			double w=e==0?1:p[4],cx=p[1],cy=p[2],cz=p[3];
			double[] v={w,w*cx,w*cy,w*cz,w*cx*cy,w*cx*cx,w*cy*cy,w*cz*cz,w*cy*cx*cx,w*cy*cy*cy,w*cy*cz*cz};
			for (int j=0;j<11;j++) s[e][j]+=v[j];
		}
		return s;
	}
	/** Cell.n0, ux, uy, uz, T and qy after Nsteps steps, Nsamples particles in all */
	double[] state(double[][] s,double Nsteps,double Nsamples) {
		double[] NE=s[0],Eq=s[1];
		double n0=(1.0/volume)*(neff*(NE[0]/Nsteps-Eq[0]/Nsteps+pkPerCell));
		double c=neff/(volume*n0)*(Nsamples/Nsteps);
		double ux=c*(NE[1]-Eq[1])/Nsamples,uy=c*(NE[2]-Eq[2])/Nsamples,uz=c*(NE[3]-Eq[3])/Nsamples;
		double d2=Nsamples*((NE[5]+NE[6]+NE[7])-(Eq[5]+Eq[6]+Eq[7]))/Nsamples/Nsteps;
		double T=-((ux*ux+uy*uy+uz*uz)*mass)/(3.*k)+(n0Ref*TRef)/n0+(d2*mass*neff)/(3.*k*volume*n0);
		if (T<0) {
			double rho=(1.0/volume)*neff*NE[0]/Nsteps,cn=neff/(volume*rho)/Nsteps;
			double U2=sq(cn*NE[1])+sq(cn*NE[2])+sq(cn*NE[3]);
			T=(mass*(-U2+((NE[5]+NE[6]+NE[7])/Nsteps*neff)/(volume*rho)))/(3.*k);
		}
		double f=neff/Nsteps;
		double WsumEq=neff*Eq[0]/Nsteps,WsumNE=neff*NE[0]/Nsteps;
		// Cell.qy, with the two missing factors put in (PROFILE.md section 8, item 23): WsumNE in R, volume in phieq
		double R=2.*f*NE[1]*ux*uy-uy*(ux*ux+uy*uy)*WsumNE+f*NE[2]*(ux*ux+3.*uy*uy)-uy*f*NE[5]-2*ux*f*NE[4]-3.*uy*f*NE[6]+f*NE[8]+f*NE[9]+f*NE[10]-uy*f*NE[7];
		double WR=2.*f*Eq[1]*ux*uy-uy*(ux*ux+uy*uy)*WsumEq+f*Eq[2]*(ux*ux+3.*uy*uy)-uy*f*Eq[5]-2*ux*f*Eq[4]-3.*uy*f*Eq[6]+f*Eq[8]+f*Eq[9]+f*Eq[10]-uy*f*Eq[7];
		double phieq=(mass*((-5*k*n0Ref*TRef*volume*uy)/mass-n0Ref*volume*uy*(ux*ux+uy*uy)))/(2.*volume);
		return new double[]{n0,ux,uy,uz,T,(mass*(R-WR))/(2.*volume)+phieq};
	}
	/** Cell.rhoNE, uxne, uyne, Tne, qyne with exact division and the missing factor in R */
	double[] plainState(double[][] s,double Nsteps) {
		double[] NE=s[0];
		double rho=(1.0/volume)*neff*NE[0]/Nsteps,cn=neff/(volume*rho)/Nsteps,ux=cn*NE[1],uy=cn*NE[2],uz=cn*NE[3],f=neff/Nsteps;
		double T=(mass*(-(ux*ux+uy*uy+uz*uz)+((NE[5]+NE[6]+NE[7])/Nsteps*neff)/(volume*rho)))/(3.*k);
		double R=2.*f*NE[1]*ux*uy-uy*(ux*ux+uy*uy)*f*NE[0]+f*NE[2]*(ux*ux+3.*uy*uy)-uy*f*NE[5]-2*ux*f*NE[4]-3.*uy*f*NE[6]+f*NE[8]+f*NE[9]+f*NE[10]-uy*f*NE[7];
		return new double[]{rho,ux,uy,uz,T,mass*R/(2.*volume)};
	}

	/** Gas.collide for one cell */
	void collideCell(int ic,List<double[]> cell,Draws r) {
		if (regular) {collideUsingKDE(ic,cell,r);return;}
		double WCellInit=sumW(cell);
		double[] st=state(sums(cell),1,cell.size());
		adjRefPDF(cell,new double[]{n0Ref,0,0,0,TRef},st);
		collideUsingKDE(ic,cell,r);
		adjRefPDF(cell,st,new double[]{n0Ref,0,0,0,TRef});
		makeWtSum(cell,WCellInit);
	}
	/** states are {n0, ux, uy, uz, T0} */
	void adjRefPDF(List<double[]> cell,double[] from,double[] to) {
		for (double[] p:cell) p[4]*=nfmb(p[1],p[2],p[3],to[1],to[2],to[3],to[0],mass,to[4])/nfmb(p[1],p[2],p[3],from[1],from[2],from[3],from[0],mass,from[4]);
	}
	int calculateCandidatesIncludingCarryOver(int ic,int cellNum) {
		double exact=((double)cellNum*(double)cellNum*PI*dia*dia*MX[ic]*neff*dt)/(2.000000*volume);
		exact+=carryOver[ic];
		int candidates=(int)exact;
		carryOver[ic]=exact-candidates;
		return candidates;
	}
	void collideUsingKDE(int ic,List<double[]> cell,Draws r) {
		double eps=eps();
		collisions[ic]=0;
		int candidates=calculateCandidatesIncludingCarryOver(ic,cell.size());
		for (int i=0;i<candidates;i++) {
			int[] ab=r.pair(i,cell.size());
			double[] A=cell.get(ab[0]),B=cell.get(ab[1]);
			double vij=sqrt(sq(A[1]-B[1])+sq(A[2]-B[2])+sq(A[3]-B[3]));
			double mxwt=max(1.0,max(A[4],B[4]));
			if (mxwt*vij>MX[ic]) {MX[ic]=1.1*mxwt*vij;candidates=calculateCandidatesIncludingCarryOver(ic,cell.size());}
			double PNE=vij/MX[ic];
			if (r.uniform(i)<PNE) {
				double whatA=wKDE(cell,A,eps),whatB=wKDE(cell,B,eps);
				double[] d=r.direction(collisions[ic]++);
				double vx=0.5*(A[1]+B[1]),vy=0.5*(A[2]+B[2]),vz=0.5*(A[3]+B[3]);
				A[1]=vx+0.5*vij*d[0];A[2]=vy+0.5*vij*d[1];A[3]=vz+0.5*vij*d[2];
				B[1]=vx-0.5*vij*d[0];B[2]=vy-0.5*vij*d[1];B[3]=vz-0.5*vij*d[2];
				A[4]=(B[4]=whatA*whatB);
			} else {
				double PeqA=B[4]*vij/MX[ic],PeqB=A[4]*vij/MX[ic];
				A[4]*=((1.0-PeqA)/(1.0-PNE));
				B[4]*=((1.0-PeqB)/(1.0-PNE));
			}
		}
	}
	double wKDE(List<double[]> cell,double[] p,double eps) {
		if (regular) return 1;
		double sum=0;int n=0;
		for (double[] q:cell) {
			double dx=q[1]-p[1],dy=q[2]-p[2],dz=q[3]-p[3];
			if ((dx*dx+dy*dy+dz*dz)<(eps*eps)) {sum+=q[4];n++;}
		}
		return sum/n;
	}
}
