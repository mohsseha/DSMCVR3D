package fastvr;

import java.nio.file.*;
import java.util.*;

/**
 * Deterministic tests: the fast code against OldRules with the same random draws, particle by particle.
 * Run: ./test.sh   (some seconds). Exit code 0 = all passed.
 */
public final class Tests {
	static int failed=0;
	static void check(String what,double worst,double limit) {
		boolean ok=worst<=limit;                      // false for NaN
		if (!ok) failed++;
		System.out.printf("%-4s %-78s worst %.1e  limit %.0e%n",ok?"ok":"FAIL",what,worst,limit);
	}
	static double rel(double a,double b,double scale) {return Math.abs(a-b)/scale;}

	/** random numbers that depend only on (step, cell, index), readable by both codes */
	static final class Script extends Rng {
		final long seed;long now;
		Script(long seed) {super(seed,true);this.seed=seed;}
		void at(int step,int cell) {now=mix(seed*1000003+step*7919L+cell);}
		long raw(int kind,long i) {return mix(now+mix(kind*0x9E3779B97F4A7C15L+i));}
		double u(int kind,long i) {return (raw(kind,i)>>>11)*0x1p-53;}
		@Override public int candidates(int first,int count) {
			for (int i=0;i<count;i++) {buf[2*i]=raw(1,first+i);buf[2*i+1]=raw(2,first+i);}
			return 0;
		}
		double[] dir(int i) {
			double c=1-2*u(3,i),s=Math.sqrt(1-c*c),f=2*Math.PI*u(4,i);
			return new double[]{c,s*Math.cos(f),s*Math.sin(f)};
		}
		@Override public void directions(double[] x,double[] y,double[] z,int at,int first,int count) {
			for (int i=0;i<count;i++) {double[] d=dir(first+i);x[at+i]=d[0];y[at+i]=d[1];z[at+i]=d[2];}
		}
		private double gauss(int kind,long i) {return Math.sqrt(-2*Math.log(1-u(kind,2*i)))*Math.cos(2*Math.PI*u(kind,2*i+1));}
		double normal(int wall,int i,int component) {return gauss(10+wall*2+component,i);}
		double exponential(int wall,int i) {return -Math.log(1-u(20+wall,i));}
		@Override public void wall(int wall,int n,double[] a,double[] b,double[] e1,double[] e2) {
			for (int i=0;i<n;i++) {a[i]=normal(wall,i,0)/Math.sqrt(2);b[i]=normal(wall,i,1)/Math.sqrt(2);e1[i]=a[i]*a[i]+b[i]*b[i];e2[i]=exponential(wall,i);}
		}
	}
	static OldRules.Draws draws(Script r) {
		return new OldRules.Draws() {
			public int[] pair(int c,int n) {long q=r.raw(1,c);return new int[]{(int)(((q>>>32)*n)>>>32),(int)(((q&0xffffffffL)*n)>>>32)};}
			public double uniform(int c) {return r.u(2,c);}
			public double[] direction(int i) {return r.dir(i);}
			public double[] wall(int w,int i) {return new double[]{r.normal(w,i,0),r.normal(w,i,1),Math.sqrt(r.exponential(w,i))};}
		};
	}

	/** a case file with chosen numbers */
	static CaseFile make(double kn,int cells,int perCell,double relDt,double wall,double dT) throws Exception {return make(kn,cells,perCell,relDt,wall,dT,10);}
	static CaseFile make(double kn,int cells,int perCell,double relDt,double wall,double dT,int neighbours) throws Exception {return make(kn,cells,perCell,relDt,wall,dT,neighbours,"");}
	/** extra: more entries for "parameters", each with a comma before it */
	static CaseFile make(double kn,int cells,int perCell,double relDt,double wall,double dT,int neighbours,String extra) throws Exception {
		String s="{\"name\":\"test\",\"kind\":\"steady\",\"parameters\":{\"knudsen\":"+kn+",\"cells\":"+cells+",\"particles_per_cell\":"+perCell
			+",\"neighbours_per_kernel\":"+neighbours+",\"time_step_over_mean_collision_time\":"+relDt+",\"wall_speed_over_most_probable_speed\":"+wall
			+",\"wall_temperature_top_K\":"+(300+dT)+",\"wall_temperature_bottom_K\":"+(300-dT)+",\"reference_temperature_K\":300.0"
			+",\"reference_number_density_per_m3\":1.4e+17,\"molecular_mass_kg\":5e-26,\"molecular_diameter_m\":4e-10,\"total_steps\":10,\"transient_snapshots\":5,\"steady_sampling_starts_at_step\":0"+extra+"}}";
		Path f=Files.createTempFile("case",".json");
		Files.writeString(f,s);
		CaseFile c=new CaseFile(f);Files.delete(f);
		return c;
	}

	/** true while the single-precision variant is tested */
	static boolean single;
	/** true: after every step the old rules take over the state of the fast code, so that rounding does not add up and runs can be long */
	static boolean follow;
	/** true: after every step the fast code is saved and goes on in a new Replica that has read it */
	static boolean restarting;
	/** state of a long run, for the message if it is stopped */
	static int done;static double soFarC,soFarW;
	/** access to the particle arrays of either version */
	interface Data {double y(int i);double cx(int i);double cy(int i);double cz(int i);double w(int i);void w(int i,double v);}
	static Data data(Replica r) {
		if (r instanceof Sim s) return new Data() {
			public double y(int i) {return s.y[i];} public double cx(int i) {return s.cx[i];} public double cy(int i) {return s.cy[i];} public double cz(int i) {return s.cz[i];}
			public double w(int i) {return s.w[i];} public void w(int i,double v) {s.w[i]=v;}
		};
		if (r instanceof PlainSim s) return new Data() {
			public double y(int i) {return s.R[4*i+3];} public double cx(int i) {return s.R[4*i];} public double cy(int i) {return s.R[4*i+1];} public double cz(int i) {return s.R[4*i+2];}
			public double w(int i) {return 1;} public void w(int i,double v) {}
		};
		if (r instanceof PlainSimF s) return new Data() {
			public double y(int i) {return s.R[4*i+3];} public double cx(int i) {return s.R[4*i];} public double cy(int i) {return s.R[4*i+1];} public double cz(int i) {return s.R[4*i+2];}
			public double w(int i) {return 1;} public void w(int i,double v) {}
		};
		final SimF s=(SimF)r;
		return new Data() {
			public double y(int i) {return s.y[i];} public double cx(int i) {return s.cx[i];} public double cy(int i) {return s.cy[i];} public double cz(int i) {return s.cz[i];}
			public double w(int i) {return s.w[i];} public void w(int i,double v) {s.w[i]=(float)v;}
		};
	}

	/**
	 * Whole steps of the two codes side by side, from the same particles with the same draws: sampling sums, output formulas,
	 * collisions, MX and carry-over, then flight, walls. The old rules continue from their own state (or see follow).
	 * In single precision a particle can end up on the other side of a cell boundary by rounding. The cells concerned are then left
	 * out of the comparison of this step, and the old rules take over the state of the fast code.
	 */
	static void steps(String name,CaseFile c,boolean vr,int steps,double mxStart,double noise) {
		if (vr&&!name.startsWith(Replica.engine(c))) System.setProperty("fastvr.engine",name.substring(0,name.indexOf(',')));
		if (single) name="single: "+name;
		Script r=new Script(77);
		Replica s=Replica.create(c,vr,single);
		Data d=data(s);
		final boolean ordered=vr&&Replica.engine(c).equals("ordered");
		OldRules o=new OldRules(c,!vr);
		final double v0=o.mpvRef,L=o.dy;
		s.newReplica(r);r.at(-1,0);s.begin();
		Random q=new Random(5);
		if (vr) for (int k=0;k<s.K;k++) for (int i=s.start(k);i<s.end[k];i++) d.w(i,d.w(i)*(1+noise*q.nextGaussian()));   // weights with some spread
		if (vr) {double t=0;for (int k=0;k<s.K;k++) for (int i=s.start(k);i<s.end[k];i++) t+=d.w(i);s.sumW=t;o.SigmaWLastStep=t;}
		if (mxStart>0) {Arrays.fill(s.mx,mxStart);Arrays.fill(o.MX,mxStart*v0);}
		// give the old rules the same particles; order[k] = the fast code's order of particles in cell k
		List<List<double[]>> order=new ArrayList<>();
		for (int k=0;k<s.K;k++) {
			List<double[]> l=new ArrayList<>();
			for (int i=s.start(k);i<s.end[k];i++) {double[] p={(d.y(i)-Replica.SHIFT)*L,d.cx(i)*v0,d.cy(i)*v0,d.cz(i)*v0,d.w(i)};l.add(p);o.pk.add(p);}
			order.add(l);
		}
		double eC=0,eW=0,eY=0,eOut=0,eMx=0,eSum=0;int coll=0,grow=0,hits=0,parted=0;long compared=0;
		double[] mxBefore=s.mx.clone();
		for (int t=0;t<steps;t++) {
			if (restarting) {s=reborn(c,s,r);d=data(s);}
			final Replica s0=s;final Data d0=d;
			List<List<double[]>> cells=o.sort();
			for (int k=0;k<s.K;k++) if (cells.get(k).size()!=order.get(k).size()) throw new AssertionError(name+": step "+t+" cell "+k+" holds "+order.get(k).size()+" particles, old rules "+cells.get(k).size());
			double[] sums=new double[s.K*Replica.M];
			final int now=t;
			s.onCell=k->r.at(now,k);
			s.onWalls=()->{r.at(now,1000);s0.hits[0]=s0.end2[s0.K]-s0.start(s0.K);s0.hits[1]=s0.end2[s0.K+1]-s0.start(s0.K+1);};
			double[][] want=new double[s.K][],more=new double[s.K][];
			for (int k=0;k<s.K;k++) {double[][] m=OldRules.sums(order.get(k));want[k]=vr?o.state(m,1,order.get(k).size()):o.plainState(m,1);more[k]=more(o,m,vr);}
			s.step(sums,0,false);
			for (int k=0;k<s.K;k++) {
				double[] f=Output.fields(c,vr,sums,k*Replica.M,1);
				eOut=Math.max(eOut,rel(f[0],want[k][0],o.n0Ref));eOut=Math.max(eOut,rel(f[1],want[k][1],v0));eOut=Math.max(eOut,rel(f[2],want[k][2],v0));
				if (!(vr&&f[3]<0)) eOut=Math.max(eOut,rel(f[3],want[k][4],300));      // the old code then shows the plain temperature instead (README.md)
				eOut=Math.max(eOut,rel(f[4],want[k][5],0.5*o.mass*o.n0Ref*v0*v0*v0));
				eOut=Math.max(eOut,Math.max(rel(f[5],more[k][0],300),rel(f[6],more[k][1],o.mass*o.n0Ref*v0*v0)));
				double before=OldRules.sumW(order.get(k));
				r.at(t,k);o.collideCell(k,order.get(k),draws(r));
				eSum=Math.max(eSum,rel(OldRules.sumW(order.get(k)),before,before));
				coll+=o.collisions[k];
				eMx=Math.max(eMx,rel(s.mx[k],o.MX[k]/v0,1));eMx=Math.max(eMx,rel(s.carry[k],o.carryOver[k],Math.max(1,s.candFactor*order.get(k).size()*order.get(k).size()*s.mx[k])));   // it is what remains of the number of candidates
				if (s.mx[k]>mxBefore[k]) grow++;
			}
			mxBefore=s.mx.clone();
			// arrival order at the walls in the fast code: cell by cell, in the order of the slots; or as it was recorded
			List<double[]> bottom=new ArrayList<>(),top=new ArrayList<>();
			if (ordered) for (int i=0;i<2*s.cap;i++) {
				if (i==s.hits[0]) i=s.cap;
				if (i==s.cap+s.hits[1]) break;
				int p=s.arrival[i];
				(i<s.cap?bottom:top).add(order.get(p/s.cap).get(p%s.cap));
			} else for (List<double[]> l:order) for (double[] p:l) {double h=p[0]+p[2]*o.dt;if (h<0) bottom.add(p); else if (h>=o.Ly) top.add(p);}
			hits+=bottom.size()+top.size();
			r.at(t,1000);if (!c.homogeneous) o.move(draws(r),bottom,top);
			// which particle is which in the new cells: by velocity; then the slots of the fast code count
			List<List<double[]>> next=new ArrayList<>();
			for (int k=0;k<s.K;k++) next.add(new ArrayList<>());
			for (double[] p:o.pk) next.get((int)(p[0]/o.dy)).add(p);
			boolean apart=false;
			for (int k=0;k<s.K;k++) {
				List<double[]> l=next.get(k);
				final int lo=s.start(k),n=s.end[k]-lo;
				if (n!=l.size()) {
					double near=1;
					for (int i=lo;i<lo+n;i++) near=Math.min(near,Math.abs(d.y(i)-Math.rint(d.y(i))));
					for (double[] p:l) near=Math.min(near,Math.abs(p[0]/L-Math.rint(p[0]/L)));
					if (!single||near>3e-5||Math.abs(n-l.size())>2) throw new AssertionError(name+": after step "+t+" cell "+k+" holds "+n+" particles, old rules "+l.size());
					apart=true;parted++;next.set(k,null);
					continue;
				}
				l.sort(Comparator.comparingDouble(p->p[3]));
				Integer[] slots=new Integer[n];
				for (int i=0;i<n;i++) slots[i]=i;
				Arrays.sort(slots,Comparator.comparingDouble(i->d0.cz(lo+i)));
				double[][] inSlot=new double[n][];
				boolean[] used=new boolean[n];
				for (int i=0;i<n;i++) {
					final int at=lo+slots[i];
					int best=-1;double least=1e9;
					for (int e=Math.max(0,i-4);e<Math.min(n,i+5);e++) if (!used[e]) {
						double[] p=l.get(e);
						double dist=Math.abs(d.cx(at)-p[1]/v0)+Math.abs(d.cy(at)-p[2]/v0)+Math.abs(d.cz(at)-p[3]/v0);
						if (dist<least) {least=dist;best=e;}
					}
					if (best<0) throw new AssertionError(name+": after step "+t+" the particles of cell "+k+" are not those of the old rules");
					used[best]=true;inSlot[slots[i]]=l.get(best);
				}
				next.set(k,new ArrayList<>(Arrays.asList(inSlot)));
			}
			order=next;
			for (int k=0;k<s.K;k++) if (order.get(k)!=null) for (int i=0;i<order.get(k).size();i++) {
				compared++;
				double[] p=order.get(k).get(i);int j=s.start(k)+i;
				eY=Math.max(eY,rel(d.y(j)-Replica.SHIFT,p[0]/L,1));
				eC=Math.max(eC,Math.max(rel(d.cx(j),p[1]/v0,1),Math.max(rel(d.cy(j),p[2]/v0,1),rel(d.cz(j),p[3]/v0,1))));
				// relative, but a weight that a rejection has brought close to 0 only has the absolute accuracy of the terms it comes from
				// diverging weights: the old code gets w = 0/0 and dies; the fast one never forms that quotient and stops a little later
				if (vr&&Double.isNaN(p[4])) throw Replica.diverged((Double.isNaN(d.w(j))?"both codes":"the old rules")+" get w = NaN in step "+(t+1));
				if (vr) eW=Math.max(eW,rel(d.w(j),p[4],Math.max(0.01,Math.abs(p[4]))));
				if (follow) {p[0]=(d.y(j)-Replica.SHIFT)*L;p[1]=d.cx(j)*v0;p[2]=d.cy(j)*v0;p[3]=d.cz(j)*v0;p[4]=d.w(j);}
			}
			done=t+1;soFarC=eC;soFarW=eW;
			if (apart) {
				o.pk.clear();
				for (int k=0;k<s.K;k++) {
					List<double[]> l=new ArrayList<>();
					for (int i=s.start(k);i<s.end[k];i++) {double[] p={(d.y(i)-Replica.SHIFT)*L,d.cx(i)*v0,d.cy(i)*v0,d.cz(i)*v0,d.w(i)};l.add(p);o.pk.add(p);}
					order.set(k,l);
				}
			}
			if (follow||apart) {
				for (int k=0;k<s.K;k++) {o.MX[k]=s.mx[k]*v0;o.carryOver[k]=s.carry[k];}
				o.SigmaWLastStep=s.sumW;
				if (follow&&(t+1)%Math.max(1,steps/10)==0) System.out.printf("     step %d: %d collisions, %d wall hits, MX grew %d times; worst so far: velocity %.0e, position %.0e, weight %.0e%n",t+1,coll,hits,grow,eC,eY,eW);
			}
		}
		System.clearProperty("fastvr.engine");
		System.out.println("     "+name+": "+steps+" steps, "+coll+" collisions, "+hits+" wall hits, MX grew "+grow+" times"+(parted>0?"; "+parted+" of "+steps*s.K+" cells left out":""));
		check(name+": share of the particles not compared",1-compared/((double)steps*s.K*s.N0),single?0.5:0);
		check(name+": velocities",eC,single?3e-6:1e-11);
		// The time left after a wall hit is (distance beyond the wall)/(normal speed): a slow particle amplifies the rounding of y.
		check(name+": positions",eY,single?1e-2:1e-8);
		if (vr) check(name+": weights",eW,single?3e-5:1e-9);
		check(name+": output formulas",eOut,single?3e-6:1e-9);
		check(name+": MX and carry-over",eMx,single?1e-2:1e-8);
		if (vr) check(name+": weight sum of a cell kept (old rules)",eSum,1e-12);
	}

	/** Output.MORE, which the old code does not have, from the plain and weighted moments of a cell in SI units: equilibrium + sum (1-w) q */
	static double[] more(OldRules o,double[][] m,boolean vr) {
		final double[] d=new double[7];
		for (int j=0;j<7;j++) d[j]=(m[0][j]-(vr?m[1][j]:0))/o.pkPerCell;
		final double e=vr?1:0,n=e+d[0],ux=d[1]/n,uy=d[2]/n;
		return new double[]{o.mass/OldRules.k*((e*OldRules.k*o.TRef/o.mass+d[6])/n-uy*uy),o.mass*o.n0Ref*(d[4]-n*ux*uy)};
	}

	/** a new Replica that has read what s has written */
	static Replica reborn(CaseFile c,Replica s,Rng r) {
		try {
			final byte[] b=Io.bytes(s::state);
			final Replica n=Replica.create(c,s.vr,single);
			n.newReplica(r);n.state(new Io(new java.io.ByteArrayInputStream(b)));
			return n;
		} catch (java.io.IOException e) {throw new java.io.UncheckedIOException(e);}
	}

	/** One replica that is stopped again and again, each time saved, thrown away and continued in a new Replica with a new generator: the result must be the same to the last bit */
	static void stopped(String name,CaseFile c,boolean vr,int samples) throws Exception {
		if (single) name="single: "+name;
		final int steps=c.steady?c.samplingStart+1+samples:samples*c.totalSteps;
		class Stop extends RuntimeException {}
		final Path f=Files.createTempFile("run",".saved");
		/** saves at a random step, to the disk, and ends the replica there */
		class Interrupter extends Saver {
			int left;
			Interrupter(int left) {super(f,"test",new double[1][][],1);this.left=left;begins(0);}
			@Override boolean due(int worker) {if (left--==0) request();return super.due(worker);}
			@Override synchronized void add(int worker,int replica,Io.Part p) {super.add(worker,replica,p);throw new Stop();}
			@Override void say(String s) {}
		}
		final Random q=new Random(8);
		final double[][] whole=RunCase.replica(c,Replica.create(c,vr,single),new Rng(31),samples);
		double[][] cut=null;
		int stops=0;
		while (cut==null&&stops<100) try (Interrupter i=new Interrupter(1+q.nextInt(Math.max(1,steps/8)))) {      // not at once, that would never end
			if (stops>0) i.open();
			// another seed: only what was saved can make it right
			cut=RunCase.replica(c,Replica.create(c,vr,single),new Rng(31+stops),samples,i,0,0,false);
		} catch (Stop e) {stops++;}
		Files.delete(f);
		int differ=0;
		for (int k=0;k<whole.length;k++) if (cut==null||!Arrays.equals(whole[k],cut[k])) differ++;
		check(name+", stopped "+stops+" times: rows that are not the same",stops<3?1000:differ,0);
	}

	/** Particles kept in a file, from which another Replica starts: with the same numbers it does what the first one would have done */
	static void fromFile(String name,CaseFile c,boolean vr) throws Exception {
		if (single) name="single: "+name;
		final Path f=Files.createTempFile("particles","");
		final Script r=new Script(12);
		Replica s=Replica.create(c,vr,single),n=null;
		s.newReplica(r);r.at(-1,0);s.begin();
		for (int t=0;t<16;t++) {
			if (t==8) {
				try (ParticleFile p=ParticleFile.create(f,c,vr,false)) {p.add(3,s);p.complete();}
				n=Replica.create(c,vr,single);n.newReplica(r);n.fromReplica=0;n.from=ParticleFile.open(f,c,vr,1);
				n.begin();
			}
			final int now=t;
			for (Replica x:n==null?new Replica[]{s}:new Replica[]{s,n}) {x.onCell=k->r.at(now,k);x.onWalls=()->r.at(now,1000);x.step(null,0,false);}
		}
		n.from.close();Files.delete(f);
		int differ=0;
		for (int k=0;k<s.K;k++) {
			if (s.end[k]!=n.end[k]||s.mx[k]!=n.mx[k]||s.carry[k]!=n.carry[k]) differ++;
			else for (int p=s.start(k);p<s.end[k];p++) for (int j=0;j<5;j++) if (s.get(j,p)!=n.get(j,p)) differ++;
		}
		check(name+", started from kept particles: differences",differ,0);
	}

	/** the particles drawn for an initial state: do they and their weights have the moments they should? In standard errors */
	static void initialMoments() throws Exception {
		final double[] n={0.7,1.2,0,2.1},u={0.1,-0.2,0,0.3},v={0,0.05,0,-0.1},t={1,0.8,1,1.3};
		for (double stream:new double[]{0,0.2}) {
			final InitialState i=new InitialState(n,u,v,t,stream);
			final Rng r=new Rng(5);
			final int N=4000000,J=13;
			final double[][] m=new double[4][J],q=new double[4][J];
			final int[] count=new int[4];
			final double[] p=new double[5];
			for (int j=0;j<N;j++) {
				i.draw(r,p);
				final int k=(int)p[0];
				final double x=p[1]-u[k],y=p[2]-v[k],z=p[3],w=p[4],T=t[k],e=p[1]*p[1]+p[2]*p[2]+z*z;
				// the particles themselves, then with their weights: equilibrium at density 1, whatever the start
				final double[] a={p[0]-k-0.5,x,y,z,x*x-T/2-stream*stream,y*y-T/2,z*z-T/2,x*y,w*n[k]-1,w*p[1],w*p[2],w*(e-1.5),w*p[1]*p[2]};
				count[k]++;
				for (int g=0;g<J;g++) {m[k][g]+=a[g];q[k][g]+=a[g]*a[g];}
			}
			double worst=Math.abs(count[2]);
			for (int k=0;k<4;k++) if (n[k]>0) {
				final double share=n[k]/4;
				worst=Math.max(worst,Math.abs(count[k]-N*share)/Math.sqrt(N*share*(1-share)));
				for (int g=0;g<J;g++) worst=Math.max(worst,Math.abs(m[k][g])/Math.sqrt(q[k][g]));
			}
			check("initial state"+(stream>0?" with two streams":"")+": moments of particles and weights, in standard errors",worst,4.5);
		}
	}

	/** the vectorised generator against the published xoshiro256+ and SplitMix64, one number at a time */
	static void generator() {
		int wrong=0;
		for (long seed:new long[]{0,1,2,50000000,-7}) {
			long x=split(seed);                                  // the seed is hashed once more before use
			long[] s=new long[16];
			for (int i=0;i<16;i++) {x+=0x9e3779b97f4a7c15L;s[i]=split(x);}
			long[][] lane=new long[4][];                         // words 0-3 of generator j are in positions 0,2,4,6 (j=0), 1,3,5,7 (j=1), and 8 later
			for (int j=0;j<4;j++) {int o=j/2*8+j%2;lane[j]=new long[]{s[o],s[o+2],s[o+4],s[o+6]};}
			Rng r=new Rng(seed);
			for (int i=0;i<5000;i++) if (r.nextLong()!=next(lane[i%4])) wrong++;
		}
		check("random numbers: differences from the published algorithm",wrong,0);
	}
	static long split(long z) {
		z=(z^(z>>>30))*0xbf58476d1ce4e5b9L;z=(z^(z>>>27))*0x94d049bb133111ebL;return z^(z>>>31);
	}
	static long next(long[] s) {
		final long result=s[0]+s[3],t=s[1]<<17;
		s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=(s[3]<<45)|(s[3]>>>19);
		return result;
	}

	/** distribution of the production numbers for wall hits and directions: moments in standard errors */
	static void wallNumbers() {
		Rng r=new Rng(99);
		final int n=1000,times=2000;
		double[] a=new double[n+4],b=new double[n+4],e1=new double[n+4],e2=new double[n+4];
		double[] m=new double[12],q=new double[12];double id=0;
		for (int t=0;t<times;t++) {
			r.wall(t&1,n,a,b,e1,e2);
			for (int i=0;i<n;i++) {
				id=Math.max(id,Math.abs(a[i]*a[i]+b[i]*b[i]-e1[i])/e1[i]);
				double[] v={a[i],b[i],a[i]*a[i]-0.5,b[i]*b[i]-0.5,a[i]*b[i],Math.pow(a[i],4)-0.75,e2[i]-1,e2[i]*e2[i]-2,(a[i]*a[i]-0.5)*(e2[i]-1),Math.pow(e2[i],3)-6,(a[i]>1?1:0)-0.078649603525142746,(e2[i]>3?1:0)-Math.exp(-3)};
				for (int j=0;j<12;j++) {m[j]+=v[j];q[j]+=v[j]*v[j];}
			}
		}
		double worst=0;
		for (int j=0;j<12;j++) worst=Math.max(worst,Math.abs(m[j])/Math.sqrt(q[j]));
		check("wall numbers: a^2+b^2 is the first exponential number",id,1e-13);
		check("wall numbers: 12 moments against theory, in standard errors",worst,4.5);
		double[] x=new double[n+2],y=new double[n+2],z=new double[n+2];
		m=new double[13];q=new double[13];id=0;
		for (int t=0;t<times;t++) {
			r.directions(x,y,z,0,0,n);
			for (int i=0;i<n;i++) {
				id=Math.max(id,Math.abs(x[i]*x[i]+y[i]*y[i]+z[i]*z[i]-1));
				double[] v={x[i],y[i],z[i],x[i]*x[i]-1/3.,y[i]*y[i]-1/3.,x[i]*y[i],x[i]*z[i],y[i]*z[i],Math.pow(z[i],4)-0.2,
					// harmonics of the angle around x, up to the eightfold one, which a mistake in the quarter circles would show
					Math.cos(4*Math.atan2(z[i],y[i])),Math.sin(4*Math.atan2(z[i],y[i])),Math.cos(8*Math.atan2(z[i],y[i])),Math.sin(2*Math.atan2(z[i],y[i]))};
				for (int j=0;j<13;j++) {m[j]+=v[j];q[j]+=v[j]*v[j];}
			}
		}
		worst=0;
		for (int j=0;j<13;j++) worst=Math.max(worst,Math.abs(m[j])/Math.sqrt(q[j]));
		check("directions: length 1",id,1e-14);
		check("directions: 13 moments against theory, in standard errors",worst,4.5);
	}

	/** particles that fly far beyond a wall in one step, to any height there is room for, must all come back */
	static void longFlights(String name,CaseFile c,boolean vr) {
		if (vr) System.setProperty("fastvr.engine",name);
		if (single) name="single: "+name;
		final Replica s=Replica.create(c,vr,single);
		s.newReplica(new Rng(3));s.begin();
		for (int j=0;j<2*Replica.SHIFT-1;j++) {
			final int i=s.start(0)+j;                      // to 0.5, 1, 1.5 ... cells from the lowest height there is
			final double v=(0.5*(j+1)-data(s).y(i))/s.dt;
			if (s instanceof Sim q) q.cy[i]=v; else if (s instanceof SimF q) q.cy[i]=(float)v; else if (s instanceof PlainSim q) q.R[4*i+1]=v; else ((PlainSimF)s).R[4*i+1]=(float)v;
		}
		double[] sums=new double[s.K*Replica.M];
		int n=0;
		s.step(sums,0,false);
		for (int k=0;k<s.K;k++) n+=s.end[k]-s.start(k);
		System.clearProperty("fastvr.engine");
		check(name+": particles lost in flights of up to 15 cells",s.K*s.N0-n,0);
	}
	/**
	 * Short channel, long steps: many particles hit both walls in one step. The original treats their weights differently (README.md), so there is
	 * nothing to replay. Instead: none is lost, and between equal walls at rest density and energy stay those of equilibrium, in every cell.
	 */
	static void acrossTheChannel(String name,boolean vr) throws Exception {
		if (vr) System.setProperty("fastvr.engine",name);
		if (single) name="single: "+name;
		final CaseFile c=make(10,3,1000,0.08,0,0);
		final Replica s=Replica.create(c,vr,single);
		final int K=s.K,batches=60,steps=10;
		final double[] sum=new double[2*K],sq=new double[2*K];
		int lost=0;
		s.newReplica(new Rng(17));s.begin();
		for (int b=0;b<batches;b++) {
			final double[] m=new double[2*K];
			for (int t=0;t<steps;t++) {
				s.step(null,0,false);
				int all=0;
				for (int k=0;k<K;k++) {
					final int n=s.end[k]-s.start(k);
					all+=n;m[2*k]+=n/(double)(steps*s.N0);
					for (int i=s.start(k);i<s.end[k];i++) {
						final double x=data(s).cx(i),v=data(s).cy(i),z=data(s).cz(i);
						m[2*k+1]+=(x*x+v*v+z*z)/1.5/(steps*s.N0);
					}
				}
				lost=Math.max(lost,Math.abs(K*s.N0-all));
			}
			for (int j=0;j<2*K;j++) {sum[j]+=m[j];sq[j]+=m[j]*m[j];}
		}
		System.clearProperty("fastvr.engine");
		double worst=0;
		for (int j=0;j<2*K;j++) {
			final double mean=sum[j]/batches,error=Math.sqrt((sq[j]/batches-mean*mean)/(batches-1));
			worst=Math.max(worst,Math.abs(mean-1)/error);
		}
		check(name+": particles lost when they cross the whole channel",lost,0);
		check(name+": density and energy of equilibrium there, in standard errors",worst,4.5);
	}
	/** case files that must be refused */
	static void refusals() {
		String[][] bad={{"\"steady\"","\"Steady\""},{"\"knudsen\":1.0","\"knudsen\":0"},{"\"knudsen\":1.0","\"knudsen\":-1"},{"\"knudsen\":1.0","\"kn\":1"},{"\"cells\":24","\"cells\":24.9"},{"\"cells\":24","\"cells\":0"},
			{"\"cells\":24","\"cells\":240"},{"cell\":100","cell\":19"},{"cell\":100","cell\":1000000"},{"kernel\":10","kernel\":0"},{"step\":0","step\":-1"},{"mass_kg\":5e-26","mass_kg\":-5e-26"},
			{"bottom_K\":290.0","bottom_K\":0"},{"step\":0","step\":0,\"homogeneous\":1"},{"step\":0","step\":0,\"initial_state\":3"},{"step\":0","step\":0,\"initial_state\":{\"temperature\":310}"},
			{"step\":0","step\":0,\"initial_state\":{\"temperature_K\":[310,300]}"},{"step\":0","step\":0,\"initial_state\":{\"temperature_K\":149}"},{"step\":0","step\":0,\"initial_state\":{\"density_over_mean\":0}"},
			{"step\":0","step\":0,\"initial_state\":{\"density_over_mean\":["+"1,".repeat(23)+"0]}"},{"collision_time\":0.04","collision_time\":0.08,\"initial_state\":{\"temperature_K\":9000}"},
			{"collision_time\":0.04","collision_time\":0.08,\"initial_state\":{\"velocity_y_over_most_probable_speed\":5}"},
			{"step\":0","step\":0,\"initial_state\":{\"velocity_x_over_most_probable_speed\":\"fast\"}"},{"\"steady\"","\"transient\",\"x\":1"},{"collision_time\":0.04","collision_time\":\"0.04\""}};
		int accepted=0;
		for (String[] b:bad) {
			String good="{\"name\":\"test\",\"kind\":\"steady\",\"parameters\":{\"knudsen\":1.0,\"cells\":24,\"particles_per_cell\":100,\"neighbours_per_kernel\":10,\"time_step_over_mean_collision_time\":0.04,"
				+"\"wall_speed_over_most_probable_speed\":0.1,\"wall_temperature_top_K\":310.0,\"wall_temperature_bottom_K\":290.0,\"reference_temperature_K\":300.0,\"reference_number_density_per_m3\":1.4e17,"
				+"\"molecular_mass_kg\":5e-26,\"total_steps\":10,\"transient_snapshots\":11,\"steady_sampling_starts_at_step\":0}}";
			try {
				Path f=Files.createTempFile("case",".json");
				Files.writeString(f,good);Replica.create(new CaseFile(f),true,false);           // the good one is accepted
				if (!good.contains(b[0])) throw new AssertionError(b[0]);
				Files.writeString(f,good.replace(b[0],b[1]));
				CaseFile c=new CaseFile(f);Files.delete(f);
				Replica.create(c,true,false);
				accepted++;System.out.println("     accepted: "+b[1]);
			} catch (IllegalArgumentException e) {
			} catch (java.io.IOException e) {throw new java.io.UncheckedIOException(e);}
		}
		check("wrong case files accepted, of "+bad.length,accepted,0);
	}

	/** replica i must depend on seed + i only: not on the number of threads, nor on what its thread computed before */
	static void reproducible(String name,CaseFile c,boolean vr,int samples) throws Exception {
		if (single) name="single: "+name;
		double[][][] a=RunCase.run(c,vr,single,500,5,samples,1,false),b=RunCase.run(c,vr,single,500,5,samples,5,false),d=RunCase.run(c,vr,single,503,2,samples,2,false);
		int differ=0;
		for (int r=0;r<5;r++) for (int i=0;i<a[r].length;i++) if (!Arrays.equals(a[r][i],b[r][i])) differ++;
		for (int r=0;r<2;r++) for (int i=0;i<a[r].length;i++) if (!Arrays.equals(a[r+3][i],d[r][i])) differ++;
		check(name+": rows that depend on threads or on earlier replicas",differ,0);
	}

	/** --skip-diverged: a replica whose weights ran away is left out, and the others are what they are without it */
	static void leftOut(CaseFile c,int samples) throws Exception {
		final int n=24;
		double[][][] a=RunCase.run(c,true,false,900,n,samples,1,true),b=RunCase.run(c,true,false,900,n,samples,6,true);
		int lost=0,differ=0;
		for (int r=0;r<n;r++) {
			double[][] alone;
			try {alone=RunCase.replica(c,Replica.create(c,true,false),new Rng(900+r),samples);} catch (Replica.Diverged e) {alone=null;lost++;}
			if (!Arrays.deepEquals(a[r],alone)||!Arrays.deepEquals(b[r],alone)) differ++;
		}
		System.out.println("     "+lost+" of "+n+" diverged");
		check("left out: replicas that are not the same as alone",differ,0);
		check("left out: this case has both kinds (0 = yes)",lost>0&&lost<n?0:1,0);
	}

	/**
	 * With the real random numbers, which the comparison above does not use: every number handed out for a candidate must be
	 * fresh (never seen before, unchanged until the next request), and equilibrium must stay equilibrium with the collision
	 * rate of the theory, sqrt(2) n sigma (mean speed) / 2 per particle, that is dt/(2 tau).
	 */
	static void production(String name,CaseFile c,boolean vr,int steps) {
		final HashSet<Long> seen=new HashSet<>();
		final int[] bad=new int[2];
		class Audit extends Rng {
			int at=-1,count;long sum;
			Audit() {super(4711);}
			// not the very first number: when MX grows, the grid collider puts the same pair there again
			long now() {long t=0;for (int i=at+1;i<at+2*count;i++) t=31*t+buf[i];return t;}
			@Override public int candidates(int first,int n) {
				if (at>=0&&n>0&&changed()) bad[0]++;
				at=super.candidates(first,n);count=n;sum=now();
				if (seen.size()<3000000) for (int i=at;i<at+2*n;i++) if (!seen.add(buf[i])) bad[1]++;
				return at;
			}
			boolean changed() {return now()!=sum;}
			@Override public void directions(double[] x,double[] y,double[] z,int at0,int first,int n) {
				super.directions(x,y,z,at0,first,n);
				if (at>=0&&changed()) bad[0]++;
			}
		}
		Audit r=new Audit();
		if (single) name="single: "+name;
		final Replica s=Replica.create(c,vr,single);
		s.newReplica(r);s.begin();
		// numbers used up are no longer protected once walls and initial state draw from the same buffer
		s.onWalls=()->r.at=-1;
		double[] sums=new double[s.K*Replica.M];
		for (int t=0;t<steps;t++) s.step(sums,0,false);
		double rate=s.collisions/((double)steps*s.K*s.N0),want=0.5*c.relDt,sd=want/Math.sqrt(s.collisions);
		check(name+": candidate numbers overwritten or repeated",bad[0]+bad[1],0);
		check(name+": collision rate against theory, in standard errors",Math.abs(rate-want)/sd,4.5);
		double mxMean=0;for (double m:s.mx) mxMean+=m/s.K;
		System.out.printf("     mean MX %.2f, %.3f candidates and %.4f collisions per particle and step%n",mxMean,s.candidates/((double)steps*s.K*s.N0),rate);
	}

	public static void main(String[] a) throws Exception {
		if (a.length>0&&a[0].equals("long")) {            // long <case.json> <steps> [scan|ordered|grid|plain]
			CaseFile c=new CaseFile(Path.of(a[1]));
			follow=true;restarting=Boolean.getBoolean("fastvr.restarting");
			String engine=a.length>3?a[3]:Replica.engine(c);
			try {steps(engine+", "+c.name+", "+c.perCell+" per cell, "+c.neighbours+" neighbours",c,!engine.equals("plain"),Integer.parseInt(a[2]),0,0);}
			catch (Replica.Diverged e) {                   // exit code 5 if everything agreed until then
				System.out.printf("     stopped after %d steps: %s. Worst difference until then: velocity %.0e, weight %.0e%n",done,e.getMessage(),soFarC,soFarW);
				System.exit(soFarC<=1e-11&&soFarW<=1e-9?5:1);
			}
			System.exit(failed==0?0:1);
		}
		Rng g=new Rng(1);
		double worst=0;
		for (int i=0;i<200000;i++) {double x=(g.nextDouble()-0.5)*60;worst=Math.max(worst,Math.abs(FastMath.exp(x)/Math.exp(x)-1));}
		check("exp",worst,1e-15);
		worst=0;
		for (int i=0;i<200000;i++) {
			double x=i%2==0?g.nextDouble():Math.exp((g.nextDouble()-0.5)*80);
			double l=FastMath.log(jdk.incubator.vector.DoubleVector.broadcast(jdk.incubator.vector.DoubleVector.SPECIES_128,x)).lane(0);
			worst=Math.max(worst,Math.abs(l-Math.log(x))/Math.abs(Math.log(x)));
		}
		check("log",worst,1e-15);
		worst=0;                                          // single precision: accurate in its range, and limited, not garbage, outside
		for (int i=0;i<200000;i++) {
			float x=(float)((g.nextDouble()-0.5)*(i%2==0?160:2000)),e=FastMath.exp(jdk.incubator.vector.FloatVector.broadcast(jdk.incubator.vector.FloatVector.SPECIES_128,x)).lane(0);
			worst=Math.max(worst,Math.abs(e/Math.exp(Math.max(-87,Math.min(87,x)))-1));
		}
		check("exp, single precision, also far outside its range",worst,3e-7);
		generator();
		wallNumbers();
		refusals();
		initialMoments();

		for (int precision=0;precision<2;precision++) {
			single=precision==1;
			steps("plain, 100 per cell",make(1,24,100,1/24.,0.085,10),false,40,0,0);
			steps("plain, 3000 per cell",make(0.1,4,3000,0.5,0.15,10),false,5,0,0);
			steps("plain, 3000 per cell, MX growing",make(0.1,4,3000,0.5,0.15,10),false,5,2.5,0);
			steps("scan, 100 per cell",make(1,24,100,1/24.,0.085,10),true,40,0,0.05);
			// a small MX makes p=v/MX come close to 1, and 1/(1-p) amplifies rounding, too much for single precision
			steps("scan, 100 per cell, large steps, MX growing",make(0.1,10,100,0.5,0.15,10),true,single?3:10,single?5:2.5,single?0.02:0.2);
			steps("grid, 3000 per cell",make(0.1,4,3000,0.5,0.15,10),true,4,0,0.05);
			steps("grid, 3000 per cell, MX growing",make(0.1,4,3000,0.5,0.15,10),true,single?2:4,single?5:2.5,single?0.02:0.2);
			steps("grid, 7500 per cell",make(0.1,3,7500,1/6.,0,10),true,3,0,0.05);
			if (!single) {
				steps("scan, 100 per cell, 40 neighbours",make(1,24,100,1/24.,0.085,10,40),true,10,0,0.05);
				steps("grid, 1600 per cell, 2 neighbours",make(0.1,4,1600,0.5,0.15,10,2),true,3,0,0.05);
				steps("grid, 1600 per cell, 40 neighbours",make(0.1,4,1600,0.5,0.15,10,40),true,3,0,0.05);
				steps("grid, 30000 per cell",make(0.1,2,30000,0.5,0.15,10),true,1,0,0.05);
				for (String engine:new String[]{"ordered","grid","scan"}) {
					System.setProperty("fastvr.engine",engine);
					steps(engine+", 1600 per cell, 3 neighbours",make(1,24,1600,1/24.,0.085,0,3),true,3,0,0.05);
					steps(engine+", 1600 per cell, 40 neighbours",make(1,24,1600,1/24.,0.085,0,40),true,3,0,0.05);
				}
				System.clearProperty("fastvr.engine");
				// Few candidates per cell and step: when MX grows, their number can fall, also below the pair that raised it (LOG.md 30)
				for (String engine:new String[]{"ordered","grid","scan"}) {
					System.setProperty("fastvr.engine",engine);
					for (int n:new int[]{100,160,250}) steps(engine+", few candidates, "+n+" per cell",make(4,30,n,0.01,0.1,20),true,60,2.2,0.1);
				}
				System.clearProperty("fastvr.engine");
			}
			for (int n:new int[]{100,160,250}) steps("plain, few candidates, "+n+" per cell",make(4,30,n,0.01,0.1,20),false,single?20:60,2.2,0);
			steps("ordered, Kn 10",make(10,10,3000,0.01,0.15,0),true,6,0,0.05);
			steps("ordered, Kn 10, walls at different temperatures, MX growing",make(10,10,1000,0.02,0.15,10),true,6,single?5:3,single?0.02:0.2);
			// the fast code saved, thrown away and read again after every step: still the old rules
			restarting=true;
			steps("plain, 100 per cell, restarted after every step",make(1,24,100,1/24.,0.085,10),false,40,0,0);
			steps("scan, 100 per cell, restarted after every step",make(1,24,100,1/24.,0.085,10),true,40,0,0.05);
			steps("grid, 3000 per cell, restarted after every step",make(0.1,4,3000,0.5,0.15,10),true,4,0,0.05);
			steps("ordered, Kn 10, restarted after every step",make(10,10,1000,0.02,0.15,10),true,12,single?5:3,single?0.02:0.05);
			restarting=false;
			// starts away from equilibrium
			final String profile=",\"initial_state\":{\"density_over_mean\":[0.8,1.1,1.3,0.8],\"temperature_K\":[330,300,270,310],\"velocity_x_over_most_probable_speed\":[0.1,0,-0.2,0.05],\"velocity_y_over_most_probable_speed\":0.03}",
				streams=",\"homogeneous\":true,\"initial_state\":{\"stream_speed_over_most_probable_speed\":0.2}";
			steps("plain, from a profile",make(0.5,4,400,0.1,0.1,10,10,profile),false,20,0,0);
			steps("scan, from a profile",make(0.5,4,100,0.1,0.1,10,10,profile),true,20,0,0);
			steps("grid, from a profile",make(0.5,4,2000,0.5,0.1,10,10,profile),true,single?2:4,0,0);
			steps("ordered, from a profile",make(5,4,2000,0.01,0.1,10,10,profile),true,10,0,0);
			steps("plain, two streams, no flight",make(1,2,1000,0.1,0,0,10,streams),false,10,0,0);
			steps("scan, two streams, no flight",make(1,2,100,0.1,0,0,10,streams),true,20,0,0);
			steps("grid, two streams, no flight",make(1,2,3000,0.5,0,0,10,streams),true,4,0,0);
			steps("ordered, two streams, no flight",make(1,2,2000,0.01,0,0,10,streams),true,10,0,0);
			if (!single) {
				// Weights running away: one particle gets nearly all the weight of its cell and then loses it in a single step. The sum of the weights must survive that (LOG.md 33)
				follow=true;
				final String away=",\"homogeneous\":true,\"initial_state\":{\"stream_speed_over_most_probable_speed\":";
				for (String engine:new String[]{"scan","ordered","grid"}) {
					steps(engine+", weights running away, 109 per cell",make(0.465,13,109,0.256,0,0,8,away+"0.143}"),true,150,0,0);
					steps(engine+", weights running away, 134 per cell",make(0.368,13,134,0.234,0,0,11,away+"0.217}"),true,230,0,0);
				}
				follow=false;System.clearProperty("fastvr.engine");
			}
			stopped("plain",make(1,24,100,1/24.,0.085,10),false,400);
			stopped("scan",make(1,24,100,1/24.,0.085,10),true,400);
			stopped("ordered",make(10,10,3000,0.01,0.15,10),true,60);
			stopped("grid",make(0.1,4,3000,0.5,0.15,10),true,30);
			stopped("plain, transient",new CaseFile(make(1,24,100,1/24.,0.085,10),10,5),false,8);
			stopped("scan, transient",new CaseFile(make(1,24,100,1/24.,0.085,10),10,5),true,8);
			stopped("ordered, transient",new CaseFile(make(10,10,1000,0.01,0.15,10),10,5),true,4);
			stopped("grid, transient from a profile",new CaseFile(make(0.5,4,2000,0.5,0.1,10,10,profile),10,5),true,4);
			fromFile("plain",make(1,24,100,1/24.,0.085,10),false);
			fromFile("scan",make(1,24,100,1/24.,0.085,10),true);
			fromFile("ordered",make(10,10,3000,0.01,0.15,10),true);
			fromFile("grid",make(0.1,4,3000,0.5,0.15,10),true);
			longFlights("plain",make(10,25,200,0.01,0.1,10),false);
			for (String engine:new String[]{"scan","grid"}) longFlights(engine,make(10,25,200,0.01,0.1,10),true);
			acrossTheChannel("plain",false);
			for (String engine:new String[]{"scan","ordered","grid"}) acrossTheChannel(engine,true);
			reproducible("plain",make(1,24,100,1/24.,0.085,10),false,200);
			reproducible("scan",make(1,24,100,1/24.,0.085,10),true,200);
			reproducible("ordered",make(10,10,3000,0.01,0.15,10),true,30);
			reproducible("grid",make(0.1,4,3000,0.5,0.15,10),true,10);
			reproducible("ordered, transient",new CaseFile(make(10,10,1000,0.01,0.15,10),10,5),true,3);
			if (!single) leftOut(make(0.5,8,60,0.1,0.3,30,3),300);
			reproducible("grid, transient",new CaseFile(make(0.1,4,1000,0.5,0.15,10),10,5),true,3);
			production("production, plain, 100 per cell",make(1,24,100,1/24.,0,0),false,4000);
			production("production, plain, 3000 per cell",make(0.1,4,3000,0.5,0,0),false,300);
			production("production, scan",make(1,24,100,1/24.,0,0),true,4000);
			production("production, ordered",make(10,10,3000,0.01,0,0),true,1000);
			production("production, grid",make(0.1,4,3000,0.5,0,0),true,300);
		}
		System.out.println(failed==0?"all tests passed":failed+" TESTS FAILED");
		System.exit(failed==0?0:1);
	}
}
