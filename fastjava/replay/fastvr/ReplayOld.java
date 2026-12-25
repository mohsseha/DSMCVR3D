package fastvr;

import edu.mit.husain.DSMCVR3D.OldProbe;
import java.nio.file.Path;
import java.util.*;
import static edu.mit.husain.DSMCVR3D.OldProbe.*;

/**
 * Is OldRules, the transcription that the tests compare the fast engines with, really the old code? Runs the real one,
 * gives OldRules the random numbers it drew, in the same order, and compares all particles after every step. OldRules then
 * takes over the state of the real one, so that every step is checked by itself: with few neighbours the method amplifies
 * rounding errors of the weights exponentially (LOG.md 30).
 * Usage: ReplayOld case.json input.txt steps; see tools/replay_old_code.py. Exit code 0: same; 1: different; 5: the real code
 * stopped with "w is NaN" (diverged weights), and all steps before that were the same.
 */
public class ReplayOld {
	/** largest differences so far; step the real code is in, 0 while it is not running */
	static double eW,eC,eY,eM;static volatile int inStep;static boolean diverged;
	static boolean same() {return eC<=1e-12&&eY<=1e-12&&eW<=1e-7&&eM<=1e-5;}          // false for NaN

	public static void main(String[] a) throws Exception {
		// the real code ends the program itself when its weights have diverged
		Runtime.getRuntime().addShutdownHook(new Thread(()->{
			if (inStep==0) return;
			System.out.printf(Locale.ROOT,"  the old code stopped in step %d. Largest differences in the steps before: velocity %.1e, position %.1e, weight %.1e, MX and carry-over %.1e%n",inStep,eC,eY,eW,eM);
			System.out.println(same()?"  same until then":"FAILED");System.out.flush();
			Runtime.getRuntime().halt(same()?5:1);
		}));
		CaseFile c=new CaseFile(Path.of(a[0]));int steps=Integer.parseInt(a[2]);
		OldProbe p=new OldProbe(a[1]);Recorder r=p.draws;
		OldRules o=new OldRules(c,p.par.regularDSMC);
		final int N=p.gas.x.length;
		if (N!=c.cells*c.perCell) throw new AssertionError("number of particles");
		if (c.initial!=null||c.homogeneous) {
			final double[][] start=new double[N][5];
			final Rng g=new Rng(N+steps);
			double sum=0;
			for (double[] q:start) {
				if (c.initial!=null) c.initial.draw(g,q);
				else {q[0]=g.nextDouble()*c.cells;for (int j=1;j<4;j++) q[j]=Math.sqrt(0.5)*g.nextGaussian();q[4]=1;}
				q[0]*=o.dy;for (int j=1;j<4;j++) q[j]*=o.mpvRef;
				if (o.regular) q[4]=1;
				sum+=q[4];
			}
			p.start(start,c.homogeneous);
			if (!o.regular) o.SigmaWLastStep=sum;
		}
		for (int i=0;i<N;i++) o.pk.add(new double[]{p.gas.y[i],p.gas.Cx[i],p.gas.Cy[i],p.gas.Cz[i],p.gas.w[i]});
		int[] at={0};
		OldRules.Draws d=new OldRules.Draws() {
			double next(int kind,int bound) {
				if (at[0]>=r.n||r.kind[at[0]]!=kind||r.bound[at[0]]!=bound) throw new AssertionError("random number "+at[0]+" of "+r.n+" is of another kind in the old code");
				return r.value[at[0]++];
			}
			public int[] pair(int i,int n) {int x=(int)next(INT,n),y=(int)next(INT,n);return new int[]{x,y};}
			public double uniform(int i) {return next(DOUBLE,0);}
			public double[] direction(int i) {double x=1-2*next(DOUBLE,0),s=Math.sqrt(1-x*x),f=2*Math.PI*next(DOUBLE,0);return new double[]{x,s*Math.cos(f),s*Math.sin(f)};}
			public double[] wall(int w,int i) {double g=next(GAUSSIAN,0),h=next(GAUSSIAN,0);return new double[]{g,h,Math.sqrt(-1*Math.log(1-next(DOUBLE,0)))};}
		};
		long collisions=0,hits=0,grew=0,draws=0;double[] mx=o.MX.clone();
		for (int t=1;t<=steps;t++) {
			inStep=t;p.step();inStep=0;
			at[0]=0;
			List<double[]> top=new ArrayList<>(),bottom=new ArrayList<>();
			if (!c.homogeneous) for (double[] q:o.pk) if (q[2]>0) {if (o.dt>(o.Ly-q[0])/q[2]) top.add(q);} else if (o.dt>-q[0]/q[2]) bottom.add(q);
			hits+=top.size()+bottom.size();
			if (!c.homogeneous) o.move(d,bottom,top);
			List<List<double[]>> cells=o.sort();
			for (int k=0;k<o.cells;k++) {
				o.collideCell(k,cells.get(k),d);
				if (o.collisions[k]!=p.collisions(k)) throw new AssertionError("step "+t+", cell "+k+": "+o.collisions[k]+" collisions, old code "+p.collisions(k));
				collisions+=o.collisions[k];
				eM=Math.max(eM,Math.max(Math.abs(o.MX[k]/p.mx(k)-1),Math.abs(o.carryOver[k]-p.carryOver(k))));
				if (o.MX[k]!=mx[k]) {grew++;mx[k]=o.MX[k];}
			}
			if (at[0]!=r.n) throw new AssertionError("step "+t+": the old code drew "+r.n+" random numbers, "+at[0]+" were used");
			draws+=r.n;
			for (int i=0;i<N;i++) {
				double[] q=o.pk.get(i);
				eY=Math.max(eY,Math.abs(q[0]-p.gas.y[i])/o.dy);
				eC=Math.max(eC,Math.max(Math.abs(q[1]-p.gas.Cx[i]),Math.max(Math.abs(q[2]-p.gas.Cy[i]),Math.abs(q[3]-p.gas.Cz[i])))/o.mpvRef);
				if (!o.regular) {
					final double w=p.gas.w[i];
					if (!Double.isFinite(w)) {diverged=true;if (Double.compare(q[4],w)!=0) eW=Double.NaN;}      // the real code stops one step later
					else if (q[4]!=w) eW=Math.max(eW,Math.abs(q[4]/w-1));                  // equal zeros happen when weights diverge
				}
				q[0]=p.gas.y[i];q[1]=p.gas.Cx[i];q[2]=p.gas.Cy[i];q[3]=p.gas.Cz[i];q[4]=p.gas.w[i];
			}
			for (int k=0;k<o.cells;k++) {o.MX[k]=mx[k]=p.mx(k);o.carryOver[k]=p.carryOver(k);}
			if (t==steps||t%Math.max(1,steps/4)==0) {
				System.out.printf(Locale.ROOT,"  %d steps: %d random numbers, %d collisions, %d wall hits, MX grew %d times. Largest differences: velocity %.1e, position %.1e, weight %.1e, MX and carry-over %.1e%n",t,draws,collisions,hits,grew,eC,eY,eW,eM);
				System.out.flush();
			}
		}
		if (!same()) {System.out.println("FAILED");System.exit(1);}
		System.out.println(diverged?"  same, weights diverged in the last step":"  same");
		if (diverged) Runtime.getRuntime().halt(5);
	}
}
