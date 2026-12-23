package fastvr;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.atomic.AtomicInteger;

/** Runs independent replicas of one case and writes their mean with error bars; interface of tools/validation/run_suite.py. */
public final class RunCase {
	static final String USAGE="run-case [--mode vr|dsmc] [--precision double|single] <case.json> <out-file> --seed S --replicas R --samples N [--workers W] [--each FILE] [--skip-diverged]";

	public static void main(String[] args) throws Exception {
		String mode="vr",precision="double";
		long seed=1;int replicas=8,samples=0,workers=Runtime.getRuntime().availableProcessors();
		String each=null;                                 // also write every replica by itself
		boolean skip=false;                               // leave out replicas whose weights ran away, instead of stopping
		List<String> files=new ArrayList<>();
		for (int i=0;i<args.length;i++) {
			switch (args[i]) {
				case "--mode": mode=args[++i];break;
				case "--precision": precision=args[++i];break;
				case "--seed": seed=Long.parseLong(args[++i]);break;
				case "--replicas": replicas=Integer.parseInt(args[++i]);break;
				case "--samples": samples=Integer.parseInt(args[++i]);break;
				case "--each": each=args[++i];break;
				case "--skip-diverged": skip=true;break;
				case "--workers": workers=Integer.parseInt(args[++i]);break;
				default:
					if (args[i].startsWith("--")) fail("unknown option "+args[i]);
					files.add(args[i]);
			}
		}
		if (files.size()!=2||!(mode.equals("vr")||mode.equals("dsmc"))||!(precision.equals("double")||precision.equals("single"))) fail("usage: "+USAGE);
		if (replicas<2||samples<1||workers<1) fail("needs --replicas of at least 2, --samples and --workers of at least 1");
		CaseFile c=null;
		try {
			c=new CaseFile(Path.of(files.get(0)));
			if (c.steady) Math.addExact(c.samplingStart+1,samples);
			writable(Path.of(files.get(1)));if (each!=null) writable(Path.of(each));
		} catch (NoSuchFileException e) {fail("no such file or folder: "+e.getMessage());
		} catch (IOException|IllegalArgumentException|ArithmeticException|StringIndexOutOfBoundsException e) {fail(files.get(0)+": "+e.getMessage());}
		long t0=System.nanoTime();
		double[][][] all=run(c,mode.equals("vr"),precision.equals("single"),seed,replicas,samples,workers,skip);
		double[][][] good=Arrays.stream(all).filter(Objects::nonNull).toArray(double[][][]::new);
		if (good.length<2) fail("fewer than 2 of "+replicas+" replicas did not diverge: nothing to average");
		if (good.length<replicas) System.out.printf("LEFT OUT, weights diverged: %d of %d replicas. The averages are over the others only%n",replicas-good.length,replicas);
		write(Path.of(files.get(1)),c,good,(long)good.length*samples);
		if (each!=null) writeEach(Path.of(each),all);
		double steps=(double)replicas*(c.steady?c.samplingStart+1+samples:(double)samples*c.totalSteps);
		double wall=(System.nanoTime()-t0)*1e-9;
		System.out.printf("%s %s %s: %d replicas, %d threads, %.1f s, %.3g particle steps/s%n",c.name,mode,precision,replicas,workers,wall,steps*c.cells*c.perCell/wall);
	}
	private static void fail(String s) {System.err.println(s);System.exit(4);}
	/** find out before the run, not after it, that the result cannot be written */
	private static void writable(Path f) throws IOException {
		final boolean there=Files.exists(f);
		Files.newOutputStream(f,StandardOpenOption.CREATE,StandardOpenOption.APPEND).close();
		if (!there) Files.delete(f);
	}

	/** result[replica][row][quantity]; row = snapshot x cells + cell. With skip, a replica that diverged is null; otherwise it ends the program */
	static double[][][] run(CaseFile c,boolean vr,boolean single,long seed,int replicas,int samples,int workers,boolean skip) throws InterruptedException {
		double[][][] all=new double[replicas][][];
		AtomicInteger next=new AtomicInteger();
		Throwable[] error=new Throwable[1];
		Thread[] pool=new Thread[Math.min(workers,replicas)];
		for (int t=0;t<pool.length;t++) {
			pool[t]=new Thread(()->{
				int r=0;
				try {
					Replica s=Replica.create(c,vr,single);
					while ((r=next.getAndIncrement())<replicas) {
						try {all[r]=replica(c,s,new Rng(seed+r),samples);}
						catch (Replica.Diverged e) {
							if (!skip) throw e;
							s=Replica.create(c,vr,single);    // nothing of the diverged one may stay behind
						}
					}
				} catch (Throwable e) {synchronized (error) {if (error[0]==null) error[0]=new Exception("replica with seed "+(seed+r),e);}next.set(replicas);}
			},"replicas-"+t);
			pool[t].start();
		}
		for (Thread t:pool) t.join();
		if (error[0]!=null) {
			if (error[0].getCause() instanceof IllegalArgumentException e) System.err.println(e.getMessage()); else error[0].printStackTrace();
			System.exit(4);
		}
		return all;
	}

	/**
	 * One replica. Steady: steps 0 .. start+samples, of which those after "start" are sampled (Result.add: time > startSSSampling).
	 * Transient: "samples" ensembles, each from equilibrium; step t adds to snapshot t.
	 */
	static double[][] replica(CaseFile c,Replica s,Rng rng,int samples) {
		final int rows=c.steady?1:c.snapshots;
		double[] sums=new double[rows*c.cells*Replica.M];
		s.newReplica(rng);
		if (c.steady) {
			int steps=c.samplingStart+1+samples;
			s.begin();
			for (int t=0;t<steps;t++) s.step(t>c.samplingStart?sums:null,0,t==steps-1);
		} else for (int e=0;e<samples;e++) {
			s.begin();
			for (int t=0;t<c.totalSteps;t++) s.step(t<c.snapshots?sums:null,t*c.cells*Replica.M,t==c.totalSteps-1);
		}
		double[][] out=new double[rows*c.cells][];
		for (int i=0;i<out.length;i++) out[i]=Output.fields(c,s.vr,sums,i*Replica.M,samples);
		return out;
	}

	/** one line per replica and row, none for replicas left out: replica, row (snapshot x cells + cell), the quantities of Output.NAMES */
	static void writeEach(Path file,double[][][] all) throws IOException {
		StringBuilder b=new StringBuilder("replica,row,"+String.join(",",Output.NAMES)+"\n");
		for (int r=0;r<all.length;r++) if (all[r]!=null) for (int row=0;row<all[r].length;row++) {
			b.append(r).append(',').append(row);
			for (int q=0;q<Output.NAMES.length;q++) b.append(',').append(all[r][row][q]);
			b.append('\n');
		}
		Files.writeString(file,b);
	}

	/** mean over replicas and its standard error */
	static void write(Path file,CaseFile c,double[][][] all,long samples) throws IOException {
		final int n=all.length;
		StringBuilder b=new StringBuilder("snapshot,cell,y_over_height");
		for (String q:Output.NAMES) b.append(',').append(q).append(',').append(q).append("_err");
		b.append(",samples\n");
		for (int row=0;row<all[0].length;row++) {
			int cell=row%c.cells;
			b.append(c.steady?"steady":Integer.toString(row/c.cells)).append(',').append(cell).append(',').append(String.format(Locale.ROOT,"%.6f",(cell+0.5)/c.cells));
			for (int q=0;q<Output.NAMES.length;q++) {
				double mean=0,var=0;
				for (double[][] r:all) mean+=r[row][q]/n;
				for (double[][] r:all) var+=(r[row][q]-mean)*(r[row][q]-mean);
				b.append(',').append(mean).append(',').append(Math.sqrt(var/(n-1.0)/n));
			}
			b.append(',').append(samples).append('\n');
		}
		Files.writeString(file,b);
	}
}
