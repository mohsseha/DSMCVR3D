package fastvr;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.atomic.AtomicInteger;

/** Runs independent replicas of one case and writes their mean with error bars; interface of tools/validation/run_suite.py. */
public final class RunCase {
	static final String USAGE="run-case [--mode vr|dsmc] [--precision double|single] <case.json> <out-file> --seed S --replicas R --samples N [--workers W] [--each FILE] [--moments FILE] [--skip-diverged]\n                [--save-every MINUTES] [--resume] [--keep-particles FILE] [--start-from FILE]";

	public static void main(String[] args) throws Exception {
		String mode="vr",precision="double";
		long seed=1;int replicas=8,samples=0,workers=Runtime.getRuntime().availableProcessors();
		String moments=null;                              // two more quantities, in a file of their own
		String each=null;                                 // also write every replica by itself
		boolean skip=false;                               // leave out replicas whose weights ran away, instead of stopping
		int minutes=120;boolean resume=false;             // the run is saved every so often, and can be continued from there
		String keep=null,start=null;                      // particles at the end of the run, and those to start from
		List<String> files=new ArrayList<>();
		try {for (int i=0;i<args.length;i++) {
			switch (args[i]) {
				case "--mode": mode=args[++i];break;
				case "--precision": precision=args[++i];break;
				case "--seed": seed=Long.parseLong(args[++i]);break;
				case "--replicas": replicas=Integer.parseInt(args[++i]);break;
				case "--samples": samples=Integer.parseInt(args[++i]);break;
				case "--each": each=args[++i];break;
				case "--moments": moments=args[++i];break;
				case "--skip-diverged": skip=true;break;
				case "--workers": workers=Integer.parseInt(args[++i]);break;
				case "--save-every": minutes=Integer.parseInt(args[++i]);break;
				case "--resume": resume=true;break;
				case "--keep-particles": keep=args[++i];break;
				case "--start-from": start=args[++i];break;
				default:
					if (args[i].startsWith("--")) fail("unknown option "+args[i]);
					files.add(args[i]);
			}
		}} catch (NumberFormatException|ArrayIndexOutOfBoundsException e) {fail("an option lacks its value, or it is not a whole number\nusage: "+USAGE);}
		if (files.size()!=2||!(mode.equals("vr")||mode.equals("dsmc"))||!(precision.equals("double")||precision.equals("single"))) fail("usage: "+USAGE);
		if (replicas<2||samples<1||workers<1) fail("needs --replicas of at least 2, --samples and --workers of at least 1");
		if (minutes<1) fail("--save-every takes whole minutes, at least 1");
		CaseFile c=null;
		Particles particles=new Particles();
		Saver saver=null;
		final double[][][] all=new double[replicas][][];
		try {
			c=new CaseFile(Path.of(files.get(0)));
			if (c.steady) Math.addExact(c.samplingStart+1,samples);
			for (String f:new String[]{files.get(1),each,moments,keep}) if (f!=null) writable(Path.of(f));
			final boolean vr=mode.equals("vr");
			if (start!=null) particles.from=ParticleFile.open(Path.of(start),c,vr,replicas);
			final Path saved=Path.of(files.get(1)+".saved");
			saver=new Saver(saved,"mode "+mode+", precision "+precision+(vr?", engine "+Replica.engine(c):"")+"\nseed "+seed+", replicas "+replicas+", samples "+samples
				+"\nstarts from "+(start==null?"the case file":"particles "+particles.from.mark())+"\nparticles are "+(keep==null?"not kept":"kept")+"\n"+c.settings(),all,Math.min(workers,replicas));
			if (resume) {
				if (!Files.exists(saved)) fail("there is no saved run "+saved+" to continue. A run is saved every "+minutes+" minutes (--save-every); without --resume it starts from the beginning");
				saver.open();
			} else if (Files.exists(saved)) fail(saved+" is there: a run with this output was stopped before its end. Continue it with --resume and otherwise the same options, or delete that file to start again");
			if (!skip) for (int r=0;r<replicas;r++) if (saver.isFinished(r)&&all[r]==null) fail("the saved run has left out replicas whose weights diverged: continue it with --skip-diverged");
			if (start!=null&&c.initial!=null) fail("both --start-from and an \"initial_state\" in the case file: only one can be the start");
			if (keep!=null) particles.keep=ParticleFile.create(Path.of(keep),c,vr,resume);
		} catch (NoSuchFileException e) {fail("no such file or folder: "+e.getMessage());
		} catch (IOException|IllegalArgumentException|ArithmeticException|StringIndexOutOfBoundsException e) {fail(files.get(0)+": "+e.getMessage());}
		long t0=System.nanoTime();
		final int[] order=saver.order();
		if (resume) System.out.printf("continues: %d of %d replicas were finished%n",replicas-order.length,replicas);
		if (particles.keep!=null) for (int r=0;r<replicas;r++) if (saver.isFinished(r)&&all[r]!=null&&!particles.keep.has(r)) fail(keep+".part has lost the particles of replica "+r+". Delete "+files.get(1)+".saved and start again");
		// for tests of the saving itself: more often than anybody needs it
		final String often=System.getProperty("fastvr.saveMillis");
		saver.every(often==null?minutes*60000L:Long.parseLong(often));
		run(c,mode.equals("vr"),precision.equals("single"),seed,all,order,samples,workers,skip,saver,particles);
		double[][][] good=Arrays.stream(all).filter(Objects::nonNull).toArray(double[][][]::new);
		if (good.length<2) fail("fewer than 2 of "+replicas+" replicas did not diverge: nothing to average");
		if (good.length<replicas) System.out.printf("LEFT OUT, weights diverged: %d of %d replicas. The averages are over the others only%n",replicas-good.length,replicas);
		write(Path.of(files.get(1)),c,good,(long)good.length*samples,Output.NAMES,0);
		if (moments!=null) write(Path.of(moments),c,good,(long)good.length*samples,Output.MORE,Output.NAMES.length);
		if (each!=null) writeEach(Path.of(each),all);
		if (particles.keep!=null) particles.keep.complete();
		saver.remove();
		double steps=(double)order.length*(c.steady?c.samplingStart+1+samples:(double)samples*c.totalSteps);
		double wall=(System.nanoTime()-t0)*1e-9;
		System.out.printf("%s %s %s: %d replicas, %d threads, %.1f s%s%n",c.name,mode,precision,replicas,workers,wall,resume?" since it was continued":String.format(", %.3g particle steps/s",steps*c.cells*c.perCell/wall));
	}
	private static void fail(String s) {System.err.println(s);System.exit(4);}
	/** find out before the run, not after it, that the result cannot be written */
	private static void writable(Path f) throws IOException {
		final boolean there=Files.exists(f);
		Files.newOutputStream(f,StandardOpenOption.CREATE,StandardOpenOption.APPEND).close();
		if (!there) Files.delete(f);
	}

	/** particles to start from and particles to keep, or null */
	static final class Particles {ParticleFile from,keep;}

	/** result[replica][row][quantity]; row = snapshot x cells + cell. With skip, a replica that diverged is null; otherwise it ends the program */
	static double[][][] run(CaseFile c,boolean vr,boolean single,long seed,int replicas,int samples,int workers,boolean skip) throws InterruptedException {
		final double[][][] all=new double[replicas][][];
		run(c,vr,single,seed,all,java.util.stream.IntStream.range(0,replicas).toArray(),samples,workers,skip,null,new Particles());
		return all;
	}
	/** the replicas in "order"; saver may be null */
	private static void run(CaseFile c,boolean vr,boolean single,long seed,double[][][] all,int[] order,int samples,int workers,boolean skip,Saver saver,Particles particles) throws InterruptedException {
		AtomicInteger next=new AtomicInteger();
		Throwable[] error=new Throwable[1];
		Thread[] pool=new Thread[Math.min(workers,order.length)];
		for (int t=0;t<pool.length;t++) {
			final int worker=t;
			if (saver!=null) saver.begins(worker);
			pool[t]=new Thread(()->{
				int r=0;
				try {
					Replica s=Replica.create(c,vr,single);
					for (int i;(i=next.getAndIncrement())<order.length;) {
						r=order[i];
						s.from=particles.from;s.fromReplica=r;
						double[][] result=null;
						try {
							result=replica(c,s,new Rng(seed+r),samples,saver,worker,r,particles.keep!=null);
							if (particles.keep!=null) particles.keep.add(r,s);
						} catch (Replica.Diverged e) {
							if (!skip) throw e;
							s=Replica.create(c,vr,single);    // nothing of the diverged one may stay behind
						}
						if (saver!=null) saver.finished(r,result); else all[r]=result;
					}
					if (saver!=null) saver.ends(worker);
				} catch (Throwable e) {synchronized (error) {if (error[0]==null) error[0]=new Exception("replica with seed "+(seed+r),e);}next.set(order.length);if (saver!=null) saver.ends(worker);}
			},"replicas-"+t);
			pool[t].start();
		}
		for (Thread t:pool) t.join();
		if (error[0]!=null) {
			if (saver!=null) saver.last();                // what the others have finished is not lost
			if (error[0].getCause() instanceof IllegalArgumentException e) System.err.println(e.getMessage()); else error[0].printStackTrace();
			if (error[0].getCause() instanceof Replica.Diverged) System.err.println("The finished replicas are saved. To go on without those whose weights diverge: the same command with --resume --skip-diverged");
			System.exit(4);
		}
	}

	static double[][] replica(CaseFile c,Replica s,Rng rng,int samples) throws IOException {return replica(c,s,rng,samples,null,0,0,false);}
	/**
	 * One replica. Steady: steps 0 .. start+samples, of which those after "start" are sampled (Result.add: time > startSSSampling).
	 * Transient: "samples" ensembles, each from the start; step t adds to snapshot t.
	 * It can be saved before every step. fly: the particles are wanted afterwards, so they make the flight after the last step too.
	 */
	static double[][] replica(CaseFile c,Replica s,Rng rng,int samples,Saver saver,int worker,int r,boolean fly) throws IOException {
		final int rows=c.steady?1:c.snapshots,ensembles=c.steady?1:samples,steps=c.steady?c.samplingStart+1+samples:c.totalSteps;
		final double[] sums=new double[rows*c.cells*Replica.M];
		final int[] now=new int[2];                       // ensemble and step that come next
		final Io.Part state=io->{io.a(now,0,2);io.a(sums,0,sums.length);s.state(io);};
		s.newReplica(rng);
		if (saver!=null&&saver.restore(r,state)) saver.say("replica "+r+" goes on at ensemble "+now[0]+", step "+now[1]);
		for (;now[0]<ensembles;now[0]++,now[1]=0) for (;now[1]<steps;now[1]++) {
			if (saver!=null&&saver.due(worker)) saver.add(worker,r,state);
			final int t=now[1];
			if (t==0) s.begin();
			final boolean sample=c.steady?t>c.samplingStart:t<c.snapshots,last=t==steps-1&&!(fly&&now[0]==ensembles-1);
			s.step(sample?sums:null,c.steady?0:t*c.cells*Replica.M,last);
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

	/** mean over replicas and its standard error, of the quantities from number "first" on */
	static void write(Path file,CaseFile c,double[][][] all,long samples,String[] names,int first) throws IOException {
		final int n=all.length;
		StringBuilder b=new StringBuilder("snapshot,cell,y_over_height");
		for (String q:names) b.append(',').append(q).append(',').append(q).append("_err");
		b.append(",samples\n");
		for (int row=0;row<all[0].length;row++) {
			int cell=row%c.cells;
			b.append(c.steady?"steady":Integer.toString(row/c.cells)).append(',').append(cell).append(',').append(String.format(Locale.ROOT,"%.6f",(cell+0.5)/c.cells));
			for (int q=first;q<first+names.length;q++) {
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
