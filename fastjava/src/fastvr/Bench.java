package fastvr;

import java.lang.management.*;
import java.nio.file.Path;
import java.util.*;

/**
 * Speed measurement.
 *   Bench <case.json> vr|dsmc|vr-single|dsmc-single <seed> <warm-up steps> <steps per block> <seconds> [threads] [summary]
 * Every thread runs its own replica: warm-up, then blocks for the given time. Prints one line per block, in the format of
 * fastjava/profiling/benchmark_baseline.py:
 *   BLOCK start(epoch ns) end steps particle-steps thread-CPU-ns
 * or with "summary" one line: CPU ns per particle and step of the best, median block, wall ns, candidates and collisions per particle and step.
 * A transient case restarts from equilibrium after every total_steps steps, as a real run does.
 */
public final class Bench {
	private static final ThreadMXBean MX=ManagementFactory.getThreadMXBean();
	private static final long EPOCH=System.currentTimeMillis()*1000000L-System.nanoTime();

	public static void main(String[] a) throws Exception {
		final CaseFile c=new CaseFile(Path.of(a[0]));
		final boolean vr=a[1].startsWith("vr"),single=a[1].endsWith("-single");
		final long seed=Long.parseLong(a[2]);
		final int warm=Integer.parseInt(a[3]),block=Integer.parseInt(a[4]);
		final double seconds=Double.parseDouble(a[5]);
		final int threads=a.length>6?Integer.parseInt(a[6]):1;
		final boolean summary=a.length>7;
		Thread[] t=new Thread[threads];
		for (int i=0;i<threads;i++) {final int id=i;t[i]=new Thread(()->run(c,vr,single,seed+id,warm,block,seconds,summary));t[i].start();}
		for (Thread x:t) x.join();
	}

	static void run(CaseFile c,boolean vr,boolean single,long seed,int warm,int block,double seconds,boolean summary) {
		Replica s=Replica.create(c,vr,single);
		s.newReplica(new Rng(seed));
		s.begin();
		double[] sums=new double[(c.steady?1:c.totalSteps)*c.cells*Replica.M];
		int step=0;
		step=go(c,s,sums,step,warm);
		StringBuilder out=new StringBuilder();
		List<double[]> r=new ArrayList<>();
		long cand0=s.candidates,coll0=s.collisions,steps=0;
		Prof.clear();
		long t0=System.nanoTime();
		while (System.nanoTime()-t0<seconds*1e9) {
			long w=System.nanoTime(),cpu=MX.getCurrentThreadCpuTime();
			step=go(c,s,sums,step,block);
			long w1=System.nanoTime(),cpu1=MX.getCurrentThreadCpuTime(),n=(long)block*c.cells*c.perCell;
			out.append("BLOCK ").append(EPOCH+w).append(' ').append(EPOCH+w1).append(' ').append(block).append(' ').append(n).append(' ').append(cpu1-cpu).append('\n');
			r.add(new double[]{(cpu1-cpu)/(double)n,(w1-w)/(double)n});
			steps+=n;
			Prof.block();
		}
		synchronized (Bench.class) {
			if (!summary) {System.out.print(out);return;}
			double[] cpu=r.stream().mapToDouble(x->x[0]).sorted().toArray(),wall=r.stream().mapToDouble(x->x[1]).sorted().toArray();
			System.out.printf("%-9s %-4s %-6s cpu ns: best %7.2f  median %7.2f   wall median %7.2f   cand %.3f  coll %.4f  (%d blocks, checksum %.6f)%n",label(c),vr?"vr":"dsmc",single?"single":"double",cpu[0],cpu[cpu.length/2],wall[wall.length/2],
				(s.candidates-cand0)/(double)steps,(s.collisions-coll0)/(double)steps,r.size(),sums[4]);
			if (Prof.ON) System.out.println(Prof.report((double)block*c.cells*c.perCell));
		}
	}
	private static String label(CaseFile c) {return c.steady?"Kn "+c.kn:"transient";}

	private static int go(CaseFile c,Replica s,double[] sums,int step,int count) {
		for (int i=0;i<count;i++) {
			if (!c.steady&&step==c.totalSteps) {s.begin();step=0;}
			s.step(sums,c.steady?0:step*c.cells*Replica.M,!c.steady&&step==c.totalSteps-1);
			step++;
		}
		return step;
	}
}
