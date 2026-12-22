package fastvr;

/** Phase timers, compiled away unless started with -Dfastvr.prof=true. Meant for cells of thousands of particles. */
final class Prof {
	static final boolean ON=Boolean.getBoolean("fastvr.prof");
	static final String[] NAME={"sums","state+toLocal","velocities","grid sort","weights","toGlobal","fly","walls","collide","other"};
	private static final long[] T=new long[NAME.length];
	private static long last;
	static void start() {if (ON) last=System.nanoTime();}
	/** charge the time since the previous call to phase i */
	static void lap(int i) {if (ON) {long t=System.nanoTime();T[i]+=t-last;last=t;}}
	/** end of a block of steps: keep the phases of the fastest block, which was disturbed least */
	private static long[] best;private static long least=Long.MAX_VALUE;
	static void block() {
		if (!ON) return;
		long sum=0;for (long t:T) sum+=t;
		if (sum<least) {least=sum;best=T.clone();}
		java.util.Arrays.fill(T,0);
	}
	static void clear() {if (ON) {java.util.Arrays.fill(T,0);least=Long.MAX_VALUE;}}
	static String report(double itemsPerBlock) {
		StringBuilder b=new StringBuilder(String.format("   ns in the fastest block, %.1f in all:",least/itemsPerBlock));
		for (int i=0;i<best.length;i++) if (best[i]>0) b.append(String.format("  %s %.2f",NAME[i],best[i]/itemsPerBlock));
		return b.toString();
	}
}
