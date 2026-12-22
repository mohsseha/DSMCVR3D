package edu.mit.husain.DSMCVR3D;
import java.lang.invoke.*;
import java.lang.management.*;

/** Runs the old code's own step loop (DSMCVR3D.run) from input.txt in the current directory and reports timed blocks.
 *  Usage: BenchDriver warmSteps blockSteps blocks   (or blocks as "90s": keep producing blocks for 90 seconds)
 *  Prints, for every measured block:  BLOCK startEpochNs endEpochNs steps particleSteps threadCpuNs
 *  and a hash of the final weights and velocities, to show that instrumentation changes no arithmetic. */
public class BenchDriver {
	public static void main(String[] a) throws Throwable {
		int warm=Integer.parseInt(a[0]),block=Integer.parseInt(a[1]);
		long limitNs=a[2].endsWith("s")?Long.parseLong(a[2].substring(0,a[2].length()-1))*1_000_000_000L:0;
		int blocks=limitNs>0?Integer.MAX_VALUE:Integer.parseInt(a[2]);
		MethodHandles.Lookup l=MethodHandles.lookup();
		DSMCVR3D c=new DSMCVR3D();
		MethodHandle save=l.unreflect(acc("saveRestartAndResultToDisk")),prog=l.unreflect(acc("printExecutionProgress"));
		Class<?> prof=null; try{prof=Class.forName("edu.mit.husain.DSMCVR3D.Prof");}catch(ClassNotFoundException e){}
		ThreadMXBean mx=ManagementFactory.getThreadMXBean();
		long np=c.gas.x.length;
		steps(c,warm,save,prog,prof);
		System.gc();
		if(prof!=null)prof.getMethod("reset").invoke(null);
		System.out.println("READY particles "+np+" gc_count "+gcs());
		long epoch=System.currentTimeMillis()*1_000_000L-System.nanoTime(),begin=System.nanoTime(),t0=begin,cpu0=mx.getCurrentThreadCpuTime();
		for(int b=0;b<blocks;b++){
			steps(c,block,save,prog,prof);
			long t1=System.nanoTime(),cpu1=mx.getCurrentThreadCpuTime();
			System.out.println("BLOCK "+(t0+epoch)+" "+(t1+epoch)+" "+block+" "+block*np+" "+(cpu1-cpu0));
			double ms=0,mm=0;for(Cell[] k:c.gas.cells[0]){double m=k[0].MX()[0]/c.params.mpvRef;ms+=m;mm=Math.max(mm,m);}
			System.out.printf("MXB mean %.3f max %.3f%n",ms/c.params.celly,mm);
			t0=System.nanoTime();cpu0=mx.getCurrentThreadCpuTime();
			if(limitNs>0&&t1-begin>limitNs)break;
		}
		System.out.println("END gc_count "+gcs());
		StringBuilder sb=new StringBuilder("MX");
		for(Cell[] k:c.gas.cells[0])sb.append(String.format(" %.3f",k[0].MX()[0]/c.params.mpvRef));
		System.out.println(sb);
		long h=0;for(int i=0;i<np;i++)h=h*31+Double.hashCode(c.gas.w[i])+17*Double.hashCode(c.gas.Cx[i]);
		System.out.println("HASH "+Long.toHexString(h));
		if(prof!=null)prof.getMethod("dump").invoke(null);
	}
	private static java.lang.reflect.Method acc(String n)throws Exception{java.lang.reflect.Method m=DSMCVR3D.class.getDeclaredMethod(n);m.setAccessible(true);return m;}
	private static long gcs(){long s=0;for(GarbageCollectorMXBean g:ManagementFactory.getGarbageCollectorMXBeans())s+=g.getCollectionCount();return s;}
	/** same order of work as DSMCVR3D.run() */
	private static void steps(DSMCVR3D c,int n,MethodHandle save,MethodHandle prog,Class<?> prof)throws Throwable{
		for(int s=0;s<n;s++){
			save.invokeExact(c);
			c.gas.step();
			add(c,prof);
			prog.invokeExact(c);
			if(++c.currentStep>=c.params.totalSteps){c.currentStep=0;c.ensemble++;c.gas.resetInitialConditions();}
		}
	}
	private static final boolean TIMED=Integer.getInteger("prof.level",0)>0;
	private static MethodHandle now,lap;
	private static void add(DSMCVR3D c,Class<?> prof)throws Throwable{
		if(!TIMED||prof==null){c.result.add(c.gas.cells,c.currentStep);return;}
		if(now==null){MethodHandles.Lookup l=MethodHandles.lookup();
			now=l.findStatic(prof,"now",MethodType.methodType(long.class));lap=l.findStatic(prof,"lap",MethodType.methodType(long.class,int.class,long.class));}
		long t0=(long)now.invokeExact();
		c.result.add(c.gas.cells,c.currentStep);
		long t1=(long)lap.invokeExact(10,t0);
	}
}
