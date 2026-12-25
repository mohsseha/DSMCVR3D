package fastvr;

import java.io.*;
import java.nio.ByteBuffer;
import java.nio.channels.*;
import java.nio.file.*;
import java.text.SimpleDateFormat;
import java.util.*;
import java.util.zip.*;

/**
 * Saves a run every now and then, and continues it. The continued run gives the same result as one that never stopped, to the last bit.
 *
 * One file holds the last save: what was asked for (settings), the results of the finished replicas, and the complete state of those
 * under way. Replicas are independent, so they need not be saved at the same moment: when a save is due every thread adds its own replica as soon as
 * it has finished its step, and the last one closes the file. It is written beside the old one and then takes its place, so there is always one that is
 * complete, whenever the program is killed. A check sum tells whether a file is whole.
 */
class Saver implements Closeable {
	private static final String MAGIC="VRDSMC saved run 1";
	private static final int END=0,UNDER_WAY=1,FINISHED=2;
	final Path file;
	private final String settings;
	private final double[][][] results;
	private final boolean[] finished;
	/** replicas that wait to be continued: place of their state in the file that is read */
	private final Map<Integer,long[]> waiting=new LinkedHashMap<>();
	private FileChannel old;

	/** number of the save that is wanted, and for each thread the last one it took part in */
	private volatile int round;
	private final int[] did;
	private final boolean[] working;
	/** threads that have not added their replica to the present file yet; 0 if none is being written */
	private int missing;
	private OutputStream out;private CheckedOutputStream sum;private FileOutputStream raw;
	private volatile boolean closed;

	Saver(Path file,String settings,double[][][] results,int workers) {
		this.file=file;this.settings=settings;this.results=results;
		finished=new boolean[results.length];did=new int[workers];working=new boolean[workers];
	}
	private Path beside() {return file.resolveSibling(file.getFileName()+".new");}

	// ---------------------------------------------------------------- saving

	/** start a save every so often */
	void every(long millis) {
		final Thread t=new Thread(()->{
			try {while (true) {Thread.sleep(millis);if (closed) return;request();}} catch (InterruptedException e) {}
		},"saver");
		t.setDaemon(true);t.start();
	}
	/** start a save, unless the last one is still being written */
	final void request() {start(false);}
	/** a save without any thread at work: before the program ends because of an error */
	final void last() {start(true);}
	private synchronized void start(boolean last) {
		if (missing>0||closed) return;
		boolean any=!waiting.isEmpty();
		for (boolean f:finished) any|=f;
		if (last&&!any) return;                         // nothing worth a file
		int n=0;
		for (int i=0;i<working.length;i++) if (working[i]) n++; else did[i]=round+1;
		if (n==0&&!last) return;
		try {
			raw=new FileOutputStream(beside().toFile());sum=new CheckedOutputStream(raw,new CRC32());out=new BufferedOutputStream(sum,1<<16);
			final Io io=new Io(out);
			io.s(MAGIC);io.s(settings);
			for (Map.Entry<Integer,long[]> w:waiting.entrySet()) {
				io.i(UNDER_WAY);io.i(w.getKey());io.l(w.getValue()[1]);
				part(w.getValue()).transferTo(out);
			}
		} catch (IOException e) {failed(e);return;}
		missing=n;round++;
		if (n==0) finish();
	}
	/** does a save wait for this thread? */
	boolean due(int worker) {return did[worker]!=round;}
	/** adds the replica on which this thread works */
	synchronized void add(int worker,int replica,Io.Part state) {
		did[worker]=round;
		if (missing==0) return;
		if (out!=null) try {
			final Io io=new Io(out);
			io.i(UNDER_WAY);io.i(replica);io.l(Io.size(state));
			state.state(io);
		} catch (IOException e) {failed(e);}
		if (--missing==0) finish();
	}
	final synchronized void begins(int worker) {working[worker]=true;did[worker]=round;}
	/** this thread has nothing left to do */
	final synchronized void ends(int worker) {
		working[worker]=false;
		if (did[worker]!=round) {did[worker]=round;if (missing>0&&--missing==0) finish();}
	}
	/** a replica is done; its result is null if its weights diverged */
	final synchronized void finished(int replica,double[][] result) {results[replica]=result;finished[replica]=true;}

	/** the results so far, check sum, and the new file takes the place of the old one */
	private void finish() {
		if (out==null) return;                        // it has failed
		try {
			final Io io=new Io(out);
			int n=0;
			for (int r=0;r<finished.length;r++) if (finished[r]) {
				n++;
				io.i(FINISHED);io.i(r);io.i(results[r]==null?0:results[r].length);
				if (results[r]!=null) for (double[] row:results[r]) {io.i(row.length);io.a(row,0,row.length);}
			}
			io.i(END);out.flush();
			new DataOutputStream(raw).writeLong(sum.getChecksum().getValue());
			raw.getChannel().force(true);raw.close();         // really on the disk, before the old one goes
			out=null;
			Files.move(beside(),file,StandardCopyOption.ATOMIC_MOVE,StandardCopyOption.REPLACE_EXISTING);
			say(String.format("%s saved to %s: %d of %d replicas finished",new SimpleDateFormat("HH:mm:ss").format(new Date()),file.getFileName(),n,finished.length));
		} catch (IOException e) {failed(e);}
	}
	void say(String s) {System.out.println(s);System.out.flush();}
	/** a full disk must not end the run; the save before this one is still there */
	private void failed(IOException e) {
		System.err.println("could not save the run, it goes on without: "+e);
		try {if (raw!=null) raw.close();Files.deleteIfExists(beside());} catch (IOException f) {}
		out=null;raw=null;
	}

	// ---------------------------------------------------------------- continuing

	/** reads the last save. IllegalArgumentException if it is damaged or belongs to another run */
	void open() throws IOException {
		old=FileChannel.open(file,StandardOpenOption.READ);
		final long size=old.size()-8;
		// first of all: is it whole?
		final CheckedInputStream s=new CheckedInputStream(part(new long[]{0,Math.max(0,size)}),new CRC32());
		for (final byte[] b=new byte[1<<16];s.read(b)>=0;);
		if (size<0||new Io(part(new long[]{size,8})).l(0)!=s.getChecksum().getValue()) throw new IllegalArgumentException(file+" is not a saved run, or damaged");
		final long[] at={0};
		final InputStream counted=new FilterInputStream(new BufferedInputStream(part(new long[]{0,size}),1<<16)) {
			@Override public int read() throws IOException {final int b=in.read();if (b>=0) at[0]++;return b;}
			@Override public int read(byte[] b,int from,int n) throws IOException {final int m=in.read(b,from,n);if (m>0) at[0]+=m;return m;}
			@Override public long skip(long n) throws IOException {final long m=in.skip(n);at[0]+=m;return m;}
		};
		final Io io=new Io(counted);
		if (!io.s(null).equals(MAGIC)) throw new IllegalArgumentException(file+" is not a saved run of this version");
		final String was=io.s(null);
		if (!was.equals(settings)) throw new IllegalArgumentException(file+" was saved by a run with other settings:\n"+differences(was,settings));
		for (int kind;(kind=io.i(0))!=END;) {
			final int r=io.i(0);
			if (kind==UNDER_WAY) {
				final long n=io.l(0);
				waiting.put(r,new long[]{at[0],n});counted.skipNBytes(n);
			} else {
				final double[][] x=new double[io.i(0)][];
				for (int i=0;i<x.length;i++) {x[i]=new double[io.i(0)];io.a(x[i],0,x[i].length);}
				results[r]=x.length==0?null:x;finished[r]=true;
			}
		}
		for (int r=0;r<finished.length;r++) if (finished[r]) waiting.remove(r);
	}
	private static String differences(String was,String is) {
		final String[] a=was.split("\n"),b=is.split("\n");
		final StringBuilder s=new StringBuilder();
		for (int i=0;i<Math.max(a.length,b.length);i++) {
			final String x=i<a.length?a[i]:"-",y=i<b.length?b[i]:"-";
			if (!x.equals(y)) s.append("  then: ").append(x).append("\n  now:  ").append(y).append('\n');
		}
		return s.toString().stripTrailing();
	}
	/** what is left to do, replicas under way first */
	final synchronized int[] order() {
		final List<Integer> l=new ArrayList<>(waiting.keySet());
		for (int r=0;r<finished.length;r++) if (!finished[r]&&!waiting.containsKey(r)) l.add(r);
		return l.stream().mapToInt(x->x).toArray();
	}
	final synchronized boolean isFinished(int replica) {return finished[replica];}
	/** gives a replica that was under way its state back; false if there is none */
	boolean restore(int replica,Io.Part state) throws IOException {
		final long[] w;
		synchronized (this) {w=waiting.get(replica);}
		if (w==null) return false;
		state.state(new Io(new BufferedInputStream(part(w),1<<16)));
		synchronized (this) {waiting.remove(replica);}
		return true;
	}
	/** a stretch {from, length} of the file that is read. It stays readable when a new save takes its place */
	private InputStream part(long[] w) {return part(old,w);}
	static InputStream part(FileChannel f,long[] w) {
		return new InputStream() {
			long at=w[0],end=w[0]+w[1];
			@Override public int read() throws IOException {final byte[] b=new byte[1];return read(b,0,1)<0?-1:b[0]&255;}
			@Override public int read(byte[] b,int from,int n) throws IOException {
				if (n==0) return 0;
				if (at>=end) return -1;
				final int m=f.read(ByteBuffer.wrap(b,from,(int)Math.min(n,end-at)),at);
				if (m>0) at+=m;
				return m;
			}
		};
	}
	@Override public synchronized void close() throws IOException {
		closed=true;
		if (out!=null) {raw.close();out=null;Files.deleteIfExists(beside());}
		if (old!=null) old.close();
	}
	/** the run is complete and its result written */
	final void remove() throws IOException {close();Files.deleteIfExists(beside());Files.deleteIfExists(file);}
}
