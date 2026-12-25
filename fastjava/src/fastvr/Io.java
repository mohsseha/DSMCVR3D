package fastvr;

import java.io.*;

/**
 * Writes numbers, or reads them back: x=io.d(x) does either. What is saved is therefore described only once (Replica.state),
 * and writing and reading cannot get out of step.
 */
final class Io {
	private final DataOutputStream out;
	private final DataInputStream in;
	Io(OutputStream o) {out=new DataOutputStream(o);in=null;}
	Io(InputStream i) {in=new DataInputStream(i);out=null;}
	boolean reading() {return in!=null;}

	int i(int x) throws IOException {if (in!=null) return in.readInt();out.writeInt(x);return x;}
	long l(long x) throws IOException {if (in!=null) return in.readLong();out.writeLong(x);return x;}
	double d(double x) throws IOException {if (in!=null) return in.readDouble();out.writeDouble(x);return x;}
	String s(String x) throws IOException {
		final byte[] b=in==null?x.getBytes("UTF-8"):new byte[in.readInt()];
		if (in!=null) {in.readFully(b);return new String(b,"UTF-8");}
		out.writeInt(b.length);out.write(b);
		return x;
	}
	/** x[from] ... x[to-1] */
	void a(double[] x,int from,int to) throws IOException {for (int j=from;j<to;j++) x[j]=d(x[j]);}
	void a(long[] x,int from,int to) throws IOException {for (int j=from;j<to;j++) x[j]=l(x[j]);}
	void a(int[] x,int from,int to) throws IOException {for (int j=from;j<to;j++) x[j]=i(x[j]);}

	/** something that is written or read with an Io */
	interface Part {void state(Io io) throws IOException;}
	/** number of bytes that p writes */
	static long size(Part p) throws IOException {
		final long[] n=new long[1];
		p.state(new Io(new OutputStream() {
			@Override public void write(int b) {n[0]++;}
			@Override public void write(byte[] b,int at,int len) {n[0]+=len;}
		}));
		return n[0];
	}
	static byte[] bytes(Part p) throws IOException {
		final ByteArrayOutputStream b=new ByteArrayOutputStream();
		final BufferedOutputStream o=new BufferedOutputStream(b,1<<16);
		p.state(new Io(o));o.flush();
		return b.toByteArray();
	}
}
