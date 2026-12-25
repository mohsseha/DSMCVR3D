package fastvr;

import java.io.*;
import java.nio.channels.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;

/**
 * The particles of every replica at the end of a run (--keep-particles), from which another run can start (--start-from): the same gas and channel, but
 * other walls, time step, neighbours, precision or random numbers if wanted. Replica i starts from the i-th replica that was kept (all, unless some were left out because their weights diverged).
 * While the run goes on the file is called .part, and every finished replica is added to it at once.
 */
final class ParticleFile implements Closeable {
	private static final String MAGIC="VRDSMC particles 1";
	private final FileChannel f;
	private final Path file,part;
	private final Map<Integer,long[]> where=new TreeMap<>();
	private int[] kept;
	/** weights are there: not after plain DSMC */
	private boolean weights;

	private ParticleFile(FileChannel f,Path file,Path part) {this.f=f;this.file=file;this.part=part;}

	/** to write; with again=true what a stopped run has left is kept */
	static ParticleFile create(Path file,CaseFile c,boolean vr,boolean again) throws IOException {
		final Path part=file.resolveSibling(file.getFileName()+".part");
		if (!again) Files.deleteIfExists(part);
		final ParticleFile p=new ParticleFile(FileChannel.open(part,StandardOpenOption.CREATE,StandardOpenOption.READ,StandardOpenOption.WRITE),file,part);
		final byte[] head=head(c,vr);
		if (p.f.size()<head.length) {p.f.truncate(0);p.append(head);} else p.f.truncate(p.scan(c,vr));
		return p;
	}
	/** to start from. replicas = how many are needed */
	static ParticleFile open(Path file,CaseFile c,boolean vr,int replicas) throws IOException {
		final ParticleFile p=new ParticleFile(FileChannel.open(file,StandardOpenOption.READ),file,null);
		try {p.scan(c,vr);} catch (EOFException e) {throw new IllegalArgumentException(file+" is not a file of particles");}
		if (vr&&!p.weights) throw new IllegalArgumentException(file+" comes from plain DSMC and has no weights. Only plain DSMC can start from it");
		if (p.where.size()<replicas) throw new IllegalArgumentException(file+" holds "+p.where.size()+" replicas. It must hold as many as the run has, "+replicas);
		p.kept=p.where.keySet().stream().mapToInt(x->x).toArray();
		return p;
	}
	private static byte[] head(CaseFile c,boolean vr) throws IOException {return Io.bytes(io->{io.s(MAGIC);io.s(c.gas());io.i(vr?1:0);});}

	/** finds the replicas; returns the end of the last complete one */
	private long scan(CaseFile c,boolean vr) throws IOException {
		final Io io=new Io(new BufferedInputStream(Saver.part(f,new long[]{0,f.size()})));
		if (io.i(0)!=MAGIC.length()) throw new IllegalArgumentException(file+" is not a file of particles");
		final byte[] magic=new byte[MAGIC.length()];
		new DataInputStream(Saver.part(f,new long[]{4,magic.length})).readFully(magic);
		if (!new String(magic,"US-ASCII").equals(MAGIC)) throw new IllegalArgumentException(file+" is not a file of particles");
		final Io h=new Io(new BufferedInputStream(Saver.part(f,new long[]{4+magic.length,f.size()-4-magic.length})));
		final String gas=h.s(null);
		weights=h.i(0)==1;
		if (!gas.equals(c.gas())) throw new IllegalArgumentException(file+" belongs to another gas or channel:\n  there: "+gas+"\n  here:  "+c.gas());
		long at=head(c,weights).length;
		while (at+20<=f.size()) {
			final Io r=new Io(new BufferedInputStream(Saver.part(f,new long[]{at,20})));
			final int replica=r.i(0);final long n=r.l(0),crc=r.l(0);
			if (n<0||at+20+n>f.size()||crc(at+20,n)!=crc) break;
			where.put(replica,new long[]{at+20,n});
			at+=20+n;
		}
		return at;
	}
	private long crc(long at,long n) throws IOException {
		final CRC32 c=new CRC32();
		final byte[] b=new byte[1<<16];
		final InputStream i=Saver.part(f,new long[]{at,n});
		for (int m;(m=i.read(b))>=0;) c.update(b,0,m);
		return c.getValue();
	}
	private void append(byte[] b) throws IOException {
		final java.nio.ByteBuffer x=java.nio.ByteBuffer.wrap(b);
		long at=f.size();
		while (x.hasRemaining()) at+=f.write(x,at);
	}
	/** adds the particles of a finished replica. They are on the disk before a save can call the replica finished */
	synchronized void add(int replica,Replica s) throws IOException {
		// twice through the particles, for length and check sum and then for the file: a copy in memory may be too large
		final long n=Io.size(s::particles);
		final CheckedOutputStream sum=new CheckedOutputStream(OutputStream.nullOutputStream(),new CRC32());
		stream(sum,s);
		append(Io.bytes(io->{io.i(replica);io.l(n);io.l(sum.getChecksum().getValue());}));
		final long at=f.size();
		stream(Channels.newOutputStream(f.position(at)),s);
		f.force(false);
		where.put(replica,new long[]{at,n});
	}
	private static void stream(OutputStream o,Replica s) throws IOException {final BufferedOutputStream b=new BufferedOutputStream(o,1<<16);s.particles(new Io(b));b.flush();}
	boolean has(int replica) {return where.containsKey(replica);}
	/** gives s the particles of the i-th replica in the file */
	void load(int i,Replica s) throws IOException {s.particles(new Io(new BufferedInputStream(Saver.part(f,where.get(kept[i])),1<<16)));}
	/** changes if the particles do: check sums of all replicas */
	String mark() throws IOException {
		final CRC32 c=new CRC32();
		for (int r:where.keySet()) {final long[] w=where.get(r);c.update(Io.bytes(io->{io.i(r);io.l(crc(w[0],w[1]));}));}
		return Long.toHexString(c.getValue());
	}
	/** the run is complete: the file gets its name */
	void complete() throws IOException {close();Files.move(part,file,StandardCopyOption.REPLACE_EXISTING);}
	@Override public void close() throws IOException {f.close();}
}
