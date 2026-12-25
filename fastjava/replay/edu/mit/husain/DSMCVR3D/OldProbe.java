package edu.mit.husain.DSMCVR3D;

import java.lang.reflect.Field;
import java.util.*;

/** Runs the unchanged old code (package-private classes, hence this package) and records every random number it draws. */
public class OldProbe {
	public static final int INT=1,DOUBLE=2,GAUSSIAN=3;
	public static class Recorder extends Random {
		public double[] value=new double[1<<20];public byte[] kind=new byte[1<<20];public int[] bound=new int[1<<20];public int n;
		private boolean inside;
		private double put(double x,int k,int b) {
			if (n==value.length) {value=Arrays.copyOf(value,2*n);kind=Arrays.copyOf(kind,2*n);bound=Arrays.copyOf(bound,2*n);}
			value[n]=x;kind[n]=(byte)k;bound[n++]=b;
			return x;
		}
		@Override public int nextInt(int b) {return (int)put(super.nextInt(b),INT,b);}
		@Override public double nextDouble() {double d=super.nextDouble();return inside?d:put(d,DOUBLE,0);}
		@Override public double nextGaussian() {inside=true;double d=super.nextGaussian();inside=false;return put(d,GAUSSIAN,0);}
	}
	public final Recorder draws=new Recorder();
	public final Parameters par;
	public final Gas gas;

	/** the gas of an input file, at equilibrium, before the first step */
	public OldProbe(String input) {myUtils.r=draws;par=new Parameters(input);gas=new Gas(par);}
	/** other particles instead: {y, cx, cy, cz, w} in SI units. The setup of the relaxation problem is commented out in the original, but the rest of it is there */
	public void start(double[][] p,boolean homogeneous) {
		double sum=0;
		for (int i=0;i<p.length;i++) {gas.y[i]=p[i][0];gas.Cx[i]=p[i][1];gas.Cy[i]=p[i][2];gas.Cz[i]=p[i][3];gas.w[i]=p[i][4];sum+=p[i][4];}
		if (!par.regularDSMC) gas.SigmaWLastStep=sum;
		try {Field f=Parameters.class.getDeclaredField("homolleIC");f.setAccessible(true);f.setBoolean(par,homogeneous);}
		catch (ReflectiveOperationException e) {throw new RuntimeException(e);}
	}
	/** one step; its random numbers are then draws 0 ... draws.n-1 */
	public void step() {draws.n=0;gas.step();}

	private double get(int cell,String field) {
		try {Field f=Cell.class.getDeclaredField(field);f.setAccessible(true);return f.getDouble(gas.cells[0][cell][0]);}
		catch (ReflectiveOperationException e) {throw new RuntimeException(e);}
	}
	public double mx(int cell) {return get(cell,"MX");}
	public double carryOver(int cell) {return get(cell,"carryOver");}
	public int collisions(int cell) {return (int)gas.cells[0][cell][0].collisions();}
}
