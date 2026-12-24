/** Copyright (c) 2008 Husain A. Al-Mohssen. MIT License, see the file LICENSE.
 * 
 * @author Husain A. Al-Mohssen
 *
 */
package edu.mit.husain.DSMCVR3D;
import java.io.FileInputStream;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.ObjectInputStream;
import java.io.ObjectOutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.Random;
import static java.lang.Math.*;

public class myUtils {
	public static Random r=new Random(218232);//random seed :Parameters controls this now
	public static double nextDouble(){return r.nextDouble();}//shorthand
	/** Gaussians with mean 0 and variance=1.0*/
	final public static double nextGaussian(){return r.nextGaussian();}
	final public static double nextBiased() {  return sqrt( -1 * log(1 - nextDouble()));}//biased distribution used at walls
	final public static boolean nextBoolean(){return r.nextBoolean();}
	final public static int nextInt(int n){return r.nextInt(n);}
	final public static double abs(double x, double y, double z) {return sqrt(x * x + y * y + z * z);}	
	final public static double sq(final double x){return x*x;}
	final public static float sq(final float x){return x*x;}
	final public static double twoSig(double x){return Math.floor(x*100)/100;}
	final public static void arrayAddTo(int[] a,int[] b){for(int i=0;i<a.length;i++)a[i]+=b[i];}
	final public static void arrayAssignTo(int[] a,int x){for(int i=0;i<a.length;i++)a[i]=x;}
	final public static void arrayAssignTo(double[] d,double x){for(int i=0;i<d.length;i++)d[i]=x;}
	final public static double avg(double[] x){double res=0;for(int i=0;i<x.length;i++)res+=x[i];return res/x.length;}
	
	final public static double arrayMax(double[] a){double res=a[0];
	for(int i=0;i<a.length;i++)if(res<a[i])res=a[i];
	return res;
	}
	final public static void die(int i){System.exit(i);}
	final public static void die(int i,String st){System.err.println(st);die(i);}
	final public static double arrayMin(double[] a){double res=a[0];
	for(int i=0;i<a.length;i++)if(res>a[i])res=a[i];
	return res;
	}
	final public static double sum(final double[] x,final ArrayListInt ptrs){
		double res=0;
		for(int i=0;i<ptrs.length;i++)res+=x[ptrs.get(i)];
		return res;
	}
	final public static double avg(final double[] x,final ArrayListInt ptrs){return sum(x,ptrs)/ptrs.length;}
	final public static double variance(double[] x,ArrayListInt ptrs){
		double x2=0,ns=ptrs.length;
		for(int i=0;i<ptrs.length;i++)x2+=sq(x[ptrs.get(i)]);
		return ((x2-ns*sq(avg(x,ptrs)))/(ns-1));
	}
	final public static double variance(double[] x){
		double x2=0,ns=x.length;
		for(int i=0;i<x.length;i++)x2+=sq(x[i]);
		return ((x2-ns*sq(avg(x)))/(ns-1));
	}
	/** delete a file or an empty directory; nothing happens if there is none, write-protected files are refused */
	final public static void deleteFileIfExist(String fileName) {
		Path path=Paths.get(fileName);
		if(Files.exists(path)&&!Files.isWritable(path))throw new IllegalArgumentException("Delete: write protected: "+fileName);
		try{Files.deleteIfExists(path);}
		catch(IOException e){throw new IllegalArgumentException("Delete: failed: "+fileName,e);}
	}
	void pushArrayAt(double[] tmp, double[] w, ArrayListInt ptrs) { 
		for(int i=0;i<ptrs.length;i++){int pk=ptrs.get(i);w[pk]=tmp[pk];}
	}

	/** PDF of Maxwell boltzmann for @ a point and for a set of given parameters
	 * 
	 * @param cx
	 * @param cy
	 * @param cz
	 * @param n0
	 * @param mass
	 * @param T0
	 * @param ux
	 * @param uy
	 * @param uz
	 * @return density fmb (ie exact and absolution function multiplied by the actual number density
	 */ 
	
	final static double nfmb(final double cx,final double cy,final double cz,
			final double ux,final double uy,final double uz,
			final double n0,final double mass,final double T0
			){
		return 
		(1.2376694183279517e33*pow(mass,1.5)*n0)/
		   (exp((3.6214818480827467e22*mass*(sq(cx - ux) + sq(cy - uy) + sq(cz - uz)))/T0)
				   *pow(T0,1.5));
	}

	/** read back what {@link #saveObject} wrote
	 * @return the object, or null (and a message) if that did not work
	 */
	final public static Object loadObjectFromFile(String filename){
		try(ObjectInputStream in=new ObjectInputStream(new FileInputStream(filename))){
			return in.readObject();
		}catch(Exception e){
			System.err.println("loadObjectFromFile: problem loading file "+filename);
			e.printStackTrace();
			return null;
		}
	}
	/** approximate error function, error below 4e-4; only used to choose a cell in velocity space */
	final public static double cheapErf(final double z) {
		final double a=0.1400122886866665f;
		final double z2=(z*z);
		final double az2=a*z2;
		double ans=1.0-Math.exp(-z2*((1.273239544735162+az2)/(1+az2)));
		if (z >= 0) return sqrt(ans);
		else        return -sqrt(ans);
	}



	/** write an object to a file, replacing the file. A failure is reported, but the calculation goes on */
	final public static void saveObject(String filename,Object obj){
		try{
			deleteFileIfExist(filename);
			try(ObjectOutputStream out=new ObjectOutputStream(new FileOutputStream(filename))){out.writeObject(obj);}
			System.err.print("...");//saved
		}catch(Exception e){e.printStackTrace();}
	}
}

class State{
	double ux,uy,uz,n0,T0;
	
	public void makeRef(Parameters pars) {	
		ux=uy=uz=0;n0=pars.n0Ref;T0=pars.TRef;
	}
/** assign the VR properties
 * 
 * @param cell
 */
	public void VRmeasureAndAssign(Cell cell) {
		ux=cell.ux();uy=cell.uy();uz=cell.uz();
		n0=cell.n0();
		T0=cell.T();
	}
}
