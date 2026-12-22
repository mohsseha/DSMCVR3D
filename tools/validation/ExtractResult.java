import java.io.*; import java.lang.reflect.*;
/** Dumps an archived DSMCVR3D .result file as plain text, using reflection so it
 *  works with whichever code version is on the classpath.
 *  Usage: java -cp <this dir>:<run folder with edu/...> ExtractResult <file.result>
 *  "P name value" lines give the run parameters.
 *  Lines: "SS|T<step>  cell  n0 ux uy T qy  rhoNE uxne uyne Tne qyne  varW nsteps"; first five are variance-reduced, next five plain  (NaN if the version lacks it) */
public class ExtractResult {
  static final String[] Q={"n0","ux","uy","T","qy","rhoNE","uxne","uyne","Tne","qyne"};
  static Object field(Object o,String n){ try{ Field f=o.getClass().getDeclaredField(n); f.setAccessible(true); return f.get(o);}catch(Throwable e){return null;} }
  static double call(Object o,String n){ try{ Method m=o.getClass().getDeclaredMethod(n); m.setAccessible(true); return ((Number)m.invoke(o)).doubleValue(); }catch(Throwable e){return Double.NaN;} }
  static void mesh(String tag,Object mesh){ // Cell[x][y][z], 1D in y
    Object col=Array.get(mesh,0); int ny=Array.getLength(col);
    for(int j=0;j<ny;j++){ Object c=Array.get(Array.get(col,j),0); StringBuilder sb=new StringBuilder(tag+" "+j);
      for(String q:Q) sb.append(" ").append(call(c,q));
      Object eq=field(c,"Eq"); sb.append(" ").append(eq==null?Double.NaN:call(eq,"varW"));
      Object ns=eq==null?null:field(eq,"Nsteps"); sb.append(" ").append(ns);
      System.out.println(sb); } }
  public static void main(String[] a) throws Exception {
    ObjectInputStream in=new ObjectInputStream(new BufferedInputStream(new FileInputStream(a[0])));
    Object r=in.readObject(); in.close();
    Object pr=field(r,"params");
    System.out.println("# "+String.valueOf(pr).replace("\n","\n# "));
    for(Field f:pr.getClass().getDeclaredFields()){ if(Modifier.isStatic(f.getModifiers()))continue;
      try{ f.setAccessible(true); System.out.println("P "+f.getName()+" "+f.get(pr)); }catch(Throwable e){} }
    Object tr=field(r,"trans"); int nt=Array.getLength(tr);
    for(int t=0;t<nt;t++) mesh("T"+t,Array.get(tr,t));
    mesh("SS",field(r,"SS"));
  }
}
