package fastvr;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

/** The parameters of one flow case, read from case.json (format: references/<case>/case.json), and their dimensionless form. */
public final class CaseFile {
	/** Boltzmann's constant and 2/sqrt(pi) as in the old code (Parameters.java); the reference results contain them */
	static final double KB=1.3806503e-23,CBAR=1.12838;

	public final String name;
	public final boolean steady;
	public final int cells,perCell,neighbours,totalSteps,snapshots,samplingStart;
	final double kn,relDt,wall,tTop,tBot,tRef,n0,mass;
	/** null: every replica starts from equilibrium */
	final InitialState initial;
	/** a uniform gas without walls: particles collide but do not move ("homogeneous": true) */
	final boolean homogeneous;

	@SuppressWarnings("unchecked")
	public CaseFile(Path file) throws IOException {
		Map<String,Object> top=(Map<String,Object>)new Json(Files.readString(file)).value(),p=(Map<String,Object>)top.get("parameters");
		if (p==null) throw bad("\"parameters\" is missing");
		name=(String)top.get("name");
		if (!"steady".equals(top.get("kind"))&&!"transient".equals(top.get("kind"))) throw bad("\"kind\" must be \"steady\" or \"transient\", not "+top.get("kind"));
		steady=top.get("kind").equals("steady");
		// at least 20 particles per cell, as the old code demands
		cells=whole(p,"cells",1);perCell=whole(p,"particles_per_cell",20);neighbours=whole(p,"neighbours_per_kernel",1);
		totalSteps=whole(p,"total_steps",steady?0:1);snapshots=whole(p,"transient_snapshots",steady?0:1);samplingStart=whole(p,"steady_sampling_starts_at_step",steady?0:-1);
		if (!steady&&snapshots>totalSteps) throw bad("\"transient_snapshots\" is larger than \"total_steps\"");
		kn=num(p,"knudsen");relDt=num(p,"time_step_over_mean_collision_time");wall=num(p,"wall_speed_over_most_probable_speed");
		tTop=num(p,"wall_temperature_top_K");tBot=num(p,"wall_temperature_bottom_K");tRef=num(p,"reference_temperature_K");
		n0=num(p,"reference_number_density_per_m3");mass=num(p,"molecular_mass_kg");
		for (String k:new String[]{"knudsen","time_step_over_mean_collision_time","wall_temperature_top_K","wall_temperature_bottom_K","reference_temperature_K","reference_number_density_per_m3","molecular_mass_kg"})
			if (!(num(p,k)>0)) throw bad("\""+k+"\" must be positive");
		final Object h=p.get("homogeneous");
		if (h!=null&&!(h instanceof Boolean)) throw bad("\"homogeneous\" must be true or false");
		homogeneous=Boolean.TRUE.equals(h);
		initial=p.get("initial_state")==null?null:initial(p.get("initial_state"));
	}
	@SuppressWarnings("unchecked")
	private InitialState initial(Object o) {
		if (!(o instanceof Map)) throw bad("\"initial_state\" must be a group { ... }");
		final Map<String,Object> m=(Map<String,Object>)o;
		final String[] known={"density_over_mean","velocity_x_over_most_probable_speed","velocity_y_over_most_probable_speed","temperature_K","stream_speed_over_most_probable_speed"};
		for (String k:m.keySet()) if (!Arrays.asList(known).contains(k)) throw bad("\"initial_state\" has an unknown entry \""+k+"\". It can have "+String.join(", ",known));
		final double[] t=profile(m,known[3],tRef);
		for (int k=0;k<cells;k++) t[k]/=tRef;
		return new InitialState(profile(m,known[0],1),profile(m,known[1],0),profile(m,known[2],0),t,m.containsKey(known[4])?num(m,known[4]):0);
	}
	/** one number for all cells, or a list with one for each */
	private double[] profile(Map<String,Object> m,String k,double otherwise) {
		final double[] x=new double[cells];
		Arrays.fill(x,otherwise);
		if (!m.containsKey(k)) return x;
		if (!(m.get(k) instanceof List<?> l)) {Arrays.fill(x,num(m,k));return x;}
		if (l.size()!=cells) throw bad("\""+k+"\" has "+l.size()+" values for "+cells+" cells");
		for (int i=0;i<cells;i++) {
			if (!(l.get(i) instanceof Double d)||d.isNaN()||d.isInfinite()) throw bad("\""+k+"\" holds something that is not a number");
			x[i]=d;
		}
		return x;
	}
	/** what must be the same for particles to be moved from one run to another */
	String gas() {return "cells "+cells+", particles per cell "+perCell+", Knudsen number "+kn+", density "+n0+", temperature "+tRef+", mass "+mass;}
	/** everything that has an influence on the result, one per line */
	String settings() {
		return gas()+"\nkind "+(steady?"steady":"transient")+"\nneighbours "+neighbours+"\ntime step "+relDt+"\nwall speed "+wall+"\nwall temperatures "+tTop+", "+tBot
			+"\ntotal steps "+totalSteps+", snapshots "+snapshots+", sampling starts at "+samplingStart+"\nhomogeneous "+homogeneous+"\ninitial state "+(initial==null?"equilibrium":initial);
	}
	private static IllegalArgumentException bad(String s) {return new IllegalArgumentException("case file: "+s);}
	private static int whole(Map<String,Object> m,String k,int least) {
		final double d=num(m,k);
		if (d!=(int)d||d<least) throw bad("\""+k+"\" must be a whole number of at least "+least);
		return (int)d;
	}
	/** the same flow as a transient of the given length */
	CaseFile(CaseFile c,int totalSteps,int snapshots) {
		name=c.name;steady=false;cells=c.cells;perCell=c.perCell;neighbours=c.neighbours;this.totalSteps=totalSteps;this.snapshots=snapshots;samplingStart=totalSteps;
		kn=c.kn;relDt=c.relDt;wall=c.wall;tTop=c.tTop;tBot=c.tBot;tRef=c.tRef;n0=c.n0;mass=c.mass;initial=c.initial;homogeneous=c.homogeneous;
	}
	private static double num(Map<String,Object> m,String k) {
		if (!(m.get(k) instanceof Double d)||d.isNaN()||d.isInfinite()) throw bad("\""+k+"\" is missing or not a number");
		return d;
	}

	// Units: velocity = reference most probable speed, length = cell height, time = one time step, T and n = reference values

	/** distance in cell heights covered in one step at the most probable speed */
	double dt() {if (homogeneous) return 0;return relDt/CBAR*kn*cells;}
	/** radius of the averaging ball in velocity space (Parameters.eps) */
	double eps() {return Math.pow(neighbours/(0.26*perCell),1.0/3.0);}
	/** collision candidates of a cell = this x (particles in it)^2 x (collision-rate bound MX) */
	double candidateFactor() {return relDt/(CBAR*2*Math.sqrt(2)*perCell);}
	double mostProbableSpeed() {return Math.sqrt(2*KB*tRef/mass);}

	/** the few parts of JSON that occur in a case file */
	private static final class Json {
		final String s;int i;
		Json(String s) {this.s=s;}
		char peek() {while (Character.isWhitespace(s.charAt(i))) i++;return s.charAt(i);}
		void expect(char c) {if (peek()!=c) throw new IllegalArgumentException("case file: expected '"+c+"' at character "+i);i++;}
		Object value() {
			char c=peek();
			if (c=='{') {
				Map<String,Object> m=new LinkedHashMap<>();i++;
				if (peek()=='}') {i++;return m;}
				while (true) {String k=string();expect(':');m.put(k,value());if (peek()==',') {i++;continue;}expect('}');return m;}
			}
			if (c=='[') {
				List<Object> l=new ArrayList<>();i++;
				if (peek()==']') {i++;return l;}
				while (true) {l.add(value());if (peek()==',') {i++;continue;}expect(']');return l;}
			}
			if (c=='"') return string();
			int a=i;
			while (i<s.length()&&"+-.0123456789eEtrufalsn".indexOf(s.charAt(i))>=0) i++;
			String t=s.substring(a,i);
			return t.equals("true")?(Object)true:t.equals("false")?(Object)false:t.equals("null")?null:(Object)Double.valueOf(t);
		}
		String string() {
			expect('"');
			StringBuilder b=new StringBuilder();
			while (s.charAt(i)!='"') {
				char c=s.charAt(i++);
				if (c=='\\') {
					c=s.charAt(i++);
					switch (c) {
						case 'n': c='\n';break;
						case 't': c='\t';break;
						case 'u': c=(char)Integer.parseInt(s.substring(i,i+4),16);i+=4;break;
						default:
					}
				}
				b.append(c);
			}
			i++;
			return b.toString();
		}
	}
}
