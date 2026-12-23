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
		kn=c.kn;relDt=c.relDt;wall=c.wall;tTop=c.tTop;tBot=c.tBot;tRef=c.tRef;n0=c.n0;mass=c.mass;
	}
	private static double num(Map<String,Object> m,String k) {
		if (!(m.get(k) instanceof Double d)||d.isNaN()||d.isInfinite()) throw bad("\""+k+"\" is missing or not a number");
		return d;
	}

	// Units: velocity = reference most probable speed, length = cell height, time = one time step, T and n = reference values

	/** distance in cell heights covered in one step at the most probable speed */
	double dt() {return relDt/CBAR*kn*cells;}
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
