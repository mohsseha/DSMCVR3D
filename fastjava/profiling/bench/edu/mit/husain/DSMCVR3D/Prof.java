package edu.mit.husain.DSMCVR3D;
import java.util.*;

/** Phase timers and operation counters for the instrumented copy.
 *  -Dprof.level=0 none, 1 one timer per phase and cell, 2 also inside accepted collisions.
 *  -Dprof.count=true counts operations (never combined with timing runs). */
public class Prof {
	static final int LEVEL=Integer.getInteger("prof.level",0);
	static final boolean COUNT=Boolean.getBoolean("prof.count");
	static final int MOVE=0,WALL_RENORM=1,CELL_RESET=2,SORT=3,STATE=4,REF_FWD=5,GRID=6,LOOP=7,REF_BACK=8,RENORM=9,RESULT=10,NN=11,AVG=12,POST=13,N=14;
	static final String[] NAME={"move","wall_renorm","cell_reset","sort+moments","cell_state","ref_forward","grid_rebuild","collision_loop","ref_back","renorm","result_add","loop.nn_search","loop.weight_avg","loop.post_collision"};
	static final long[] t=new long[N],n=new long[N];
	static long now(){return LEVEL>0?System.nanoTime():0;}
	static long now2(){return LEVEL>1?System.nanoTime():0;}
	static long lap(int p,long t0){if(LEVEL==0)return 0;long x=System.nanoTime();t[p]+=x-t0;n[p]++;return x;}
	static long lap2(int p,long t0){if(LEVEL<2)return 0;long x=System.nanoTime();t[p]+=x-t0;n[p]++;return x;}

	static long gcCalls,gcNanos,wallHits,candidates,collisions,mxGrowths,selfPairs,searches,neighbours,gridCells,tests,drops,dropScan;
	static long touchedAll,touchedCand,steps,cellVisits; static double maxLnG,maxW,sumLnG2; static long nLnG,lnGover1;
	private static final int[] mark=new int[COUNT?1_000_000:0],markC=new int[COUNT?1_000_000:0]; private static int stamp=1;
	/** particle whose reference conversion is needed this step (candidate or neighbour) */
	static void touch(int i){if(mark[i]!=stamp){mark[i]=stamp;touchedAll++;}}
	/** particle in a candidate pair */
	static void touchCand(int i){touch(i);if(markC[i]!=stamp){markC[i]=stamp;touchedCand++;}}
	static void noteWeight(double w){if(w>maxW)maxW=w;}
	/** size of ln(f_cell/f_ref) over the particles of a cell: sets what an exponential has to cover */
	static void countRef(Cell c,Gas g){
		cellVisits++;
		final State a=Gas.refState,b=Gas.cellState;
		for(int i=0;i<c.pkPtrs.length;i++){int p=c.pkPtrs.get(i);
			double l=Math.log(myUtils.nfmb(g.Cx[p],g.Cy[p],g.Cz[p],b.ux,b.uy,b.uz,b.n0,g.params.mass,b.T0)/myUtils.nfmb(g.Cx[p],g.Cy[p],g.Cz[p],a.ux,a.uy,a.uz,a.n0,g.params.mass,a.T0));
			nLnG++;sumLnG2+=l*l;if(Math.abs(l)>1)lnGover1++;if(Math.abs(l)>maxLnG)maxLnG=Math.abs(l);if(g.w[p]>maxW)maxW=g.w[p];}
	}
	static void endStep(Gas g){steps++;stamp++;}

	public static void reset(){Arrays.fill(t,0);Arrays.fill(n,0);
		gcCalls=gcNanos=wallHits=candidates=collisions=mxGrowths=selfPairs=searches=neighbours=gridCells=tests=drops=dropScan=touchedAll=touchedCand=steps=cellVisits=nLnG=lnGover1=0;maxLnG=maxW=sumLnG2=0;}
	/** mean of the difference of two back-to-back nanoTime calls = bias of one lap */
	static double lapCost(){long s=0;int m=2_000_000;for(int i=0;i<m;i++){long a=System.nanoTime();s+=System.nanoTime()-a;}return s/(double)m;}
	public static void dump(){
		System.out.printf("PROF gc_calls %d gc_ms %.3f%n",gcCalls,gcNanos/1e6);
		if(LEVEL>0){lapCost();System.out.printf("PROF lap_cost_ns %.2f%n",lapCost());
			for(int i=0;i<N;i++)System.out.printf("PHASE %s ns %d laps %d%n",NAME[i],t[i],n[i]);}
		if(COUNT){
			long[] v={wallHits,candidates,collisions,mxGrowths,selfPairs,searches,neighbours,gridCells,tests,drops,dropScan,touchedAll,touchedCand,steps,cellVisits,nLnG,lnGover1};
			String[] s={"wallHits","candidates","collisions","mxGrowths","selfPairs","searches","neighbours","gridCells","tests","drops","dropScan","touchedAll","touchedCand","steps","cellVisits","nLnG","lnGover1"};
			for(int i=0;i<v.length;i++)System.out.printf("COUNT %s %d%n",s[i],v[i]);
			System.out.printf("COUNTF maxLnG %.4f rmsLnG %.4f maxW %.4f%n",maxLnG,Math.sqrt(sumLnG2/nLnG),maxW);}
	}
}
