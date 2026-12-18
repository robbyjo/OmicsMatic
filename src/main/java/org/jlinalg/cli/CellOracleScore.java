/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.math3.linear.*;
import org.jlinalg.cli.CellOracleGrid.Cell;
import org.jlinalg.cli.CellOracleGrid.Point;

/** R021 notebooks F and G. Cell shifts are inputs, not inferred from a count matrix. */
final class CellOracleScore {
    private CellOracleScore() {}
    private static final int N=40, K=50;
    private static final double SMOOTH=0.8, MIN_MASS=0.005;
    private static final String HEADER="condition\tcell\tcluster\tx\ty\tpseudotime\tdx\tdy\trx\try";
    private record Site(String id,String cluster,double x,double y,double time) {}
    private record Reference(double[] time,double[] x,double[] y) {}

    static double[] features(double x,double y) {
        return new double[]{x,y,x*x,x*y,y*y,x*x*x,x*x*y,x*y*y,y*y*y};
    }

    private static double finite(double x) {
        if (!Double.isFinite(x)) throw new IllegalArgumentException("Nonfinite input or calculation. Check units and missing values");
        return x;
    }

    // sklearn PolynomialFeatures(3, include_bias=false), centered Ridge(alpha=1).
    private static Reference fit(List<Site> sites,Point[] grid) {
        int size=sites.size();
        double[] means=new double[9];
        double timeMean=0;
        for (Site s:sites) {
            double[] row=features(s.x,s.y);
            for (int i=0;i<9;i++) means[i]+=row[i];
            timeMean+=s.time;
        }
        for (int i=0;i<9;i++) means[i]/=size;
        timeMean/=size;
        double[][] gram=new double[9][9];
        double[] rhs=new double[9];
        for (Site s:sites) {
            double[] row=features(s.x,s.y);
            for (int i=0;i<9;i++) {
                row[i]-=means[i];
                rhs[i]+=row[i]*(s.time-timeMean);
                for (int j=0;j<=i;j++) gram[i][j]=finite(gram[i][j]+row[i]*row[j]);
            }
        }
        for (int i=0;i<9;i++) {
            gram[i][i]+=1;
            for (int j=0;j<i;j++) gram[j][i]=gram[i][j];
        }
        var decomp=new CholeskyDecomposition(new Array2DRowRealMatrix(gram,false));
        double[] beta=decomp.getSolver().solve(new ArrayRealVector(rhs,false)).toArray();
        double[] t=new double[grid.length];
        for (int i=0;i<t.length;i++) {
            double[] row=features(grid[i].x(),grid[i].y());
            double prediction=timeMean;
            for (int j=0;j<9;j++) prediction+=beta[j]*(row[j]-means[j]);
            t[i]=finite(prediction);
        }
        double[] gx=new double[t.length], gy=new double[t.length];
        double normSum=0;
        for (int i=0;i<t.length;i++) {
            int x=i%N,y=i/N;
            double dx=(t[x==N-1?i:i+1]-t[x==0?i:i-1])/(x==0||x==N-1?1:2);
            double dy=(t[y==N-1?i:i+N]-t[y==0?i:i-N])/(y==0||y==N-1?1:2);
            double div=Math.sqrt(Math.sqrt(dx*dx+dy*dy));
            if (div==0) div=1;
            gx[i]=finite(dx/div);
            gy[i]=finite(dy/div);
            normSum+=Math.sqrt(gx[i]*gx[i]+gy[i]*gy[i]);
        }
        if (finite(normSum)==0) throw new IllegalArgumentException("Constant fitted pseudotime. The gradient cannot be normalized");
        double scale=t.length/normSum;
        for (int i=0;i<t.length;i++) {
            gx[i]=finite(gx[i]*scale);
            gy[i]=finite(gy[i]*scale);
        }
        return new Reference(t,gx,gy);
    }

    // Active _get_bins (not the commented-out predecessor) and numpy.digitize.
    static double[] cuts(double min,double max) {
        double width=(max-min)/10.0;
        if (!(width>0)) throw new IllegalArgumentException("Insufficient pseudotime range for ten bins");
        int length=(int)Math.ceil(finite((max+width-min)/width));
        if (length<3 || length>13) throw new IllegalArgumentException("Unstable pseudotime range");
        double increment=(min+width)-min;
        if (increment<=0) throw new IllegalArgumentException("Pseudotime resolution is too small");
        double[] edges=new double[length-2];
        for (int j=0;j<edges.length;j++) edges[j]=min+(j+1)*increment;
        return edges;
    }

    private static final class Scorer {
        final List<Site> reference=new ArrayList<>();
        final Map<String,List<Integer>> clusters=new LinkedHashMap<>();
        final Set<String> processed=new LinkedHashSet<>();
        final List<String> warnings;
        final Writer matrix,stats,details;
        Reference gradient;
        double xmin=Double.POSITIVE_INFINITY,xmax=Double.NEGATIVE_INFINITY;
        double ymin=Double.POSITIVE_INFINITY,ymax=Double.NEGATIVE_INFINITY;
        long accepted,skipped,kept;
        Scorer(Writer matrix,Writer stats,Writer details,List<String> warnings) throws IOException {
            this.matrix=matrix;
            this.stats=stats;
            this.details=details;
            this.warnings=warnings;
            stats.write("condition\tcluster\tcells\tretained\tmean\trandom_mean\tstatus\n");
            if (details!=null)
                details.write("condition\tcluster\tgrid\tx\ty\tmass\tpseudotime\tgx\tgy\tdx\tdy\trx\try\tscore\trandom_score\tbin\n");
        }

        void init(List<Site> sites) throws IOException {
            reference.addAll(sites);
            matrix.write("condition");
            for (int i=0;i<sites.size();i++) {
                Site s=sites.get(i);
                xmin=Math.min(xmin,s.x); xmax=Math.max(xmax,s.x);
                ymin=Math.min(ymin,s.y); ymax=Math.max(ymax,s.y);
                clusters.computeIfAbsent(s.cluster,key->new ArrayList<>()).add(i);
            }
            for (String group:clusters.keySet()) matrix.write("\t"+group);
            matrix.write("\n");
        }

        void accept(String condition,List<Site> sites,List<Cell> shifts) throws IOException {
            if (!processed.add(condition)) throw new IllegalArgumentException("Group each condition in one contiguous block");
            if (processed.size()==1) init(sites);
            else if (!sites.equals(reference))
                throw new IllegalArgumentException("Every condition needs the same ordered cells, clusters, embedding and pseudotime. Run different trajectories separately");
            matrix.write(condition);
            for (var entry:clusters.entrySet()) {
                String group=entry.getKey();
                List<Cell> subset=entry.getValue().stream().map(shifts::get).toList();
                String prefix=condition+"\t"+group+"\t";
                stats.write(prefix+subset.size()+"\t");
                if (subset.size()<K) {
                    skip(prefix,0,"TOO_FEW_CELLS");
                    continue;
                }
                Point[] grid=CellOracleGrid.project(subset,N,K,SMOOTH,xmin,xmax,ymin,ymax);
                if (gradient==null) gradient=fit(reference,grid);
                double lo=Double.POSITIVE_INFINITY,hi=Double.NEGATIVE_INFINITY;
                int count=0;
                for (int i=0;i<grid.length;i++) {
                    if (grid[i].mass()<MIN_MASS) continue;
                    lo=Math.min(lo,gradient.time[i]); hi=Math.max(hi,gradient.time[i]);
                    count++;
                }
                if (count==0 || hi==lo) {
                    skip(prefix,count,count==0?"EMPTY_GRID":"CONSTANT_TIME");
                    continue;
                }
                double[] edges=cuts(lo,hi);
                double sum=0,random=0;
                for (int i=0;i<grid.length;i++) {
                    Point p=grid[i];
                    if (p.mass()<MIN_MASS) continue;
                    double gx=gradient.x[i],gy=gradient.y[i],t=gradient.time[i];
                    double score=finite(gx*p.dx()+gy*p.dy()), control=finite(gx*p.rx()+gy*p.ry());
                    sum+=score;
                    random+=control;
                    if (details!=null) {
                        int bin=0;
                        while (bin<edges.length && t>=edges[bin]) bin++;
                        details.write(prefix+i+"\t"+p.x()+"\t"+p.y()+"\t"+p.mass()+"\t"+t+"\t"+gx+"\t"+gy+"\t"
                                +p.dx()+"\t"+p.dy()+"\t"+p.rx()+"\t"+p.ry()+"\t"+score+"\t"+control+"\t"+bin+"\n");
                    }
                }
                matrix.write("\t"+finite(sum/count));
                stats.write(count+"\t"+(sum/count)+"\t"+finite(random/count)+"\tOK\n");
                accepted++; kept+=count;
            }
            matrix.write("\n");
        }
        void skip(String prefix,int count,String why) throws IOException {
            matrix.write("\tNA");
            stats.write(count+"\tNA\tNA\t"+why+"\n");
            if (++skipped<=5) warnings.add(why+" for "+prefix.trim().replace('\t','/')+". See cluster-stats.tsv.");
        }
    }

    static Map<String,Long> score(Path input,Path output,boolean details,List<String> warnings) throws IOException {
        try (var in=FollowupSupport.textReader(input);
             var scores=Files.newBufferedWriter(output.resolve("scores.tsv"));
             var stats=Files.newBufferedWriter(output.resolve("cluster-stats.tsv"));
             var grid=details?Files.newBufferedWriter(output.resolve("grid.tsv")):null) {
            if (!HEADER.equals(in.readLine())) throw new IllegalArgumentException("Expected tab-separated header "+HEADER);
            var calc=new Scorer(scores,stats,grid,warnings);
            var sites=new ArrayList<Site>();
            var cells=new ArrayList<Cell>();
            var ids=new HashSet<String>();
            String current=null;
            int n=1;
            for (String line;(line=in.readLine())!=null;) {
                n++;
                String[] f=line.split("\t",-1);
                if (f.length!=10 || !(f[0].endsWith("_KO")||f[0].endsWith("_OE")) || f[0].length()<=3 ||
                        f[1].isBlank() || f[2].isBlank() || f[2].equals("condition"))
                    throw new IllegalArgumentException("Check labels and ten fields at cell row "+n);
                for (int j=0;j<3;j++) if (!f[j].equals(f[j].strip()) || f[j].chars().anyMatch(Character::isISOControl))
                    throw new IllegalArgumentException("Check whitespace in identifiers at cell row "+n);
                if (!f[0].equals(current)) {
                    if (current!=null) calc.accept(current,sites,cells);
                    current=f[0];
                    ids.clear(); sites.clear(); cells.clear();
                }
                if (!ids.add(f[1])) throw new IllegalArgumentException("Duplicate cell in a condition at row "+n);
                double[] v=new double[7];
                for (int j=0;j<7;j++) v[j]=FollowupSupport.finite(f[j+3],"cell row "+n);
                sites.add(new Site(f[1],f[2],v[0],v[1],v[2]));
                cells.add(new Cell(v[0],v[1],v[3],v[4],v[5],v[6]));
            }
            if (current==null) throw new IllegalArgumentException("Cell table has no data");
            calc.accept(current,sites,cells);
            if (calc.skipped>0) warnings.add(calc.skipped+" cluster scores unavailable. Check the 50-cell minimum and pseudotime coverage. NA is not zero.");
            return Map.of("conditions",(long)calc.processed.size(),"cells_per_condition",(long)calc.reference.size(),
                    "clusters",(long)calc.clusters.size(),"scored",calc.accepted,"skipped",calc.skipped,"retained_grid_rows",calc.kept);
        }
    }
}
