/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import io.jhdf.api.Group;
import io.jhdf.api.Dataset;
import io.jhdf.object.datatype.EnumDataType;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

final class CellrankVelocity {
    private CellrankVelocity() {}
    static void run(CellrankData d, Map<String,String> opts, Path out, Map<String,Object> meta,List<String> warnings) throws IOException {
        String attr=opts.getOrDefault("attr","layers"), xkey=opts.getOrDefault("xkey","Ms"), vkey=opts.getOrDefault("vkey","velocity");
        if (!Set.of("layers","obsm").contains(attr)) throw new IOException("Select layers or obsm for --attr");
        String similarity=opts.getOrDefault("similarity","correlation");
        if (!Set.of("correlation","cosine","dot_product").contains(similarity)) throw new IOException("Unknown velocity similarity");
        var xm=d.matrix(xkey.equals("X") ? "X" : attr+"/"+CellrankCli.key(xkey));
        var vm=d.matrix(vkey.equals("X") ? "X" : attr+"/"+CellrankCli.key(vkey));
        vm.shape(d.cells.length,xm.cols); xm.shape(d.cells.length,xm.cols);
        if (attr.equals("layers")) xm.shape(d.cells.length,d.genes.length);
        int[] map=new int[xm.cols];int selected=0;
        String maskKey=vkey+"_genes";
        var maskNode=attr.equals("layers") ? d.node("var/"+maskKey) : null;
        Object[] mask=maskNode==null ? null : GsMapObs.column((Group)d.node("var"),maskKey);
        if (mask!=null && mask.length!=map.length) throw new IOException("Velocity-gene mask does not align with expression columns");
        // h5py stores NumPy booleans as the integer enum {0: FALSE, 1: TRUE}.
        // jHDF returns the enum labels as strings; ordinary string columns contain gene names.
        boolean boolEnum=maskNode instanceof Dataset ds && ds.getDataType() instanceof EnumDataType type
                && type.getEnumMapping().equals(Map.of(0,"FALSE",1,"TRUE"));
        boolean[] use=selectedFeatures(d.genes,mask,boolEnum);
        for (int j=0;j<map.length;j++) map[j]=(use==null || use[j]) ? selected++ : -1;
        double[][] v=new double[d.cells.length][selected], x=new double[d.cells.length][selected];
        boolean[] missing=new boolean[selected];
        vm.visit(false,(i,j,value)->{
            int g=map[j];
            if (g>=0) {
                if (Double.isInfinite(value)) throw new IOException("Infinite velocity coordinate");
                v[i][g]=value;
                if (Double.isNaN(value)) missing[g]=true;
            }
        });
        xm.visit(false,(i,j,value)->{
            int g=map[j];
            if (g>=0 && !missing[g]) {
                if (!Double.isFinite(value)) throw new IOException("Nonfinite coordinate in retained velocity features");
                x[i][g]=value;
            }
        });
        int[] dims=java.util.stream.IntStream.range(0,selected).filter(j->!missing[j]).toArray();
        if (dims.length!=selected) warnings.add("Omitted "+(selected-dims.length)+" features with NaN velocity, as in CellRank.");
        String graphKey=CellrankCli.key(opts.getOrDefault("graph","connectivities"));
        var graph=d.matrix("obsp/"+graphKey);
        graph.shape(d.cells.length,d.cells.length);
        int[][] neighbors=neighbors(graph);
        Double scale=opts.containsKey("softmax-scale")
                ? FollowupSupport.finite(opts.get("softmax-scale"),"softmax-scale") : null;
        var fitted=fit(x,v,dims,neighbors,similarity,scale);
        long nnz=0;
        for (double[] row:fitted.probabilities) for (double p:row) if (p>0) nnz++;
        try (var cells=VariantScoreAnalysis.output(out,"cells.tsv","cell_id");
             var matrix=Files.newBufferedWriter(out.resolve("transition.mtx"),StandardCharsets.UTF_8)) {
            for (String cell:d.cells) cells.printRecord(cell);
            matrix.write("%%MatrixMarket matrix coordinate real general\n");
            matrix.write(d.cells.length+" "+d.cells.length+" "+nnz+"\n");
            for (int i=0;i<neighbors.length;i++) for (int j=0;j<neighbors[i].length;j++) {
                double p=fitted.probabilities[i][j];
                if (p>0) matrix.write((i+1)+" "+(neighbors[i][j]+1)+" "+p+"\n");
            }
        }
        meta.put("model","deterministic"); meta.put("attr",attr); meta.put("xkey",xkey); meta.put("vkey",vkey);
        meta.put("features",dims.length); meta.put("graph",graphKey); meta.put("similarity",similarity);
        meta.put("softmax_scale",Double.isFinite(fitted.scale) ? fitted.scale : null);
        meta.put("zero_velocity_rows",fitted.uniformRows); meta.put("transition_nnz",nnz);
        if (fitted.uniformRows>0) warnings.add(fitted.uniformRows+" cells have zero velocity. Each has uniform probability over its stored neighbors.");
    }

    static boolean[] selectedFeatures(String[] genes,Object[] mask,boolean boolEnum) throws IOException {
        if (mask==null) return null;
        boolean[] selected=new boolean[genes.length];
        if (boolEnum || Arrays.stream(mask).allMatch(Boolean.class::isInstance)) {
            for (int j=0;j<selected.length;j++) {
                if (boolEnum && !Set.of("TRUE","FALSE").contains(mask[j]))
                    throw new IOException("Invalid HDF5 Boolean velocity-gene flag");
                selected[j]=boolEnum ? "TRUE".equals(mask[j]) : Boolean.TRUE.equals(mask[j]);
            }
        } else {
            Set<Object> names=new HashSet<>(Arrays.asList(mask));
            for (int j=0;j<genes.length;j++) selected[j]=names.contains(genes[j]);
        }
        return selected;
    }

    private static int[][] neighbors(CellrankData.Matrix graph) throws IOException {
        int[] count=new int[graph.rows];
        graph.visit(true,(i,j,weight)->{
            if (!Double.isFinite(weight) || weight<0) throw new IOException("Expected finite nonnegative adjacency weight at row "+i);
            count[i]++;
        });
        int[][] ids=new int[graph.rows][];
        for (int i=0;i<ids.length;i++) {
            if (count[i]==0) throw new IOException("No outgoing neighbors at row "+i+". Supply a connected neighbor graph.");
            ids[i]=new int[count[i]];
        }
        Arrays.fill(count,0);
        graph.visit(true,(i,j,w)->ids[i][count[i]++]=j);
        for (int[] row:ids) Arrays.sort(row);
        return ids;
    }

    record Result(double[][] probabilities,double scale,int uniformRows) {}

    static Result fit(double[][] x,double[][] velocity,int[] dims,int[][] neighbors,
                      String similarity,Double requestedScale) throws IOException {
        boolean center=similarity.equals("correlation"), normalize=!similarity.equals("dot_product");
        double[][] scores=new double[neighbors.length][];
        boolean[] uniform=new boolean[scores.length];
        int uniformRows=0, nonzero=0;
        for (int i=0;i<scores.length;i++) {
            int[] row=neighbors[i];
            scores[i]=new double[row.length];
            boolean zero=true;
            double vmean=0;
            for (int g:dims) {
                if (velocity[i][g]!=0) zero=false;
                if (center) vmean+=velocity[i][g];
            }
            if (row.length==0) throw new IOException("Empty neighbor list at row "+i);
            if (zero) { uniform[i]=true; uniformRows++; continue; }
            if (center) vmean/=dims.length;
            int eligible=0;
            for (int j=0;j<row.length;j++) {
                double score=similarity(x[i],x[row[j]],velocity[i],dims,vmean,center,normalize);
                scores[i][j]=score;
                if (Double.isNaN(score)) continue;
                if (!Double.isFinite(score)) throw new IOException("Nonfinite similarity at row "+i);
                eligible++;
                if (score!=0) nonzero=Math.incrementExact(nonzero);
            }
            if (eligible==0) throw new IOException("All neighbors have undefined similarity at row "+i+". Inspect constant coordinates and the neighbor graph.");
        }
        double scale=Double.NaN;
        if (requestedScale!=null) scale=requestedScale;
        else if (nonzero>0) {
            double[] absolute=new double[nonzero];
            int k=0;
            for (double[] row:scores) for (double s:row) if (Double.isFinite(s) && s!=0) absolute[k++]=Math.abs(s);
            Arrays.sort(absolute);
            double median=(nonzero%2==1) ? absolute[nonzero/2] : absolute[nonzero/2-1]+(absolute[nonzero/2]-absolute[nonzero/2-1])*0.5;
            scale=1/median;
        }
        if (!Double.isFinite(scale) && uniformRows!=scores.length)
            throw new IOException("Automatic softmax scaling is undefined. Inspect the velocities or supply a finite --softmax-scale.");
        for (int i=0;i<scores.length;i++) {
            double[] row=scores[i];
            if (uniform[i]) { Arrays.fill(row,1.0/row.length); continue; }
            double max=Double.NEGATIVE_INFINITY;
            for (int j=0;j<row.length;j++) if (!Double.isNaN(row[j])) {
                row[j]*=scale; max=Math.max(max,row[j]);
            }
            if (!Double.isFinite(max)) throw new IOException("Scaled logits overflow at row "+i);
            double sum=0;
            for (int j=0;j<row.length;j++) {
                row[j]=Double.isNaN(row[j]) ? 0 : Math.exp(row[j]-max);
                sum+=row[j];
            }
            for (int j=0;j<row.length;j++) row[j]/=sum;
        }
        return new Result(scores,scale,uniformRows);
    }

    private static double similarity(double[] x,double[] neighbor,double[] velocity,int[] dims,
                                     double vmean,boolean center,boolean normalize) {
        double dmean=0;
        if (center) {
            for (int g:dims) dmean+=neighbor[g]-x[g];
            dmean/=dims.length;
        }
        double product=0,vnorm=0,dnorm=0;
        for (int g:dims) {
            double diff=(neighbor[g]-x[g])-dmean, v=velocity[g]-vmean;
            product+=v*diff;
            if (normalize) {vnorm+=v*v; dnorm+=diff*diff;}
        }
        if (!normalize) return product;
        double denominator=Math.sqrt(vnorm)*Math.sqrt(dnorm);
        return denominator==0 ? Double.NaN : product/denominator;
    }
}
