/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import org.apache.commons.math3.linear.*;
import org.jlinalg.singlecell.ScarchesTransfer;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P083 ArchMap v1.0.0, statistics on prepared human cell latent summaries. */
final class ArchMapCli {
    private ArchMapCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    archmap transfer --reference reference.tsv --query query.tsv --out NEW
                      Reference starts with cell, label, train (1 for the classifier subset, else 0).
                      Both modes require query cell then ordered latent axes matching the reference or means.
                      Reports the 5-neighbor classifier and the distinct 15-neighbor score and label.
                    archmap mahalanobis --centroids means.tsv --posterior probabilities.tsv --query query.tsv --out NEW
                      Centroids start with component. Posterior needs cell then each component in centroid order.
                      Scores depend on the query cohort. Read WARNINGS.md and docs/literature/archmap.md.
                      SKIP3 for unavailable input. FAIL2 for invalid data.""");
            return 0;
        }
        try {
            boolean transfer=args[0].equals("transfer");
            if (!transfer && !args[0].equals("mahalanobis")) throw new IOException("Choose transfer or mahalanobis");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),transfer
                    ? Set.of("reference","query","out") : Set.of("centroids","posterior","query","out"));
            return VariantScoreAnalysis.execute("archmap",args[0],opt,out,err,(dir,m,w)->{
                var q=load(opt,"query",m);
                m.put("archmap_release","v1.0.0");
                m.put("query_cells",q.ids.size());
                m.put("axes",q.axes);
                if (transfer) transfer(q,load(opt,"reference",m),dir,m,w);
                else mahalanobis(q,load(opt,"centroids",m),load(opt,"posterior",m),dir,m,w);
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". Check archmap --help.");
            return 2;
        }
    }

    private record Matrix(List<String> ids,List<String> axes,double[][] values,String[] labels,BitSet train) {}

    private static Matrix load(Map<String,String> opt,String name,Map<String,Object> m) throws IOException {
        Path file=Path.of(FollowupSupport.required(opt,name));
        if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Supply --"+name+" at "+file);
        var hash=FollowupSupport.hash(file);
        var prefix=switch (name) {
            case "reference" -> List.of("cell","label","train");
            case "centroids" -> List.of("component");
            default -> List.of("cell");
        };
        var ids=new LinkedHashSet<String>();
        var rows=new ArrayList<double[]>();
        var labels=new ArrayList<String>();
        var train=new BitSet();
        List<String> axes;
        try (var reader=Files.newBufferedReader(file)) {
            String line=reader.readLine();
            if (line==null) throw new IOException("Empty "+name);
            var header=List.of(line.split("\t",-1));
            int base=prefix.size();
            if (header.size()<=base || !header.subList(0,base).equals(prefix) || new HashSet<>(header).size()!=header.size())
                throw new IOException(name+" needs "+prefix+" then distinct numeric columns");
            for (var h:header) validate(h);
            axes=header.subList(base,header.size());
            while ((line=reader.readLine())!=null) {
                var fields=line.split("\t",-1);
                if (fields.length!=header.size()) throw new IOException("Wrong column count in "+name);
                validate(fields[0]);
                if (!ids.add(fields[0])) throw new IOException("Duplicate ID in "+name);
                if (base==3) {
                    validate(fields[1]);
                    labels.add(fields[1]);
                    if (fields[2].equals("1")) train.set(rows.size());
                    else if (!fields[2].equals("0")) throw new IOException("train must be 0 or 1");
                }
                var x=new double[axes.size()];
                for (int j=0;j<x.length;j++) {
                    x[j]=Double.parseDouble(fields[j+base]);
                    if (!Double.isFinite(x[j])) throw new IOException("Nonfinite number in "+name);
                }
                rows.add(x);
            }
        }
        if (rows.isEmpty()) throw new IOException("No rows in "+name);
        if (!hash.equals(FollowupSupport.hash(file))) throw new IOException(name+" changed during read");
        m.put(name+"_sha256",hash);
        return new Matrix(List.copyOf(ids),axes,rows.toArray(double[][]::new),labels.toArray(String[]::new),train);
    }

    private static void validate(String id) throws IOException {
        if (id.isBlank() || !id.strip().equals(id) || id.indexOf('"')>=0 || id.indexOf('\uFFFD')>=0)
            throw new IOException("Use unquoted IDs without surrounding spaces");
    }

    private static void transfer(Matrix q,Matrix r,Path dir,Map<String,Object> m,List<String> w) throws IOException {
        if (!q.axes.equals(r.axes)) throw new IOException("Match query axes to the reference in order");
        if (r.ids.size()<15 || r.train.cardinality()<5)
            throw new IOException("Supply at least 15 atlas cells with at least 5 training rows");
        int[] training=r.train.stream().toArray();
        var classifier=new ScarchesTransfer(Arrays.stream(training).mapToObj(i->r.values[i]).toArray(double[][]::new));
        var atlas=new ScarchesTransfer(r.values);
        int masked=0,different=0,ties=0,flat=0;
        try (var table=output(dir,"predictions.tsv","cell","knn5","knn5_votes","weighted15",
                "weighted_probability","uncertainty_euclidean","masked","knn5_filtered","weighted15_filtered","boundary_tie")) {
            for (int i=0;i<q.ids.size();i++) {
                // The released classifier works on the training split. Its uncertainty uses the entire atlas.
                var subset=classifier.neighbors(q.values[i],5);
                var counts=new TreeMap<String,Integer>((a,b) -> Arrays.compare(a.codePoints().toArray(),b.codePoints().toArray()));
                for (var n:subset.neighbors()) counts.merge(r.labels[training[n.index()]],1,Integer::sum);
                String label=null;
                int votes=0;
                for (var entry:counts.entrySet()) if (entry.getValue()>votes) {
                    votes=entry.getValue();
                    label=entry.getKey();
                }
                var all=atlas.neighbors(q.values[i],15);
                boolean tie=all.boundaryTie() || subset.boundaryTie();
                if (tie) ties++;
                if (all.zeroSpread()) flat++;
                if (all.undefinedWeights()) throw new IOException("Undefined 15-neighbor weights. Check latent scale");
                var pred=ScarchesTransfer.predict(all,r.labels,null);
                if (!pred.label().equals(label)) different++;
                double score=(float)pred.uncertainty();
                boolean mask=score>0.5;
                if (mask) masked++;
                table.printRecord(q.ids.get(i),label,votes,pred.label(),pred.probability(),score,mask,
                        mask?"Unknown":label,mask?"Unknown":pred.label(),tie);
            }
        }
        m.put("atlas_cells",r.ids.size());
        m.put("classifier_training_cells",training.length);
        m.put("masked_cells",masked);
        m.put("percent_unknown",100.0*masked/q.ids.size());
        m.put("different_labels",different);
        if (different>0) w.add("The two votes differ for "+different+" cells. Use knn5_filtered for the released KNN classifier and weighted15_filtered for weighted transfer.");
        if (ties>0) w.add("Equal distances across the cutoff for "+ties+" cells. Inspect boundary_tie. Reference order breaks ties and may differ from sklearn.");
        if (flat>0) w.add("All 15 distances equal for "+flat+" cells. The kernel gives equal weights.");
    }

    // Whiten differences with the sample covariance of the centroids, shared by all cells.
    // A truncated eigensystem handles exact rank deficiency without inverting a singular matrix.
    private static RealMatrix whitening(double[][] means,List<String> warnings) throws IOException {
        var cov=new org.apache.commons.math3.stat.correlation.Covariance(means).getCovarianceMatrix();
        for (double[] row:cov.getData()) for (double value:row)
            if (!Double.isFinite(value)) throw new IOException("Covariance overflow. Check centroid scale");
        var eigen=new EigenDecomposition(cov);
        var vectors=eigen.getVT();
        int rank=0;
        double cutoff=eigen.getRealEigenvalue(0)*1e-15;
        for (int i=0;i<means[0].length;i++) {
            double lambda=eigen.getRealEigenvalue(i);
            if (!Double.isFinite(lambda) || lambda < -cutoff)
                throw new IOException("Invalid covariance spectrum. Check centroid conditioning");
            if (lambda>cutoff) rank++;
            vectors.setRowVector(i,vectors.getRowVector(i).mapMultiply(lambda>cutoff?1/Math.sqrt(lambda):0));
        }
        if (rank<means[0].length) warnings.add("Centroid covariance has effective rank "+rank+
                ". Using a pseudoinverse. Inspect redundant axes and compare with the fitted model.");
        return vectors;
    }

    private static void mahalanobis(Matrix q,Matrix c,Matrix p,Path dir,Map<String,Object> m,List<String> w) throws IOException {
        if (!q.axes.equals(c.axes) || q.axes.size()<2 || c.ids.size()<2)
            throw new IOException("Supply at least two components and two axes matching query order");
        if (!c.ids.equals(p.axes)) throw new IOException("Posterior columns must match centroid IDs in order");
        var index=new HashMap<String,Integer>();
        for (int i=0;i<p.ids.size();i++) index.put(p.ids.get(i),i);
        if (q.ids.size()!=p.ids.size() || !index.keySet().containsAll(q.ids))
            throw new IOException("Supply posterior rows for exactly the query cells");
        var transform=whitening(c.values,w);
        var raw=new double[q.ids.size()];
        double min=Double.POSITIVE_INFINITY,max=Double.NEGATIVE_INFINITY;
        var delta=new double[q.axes.size()];
        for (int i=0;i<raw.length;i++) {
            var prob=p.values[index.get(q.ids.get(i))];
            double sum=0;
            for (int j=0;j<prob.length;j++) {
                if (prob[j]<0 || prob[j]>1) throw new IOException("Use posterior probabilities in [0,1]");
                sum+=prob[j];
                for (int k=0;k<delta.length;k++) delta[k]=q.values[i][k]-c.values[j][k];
                double squared=0;
                for (double x:transform.operate(delta)) squared+=x*x;
                raw[i]+=prob[j]*Math.sqrt(squared);
            }
            if (Math.abs(1-sum)>1e-6) throw new IOException("Each posterior row must sum to one within 1e-6");
            raw[i]/=prob.length; // ArchMap uses mean(p * distance), including the component count divisor.
            if (!Double.isFinite(raw[i])) throw new IOException("Nonfinite distance. Check coordinate scale");
            min=Math.min(min,raw[i]);
            max=Math.max(max,raw[i]);
        }
        if (min==max) w.add("Constant distances give zero scaled scores. Check the raw scores and use a varied cohort.");
        m.put("components",c.ids.size());
        m.put("raw_min",min);
        m.put("raw_max",max);
        try (var table=output(dir,"mahalanobis.tsv","cell","raw_mean","uncertainty_mahalanobis")) {
            for (int i=0;i<raw.length;i++)
                table.printRecord(q.ids.get(i),raw[i],(double)(float)((raw[i]-min)/(max-min+1e-8)));
        }
    }
}
