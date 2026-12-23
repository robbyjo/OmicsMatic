/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.embedding.SimilarityNetworkFusion;
import org.jlinalg.embedding.SnfConcordance;
import static org.jlinalg.cli.FollowupSupport.*;

final class SnfCli {
    private SnfCli() {}
    static final String HELP = """

        cell-embed --method snf --views views.tsv --out NEW [--k 20 --sigma 0.3 --iterations 16]
        cell-embed --method snf-view --views one.tsv --out NEW [--k 20 --sigma 0.3]
          Java SNFtool profile. Header view, metric, matrix (tabs). Use ordered, matched obs_id rows.
          Use sqeuclidean, variance40, jaccard or precomputed. The single-view mode prepares one layer.
          Review WARNINGS.md before using distances.tsv with Java UMAP --metric precomputed.
          Check the diagonal convention, retained features and input hashes. See docs/literature/snf.md.
        """;
    private record Layer(String name, String metric, Pin pin) {}

    static boolean requested(String[] args) {
        var a=Arrays.asList(args);
        return Collections.indexOfSubList(a,List.of("--method","snf"))>=0
                || Collections.indexOfSubList(a,List.of("--method","snf-view"))>=0;
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            String[] local=Arrays.stream(args).filter(s -> !s.equals("--no-log") && !s.equals("--no-config"))
                    .toArray(String[]::new);
            var o=options(local,Set.of("method","engine","views","out","k","sigma","iterations"));
            if (!requested(local) || !"java".equals(o.getOrDefault("engine","java")))
                throw new IllegalArgumentException("Select snf or snf-view with the Java engine");
            return VariantScoreAnalysis.execute("cell-embed",o.get("method"),o,out,err,
                    (dir,meta,warnings)->fit(o,dir,meta,warnings));
        } catch (IllegalArgumentException bad) {
            err.println("FAIL2. "+bad.getMessage()+". Check cell-embed --help");
            return 2;
        }
    }

    private static List<Layer> layers(Path manifest, boolean single) throws IOException {
        var result=new ArrayList<Layer>();
        var names=new HashSet<String>(Set.of("fused","obs_id","view"));
        try (var reader=textReader(manifest)) {
            if (!"view\tmetric\tmatrix".equals(reader.readLine()))
                throw new IOException("Expected tab-separated header view, metric, matrix");
            for (String line; (line=reader.readLine())!=null;) {
                String[] f=line.split("\t",-1);
                if (f.length!=3 || !f[0].matches("[A-Za-z0-9_][A-Za-z0-9_.-]{0,79}")
                        || !names.add(f[0]) || f[2].isBlank())
                    throw new IOException("Supply unique view names (fused, obs_id and view are reserved) and matrix paths at line "+(2+result.size()));
                if (result.size()>=32) throw new IOException("Use at most 32 views");
                Pin pin=Pin.read(manifest.resolveSibling(f[2]).normalize());
                for (var layer:result)
                    if (Files.isSameFile(pin.path(),layer.pin.path()))
                        throw new IOException("Repeated input matrix at view "+f[0]);
                result.add(new Layer(f[0],f[1],pin));
            }
        }
        if (single ? result.size()!=1 : result.size()<2)
            throw new IOException("Use snf-view with one layer or snf with at least two");
        return result;
    }

    private static void fit(Map<String,String> o,Path dir,Map<String,Object> meta,List<String> warnings) throws IOException {
        boolean single="snf-view".equals(o.get("method"));
        if (single && o.containsKey("iterations")) throw new IOException("Iterations apply only to fusion");
        int k=integer(o,"k",20,2,1000);
        int passes=integer(o,"iterations",16,1,1000);
        double sigma=number(o,"sigma",0.3);
        Pin manifest=AnalysisFileSupport.input(o,"views");
        var inputs=layers(manifest.path(),single);
        var matrices=new ArrayList<double[][]>();
        var names=new ArrayList<String>();
        var hashes=new TreeMap<String,String>();
        List<String> ids=null;
        try (var audit=Files.newBufferedWriter(dir.resolve("views.tsv"))) {
            audit.write("view\tmetric\tcolumns\tretained\tmatrix_sha256\tprefix\n");
            for (var input:inputs) {
                boolean precomputed=input.metric.equals("precomputed");
                var x=UmapTables.matrix(input.pin.path(),precomputed);
                if (ids==null) ids=x.ids();
                if (!ids.equals(x.ids())) throw new IOException("Match observation IDs and order across all views");
                int n=ids.size(), m=x.data()[0].length;
                if (n>1000 || k>=n || (long)inputs.size()*n*n>8_000_000L
                        || (!single && 2L*inputs.size()*n*n*k*passes>2_000_000_000L)
                        || (!precomputed && (long)n*(n-1)/2>250_000_000L/m))
                    throw new IOException("Check k < samples and the matrix and diffusion bounds in docs/literature/snf.md");
                var view=SimilarityNetworkFusion.prepare(x.data(),input.metric,k,sigma);
                String prefix=String.format(Locale.ROOT,"view-%02d",names.size()+1);
                names.add(input.name);
                hashes.put(input.name,input.pin.sha256());
                matrices.add(view.affinity());
                write(dir.resolve(prefix+"-affinity.tsv"),"obs_id",ids,view.affinity());
                write(dir.resolve(single ? "distances.tsv" : prefix+"-distances.tsv"),"obs_id",ids,view.distances());
                audit.write(input.name+"\t"+input.metric+"\t"+m+"\t"+(precomputed ? "-" : view.columns().length)
                        +"\t"+input.pin.sha256()+"\t"+prefix+"\n");
                if (input.metric.equals("variance40")) {
                    try (var columns=Files.newBufferedWriter(dir.resolve(prefix+"-features.tsv"));
                         var in=textReader(input.pin.path())) {
                        String[] header=in.readLine().split("\t",-1);
                        columns.write("feature_index\tfeature\n");
                        for (int j:view.columns()) columns.write((j+1)+"\t"+header[j+1]+"\n");
                    }
                    warnings.add("Review "+prefix+"-features.tsv. Retained the ceiling of 40% by sample variance. Ties follow column order. Supply complete scores after missingness review.");
                }
            }
        }
        if (!single) {
            double[][] fused=SimilarityNetworkFusion.fuse(matrices,k,passes);
            names.add("fused");
            matrices.add(fused);
            write(dir.resolve("fusion.tsv"),"obs_id",ids,fused);
            int n=ids.size();
            var distances=new double[n][n];
            boolean valid=true;
            for (int i=0; i<n; i++) for (int j=0; j<n; j++) {
                distances[i][j]=0.5-fused[i][j];
                if (i!=j && distances[i][j]<0) valid=false;
            }
            write(dir.resolve("half-minus-similarity.tsv"),"obs_id",ids,distances);
            if (valid) {
                for (int i=0; i<n; i++) distances[i][i]=0;
                write(dir.resolve("distances.tsv"),"obs_id",ids,distances);
                warnings.add("Review half-minus-similarity.tsv. The literal 0.5 minus similarity has negative self-distances. "
                        +"Only distances.tsv sets the diagonal to zero for precomputed UMAP. The original diagonal handling was unspecified.");
            } else warnings.add("NO_RESULT for UMAP. Negative off-diagonal distances. Inspect the fused similarity and input layers. No distances.tsv was written.");
            meta.put("umap_distances_available",valid);
            meta.put("iterations",passes);
        }
        concordance(dir,names,matrices,ids,warnings);
        verify(manifest);
        for (Layer input:inputs) verify(input.pin);
        meta.put("engine","java");
        meta.put("profile","maxconway/SNFtool 3642405689babb0ecedb80f6dd213273f70e8b73");
        meta.put("views_sha256",manifest.sha256());
        meta.put("matrices_sha256",hashes);
        meta.put("k",k);
        meta.put("sigma",sigma);
        meta.put("observations",ids.size());
        meta.put("clusters",2);
        warnings.add("Confirm matching samples, feature selection and distance metrics. Groups are exploratory. Numeric labels have no biological meaning.");
    }

    private static void concordance(Path dir,List<String> names,List<double[][]> matrices,List<String> ids,
                                    List<String> warnings) throws IOException {
        var parts=new ArrayList<SnfConcordance.Partition>();
        try (var table=Files.newBufferedWriter(dir.resolve("partitions.tsv"))) {
            table.write("obs_id\t"+String.join("\t",names)+"\n");
            for (int i=0; i<matrices.size(); i++) {
                var p=SnfConcordance.cluster(matrices.get(i));
                if (p.ambiguous()) warnings.add("Unresolved two-group eigenvalue gap for "+names.get(i)
                        +". Treat the partition and associated concordance as unstable.");
                if (p.labels().length==0) warnings.add("NO_RESULT for "+names.get(i)+". A spectral row could not be normalized.");
                parts.add(p);
            }
            for (int i=0; i<ids.size(); i++) {
                table.write(ids.get(i));
                for (var part:parts) table.write(part.labels().length==0 ? "\tNA" : "\t"+part.labels()[i]);
                table.write("\n");
            }
        }
        if (parts.size()==1) return;
        var scores=new double[names.size()][names.size()];
        for (int i=0; i<scores.length; i++) for (int j=0; j<=i; j++) {
            int[] x=parts.get(i).labels(), y=parts.get(j).labels();
            scores[i][j]=scores[j][i]=x.length==0 || y.length==0 ? Double.NaN : SnfConcordance.nmi(x,y);
        }
        write(dir.resolve("concordance.tsv"),"view",names,scores);
        for (double[] row:scores) for (int j=0; j<row.length; j++) row[j]=1-row[j];
        write(dir.resolve("view-distances.tsv"),"view",names,scores);
    }

    private static void verify(Pin pin) throws IOException {
        pin.check();
        if (!hash(pin.path()).equals(pin.sha256())) throw new IOException("Input changed during fusion");
        pin.check();
    }

    private static void write(Path path,String first,List<String> labels,double[][] values) throws IOException {
        try (var table=Files.newBufferedWriter(path)) {
            table.write(first+"\t"+String.join("\t",labels)+"\n");
            for (int i=0; i<labels.size(); i++) {
                table.write(labels.get(i));
                for (double d:values[i]) table.write(Double.isNaN(d) ? "\tNA" : "\t"+d);
                table.write("\n");
            }
        }
    }
}
