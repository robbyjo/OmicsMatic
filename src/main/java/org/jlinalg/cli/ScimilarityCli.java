/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** SCimilarity 0.3.0 CPU encoder and study integration metrics for R027. */
final class ScimilarityCli {
    private ScimilarityCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    scimilarity embed --counts cells.tsv --model encoder.bin --out NEW [--min-overlap 5000]
                      Give raw human count columns named by gene symbol, with cell as the first column.
                      Use docs/literature/scimilarity/verify.py to convert a trusted checkpoint once.
                    scimilarity benchmark --embedding embedding.tsv --labels labels.tsv --ontology edges.tsv
                      --distance cosine|euclidean --between printed|mean --out NEW
                      Labels need cell, study, type and cluster columns. Edges need child and parent.
                      Read per-cell denominators and WARNINGS.md. SKIP3 missing input. FAIL2 invalid data.
                      See docs/literature/scimilarity.md for metric assumptions and input requirements.""");
            return 0;
        }
        try {
            boolean embed=args[0].equals("embed");
            if (!embed && !args[0].equals("benchmark")) throw new IOException("Choose embed or benchmark");
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),embed
                    ? Set.of("counts","model","min-overlap","out")
                    : Set.of("embedding","labels","ontology","distance","between","out"));
            return VariantScoreAnalysis.execute("scimilarity",args[0],options,out,err,(dir,m,w)->{
                if (embed) embed(options,dir,m,w); else benchmark(options,dir,m,w);
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See scimilarity --help.");
            return 2;
        }
    }

    private static Path path(Map<String,String> opt,String field) throws IOException {
        var p=Path.of(FollowupSupport.required(opt,field));
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Supply --"+field+" at "+p);
        return p;
    }

    private static String id(String s) throws IOException {
        if (s.isBlank() || !s.equals(s.strip()) || s.indexOf('\t')>=0 || s.indexOf('\n')>=0 ||
                s.indexOf('\r')>=0 || s.indexOf('"')>=0 || s.indexOf('\uFFFD')>=0)
            throw new IOException("Use nonblank, unquoted identifiers without surrounding spaces");
        return s;
    }

    private static String[] columns(BufferedReader r) throws IOException {
        String line=r.readLine();
        if (line==null) throw new IOException("Missing matrix header");
        String[] fields=line.split("\t",-1);
        if (fields.length<2 || !fields[0].equals("cell")) throw new IOException("Expected cell then feature columns");
        Set<String> seen=new HashSet<>();
        for (String s:fields) if (!seen.add(id(s))) throw new IOException("Duplicate column "+s);
        return fields;
    }

    private static double number(String field) throws IOException {
        double d=Double.parseDouble(field);
        if (!Double.isFinite(d)) throw new IOException("Use finite values throughout the matrix");
        return d;
    }

    private static float[] vector(DataInputStream in,int length) throws IOException {
        float[] v=new float[length];
        for (int i=0;i<length;i++) {
            v[i]=in.readFloat();
            if (!Float.isFinite(v[i])) throw new IOException("Nonfinite encoder parameter");
        }
        return v;
    }

    private record Layer(float[] weights,float[] bias,float[] scale,float[] shift,float[] mean,float[] variance,float slope) {
        double[] forward(double[] x) throws IOException {
            var y=new double[bias.length];
            for (int j=0;j<y.length;j++) {
                double z=bias[j];
                int offset=j*x.length;
                for (int k=0;k<x.length;k++) z+=weights[offset+k]*x[k];
                if (scale!=null) {
                    z=(z-mean[j])*scale[j]/Math.sqrt(variance[j]+1e-5)+shift[j];
                    if (z<0) z*=slope;
                }
                if (!Double.isFinite(z)) throw new IOException("Nonfinite encoder output. Check exported parameters");
                y[j]=z;
            }
            return y;
        }
    }

    private record Model(Map<String,Integer> genes,List<Layer> layers) {
        static Model load(Path p) throws IOException {
            try (var in=new DataInputStream(new BufferedInputStream(Files.newInputStream(p)))) {
                if (in.readLong()!=0x5343494530333000L) throw new IOException("Run the SCimilarity 0.3.0 checkpoint converter first");
                int n=in.readInt(),depth=in.readInt();
                if (n<=0 || n>1000000 || depth<2 || depth>64) throw new IOException("Invalid encoder dimensions");
                Map<String,Integer> genes=new HashMap<>();
                for (int i=0;i<n;i++) {
                    int size=in.readUnsignedShort();
                    String name=id(new String(in.readNBytes(size),StandardCharsets.UTF_8));
                    if (genes.put(name,i)!=null) throw new IOException("Duplicate model gene "+name);
                }
                long total=0;
                List<Layer> layers=new ArrayList<>();
                for (int i=0;i<depth;i++) {
                    int rows=in.readInt();
                    long length=(long)n*rows;
                    if (rows<=0 || rows>1000000 || length>Integer.MAX_VALUE ||
                            (total+=length*4)>Math.min(Files.size(p),Runtime.getRuntime().maxMemory()/2))
                        throw new IOException("Invalid encoder size or insufficient Java heap. Verify model and -Xmx");
                    float[] weight=vector(in,(int)length),bias=vector(in,rows);
                    if (i+1==depth) layers.add(new Layer(weight,bias,null,null,null,null,0));
                    else {
                        var layer=new Layer(weight,bias,vector(in,rows),vector(in,rows),vector(in,rows),vector(in,rows),vector(in,1)[0]);
                        for (float v:layer.variance) if (v<0) throw new IOException("Negative running variance");
                        layers.add(layer);
                    }
                    n=rows;
                }
                if (in.read()!=-1) throw new IOException("Unexpected data after final layer");
                return new Model(genes,layers);
            } catch (EOFException ex) { throw new IOException("Truncated encoder. Repeat the checkpoint conversion",ex); }
        }
    }

    private static double norm(double[] x) {
        double sum=0;
        for (double v:x) sum+=v*v;
        return Math.sqrt(sum);
    }

    private static void embed(Map<String,String> opt,Path dir,Map<String,Object> m,List<String> w) throws IOException {
        Path f=path(opt,"model"),counts=path(opt,"counts");
        int threshold=FollowupSupport.integer(opt,"min-overlap",5000,1,1000000);
        Model model=Model.load(f);
        int d=model.layers.get(model.layers.size()-1).bias.length;
        String[] names=new String[d+1];
        names[0]="cell";
        for (int i=1;i<=d;i++) names[i]="z"+i;
        if (threshold<5000) w.add("The overlap threshold is below the SCimilarity 0.3.0 default of 5,000. Verify gene space and species.");
        try (var in=Files.newBufferedReader(counts);var out=output(dir,"embedding.tsv",names);
             var qc=output(dir,"cells.tsv","cell","aligned_counts","ignored_counts","latent_norm")) {
            String[] header=columns(in);
            int[] pos=new int[header.length];
            int overlap=0;
            for (int i=1;i<header.length;i++) {
                pos[i]=model.genes.getOrDefault(header[i],-1);
                if (pos[i]>=0) overlap++;
            }
            if (overlap<threshold) throw new IOException("Only "+overlap+" shared gene symbols. Check gene naming and model compatibility");
            if (overlap!=model.genes.size() || overlap!=header.length-1)
                w.add("Zero-filled "+(model.genes.size()-overlap)+" absent model genes and discarded "+(header.length-1-overlap)+" input genes before normalization. Inspect cells.tsv.");
            Set<String> seen=new HashSet<>();
            int zero=0;
            for (String line;(line=in.readLine())!=null;) {
                String[] row=line.split("\t",-1);
                if (row.length!=header.length || !seen.add(id(row[0]))) throw new IOException("Expected unique cells and a rectangular count matrix");
                double[] x=new double[model.genes.size()];
                double total=0,other=0;
                for (int i=1;i<row.length;i++) {
                    double val=number(row[i]);
                    if (val<0 || val!=Math.rint(val)) throw new IOException("Supply nonnegative integer UMI counts");
                    if (pos[i]>=0) { x[pos[i]]=val;total+=val; } else other+=val;
                }
                if (!Double.isFinite(total+other)) throw new IOException("Count total overflow");
                if (total==0) zero++;
                else for (int i=0;i<x.length;i++) x[i]=Math.log1p(x[i]/total*10000);
                for (Layer layer:model.layers) x=layer.forward(x);
                double scale=norm(x);
                if (!Double.isFinite(scale)) throw new IOException("Latent norm overflow");
                Object[] values=new Object[x.length+1];
                values[0]=row[0];
                for (int i=0;i<x.length;i++) values[i+1]=x[i]/Math.max(1e-12,scale);
                out.printRecord(values);
                qc.printRecord(row[0],total,other,scale);
            }
            if (seen.isEmpty()) throw new IOException("No cells");
            if (zero>0) w.add(zero+" zero aligned libraries passed through the encoder as zeros before the first linear layer. Exclude uninformative cells before benchmarking.");
            m.put("cells",seen.size());m.put("overlap",overlap);m.put("latent_dim",d);m.put("model_sha256",FollowupSupport.hash(f));
        }
    }

    private record Label(String study,String type,String cluster) {}
    private record Pair(String study,String cluster) {}
    private static double choose(long x) {return x*(x-1.0)/2.0;}

    private static double entropy(Collection<Integer> counts,int n) {
        double h=0;
        for (int v:counts) {
            double p=(double)v/n;
            h-=p*Math.log(p);
        }
        return h;
    }

    // ARI and arithmetic-mean NMI of the study-by-cluster contingency table.
    private static double[] mixing(List<Label> labels) {
        var studies=new HashMap<String,Integer>();
        var clusters=new HashMap<String,Integer>();
        var table=new HashMap<Pair,Integer>();
        int n=labels.size();
        for (var l:labels) {
            studies.merge(l.study,1,Integer::sum);clusters.merge(l.cluster,1,Integer::sum);
            table.merge(new Pair(l.study,l.cluster),1,Integer::sum);
        }
        double a=studies.values().stream().mapToDouble(ScimilarityCli::choose).sum();
        double b=clusters.values().stream().mapToDouble(ScimilarityCli::choose).sum();
        double same=0,mutual=0;
        for (var e:table.entrySet()) {
            int nij=e.getValue();
            same+=choose(nij);
            double expected=studies.get(e.getKey().study)*(double)clusters.get(e.getKey().cluster)/n;
            mutual+=nij/(double)n*Math.log(nij/expected);
        }
        double correction=a*b/choose(n),denom=(a+b)/2-correction;
        double avg=(entropy(studies.values(),n)+entropy(clusters.values(),n))/2;
        return new double[]{denom==0 ? 1:(same-correction)/denom,avg==0 ? 1:Math.max(0,mutual/avg)};
    }

    // Topological traversal covers intermediate ontology terms even if no cell has that annotation.
    private static Map<String,Set<String>> ancestors(Path p) throws IOException {
        var parents=new HashMap<String,Set<String>>();
        var children=new HashMap<String,Set<String>>();
        var terms=new HashSet<String>();
        try (var edges=AnalysisFileSupport.open(p,"child","parent")) {
            for (var row:edges) {
                if (!row.isConsistent()) throw new IOException("Invalid ontology row");
                String c=id(row.get("child")),a=id(row.get("parent"));
                parents.computeIfAbsent(c,k->new HashSet<>()).add(a);
                children.computeIfAbsent(a,k->new HashSet<>()).add(c);
                terms.add(c);terms.add(a);
            }
        }
        var ready=new ArrayDeque<String>();
        Map<String,Set<String>> result=new HashMap<>();
        for (var term:terms) if (!parents.containsKey(term)) ready.add(term);
        while (!ready.isEmpty()) {
            String p1=ready.remove();
            var up=result.computeIfAbsent(p1,k->new HashSet<>());
            for (String c:children.getOrDefault(p1,Set.of())) {
                var higher=result.computeIfAbsent(c,k->new HashSet<>());
                higher.add(p1);higher.addAll(up);
                parents.get(c).remove(p1);
                if (parents.get(c).isEmpty()) {parents.remove(c);ready.add(c);}
            }
        }
        if (!parents.isEmpty()) throw new IOException("Cycle in ontology child-parent edges");
        return result;
    }

    private static class Groups {
        final List<String> names;
        final int[] index,size;
        final double[][] sums;
        Groups(List<String> ids,List<double[]> x,boolean cosine) {
            var map=new LinkedHashMap<String,Integer>();
            index=ids.stream().mapToInt(v->map.computeIfAbsent(v,k->map.size())).toArray();
            names=List.copyOf(map.keySet());
            size=new int[names.size()];
            sums=cosine ? new double[size.length][x.get(0).length] : null;
            for (int i=0;i<ids.size();i++) {
                int g=index[i];
                size[g]++;
                if (cosine) for (int k=0;k<x.get(i).length;k++) sums[g][k]+=x.get(i)[k];
            }
        }
        // For unit rows the sum of cosine distances is count minus the dot with the group sum.
        double[] distances(int i,List<double[]> x) {
            double[] d=new double[size.length],row=x.get(i);
            if (sums!=null) {
                for (int g=0;g<size.length;g++) {
                    double dot=0;
                    for (int k=0;k<row.length;k++) dot+=row[k]*sums[g][k];
                    d[g]=Math.max(0,size[g]-dot);
                }
            } else {
                for (int j=0;j<x.size();j++) if (j!=i) {
                    double ss=0;
                    for (int k=0;k<row.length;k++) {
                        double diff=row[k]-x.get(j)[k]; ss+=diff*diff;
                    }
                    d[index[j]]+=Math.sqrt(ss);
                }
            }
            return d;
        }
        Width width(int i,double[] d,Map<String,Set<String>> anc,boolean printed) {
            String label=names.get(index[i]);
            Set<String> excluded=anc.getOrDefault(label,Set.of());
            int peers=-1;
            double a=0,b=Double.POSITIVE_INFINITY;
            for (int g=0;g<size.length;g++) {
                String other=names.get(g);
                if (label.equals(other) || anc.getOrDefault(other,Set.of()).contains(label)) {
                    a+=d[g];peers+=size[g];
                } else if (!excluded.contains(other) && size[g]>(printed?1:0)) {
                    b=Math.min(b,d[g]/(size[g]-(printed?1:0)));
                }
            }
            a=peers>0?a/peers:Double.NaN;
            if (!Double.isFinite(b)) b=Double.NaN;
            double score=Math.max(a,b)==0 ? 0:(b-a)/Math.max(a,b);
            return new Width(peers,a,b,score);
        }
    }

    private record Width(int peers,double within,double nearest,double score) {}

    private static void benchmark(Map<String,String> opt,Path dir,Map<String,Object> m,List<String> w) throws IOException {
        String metric=FollowupSupport.required(opt,"distance"),rule=FollowupSupport.required(opt,"between");
        if (!Set.of("cosine","euclidean").contains(metric) || !Set.of("printed","mean").contains(rule))
            throw new IOException("Choose --distance cosine|euclidean and --between printed|mean");
        boolean cosine=metric.equals("cosine"),printed=rule.equals("printed");
        var up=ancestors(path(opt,"ontology"));
        var labels=new HashMap<String,Label>();
        try (var tab=AnalysisFileSupport.open(path(opt,"labels"),"cell","study","type","cluster")) {
            for (var row:tab) {
                if (!row.isConsistent()) throw new IOException("Invalid labels row");
                var label=new Label(id(row.get("study")),id(row.get("type")),id(row.get("cluster")));
                if (labels.put(id(row.get("cell")),label)!=null) throw new IOException("Duplicate label cell");
            }
        }
        var x=new ArrayList<double[]>();
        var ordered=new ArrayList<Label>();
        var cells=new ArrayList<String>();
        try (var r=Files.newBufferedReader(path(opt,"embedding"))) {
            int n=columns(r).length;
            for (String s;(s=r.readLine())!=null;) {
                var row=s.split("\t",-1);
                Label l=labels.remove(id(row[0]));
                if (l==null || row.length!=n) throw new IOException("Check cell IDs, duplicates and embedding width");
                cells.add(row[0]);ordered.add(l);
                var v=new double[n-1];
                for (int i=1;i<n;i++) v[i-1]=number(row[i]);
                double length=norm(v);
                if (!Double.isFinite(length) || (cosine && length==0))
                    throw new IOException("Invalid norm for selected distance");
                if (cosine) for (int i=0;i<v.length;i++) v[i]/=length;
                x.add(v);
            }
        }
        if (!labels.isEmpty() || x.size()<2) throw new IOException("Provide the same two or more cells in both tables");
        var types=new Groups(ordered.stream().map(Label::type).toList(),x,cosine);
        var studies=new Groups(ordered.stream().map(Label::study).toList(),x,cosine);
        if (studies.size.length<2) throw new IOException("Study mixing requires at least two studies");
        long isolated=types.names.stream().filter(t->!up.containsKey(t)).count();
        if (isolated>0) w.add(isolated+" observed types have no ontology connections. Review edge coverage.");
        if (printed && Arrays.stream(types.size).anyMatch(n->n==1))
            w.add("Singleton candidate groups have zero denominator in equation 13. They are omitted as competitors.");
        DoubleSummaryStatistics a=new DoubleSummaryStatistics(),b=new DoubleSummaryStatistics();
        try (var out=output(dir,"silhouettes.tsv","cell","type","study","peers","within","nearest","type_asw","study_asw")) {
            for (int i=0;i<x.size();i++) {
                Label l=ordered.get(i);
                Width type=types.width(i,types.distances(i,x),up,printed);
                Width study=studies.width(i,studies.distances(i,x),Map.of(),false);
                out.printRecord(cells.get(i),l.type,l.study,type.peers,type.within,type.nearest,type.score,study.score);
                if (Double.isFinite(type.score)) a.accept(type.score);
                if (Double.isFinite(study.score)) b.accept(study.score);
            }
        }
        if (a.getCount()<x.size() || b.getCount()<x.size())
            w.add("Undefined widths have no peers or no eligible competitors. Inspect NaN values and contributing counts before comparing methods.");
        double[] metrics=mixing(ordered);
        try (var out=output(dir,"benchmark.tsv","cells","type_n","study_n","type_asw","study_asw","study_ari","study_nmi","distance","between")) {
            out.printRecord(x.size(),a.getCount(),b.getCount(),a.getCount()==0?Double.NaN:a.getAverage(),
                    b.getCount()==0?Double.NaN:b.getAverage(),metrics[0],metrics[1],metric,rule);
        }
        m.put("cells",x.size());m.put("distance",metric);m.put("between",rule);
        w.add("Use clusters derived from this embedding. The paper does not resolve all metric and clustering settings. Compare matched labels and settings across methods.");
    }
}
