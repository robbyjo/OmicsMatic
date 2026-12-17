/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.yaml.snakeyaml.LoaderOptions;
import org.yaml.snakeyaml.Yaml;
import org.yaml.snakeyaml.constructor.SafeConstructor;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Recursive marker scores on a supplied clustering of human single-cell expression measurements. */
final class SnapseedCli {
    private SnapseedCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                    snapseed annotate --expression CELLS.tsv --markers HIERARCHY.yaml --out NEW
                    Use cell, cluster and marker columns with nonnegative expression.
                    --rule notebook (default) averages maximum AUROC and maximum detection.
                    --rule product multiplies them as described in the paper.
                    --min-expr 0 disables masking. A positive threshold requires strictly greater detection.
                    Check WARNINGS.md for ties and unavailable comparisons. SKIP3 missing input. FAIL2 invalid data.
                    See docs/literature/snapseed.md for the study hierarchy and limitations.""");
            return 0;
        }
        try {
            if (!args[0].equals("annotate")) throw new IllegalArgumentException("Choose annotate");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("expression","markers","rule","min-expr","out"));
            return VariantScoreAnalysis.execute("snapseed","annotate",opts,out,err,
                    (dir,manifest,warnings) -> new SnapseedCli().annotate(opts,dir,manifest,warnings));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See snapseed --help.");
            return 2;
        }
    }

    private record Node(String name, Set<String> genes, List<Node> children) {}
    private record Hit(String label, float auc, float detection, float score, int ties) {}
    private static final class Cluster {
        final String label;
        final int id;
        int count;
        final List<Hit> hits = new ArrayList<>();
        Cluster(String label, int id) { this.label=label; this.id=id; }
    }

    // Each positive observation packs an ordered float32 expression and a cluster id.
    // Zeros are implicit, including in the computation of midranks.
    private static final class Feature {
        long[] observed = new long[64];
        int length;
        void append(float value, int id) {
            if (value==0) return;
            if (length==observed.length) observed=Arrays.copyOf(observed,Math.multiplyExact(length,2));
            observed[length++]=((long)Float.floatToRawIntBits(value)<<32) | id;
        }

        void score(List<Cluster> subset, int[] local, int total, float[] auc, float[] detection) {
            int[] positive = new int[subset.size()];
            int zeros=total;
            for (int i=0;i<length;i++) {
                int group=local[(int)observed[i]];
                if (group>=0) {
                    positive[group]++;
                    zeros--;
                }
            }
            double[] ranks=new double[subset.size()];
            for (int i=0;i<ranks.length;i++) {
                int count=subset.get(i).count;
                ranks[i]=(count-positive[i])*(zeros+1.0)/2;
                detection[i]=(float)positive[i]/count;
            }
            int previous=zeros;
            for (int start=0;start<length;) {
                int end=start+1;
                while (end<length && (observed[end]>>>32)==(observed[start]>>>32)) end++;
                int tied=0;
                for (int k=start;k<end;k++) if (local[(int)observed[k]]>=0) tied++;
                double rank=previous+(tied+1.0)/2;
                for (int k=start;k<end;k++) {
                    int group=local[(int)observed[k]];
                    if (group>=0) ranks[group]+=rank;
                }
                previous+=tied;
                start=end;
            }
            for (int i=0;i<ranks.length;i++) {
                double n=subset.get(i).count;
                auc[i]=n==total ? Float.NaN : (float)((ranks[i]-n*(n+1)/2)/(n*(total-n)));
            }
        }
    }

    private final Map<String,Feature> features = new HashMap<>();
    private final Set<String> requested = new TreeSet<>();
    private final Map<String,Cluster> clusters = new TreeMap<>();
    private boolean product;
    private double minimum;
    private int tied, unavailable, depth, masked, repeated, unmeasured;
    private long observations;

    private List<Node> parse(Object input, int level) throws IOException {
        if (!(input instanceof Map<?,?> mapping) || mapping.isEmpty() || level>32)
            throw new IOException("Expected a nonempty marker hierarchy of at most 32 levels");
        var result=new ArrayList<Node>();
        for (var entry:mapping.entrySet()) {
            if (!(entry.getKey() instanceof String label) || label.isBlank()
                    || !(entry.getValue() instanceof Map<?,?> node)
                    || !Set.of("marker_genes","subtypes").containsAll(node.keySet())
                    || !(node.get("marker_genes") instanceof List<?> terms) || terms.isEmpty())
                throw new IOException("Use a string class name, a marker_genes list and optional subtypes");
            var genes=new LinkedHashSet<String>();
            for (Object term:terms) {
                if (!(term instanceof String gene) || gene.isBlank() || gene.equals("cell") || gene.equals("cluster"))
                    throw new IOException("Expected nonempty marker names distinct from cell and cluster");
                if (!genes.add(gene)) repeated++;
                requested.add(gene);
            }
            List<Node> children=node.containsKey("subtypes") ? parse(node.get("subtypes"),level+1) : List.of();
            result.add(new Node(label,genes,children));
        }
        // The binary indicator matrix uses pandas groupby with sorted class labels.
        result.sort(Comparator.comparing(Node::name));
        return result;
    }

    private void load(Path path) throws IOException {
        var ids=new HashSet<String>();
        try (var in=open(path,"cell","cluster")) {
            var header=in.getHeaderNames();
            for (String gene:header) if (requested.contains(gene)) features.put(gene,new Feature());
            for (var row:in) {
                String cell=field(row,"cell"), label=field(row,"cluster");
                if (!ids.add(cell)) throw new IOException("Duplicate cell identifier at row "+row.getRecordNumber());
                Cluster group=clusters.computeIfAbsent(label,key->new Cluster(key,clusters.size()));
                group.count++;
                observations++;
                for (int i=0;i<header.size();i++) {
                    String gene=header.get(i);
                    if (gene.equals("cell") || gene.equals("cluster")) continue;
                    double x=number(row.get(i),gene);
                    if (x<0 || !Float.isFinite((float)x)) throw new IOException("Expected nonnegative float32 expression for "+gene);
                    Feature f=features.get(gene);
                    if (f!=null) f.append((float)x,group.id);
                }
            }
        }
        if (observations==0) throw new IOException("Supply cell expression rows");
        for (var feature:features.values()) Arrays.sort(feature.observed,0,feature.length);
    }

    private void recurse(List<Node> candidates, List<Cluster> subset, int level) throws IOException {
        depth=Math.max(depth,level);
        int n=subset.size();
        int[] local=new int[clusters.size()];
        Arrays.fill(local,-1);
        int total=0;
        for (int i=0;i<n;i++) {
            Cluster c=subset.get(i);
            local[c.id]=i;
            total=Math.addExact(total,c.count);
        }
        Node[] winners=new Node[n];
        float[] best=new float[n], selectedAuc=new float[n], selectedDetection=new float[n];
        int[] ties=new int[n];
        float[] auc=new float[n], detection=new float[n];
        boolean overlap=false;
        for (var candidate:candidates) {
            float[] maxAuc=new float[n], maxDetection=new float[n];
            boolean present=false;
            for (String gene:candidate.genes) {
                var feature=features.get(gene);
                if (feature==null) continue;
                present=true;
                overlap=true;
                feature.score(subset,local,total,auc,detection);
                for (int i=0;i<n;i++) {
                    maxAuc[i]=Math.max(maxAuc[i],auc[i]);
                    maxDetection[i]=Math.max(maxDetection[i],detection[i]);
                }
            }
            if (!present) unmeasured++;
            for (int i=0;i<n;i++) {
                float a=n==1 ? Float.NaN : maxAuc[i], d=maxDetection[i];
                float score=product ? a*d : (a+d)*0.5f;
                if (winners[i]==null || score>best[i]) {
                    winners[i]=candidate;
                    best[i]=score;
                    selectedAuc[i]=a;
                    selectedDetection[i]=d;
                    ties[i]=1;
                } else if (Float.compare(best[i],score)==0) ties[i]++;
            }
        }
        if (!overlap) throw new IOException("No markers at a visited branch of level "+level+" match expression columns");
        var next=new LinkedHashMap<Node,List<Cluster>>();
        for (int i=0;i<n;i++) {
            var c=subset.get(i);
            var winner=winners[i];
            if (n==1) unavailable++;
            else if (ties[i]>1) tied++;
            if (minimum>0 && selectedDetection[i]<=(float)minimum) masked++;
            c.hits.add(new Hit(winner.name,selectedAuc[i],selectedDetection[i],best[i],ties[i]));
            // Filtering in get_annot_df comes after all recursive assignments.
            if (!winner.children.isEmpty()) next.computeIfAbsent(winner,k->new ArrayList<>()).add(c);
        }
        for (var e:next.entrySet()) recurse(e.getKey().children,e.getValue(),level+1);
    }

    private String visible(Hit h) {
        return minimum>0 && h.detection<=(float)minimum ? "" : h.label;
    }

    private String[] header(String... fields) {
        String[] header=Arrays.copyOf(fields,fields.length+depth);
        for (int i=1;i<=depth;i++) header[fields.length+i-1]="level_"+i;
        return header;
    }

    private void write(Path dir, Path expression) throws IOException {
        try (var metrics=output(dir,"metrics.tsv","cluster","level","class","score","auc","expr","ties","cells");
             var assignments=output(dir,"assignments.tsv",header("cluster"))) {
            for (var group:clusters.values()) {
                Object[] row=new Object[1+depth];
                Arrays.fill(row,"");
                row[0]=group.label;
                for (int i=0;i<group.hits.size();i++) {
                    Hit h=group.hits.get(i);
                    row[i+1]=visible(h);
                    metrics.printRecord(group.label,"level_"+(i+1),h.label,h.score,h.auc,h.detection,h.ties,group.count);
                }
                assignments.printRecord(row);
            }
        }
        try (var input=open(expression,"cell","cluster");
             var cells=output(dir,"cells.tsv",header("cell","cluster"))) {
            long n=0;
            for (var r:input) {
                var group=clusters.get(field(r,"cluster"));
                if (group==null) throw new IOException("Expression file changed while joining labels");
                Object[] row=new Object[2+depth];
                row[0]=field(r,"cell");
                row[1]=group.label;
                String current="";
                for (int i=0;i<depth;i++) {
                    String label=i<group.hits.size() ? visible(group.hits.get(i)) : "";
                    if (!label.isEmpty()) current=label;
                    row[2+i]=current;
                }
                cells.printRecord(row);
                n++;
            }
            if (n!=observations) throw new IOException("Cell count changed during analysis");
        }
    }

    private void annotate(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        String rule=opts.getOrDefault("rule","notebook");
        if (!rule.equals("notebook") && !rule.equals("product")) throw new IOException("Choose notebook or product");
        product=rule.equals("product");
        minimum=number(opts.getOrDefault("min-expr","0"),"min-expr");
        if (minimum<0 || minimum>1) throw new IOException("Require min-expr between zero and one");
        Pin expression=input(opts,"expression"), markers=input(opts,"markers");
        var config=new LoaderOptions();
        config.setAllowDuplicateKeys(false);
        config.setMaxAliasesForCollections(0);
        config.setNestingDepthLimit(72);
        config.setCodePointLimit(1_000_000);
        var yaml=new Yaml(new SafeConstructor(config));
        List<Node> tree;
        try (var f=Files.newBufferedReader(markers.path())) {
            tree=parse(yaml.load(f),1);
        }
        markers.check();
        load(expression.path());
        expression.check();
        recurse(tree,new ArrayList<>(clusters.values()),1);
        write(dir,expression.path());
        expression.check();
        var missing=new TreeSet<>(requested);
        missing.removeAll(features.keySet());
        try (var table=output(dir,"missing-markers.tsv","gene")) {
            for (String gene:missing) table.printRecord(gene);
        }
        warnings.add("The notebook and package use an equal-weight average. The article describes a product. "
                +"Selected --rule "+rule+". Report this choice because labels can change.");
        if (!missing.isEmpty()) warnings.add(missing.size()+" markers absent. Check missing-markers.tsv and gene identifiers.");
        if (unmeasured>0) warnings.add(unmeasured+" candidate types have no measured markers. Their maxima are zero where AUROC is defined.");
        if (unavailable>0) warnings.add(unavailable+" single-cluster branches have undefined AUROC. The release still selects the first sorted class. Treat those labels and their descendants as unsupported.");
        if (tied>0) warnings.add(tied+" score ties selected the first sorted class. Review metrics.tsv.");
        if (masked>0) warnings.add(masked+" assignments failed the detection threshold. The notebook cell join carries the last visible label forward.");
        manifest.put("markers_sha256",markers.sha256());
        manifest.put("expression_sha256",expression.sha256());
        manifest.put("cells",observations);
        manifest.put("clusters",clusters.size());
        manifest.put("levels",depth);
        manifest.put("matched_markers",features.size());
        manifest.put("repeated_markers_within_types",repeated);
        manifest.put("rule",rule);
        manifest.put("min_expr",minimum);
        manifest.put("undefined_auc",unavailable);
        manifest.put("ties",tied);
        manifest.put("masked",masked);
    }
}
