/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Statistical propagation of precomputed human GWAS and cluster marker scores (R021). */
final class Snp2cellCli {
    private Snp2cellCli() {}
    private static final String HELP = """
            snp2cell propagate --scores NODES.tsv --edges EDGES.tsv --out NEW
                               [--permutations 1000] [--seed 42]
              One pre-scored human graph and one marker profile per run.
              NODES columns: node, gwas, marker. EDGES columns: source, target, weight.
              Use finite nonnegative values. Each profile needs positive mass.
              Results include strict permutation P, BH FDR, sample-SD Z and min(Z).
              SKIP3. Restore missing files. FAIL2. Check tables or numerical convergence.
              See docs/literature/snp2cell.md and retry with a new output directory.
            """;

    private record Edge(int from, int to, double weight) {}
    private record Profile(double[] score, double[] p, double[] fdr, double[] z) {}
    private record Graph(List<String> nodes, double[] gwas, double[] marker,
                         List<Edge> edges, boolean[] dangling) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("propagate")) throw new IllegalArgumentException("Choose propagate");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("scores","edges","out","permutations","seed"));
            return VariantScoreAnalysis.execute("snp2cell","propagate",opts,out,err,(dir,m,w) -> {
                int b=FollowupSupport.integer(opts,"permutations",1000,2,Integer.MAX_VALUE-1);
                int seed=FollowupSupport.integer(opts,"seed",42,0,Integer.MAX_VALUE);
                Pin scores=input(opts,"scores"), edges=input(opts,"edges");
                Graph graph=read(scores.path(),edges.path());
                scores.check();
                edges.check();
                m.put("scores_sha256",scores.sha256());
                m.put("edges_sha256",edges.sha256());
                m.put("seed",seed);
                m.put("permutations",b);
                m.put("nodes",graph.nodes.size());
                m.put("edges",graph.edges.size());
                Random rng=new Random(seed);
                Profile g=propagate(graph,graph.gwas,b,rng);
                Profile t=propagate(graph,graph.marker,b,rng);
                int undefined=0;
                try (var table=output(dir,"results.tsv","node","gwas","gwas__pval","gwas__FDR","gwas__zscore",
                        "marker","marker__pval","marker__FDR","marker__zscore","min(gwas__zscore,marker__zscore)","status")) {
                    for (int i=0;i<graph.nodes.size();i++) {
                        boolean ok=Double.isFinite(g.z[i]) && Double.isFinite(t.z[i]);
                        if (!ok) undefined++;
                        table.printRecord(graph.nodes.get(i),g.score[i],g.p[i],g.fdr[i],g.z[i],
                                t.score[i],t.p[i],t.fdr[i],t.z[i],Math.min(g.z[i],t.z[i]),ok ? "ok" : "undefined_z");
                    }
                }
                m.put("undefined_nodes",undefined);
                if (undefined>0) w.add("Undefined Z at " + undefined + " nodes. Check zero permutation variance. "
                        + "Do not interpret these nodes or their combined scores. See results.tsv status.");
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See snp2cell --help.");
            return 2;
        }
    }

    private static double nonnegative(CSVRecord r,String key) throws IOException {
        double n=number(field(r,key),key);
        if (n<0) throw new IOException("Negative " + key + " at row " + r.getRecordNumber());
        return n;
    }

    private static Graph read(Path scores,Path links) throws IOException {
        Map<String,Integer> index=new LinkedHashMap<>();
        List<Double> g=new ArrayList<>(), t=new ArrayList<>();
        try (var table=open(scores,"node","gwas","marker")) {
            for (var r : table) {
                String id=field(r,"node");
                if (index.putIfAbsent(id,index.size())!=null) throw new IOException("Duplicate node " + id);
                g.add(nonnegative(r,"gwas"));
                t.add(nonnegative(r,"marker"));
            }
        }
        int n=index.size();
        if (n==0) throw new IOException("Supply at least one scored node");
        List<Edge> edges=new ArrayList<>();
        Set<Long> seen=new HashSet<>();
        try (var table=open(links,"source","target","weight")) {
            for (var r : table) {
                Integer from=index.get(field(r,"source")), to=index.get(field(r,"target"));
                if (from==null || to==null)
                    throw new IOException("Include both endpoints of edge row " + r.getRecordNumber() + " in --scores");
                if (!seen.add(((long)from<<32) | to)) throw new IOException("Duplicate directed edge at row " + r.getRecordNumber());
                edges.add(new Edge(from,to,nonnegative(r,"weight")));
            }
        }
        edges.sort(Comparator.comparingInt(Edge::from).thenComparingInt(Edge::to));
        double[] sums=new double[n];
        for (Edge e : edges) sums[e.from]+=e.weight;
        boolean[] dangling=new boolean[n];
        for (int i=0;i<n;i++) {
            dangling[i]=sums[i]==0;
            if (!dangling[i] && (!Double.isFinite(sums[i]) || !Double.isFinite(1.0/sums[i])))
                throw new IOException("Rescale outgoing edge weights for node " + i);
        }
        edges.replaceAll(e -> new Edge(e.from,e.to,dangling[e.from] ? 0 : e.weight*(1.0/sums[e.from])));
        return new Graph(List.copyOf(index.keySet()),g.stream().mapToDouble(Double::doubleValue).toArray(),
                t.stream().mapToDouble(Double::doubleValue).toArray(),edges,dangling);
    }

    /** NetworkX default personalized PageRank. A dangling node redistributes to the profile. */
    private static double[] rank(Graph graph,double[] raw) throws IOException {
        int n=raw.length;
        double[] p=new double[n], x=new double[n], y=new double[n];
        double sum=0;
        for (double value : raw) sum+=value;
        if (!(sum>0) || !Double.isFinite(sum)) throw new IOException("Each profile needs a finite positive total score");
        for (int i=0;i<n;i++) p[i]=raw[i]/sum;
        Arrays.fill(x,1.0/n);
        for (int iteration=0;iteration<100;iteration++) {
            Arrays.fill(y,0);
            for (Edge e : graph.edges) y[e.to]+=x[e.from]*e.weight;
            double dangling=0, error=0;
            for (int i=0;i<n;i++) if (graph.dangling[i]) dangling+=x[i];
            for (int i=0;i<n;i++) {
                y[i]=.85*(y[i]+dangling*p[i])+(1-.85)*p[i];
                error+=Math.abs(y[i]-x[i]);
            }
            if (error<n*1e-6) return y;
            double[] swap=x;
            x=y;
            y=swap;
        }
        throw new IOException("PageRank failed to converge in 100 iterations. Check score and edge scales");
    }

    private static Profile propagate(Graph graph,double[] raw,int b,Random rng) throws IOException {
        int n=raw.length;
        double[] observed=rank(graph,raw), shuffled=new double[n];
        double[] mean=new double[n], m2=new double[n], p=new double[n], z=new double[n];
        int[] order=new int[n];
        for (int k=1;k<=b;k++) {
            // Shuffle node labels, then assign the original values in their original order.
            for (int i=0;i<n;i++) order[i]=i;
            for (int i=n-1;i>0;i--) {
                int j=rng.nextInt(i+1);
                int tmp=order[i];
                order[i]=order[j];
                order[j]=tmp;
            }
            for (int i=0;i<n;i++) shuffled[order[i]]=raw[i];
            double[] simulated=rank(graph,shuffled);
            for (int i=0;i<n;i++) {
                if (observed[i]<simulated[i]) p[i]++;
                // Online moments avoid materializing a permutations by nodes matrix.
                double delta=simulated[i]-mean[i];
                mean[i]+=delta/k;
                m2[i]+=delta*(simulated[i]-mean[i]);
            }
        }
        for (int i=0;i<n;i++) {
            p[i]/=b;
            z[i]=(observed[i]-mean[i])/Math.sqrt(m2[i]/(b-1));
        }
        return new Profile(observed,p,bh(p),z);
    }

    private static double[] bh(double[] p) {
        int n=p.length;
        Integer[] order=new Integer[n];
        for (int i=0;i<n;i++) order[i]=i;
        Arrays.sort(order,Comparator.comparingDouble(i -> p[i]));
        double[] fdr=new double[n];
        double minimum=1;
        for (int rank=n;rank>0;rank--) {
            int i=order[rank-1];
            minimum=Math.min(minimum,p[i]/((double)rank/n));
            fdr[i]=minimum;
        }
        return fdr;
    }
}
