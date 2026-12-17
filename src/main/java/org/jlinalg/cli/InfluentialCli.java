/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Directed graph constructor and outgoing centralities of influential 2.2.7. */
final class InfluentialCli {
    private InfluentialCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help")) {
            out.print("""
                    influential construct --edges E.tsv [--vertices V.tsv] --out NEW
                    influential directed --edges E.tsv [--vertices V.tsv] [--distance 3] --out NEW
                    Begin edges with from, to and vertices with name. Use igraph escaped TSV.
                    construct preserves attributes, loops and parallel links. directed adds outgoing
                    centralities and IVI for simple unweighted graphs. No R runtime required.
                    SKIP3. Restore missing inputs. FAIL2. Check graph, options and output path.
                    See docs/literature/influential.md for attribution and numerical warnings.
                    """);
            return 0;
        }
        try {
            boolean score=args[0].equals("directed");
            if (!score && !args[0].equals("construct")) throw new IOException("Choose construct or directed");
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    score ? Set.of("edges","vertices","out","distance") : Set.of("edges","vertices","out"));
            return VariantScoreAnalysis.execute("influential",args[0],options,out,err,(dir,m,w)->{
                Pin edges=input(options,"edges");
                Pin vertices=options.containsKey("vertices") ? input(options,"vertices") : null;
                var graph=IgraphConstructors.edges(edges.path(),vertices==null ? null : vertices.path(),
                        true,true,false,null,false,null,dir);
                edges.check();
                if (vertices!=null) {
                    vertices.check();
                    m.put("vertices_sha256",vertices.sha256());
                }
                m.put("edges_sha256",edges.sha256());
                m.put("version","2.2.7");
                m.put("vertices",graph.vertices());
                m.put("edges",graph.edges());
                m.put("isolates",graph.isolates());
                w.addAll(graph.warnings());
                if (score) {
                    int d=positive(options.getOrDefault("distance","3"),"distance");
                    m.put("distance",d);
                    m.put("mode","out");
                    score(dir,d,w);
                }
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See influential --help.");
            return 2;
        }
    }

    private static void score(Path dir,int distance,List<String> warnings) throws IOException {
        // IgraphConstructors has already checked the table schema, endpoint names and order.
        Map<String,Integer> names=new LinkedHashMap<>();
        try (var rows=Files.newBufferedReader(dir.resolve("vertices.tsv"))) {
            rows.readLine();
            for (String line;(line=rows.readLine())!=null;) {
                String id=line.split("\t",2)[0];
                if (id.isBlank()) throw new IOException("Supply a nonblank name for each vertex");
                names.put(id,names.size());
            }
        }
        int n=names.size();
        if (n<2) throw new IOException("Supply at least two vertices");
        var lists=new ArrayList<Set<Integer>>(n);
        for (int i=0;i<n;i++) lists.add(new TreeSet<>());
        try (var rows=Files.newBufferedReader(dir.resolve("edges.tsv"))) {
            String[] fields=rows.readLine().split("\t");
            if (List.of(fields).contains("weight")) throw new IOException("Weighted IVI is unsupported. Use construct to retain weights");
            if (fields.length>2) warnings.add("Directed scores use only from and to. Additional attributes are preserved in edges.tsv.");
            for (String line;(line=rows.readLine())!=null;) {
                String[] e=line.split("\t",3);
                int from=names.get(e[0]), to=names.get(e[1]);
                if (from==to || !lists.get(from).add(to))
                    throw new IOException("Use construct for self-loops or parallel edges. Directed scores require a simple graph");
            }
        }
        int[][] next=lists.stream().map(row->row.stream().mapToInt(Integer::intValue).toArray()).toArray(int[][]::new);
        var c=new Centralities(next,distance);
        var raw=c.integrate();
        var scaled=raw.clone();
        if (Double.isNaN(raw[0]))
            warnings.add("IVI is undefined because a positive component is constant. Use the individual columns in centrality.tsv.");
        else normalize(scaled,false);
        if (Arrays.stream(c.cr).anyMatch(Double::isNaN))
            warnings.add("ClusterRank is NaN below two outgoing neighbors. IVI uses zero for those values as in influential 2.2.7.");
        try (var out=Files.newBufferedWriter(dir.resolve("centrality.tsv"))) {
            out.write("name\tdegree\th_index\tlh_index\tneighborhood_connectivity\tcluster_rank\tbetweenness\tcollective_influence\tivi_unscaled\tivi\n");
            for (var entry:names.entrySet()) {
                int i=entry.getValue();
                out.write(entry.getKey());
                for (double v:new double[]{c.dc[i],c.h[i],c.lh[i],c.nc[i],c.cr[i],c.bc[i],c.ci[i],raw[i],scaled[i]})
                    out.write("\t"+v);
                out.write('\n');
            }
        }
    }

    private static final class Centralities {
        final double[] dc,h,lh,nc,cr,bc,ci;
        Centralities(int[][] next,int d) throws IOException {
            int n=next.length;
            dc=new double[n]; h=new double[n]; lh=new double[n]; nc=new double[n];
            cr=new double[n]; bc=new double[n]; ci=new double[n];
            var adjacent=new boolean[n];
            for (int v=0;v<n;v++) {
                int k=next[v].length;
                dc[v]=k;
                int[] freq=new int[k+1];
                long degreeSum=0, arcs=0;
                for (int u:next[v]) {
                    int degree=next[u].length;
                    degreeSum+=degree;
                    freq[Math.min(k,degree)]++;
                    adjacent[u]=true;
                }
                // The directed clustering coefficient counts ordered edges among successors.
                for (int u:next[v]) for (int t:next[u]) if (adjacent[t]) arcs++;
                for (int u:next[v]) adjacent[u]=false;
                cr[v]=k<2 ? Double.NaN : ((double)arcs/(k*(double)(k-1)))*(degreeSum+k);
                nc[v]=k==0 ? 0 : degreeSum/(double)k;
                for (int r=k,count=0;r>0;r--) {
                    count+=freq[r];
                    if (count>=r) { h[v]=r; break; }
                }
            }
            for (int v=0;v<n;v++) {
                lh[v]=h[v];
                for (int u:next[v]) lh[v]+=h[u];
            }
            paths(next,d);
        }

        // Brandes for directed, unweighted paths. Reuse the BFS distances for the exact CI shell.
        private void paths(int[][] next,int d) throws IOException {
            int n=next.length;
            int[] queue=new int[n], dist=new int[n];
            double[] count=new double[n], dependency=new double[n];
            Arrays.fill(dist,-1);
            for (int start=0;start<n;start++) {
                int size=1;
                queue[0]=start;
                count[start]=1;
                dist[start]=0;
                double shell=0;
                for (int i=0;i<size;i++) {
                    int v=queue[i];
                    if (dist[v]==d) shell+=dc[v]-1;
                    for (int u:next[v]) {
                        if (dist[u]<0) {
                            queue[size++]=u;
                            dist[u]=dist[v]+1;
                            count[u]=0;
                        }
                        if (dist[u]==dist[v]+1) count[u]+=count[v];
                    }
                }
                ci[start]=(dc[start]-1)*shell;
                for (int i=size-1;i>0;i--) {
                    int v=queue[i];
                    if (!Double.isFinite(count[v])) throw new IOException("Shortest path count overflow. Use a smaller network");
                    dependency[v]=0;
                    for (int u:next[v]) if (dist[u]==dist[v]+1)
                        dependency[v]+=(count[v]/count[u])*(1+dependency[u]);
                    bc[v]+=dependency[v];
                }
                for (int i=0;i<size;i++) dist[queue[i]]=-1;
            }
        }

        double[] integrate() {
            var values=new double[][]{dc.clone(),cr.clone(),lh.clone(),nc.clone(),bc.clone(),ci.clone()};
            for (var x:values) normalize(x,true);
            double[] raw=new double[dc.length];
            for (int i=0;i<raw.length;i++) {
                double hub=values[0][i]+values[2][i];
                double spread=(values[3][i]+values[1][i])*(values[4][i]+values[5][i]);
                raw[i]=(hub==0 ? 1 : hub)*(spread==0 ? 1 : spread);
            }
            return raw;
        }
    }

    // 2.2.7 scales a component only if it has a positive value, even for scaled=FALSE.
    // A constant positive component produces 0/0. The final IVI range check is different.
    private static void normalize(double[] x,boolean component) {
        double lo=Double.POSITIVE_INFINITY,hi=Double.NEGATIVE_INFINITY;
        for (int i=0;i<x.length;i++) {
            if (Double.isNaN(x[i])) x[i]=0;
            lo=Math.min(lo,x[i]);
            hi=Math.max(hi,x[i]);
        }
        if (component ? hi>0 : hi!=lo) {
            for (int i=0;i<x.length;i++) x[i]=1+((x[i]-lo)*99)/(hi-lo);
        }
    }
}
