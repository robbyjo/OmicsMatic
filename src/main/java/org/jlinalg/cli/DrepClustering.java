/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigInteger;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;

/** Replay dRep primary Mash and secondary ANI linkage from the original pairwise tables. */
final class DrepClustering {
    private record Pair(String group,String reference,String query,double ani,double coverage) {}
    @FunctionalInterface private interface Visitor { void visit(Pair p) throws IOException; }
    private record Merge(int a,int b,double height) {}
    private record Visit(int node,int label) {}

    private static void scan(Path path,boolean primary,Visitor visitor) throws IOException {
        char delimiter=path.getFileName().toString().matches("(?i).*\\.csv(?:\\.gz)?")?',':'\t';
        try (var reader=FollowupSupport.textReader(path)) {
            String line=reader.readLine();
            if (line==null) throw new IOException("Empty pairwise ANI table");
            List<String> h=DelimitedData.parse(line,delimiter,1,path);
            if (new HashSet<>(h).size()!=h.size()) throw new IOException("Duplicate ANI table column");
            int ref=h.indexOf(primary?"genome1":"reference"), query=h.indexOf(primary?"genome2":"querry");
            int group=primary?-1:h.indexOf("primary_cluster");
            int ani=h.indexOf(primary?"similarity":"ani"), cov=h.indexOf("alignment_coverage");
            if (ref<0 || query<0 || ani<0 || (!primary && cov<0))
                throw new IOException(primary?"Mdb requires genome1, genome2 and similarity":
                    "Ndb requires reference, querry, ani and alignment_coverage (querry is the upstream spelling)");
            long n=1;
            while ((line=reader.readLine())!=null) {
                n++;
                if (line.isBlank()) continue;
                var v=DelimitedData.parse(line,delimiter,n,path);
                if (v.size()!=h.size()) throw new IOException("Incorrect number of ANI fields on line "+n);
                Pair p=new Pair(group<0?"1":v.get(group),v.get(ref),v.get(query),
                        DrepNativeCli.numeric(v.get(ani)),primary?1:DrepNativeCli.numeric(v.get(cov)));
                if (p.group.isBlank() || p.reference.isBlank() || p.query.isBlank()
                    || !(p.ani>=0 && p.ani<=1) || !(p.coverage>=0) || !Double.isFinite(p.coverage))
                    throw new IOException("Invalid identifier, ANI or coverage on line "+n);
                visitor.visit(p);
            }
        }
    }

    private static final class Group {
        final List<String> names;
        final Map<String,Integer> index=new HashMap<>();
        final double[][] distance;
        Group(TreeSet<String> sorted) {
            names=List.copyOf(sorted);
            distance=new double[names.size()][names.size()];
            for (int i=0;i<names.size();i++) {
                index.put(names.get(i),i);
                Arrays.fill(distance[i],Double.NaN);
            }
        }
        void add(Pair p,double minCoverage,boolean useFloatAni,boolean primary) throws IOException {
            if (!index.containsKey(p.reference) || !index.containsKey(p.query))
                throw new IOException("Comparison roster changed while reading the tables");
            int i=index.get(p.reference),j=index.get(p.query);
            if (!Double.isNaN(distance[i][j])) throw new IOException("Duplicate directed comparison for "+p.reference+" and "+p.query);
            double ani=useFloatAni?(double)(float)p.ani:p.ani;
            distance[i][j]=primary ? (1.0f-(float)p.ani) : (p.coverage<=minCoverage?0:ani);
        }
        void pairDistances(boolean primary) throws IOException {
            for (int i=0;i<names.size();i++) {
                if (Double.isNaN(distance[i][i])) throw new IOException("Missing self comparison for "+names.get(i));
                if (primary && distance[i][i]!=0) throw new IOException("Nonzero Mash self distance for "+names.get(i));
                distance[i][i]=0;
                for (int j=0;j<i;j++) {
                    if (primary && distance[i][j]!=distance[j][i]) throw new IOException("Missing or asymmetric reciprocal Mash distance");
                    double d=primary?distance[i][j]:1-(distance[i][j]+distance[j][i])/2;
                    if (Double.isNaN(d)) throw new IOException("Missing directed comparison between "+names.get(i)+" and "+names.get(j));
                    distance[i][j]=distance[j][i]=d;
                }
            }
        }
    }

    /** Reciprocal nearest-neighbor chain. Keeping the previous neighbor on ties makes the chain terminate. */
    private static List<Merge> hierarchy(double[][] d,String linkage) {
        int n=d.length;
        int[] counts=new int[n],chain=new int[n];
        Arrays.fill(counts,1);
        List<Merge> merges=new ArrayList<>(n-1);
        int depth=0;
        while (merges.size()<n-1) {
            if (depth==0) {
                int first=0;
                while (counts[first]==0) first++;
                chain[depth++]=first;
            }
            int x=chain[depth-1], y=depth>1?chain[depth-2]:-1;
            double best=y<0?Double.POSITIVE_INFINITY:d[x][y];
            for (int i=0;i<n;i++) {
                if (i!=x && counts[i]>0 && d[x][i]<best) {
                    best=d[x][i];
                    y=i;
                }
            }
            if (depth==1 || chain[depth-2]!=y) {
                chain[depth++]=y;
                continue;
            }
            depth-=2;
            int a=Math.min(x,y),b=Math.max(x,y);
            merges.add(new Merge(a,b,best));
            for (int i=0;i<n;i++) {
                if (counts[i]==0 || i==a || i==b) continue;
                double da=d[a][i], db=d[b][i];
                double joined=switch (linkage) {
                    case "complete" -> Math.max(da,db);
                    case "weighted" -> (da+db)/2;
                    default -> (counts[a]*da+counts[b]*db)/(counts[a]+counts[b]);
                };
                d[b][i]=d[i][b]=joined;
            }
            counts[b]+=counts[a];
            counts[a]=0;
        }
        merges.sort(Comparator.comparingDouble(Merge::height));
        return merges;
    }

    private static int root(int[] parent,int node) {
        while (parent[node]!=node) {
            parent[node]=parent[parent[node]];
            node=parent[node];
        }
        return node;
    }

    private static int[] labels(int n,List<Merge> merges,double cut) {
        int[] parent=new int[2*n-1],left=new int[n-1],right=new int[n-1];
        double[] height=new double[2*n-1];
        Arrays.setAll(parent,i->i);
        for (int i=0;i<merges.size();i++) {
            Merge m=merges.get(i);
            int a=root(parent,m.a), b=root(parent,m.b);
            left[i]=Math.min(a,b);
            right[i]=Math.max(a,b);
            parent[a]=parent[b]=n+i;
            height[n+i]=Math.max(m.height,Math.max(height[a],height[b]));
        }
        int[] result=new int[n];
        var pending=new ArrayDeque<Visit>();
        pending.push(new Visit(2*n-2,0));
        int number=0;
        while (!pending.isEmpty()) {
            Visit v=pending.pop();
            int label=v.label;
            if (v.node<n) {
                result[v.node]=label==0?++number:label;
                continue;
            }
            if (label==0 && height[v.node]<=cut) label=++number;
            int l=left[v.node-n], r=right[v.node-n];
            // SciPy visits internal subtrees before singleton children when assigning flat labels.
            if (l<n && r>=n) {
                pending.push(new Visit(l,label));
                pending.push(new Visit(r,label));
            } else {
                pending.push(new Visit(r,label));
                pending.push(new Visit(l,label));
            }
        }
        return result;
    }

    static Map<String,Object> cluster(Path path,Map<String,String> opts,Path stage,boolean primary) throws IOException {
        double similarity=primary?FollowupSupport.number(opts,"primary-ani",0.9):FollowupSupport.number(opts,"secondary-ani",0.99);
        double coverage=FollowupSupport.number(opts,"minimum-coverage",0.1);
        if (similarity<0 || similarity>1 || coverage<0 || coverage>1)
            throw new IOException("Supply ANI and coverage thresholds as fractions from zero to one");
        String linkage=opts.getOrDefault("linkage","average");
        if (!List.of("average","weighted","complete").contains(linkage))
            throw new IOException("Native linkage supports average, weighted and complete");
        String algorithm=opts.getOrDefault("algorithm","ANImf");
        if (!List.of("fastANI","ANImf","ANIn","gANI","goANI").contains(algorithm))
            throw new IOException("Unknown source algorithm "+algorithm);
        boolean floatAni=algorithm.equals("ANImf")||algorithm.equals("ANIn");
        var rosters=new LinkedHashMap<String,TreeSet<String>>();
        var memberships=new HashMap<String,String>();
        scan(path,primary,p->{
            TreeSet<String> names=rosters.computeIfAbsent(p.group,key->new TreeSet<>());
            for (String name:List.of(p.reference,p.query)) {
                String existing=memberships.putIfAbsent(name,p.group);
                if (existing!=null && !existing.equals(p.group)) throw new IOException("Genome in multiple primary clusters: "+name);
                names.add(name);
            }
        });
        if (rosters.isEmpty()) throw new IOException("No directed ANI measurements");
        List<String> order=new ArrayList<>(rosters.keySet());
        if (order.stream().allMatch(s->s.matches("[0-9]+"))) order.sort(Comparator.comparing(BigInteger::new));
        else order.sort(String::compareTo);
        var groups=new LinkedHashMap<String,Group>();
        for (String key:order) groups.put(key,new Group(rosters.get(key)));
        scan(path,primary,p->{
            Group group=groups.get(p.group);
            if (group==null) throw new IOException("Primary roster changed while reading the tables");
            group.add(p,coverage,floatAni,primary);
        });
        int total=0;
        double cut=1-similarity;
        try (var out=Files.newBufferedWriter(stage.resolve("Cdb.csv"))) {
            if (primary) DrepNativeCli.csv(out,"primary_cluster","genome");
            else DrepNativeCli.csv(out,"genome","secondary_cluster","threshold","cluster_method","comparison_algorithm","primary_cluster");
            for (var entry:groups.entrySet()) {
                Group group=entry.getValue();
                group.pairDistances(primary);
                int n=group.names.size();
                if (primary && n==1) throw new IOException("Mash linkage needs at least two genomes");
                int[] assigned=n==1?new int[]{0}:labels(n,hierarchy(group.distance,linkage),cut);
                if (primary) {
                    for (int i=0;i<n;i++) DrepNativeCli.csv(out,Integer.toString(assigned[i]),group.names.get(i));
                    total=(int)Arrays.stream(assigned).distinct().count();
                    continue;
                }
                var members=new java.util.TreeMap<Integer,List<String>>();
                for (int i=0;i<n;i++) members.computeIfAbsent(assigned[i],unused->new ArrayList<>()).add(group.names.get(i));
                total+=members.size();
                for (var cluster:members.entrySet())
                    for (String name:cluster.getValue())
                        DrepNativeCli.csv(out,name,entry.getKey()+"_"+cluster.getKey(),Double.toString(cut),linkage,algorithm,entry.getKey());
            }
        }
        return primary?Map.of("genomes",memberships.size(),"primary_clusters",total):
            Map.of("genomes",memberships.size(),"primary_clusters",groups.size(),"secondary_clusters",total);
    }
    private DrepClustering() {}
}
