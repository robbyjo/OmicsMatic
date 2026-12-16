/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.BitSet;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.PriorityQueue;

/** Term-incidence kappa and fuzzy seeding as in DAVID's published worked example. */
final class DavidClusters {
    private DavidClusters() {}

    record Settings(int overlap, double similarity, int initial, int finalSize, double linkage, String precision) {
        double comparisonKappa(double k) {
            if (!Double.isFinite(k) || precision.equals("exact")) return k;
            return Math.round(100*k)/100.0;
        }
    }

    static double kappa(int both,int a,int b,int total) {
        double expectedTwice = 2.0*a*b;
        double denominator = (double)total*((long)a+b)-expectedTwice;
        return denominator == 0 ? Double.NaN : (2.0*total*both-expectedTwice)/denominator;
    }

    private static int intersection(long[] a,long[] b) {
        int n = 0;
        for (int i=0; i<Math.min(a.length,b.length); i++) n += Long.bitCount(a[i] & b[i]);
        return n;
    }

    private static int intersection(BitSet a,BitSet b) {
        BitSet common = (BitSet)a.clone();
        common.and(b);
        return common.cardinality();
    }

    private static List<BitSet> seeds(BitSet[] edges, int minimum) {
        List<BitSet> seeds = new ArrayList<>();
        var seen = new HashSet<BitSet>();
        for (int i=0; i<edges.length; i++) {
            BitSet neighbors = edges[i];
            int n = neighbors.cardinality();
            if (n+1 < minimum) continue;
            long connectedTwice = 0;
            for (int j=neighbors.nextSetBit(0); j>=0; j=neighbors.nextSetBit(j+1))
                connectedTwice += intersection(neighbors,edges[j]);
            // Compare links between OTHER neighbors. Including the medoid accepts the false bridge in the worked example.
            if (n > 1 && 2*connectedTwice <= (long)n*(n-1)) continue;
            BitSet members = (BitSet)neighbors.clone();
            members.set(i);
            if (seen.add(members)) seeds.add(members);
        }
        return seeds;
    }

    private record Link(int a,int b,int aGeneration,int bGeneration,double score) {}

    private static void consider(List<BitSet> groups,int a,int b,int[] generation,double threshold,PriorityQueue<Link> links) {
        BitSet x=groups.get(a), y=groups.get(b);
        int nx=x.cardinality(), ny=y.cardinality();
        if (Math.min(nx,ny) <= threshold*Math.max(nx,ny)) return;
        int common=intersection(x,y);
        double score=(double)common/((long)nx+ny-common);
        if (score>threshold) links.add(new Link(a,b,generation[a],generation[b],score));
    }

    private static void merge(List<BitSet> groups, double threshold) {
        // The released example specifies iterative majority sharing; the server's scan order and
        // denominator for unequal seeds are not published. Use largest Jaccard, then stable seed order.
        int[] generation=new int[groups.size()];
        PriorityQueue<Link> links=new PriorityQueue<>(Comparator.comparingDouble(Link::score).reversed()
                .thenComparingInt(Link::a).thenComparingInt(Link::b));
        for (int i=0;i<groups.size();i++)
            for (int j=i+1;j<groups.size();j++) consider(groups,i,j,generation,threshold,links);
        while (!links.isEmpty()) {
            Link next=links.remove();
            int a=next.a, b=next.b;
            if (generation[a]!=next.aGeneration || generation[b]!=next.bGeneration) continue;
            groups.get(a).or(groups.get(b));
            groups.set(b,null);
            generation[a]++;
            generation[b]++;
            for (int i=0;i<groups.size();i++) {
                if (i!=a && groups.get(i)!=null) consider(groups,Math.min(a,i),Math.max(a,i),generation,threshold,links);
            }
        }
        groups.removeIf(java.util.Objects::isNull);
    }

    static void run(Path out, List<DavidStatistics.Row> rows, int mapped, Settings s,
                    Map<String,Object> manifest, List<String> warnings) throws IOException {
        int n = rows.size();
        BitSet[] edges = new BitSet[n];
        long[][] features = new long[n][];
        for (int i=0; i<n; i++) {
            edges[i]=new BitSet();
            features[i]=rows.get(i).queryGenes.toLongArray();
        }
        long edgeCount = 0;
        try (BufferedWriter writer=Files.newBufferedWriter(out.resolve("similarity.tsv"))) {
            writer.write("category1\tterm1\tcategory2\tterm2\tshared_genes\tkappa\tcomparison_kappa\n");
            for (int i=0; i<n; i++) {
                var a=rows.get(i);
                int aSize=a.margins.count();
                for (int j=i+1; j<n; j++) {
                    var b=rows.get(j);
                    int bSize=b.margins.count(), maxShared=Math.min(aSize,bSize);
                    if (maxShared<s.overlap || s.comparisonKappa(kappa(maxShared,aSize,bSize,mapped))<s.similarity) continue;
                    int shared=intersection(features[i],features[j]);
                    double k=kappa(shared,aSize,bSize,mapped);
                    double compared=s.comparisonKappa(k);
                    if (shared>=s.overlap && compared>=s.similarity) {
                        edges[i].set(j); edges[j].set(i);
                        edgeCount++;
                        writer.write(a.key.category()+"\t"+a.key.term()+"\t"+b.key.category()+"\t"+b.key.term()+"\t"+shared+"\t"+k+"\t"+compared+"\n");
                    }
                }
            }
        }
        List<BitSet> groups=seeds(edges,s.initial);
        manifest.put("distinct_seed_groups",groups.size());
        merge(groups,s.linkage);
        groups.removeIf(g->g.cardinality()<s.finalSize);
        record Group(List<DavidStatistics.Row> members,double score) {}
        var ordered=new ArrayList<Group>();
        var represented=new BitSet(n);
        for (BitSet group:groups) {
            List<DavidStatistics.Row> members = group.stream().mapToObj(rows::get).toList();
            ordered.add(new Group(members,DavidStatistics.groupScore(members)));
            represented.or(group);
        }
        ordered.sort(Comparator.comparingDouble(Group::score).reversed());
        try (var writer=Files.newBufferedWriter(out.resolve("clusters.tsv"))) {
            writer.write("cluster\tenrichment_score\tcategory\tterm\n");
            int rank=0;
            for (Group group:ordered) {
                rank++;
                for (var row:group.members)
                    writer.write(rank+"\t"+group.score+"\t"+row.key.category()+"\t"+row.key.term()+"\n");
            }
        }
        manifest.put("passing_kappa_pairs",edgeCount);
        manifest.put("kappa_comparison_precision",s.precision);
        manifest.put("final_groups",ordered.size());
        manifest.put("unclustered_terms",n-represented.cardinality());
        if (ordered.isEmpty()) warnings.add("No groups met the declared shared-gene, kappa, seed and merge criteria. Inspect chart.tsv and similarity.tsv.");
        warnings.add("Native fuzzy clustering uses the published neighbor-cohesion rule and a deterministic Jaccard merge convention. Historical server tie order and the denominator for unequal seeds were not disclosed. Validate historical assignments against the deposited report.");
    }
}
