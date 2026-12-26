/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.stats.NumpyRandomState;
import static org.jlinalg.cli.OncodriveClustlInputs.*;
import static org.jlinalg.cli.OncodriveClustlClusters.*;

/** The concatenated coding-region profile of OncodriveCLUSTL used by IntOGen v2023. */
final class OncodriveClustl {
    private OncodriveClustl() {}

    static final String HELP = """
        intogen clustl --mutations TSV --regions TSV --reference FASTA --signature JSON --seed N --out NEW
        Test coding mutation clusters with 1,000 region-restricted simulations per eligible element.
        Supply hg38 one-based inclusive intervals, matching FASTA and flat genomic triplet weights.
        Read WARNINGS.md and eligibility.tsv before using elements_results.txt with intogen fit.
        See docs/literature/intogen/ONCODRIVECLUSTL.md for the 1.1.3 profile and assumptions.
        """;

    private static final int N = 1000;
    private static final String BASES = "ACGT";
    private static final String CGC = "Non Available";  // The original does not annotate hg38.

    static Map<String,Object> run(Map<String,String> options, Path products) throws IOException {
        long seed = Long.parseLong(FollowupSupport.required(options, "seed"));
        var master = new NumpyRandomState(seed);
        var input = IntogenCli.file(options, "mutations");
        var intervals = IntogenCli.file(options, "regions");
        var reference = IntogenCli.file(options, "reference");
        var weights = SmRegions.signature(IntogenCli.file(options, "signature"));
        var warnings = new ArrayList<String>();
        var genes = OncodriveClustlInputs.read(input, intervals, warnings);
        var rows = new ArrayList<Row>();
        long groupSeed = 0;
        int eligible = 0, tested = 0, missing = 0;
        try (var fasta = new SmRegionsReference(reference)) {
            for (Gene gene : genes) {
                Row row = new Row(gene);
                rows.add(row);
                if (gene.hits().size() < 2) continue;
                // One seed per group of 100 eligible elements, including elements without clusters.
                if (eligible++ % 100 == 0) {
                    int value;
                    do { value = master.nextInt(); } while (value == -1);
                    groupSeed = Integer.toUnsignedLong(value);
                }
                row.seed = groupSeed;
                row.calculate(fasta, weights);
                if (row.status.equals("tested")) tested++;
                if (row.status.equals("no_signature_mass")) missing++;
            }
        }
        if (missing > 0) warnings.add(missing + " element(s) skipped for zero signature mass. Check the genomic triplets and every exon in eligibility.tsv.");
        if (tested < genes.size()) warnings.add((genes.size()-tested) + " element(s) have blank P values. Review eligibility.tsv before combining.");
        if (tested == 0) warnings.add("No elements tested. Do not use this table in fit. Check mutation coverage, chromosome labels and signature weights.");
        if (rows.stream().anyMatch(r -> r.p[0] > 1))
            warnings.add("The original empirical formula can give 1.001. Use the analytical column for IntOGen.");
        warnings.add("P042 reports IntOGen v2023. This is a native calculation for the 1.1.3 triplet profile. The study installation, inputs and seed are unverified.");
        for (int i = 0; i < 3; i++) adjust(rows, i);
        write(rows, products);
        return Map.of("profile","OncodriveCLUSTL 1.1.3 hg38 region_restricted concatenate",
                "seed",seed, "simulations",N, "elements",genes.size(), "eligible",eligible,
                "tested",tested, "warnings",warnings);
    }

    /** Inverse CDF over the 3 ordered alternatives at each base, projected back to positions. */
    private record Window(int first, double[] cdf) {
        int draw(double u) {
            int lo = 0, hi = cdf.length;
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                if (cdf[mid] > u) hi = mid;
                else lo = mid + 1;
            }
            return first + lo / 3;
        }
    }

    private static Window[] background(Gene gene, SmRegionsReference fasta, double[] weights) throws IOException {
        var byExon = new HashMap<Exon,double[]>();
        boolean zero = false;
        for (Exon exon : gene.exons()) {
            // The upstream check uses 15 bases of padding on both sides, then restricts draws.
            String bases = fasta.bases(gene.chromosome(), exon.start()-16, Math.addExact(exon.end(),16));
            double[] probs = new double[Math.multiplyExact(bases.length()-2,3)];
            boolean positive = false;
            for (int i = 0; i < bases.length()-2; i++) {
                String kmer = bases.substring(i,i+3);
                if (kmer.indexOf('N') >= 0) continue;
                int j = 3*i;
                for (int alt = 0; alt < 4; alt++) if (BASES.charAt(alt) != kmer.charAt(1)) {
                    double value = SmRegions.weight(weights,kmer + ">" + BASES.charAt(alt));
                    probs[j++] = value;
                    positive |= value > 0;
                }
            }
            zero |= !positive;
            byExon.put(exon,probs);
        }
        if (zero) return null;
        Window[] windows = new Window[gene.hits().size()];
        int index = 0;
        for (Hit hit : gene.hits()) {
            Exon exon = gene.exon(hit.offset());
            int width = Math.min(31,exon.length());
            int left = Math.max(0,Math.min(exon.length()-width,hit.offset()-exon.offset()-15));
            int start = 3*(left+15);
            double[] cdf = Arrays.copyOfRange(byExon.get(exon),start,start+3*width);
            double total = 0;
            for (double v : cdf) total += v;
            if (!(total > 0) || !Double.isFinite(1/total) || !Double.isFinite(total))
                throw new IOException("Invalid signature mass in " + gene.symbol() + " window at " + gene.genomic(hit.offset()));
            double sum = 0, scale = 1/total;
            for (int i = 0; i < cdf.length; i++) cdf[i] = sum += cdf[i]*scale;
            for (int i = 0; i < cdf.length; i++) cdf[i] /= sum;
            windows[index++] = new Window(exon.offset()+left,cdf);
        }
        return windows;
    }

    // NumPy RandomState.choice(replace=False) takes a prefix of a full Fisher-Yates permutation.
    static double[] sample(double[] values, NumpyRandomState rng) {
        for (int i = values.length-1; i > 0; i--) {
            int mask = -1 >>> Integer.numberOfLeadingZeros(i);
            int j;
            do { j = rng.nextInt() & mask; } while (j > i);
            double tmp = values[i];
            values[i] = values[j];
            values[j] = tmp;
        }
        return Arrays.copyOf(values,N);
    }

    private static final class Row {
        final Gene gene;
        long seed;
        String status = "below_minimum";
        int clustered, simulated;
        double score = Double.NaN;
        final double[] p = {Double.NaN,Double.NaN,Double.NaN}, q = p.clone();
        List<Cluster> observed = List.of();
        double[] tails;

        Row(Gene gene) { this.gene = gene; }

        void calculate(SmRegionsReference fasta, double[] weights) throws IOException {
            int[] positions = new int[gene.hits().size()];
            for (int i = 0; i < positions.length; i++) {
                Hit hit = gene.hits().get(i);
                int x = gene.genomic(hit.offset());
                if (fasta.bases(gene.chromosome(),x,x).charAt(0) != hit.ref())
                    throw new IOException("REF mismatch for " + gene.symbol() + " at " + gene.chromosome() + ":" + x);
                positions[i] = hit.offset();
            }
            int[] starts = gene.exonStarts();
            int length = gene.length();
            var clusters = find(length,positions,starts);
            if (clusters.isEmpty()) {
                status = "no_cluster";
                score = 0;
                return;
            }
            Window[] windows = background(gene,fasta,weights);
            if (windows == null) {
                status = "no_signature_mass";
                return;
            }
            observed = clusters;
            score = 0;
            for (Cluster c : observed) {
                score += c.score();
                clustered += c.members().length;
            }
            double[] elements = new double[N], pooled = new double[N];
            int batch = N/(positions.length/100+1)+1;
            // Each partition restarts the same stream. Draw all replicates of one hit before the next.
            for (int offset = 0; offset < N; offset += batch) {
                var rng = new NumpyRandomState(seed);
                int size = Math.min(batch,N-offset);
                int[][] draws = new int[size][positions.length];
                for (int j = 0; j < windows.length; j++)
                    for (int i = 0; i < size; i++) draws[i][j] = windows[j].draw(rng.uniform());
                for (int i = 0; i < size; i++) {
                    for (Cluster c : find(length,draws[i],starts)) {
                        elements[offset+i] += c.score();
                        if (simulated == pooled.length) pooled = Arrays.copyOf(pooled,2*simulated);
                        pooled[simulated++] = c.score();
                    }
                }
            }
            int count = 1;
            for (double v : elements) if (v >= score) count++;
            p[0] = (double)count/N;
            var rng = new NumpyRandomState(seed);
            tails = new double[observed.size()];
            if (simulated == 0) {
                p[1] = p[2] = new OncodriveClustlKde(elements).tail(score);
                Arrays.fill(tails,1.1102230246251566e-19);
            } else {
                p[1] = new OncodriveClustlKde(sample(elements,rng)).tail(score);
                double[] scores = Arrays.copyOf(pooled,Math.max(N,simulated));
                var kde = new OncodriveClustlKde(sample(scores,rng));
                double best = -1;
                for (int i = 0; i < observed.size(); i++) {
                    double value = observed.get(i).score();
                    tails[i] = kde.tail(value);
                    if (value > best) {
                        best = value;
                        p[2] = tails[i];
                    }
                }
            }
            status = "tested";
        }
    }

    private static void adjust(List<Row> rows, int i) {
        var tested = rows.stream().filter(r -> Double.isFinite(r.p[1]))
                .sorted(Comparator.comparingDouble(r -> r.p[i])).toList();
        double next = 1;
        for (int j = tested.size()-1; j >= 0; j--) {
            Row r = tested.get(j);
            next = Math.min(next, r.p[i] / ((j+1.0)/tested.size()));
            r.q[i] = next;
        }
    }

    private static String number(double value) {
        return Double.isNaN(value) ? "" : Double.toString(value);
    }

    private static void write(List<Row> rows, Path products) throws IOException {
        rows.sort(Comparator.comparingDouble((Row r) -> r.q[1]).thenComparingDouble(r -> r.p[1])
                .thenComparingDouble(r -> -r.score));
        try (var audit = Files.newBufferedWriter(products.resolve("eligibility.tsv"));
             var genes = Files.newBufferedWriter(products.resolve("elements_results.txt"));
             var clusters = Files.newBufferedWriter(products.resolve("clusters_results.tsv"))) {
            audit.write("SYMBOL\tENSID\tTOTAL_MUT\tSEED\tSTATUS\n");
            genes.write("SYMBOL\tENSID\tCGC\tCHROMOSOME\tSTRAND\tLENGTH\tTOTAL_MUT\tCLUSTERED_MUT\tCLUSTERS\tSIM_CLUSTERS\tSCORE\tP_EMPIRICAL\tQ_EMPIRICAL\tP_ANALYTICAL\tQ_ANALYTICAL\tP_TOPCLUSTER\tQ_TOPCLUSTER\n");
            clusters.write("RANK\tSYMBOL\tENSID\tCGC\tCHROMOSOME\tSTRAND\tCOORDINATES\tMAX_COORD\tWIDTH\tN_MUT\tN_SAMPLES\tFRA_UNIQ_SAMPLES\tSCORE\tP\n");
            int rank = 0;
            for (Row r : rows) {
                rank++;
                Gene g = r.gene;
                int total = g.hits().size();
                audit.write(g.symbol()+"\t"+g.id()+"\t"+total+"\t"+(total<2 ? "" : r.seed)+"\t"+r.status+"\n");
                String label = String.join("\t",g.symbol(),g.id(),CGC,g.chromosome(),g.strand());
                boolean blank = Double.isNaN(r.score);
                genes.write(String.join("\t",label,""+g.length(),""+total,blank?"":""+r.clustered,
                        blank?"":""+r.observed.size(),r.observed.isEmpty()?"":""+r.simulated,number(r.score),
                        number(r.p[0]),number(r.q[0]),number(r.p[1]),number(r.q[1]),number(r.p[2]),number(r.q[2]))+"\n");
                List<Integer> order = new ArrayList<>();
                for (int i = 0; i < r.observed.size(); i++) order.add(i);
                order.sort(Comparator.comparingDouble((Integer i) -> r.tails[i])
                        .thenComparingDouble(i -> -r.observed.get(i).score()));
                for (int i : order) {
                    Cluster c = r.observed.get(i);
                    Exon first = g.exon(c.left()), last = g.exon(c.right());
                    String span = first.equals(last) ? "" : first.end()+";"+last.start()+",";
                    String coordinates = g.genomic(c.left())+","+span+g.genomic(c.right());
                    var samples = new HashSet<String>();
                    for (int j : c.members()) samples.add(g.hits().get(j).sample());
                    int count = c.members().length;
                    double rounded = new BigDecimal(c.score()).setScale(4,RoundingMode.HALF_EVEN).doubleValue();
                    clusters.write(String.join("\t",""+rank,label,coordinates,""+g.genomic(c.peak()),
                            ""+(c.right()-c.left()+1),""+count,""+samples.size(),""+((double)samples.size()/count),
                            ""+rounded,number(r.tails[i]))+"\n");
                }
            }
        }
    }
}
