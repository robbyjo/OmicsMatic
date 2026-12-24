/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.*;
import java.util.stream.IntStream;
import org.jlinalg.genetics.GeneticPrincipalComponents.Marker;
import org.jlinalg.genetics.GeneticPrincipalComponents.SampleId;
import org.jlinalg.genetics.SnprelateVariantQc.*;

/**
 * Dense exact PC-AiR on preselected autosomal hard calls. The unrelated samples
 * define the frequencies, QC, trace and eigenbasis. Relatives only receive scores.
 * See GENESIS 2.42.0 R/pcair.R and SNPRelate 1.46.0 R/PCA.R, src/genPCA.cpp.
 */
public final class GenesisPcair {
    private GenesisPcair() {}

    /** One positive and one nonpositive threshold, plus unrelated-set PCA filters. */
    public record Settings(int components, double kinship, double divergence, double maf,
                           double missingRate, long maxProducts) {
        public Settings {
            if (components < 1 || components > 100 || !(kinship > 0 && kinship < .5)
                    || !Double.isFinite(divergence) || divergence > 0 || !(maf >= 0 && maf <= .5)
                    || !(missingRate >= 0 && missingRate <= 1) || maxProducts < 1)
                throw new IllegalArgumentException("Check components (1..100), kinship (0,.5), divergence <= 0, "
                        + "MAF [0,.5], missing rate [0,1] and the positive work bound");
        }
    }

    /** Kinship QC is absent when a caller provides the matrix. */
    public record Variant(Statistics unrelated, Decision pcaDecision, Optional<Decision> kingDecision) { }

    /** Rows follow genotype order. Each fitted axis is unit length on the unrelated set. */
    public static final class Result {
        private final GenesisPcairPartition.Result split;
        private final List<Variant> variants;
        private final List<String> ids;
        private final GenesisPcairPartition.Matrix matrix;
        private final double[][] scores;
        private final int[] observed;
        private final double[] values;
        private final double trace, residual;
        private final boolean[] fitted;

        private Result(GenesisPcairPartition.Result split, List<Variant> variants, List<String> ids,
                       GenesisPcairPartition.Matrix matrix, double[][] scores, int[] observed,
                       double[] values, double trace, double residual, boolean[] fitted) {
            this.split = split;
            this.variants = List.copyOf(variants);
            this.ids = ids;
            this.matrix = matrix;
            this.scores = scores;
            this.observed = observed;
            this.values = values;
            this.trace = trace;
            this.residual = residual;
            this.fitted = fitted;
        }
        /** Internal S1, S2, ... labels are one-based original sample positions. */
        public GenesisPcairPartition.Result partition() { return split; }
        public List<Variant> variants() { return variants; }
        public boolean unrelated(int i) { return fitted[i]; }
        public int observed(int i) { return observed[i]; }
        public double coordinate(int sample, int pc) { return scores[sample][pc]; }
        public double eigenvalue(int pc) { return values[pc]; }
        public double proportion(int pc) { return values[pc] / trace; }
        public double trace() { return trace; }
        public double maximumResidual() { return residual; }
        /** Matrix restored to original sample order. */
        public double[][] kinship() {
            double[][] ordered = matrix.values();
            int[] order = matrix.ids().stream().mapToInt(ids::indexOf).toArray();
            double[][] out = new double[order.length][order.length];
            for (int i=0;i<order.length;i++) for (int j=0;j<order.length;j++)
                out[order[i]][order[j]] = ordered[i][j];
            return out;
        }
    }

    /**
     * Supply either complete kinship (and optionally separate divergence) or
     * neither to compute SNPRelate KING-robust with family.id=NULL. Matrices
     * are in genotype order. An optional permutation preserves the input
     * matrix order for PC-AiR tie breaking. All ordinal arguments are zero-based.
     */
    public static Result fit(List<Marker> markers, List<SampleId> samples, double[][] calls,
                             double[][] kinship, double[][] divergence, int[] matrixOrder,
                             Settings settings) {
        Objects.requireNonNull(settings);
        int n = samples.size(), m = markers.size(), k = settings.components();
        if (n < 2 || n > 1000 || m < 1 || m > 100000 || (long)n*m > 25_000_000 || calls.length != m)
            throw new IllegalArgumentException("Use 2..1000 samples, 1..100000 variants and <=25 million cells");
        long heap = Runtime.getRuntime().maxMemory();
        long bytes = 32L*n*m + 160L*n*n + 24L*m*k + 768L*(m+n);
        if (bytes > heap/2)
            throw new IllegalArgumentException("PC-AiR storage estimate exceeds half the JVM heap. Increase heap or reduce panel");
        markers = List.copyOf(markers);
        samples = List.copyOf(samples);
        if (new HashSet<>(samples).size()!=n || markers.stream().map(Marker::id).distinct().count()!=m)
            throw new IllegalArgumentException("Use unique sample pairs and unique marker IDs");
        for (double[] row : calls) {
            if (row == null || row.length != n) throw new IllegalArgumentException("Check marker by sample dimensions");
            for (double x : row) if (x!=0 && x!=1 && x!=2 && !Double.isNaN(x))
                throw new IllegalArgumentException("Use 0, 1, 2 or NaN hard calls only");
        }
        int[] all = IntStream.range(0,n).toArray();
        int[] order = matrixOrder == null ? all : matrixOrder.clone();
        int[] sorted = order.clone();
        Arrays.sort(sorted);
        if (!Arrays.equals(all,sorted)) throw new IllegalArgumentException("Supply each sample once in matrix order");
        Decision[] kingQc = new Decision[m];
        if (kinship == null) {
            if (divergence != null || matrixOrder != null)
                throw new IllegalArgumentException("Supply kinship for a separate divergence matrix or matrix order");
            kinship = king(calls,all,kingQc,settings.maxProducts());
        }
        List<String> ids = IntStream.rangeClosed(1,n).mapToObj(i -> "S"+i).toList();
        var kin = matrix(kinship,ids,order);
        var div = divergence == null ? kin : matrix(divergence,ids,order);
        var split = GenesisPcairPartition.partition(kin,div,
                new GenesisPcairPartition.Options(settings.kinship(),settings.divergence(),null,null),
                new GenesisPcairPartition.Limits(n,32L*n*n,Math.max(1L<<20,heap/2)));
        if (split.unrelatedPairsAboveThreshold()!=0 || split.selectedSamples()!=n)
            throw new IllegalArgumentException("Check the supplied matrix. GENESIS partition left a related pair or omitted samples");
        if (k==1 && !split.related().isEmpty())
            throw new IllegalArgumentException("GENESIS 2.42.0 drops the score matrix dimensions with one PC and relatives. "
                    + "Review the requested count. A projected fit needs at least two components");
        Set<String> group = new HashSet<>(split.unrelated());
        int[] basis = IntStream.range(0,n).filter(i -> group.contains(ids.get(i))).toArray();
        if (k>=basis.length) throw new IllegalArgumentException("Request fewer PCs than the number of unrelated samples");
        var filter = new Filters(true,settings.maf(),settings.missingRate());
        var variants = new ArrayList<Variant>(m);
        var kept = new ArrayList<Marker>();
        var rows = new ArrayList<double[]>();
        var freq = new double[m];
        for (int j=0;j<m;j++) {
            var stats = stats(calls[j],basis);
            var decision = SnprelateVariantQc.decide(stats,filter);
            variants.add(new Variant(stats,decision,Optional.ofNullable(kingQc[j])));
            if (SnprelateVariantQc.selected(decision)) {
                freq[kept.size()] = stats.alleleFrequency();
                kept.add(markers.get(j));
                rows.add(calls[j]);
            }
        }
        if (kept.isEmpty()) throw new IllegalArgumentException("No markers pass QC in the unrelated subset. Review the panel and filters");
        if ((long)kept.size()*split.related().size()*k > settings.maxProducts())
            throw new IllegalArgumentException("PC-AiR projection exceeds --maximum-products. "
                    + "Review the marker count, projected sample count and requested components");
        var limits = new GeneticPrincipalComponents.Limits(m,n,n,25_000_000L,settings.maxProducts(),
                1_000_000_000L,heap/2);
        var options = new GeneticPrincipalComponents.Options(k,GeneticPrincipalComponents.Missingness.MEAN_IMPUTE,
                1e-10,1e-8,limits);
        var model = GeneticPrincipalComponents.fit(kept,samples,rows.toArray(double[][]::new),basis,
                Arrays.copyOf(freq,kept.size()),options);
        // Exact PCA uses Z'Z/M. SNPRelate uses X=sqrt(2) Z, scaled to trace U-1.
        // The scale cancels for scores and for the projection Z v / (M lambda).
        double[] gram = model.relationshipMatrix();
        double trace = 0;
        for (int i=0;i<basis.length;i++) trace += gram[i*basis.length+i];
        if (!(trace>0 && Double.isFinite(trace))) throw new IllegalArgumentException("No genotype variance in the unrelated set");
        double scale = (basis.length-1)/trace;
        double[] lambda = Arrays.copyOf(model.spectrum(),k);
        for (int j=0;j<k;j++) lambda[j] *= scale;
        double[][] scores = new double[n][k], fittedScores = model.fittedCoordinates();
        boolean[] fitted = new boolean[n];
        for (int j=0;j<basis.length;j++) {
            scores[basis[j]] = fittedScores[j];
            fitted[basis[j]] = true;
        }
        int[] observed = new int[n];
        double[][] weights = model.projectionWeights();
        for (int j=0;j<kept.size();j++) {
            double p = freq[j], sd = Math.sqrt(2*p*(1-p));
            double[] row = rows.get(j);
            for (int i=0;i<n;i++) {
                if (Double.isNaN(row[i])) continue;
                observed[i]++;
                if (fitted[i]) continue;
                double z = (row[i]-2*p)/sd;
                for (int c=0;c<k;c++) scores[i][c] += z*weights[j][c];
            }
        }
        for (double[] score:scores) for (double x:score)
            if (!Double.isFinite(x)) throw new IllegalArgumentException("Nonfinite PC-AiR projection");
        return new Result(split,variants,ids,kin,scores,observed,lambda,basis.length-1,
                scale*model.maximumEigenResidual(),fitted);
    }

    private static GenesisPcairPartition.Matrix matrix(double[][] a,List<String> ids,int[] order) {
        int n = ids.size();
        if (a.length!=n) throw new IllegalArgumentException("Matrix dimensions differ from the cohort");
        double[][] v = new double[n][n];
        for (int i=0;i<n;i++) {
            if (a[order[i]]==null || a[order[i]].length!=n)
                throw new IllegalArgumentException("Expected one square matrix row per sample");
            for (int j=0;j<n;j++) v[i][j] = a[order[i]][order[j]];
        }
        return new GenesisPcairPartition.Matrix(Arrays.stream(order).mapToObj(ids::get).toList(),v);
    }

    private static Statistics stats(double[] row,int[] members) {
        int called=0;
        long copies=0;
        for (int i:members) if (!Double.isNaN(row[i])) {
            called++;
            copies+=(long)row[i];
        }
        return SnprelateVariantQc.statistics(new Counts(members.length,called,copies),Layout.SNP_BY_SAMPLE);
    }

    private static double[][] king(double[][] calls,int[] all,Decision[] qc,long maxProducts) {
        int n=all.length, kept=0;
        for (int j=0;j<calls.length;j++) {
            qc[j]=SnprelateVariantQc.decide(stats(calls[j],all),Filters.defaults146());
            if (SnprelateVariantQc.selected(qc[j])) kept++;
        }
        if (kept==0 || (long)kept*n*(n-1)/2 > maxProducts)
            throw new IllegalArgumentException("No usable KING markers or KING work exceeds --maximum-products. Check panel and sample count");
        byte[][] rows = new byte[n][kept];
        for (int j=0,col=0;j<calls.length;j++) if (SnprelateVariantQc.selected(qc[j])) {
            for (int i=0;i<n;i++) rows[i][col] = Double.isNaN(calls[j][i]) ? -1 : (byte)calls[j][i];
            col++;
        }
        double[][] a = new double[n][n];
        for (int i=0;i<n;i++) {
            a[i][i]=SnprelateKingRobust.DIAGONAL_KINSHIP;
            for (int j=0;j<i;j++) {
                int joint=0, both=0, opp=0, first=0, second=0;
                for (int t=0;t<kept;t++) {
                    int x=rows[i][t], y=rows[j][t];
                    if (x<0 || y<0) continue;
                    joint++;
                    if (x==1 && y==1) both++;
                    else if (x==1) first++;
                    else if (y==1) second++;
                    else if (x!=y) opp++;
                }
                var pair = SnprelateKingRobust.estimate(new KingRobustKinship.Counts(joint,both,opp,first,second),
                        SnprelateKingRobust.Context.BETWEEN_OR_SINGLETONS);
                if (!Double.isFinite(pair.kinship()))
                    throw new IllegalArgumentException("Undefined KING-robust kinship at sample rows "+(j+1)+" and "+(i+1)
                            +". Check joint calls and heterozygosity. No missing pair is filled");
                a[i][j]=a[j][i]=pair.kinship();
            }
        }
        return a;
    }
}
