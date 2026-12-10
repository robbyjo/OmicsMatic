/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.settest.ScoreVariantKey;

/** Residualized additive ALT dosage scores and covariance, streamed one gene at a time. */
final class ApexQtlData {
    record Variant(ScoreVariantKey key, double score, double variance) {}
    record Cohort(String name, long n, long df, double rss, Map<String,Variant> variants) {}
    record Gene(String name, String build, List<Cohort> cohorts, List<ScoreVariantKey> shared, int unionSize) {}
    private ApexQtlData() {}

    static final class Rows implements AutoCloseable {
        final OmniPathTable table;
        private final int geneColumn;
        private String[] current;
        private String previous;
        Rows(Path path) throws IOException {
            table = new OmniPathTable(path);
            try {
                geneColumn = table.column("gene");
                advance();
            } catch (RuntimeException | IOException ex) {
                table.close();
                throw ex;
            }
        }
        String gene() { return current == null ? null : current[geneColumn]; }
        String get(String name) throws IOException { return current[table.column(name)]; }
        void advance() throws IOException {
            current = table.next();
            if (current == null) return;
            String id = gene();
            if (id.isBlank() || !id.equals(id.strip()) || (previous != null && id.compareTo(previous) < 0))
                throw new IOException("Group input by nonempty gene ID in ascending lexical order: " + id);
            previous = id;
        }
        @Override public void close() throws IOException { table.close(); }
    }

    static double finite(String text, String column) throws IOException {
        double number = Double.parseDouble(text);
        if (!Double.isFinite(number)) throw new IOException("Nonfinite " + column + ": " + text);
        return number;
    }

    static Gene gene(Rows rows) throws IOException {
        String gene = rows.gene(), build = rows.get("build"), chromosome = null;
        if (build.isBlank()) throw new IOException("Specify the genome build for " + gene);
        var studies = new LinkedHashMap<String,Cohort>();
        var union = new LinkedHashMap<String,ScoreVariantKey>();
        while (gene.equals(rows.gene())) {
            String study = rows.get("study");
            if (study.isBlank() || !study.equals(study.strip()) || study.contains(","))
                throw new IOException("Use a nonempty study label without commas");
            if (!build.equals(rows.get("build"))) throw new IOException("Mismatched genome builds for " + gene);
            long n = Long.parseLong(rows.get("n")), df = Long.parseLong(rows.get("null_df"));
            double rss = finite(rows.get("null_rss"), "null_rss");
            if (n < 3 || df < 2 || df >= n || rss <= 0) throw new IOException("Require 2 <= null_df < n and positive null_rss for " + gene + "/" + study);
            Cohort cohort = studies.computeIfAbsent(study, k -> new Cohort(study,n,df,rss,new LinkedHashMap<>()));
            if (cohort.n != n || cohort.df != df || cohort.rss != rss)
                throw new IOException("All SNPs of a gene/study require the same sample mask, null_df and null_rss: " + gene + "/" + study);
            var key = ScoreVariantKey.parse(rows.get("variant"));
            if (chromosome == null) chromosome = key.chromosome();
            if (!chromosome.equals(key.chromosome())) throw new IOException("A cis gene spans multiple variant chromosomes: " + gene);
            String id = key.unorientedIdentity();
            double score = finite(rows.get("score"), "score"), variance = finite(rows.get("variance"), "variance");
            if (variance < 0 || (variance == 0 && score != 0) || Math.abs(score) > Math.sqrt(rss)*Math.sqrt(variance)*(1+1e-10))
                throw new IOException("Inconsistent score or genotype variance for " + gene + "/" + study + "/" + key);
            if (cohort.variants.putIfAbsent(id, new Variant(key,score,variance)) != null)
                throw new IOException("Duplicate or reverse-duplicate variant for " + gene + "/" + study + "/" + key);
            union.putIfAbsent(id,key);
            rows.advance();
        }
        var shared = new ArrayList<ScoreVariantKey>();
        for (var e : union.entrySet()) {
            if (studies.values().stream().allMatch(c -> c.variants.containsKey(e.getKey()))) shared.add(e.getValue());
        }
        shared.sort(Comparator.comparingLong(ScoreVariantKey::position)); // stable within multiallelic positions
        return new Gene(gene,build,List.copyOf(studies.values()),shared,union.size());
    }

    static final class Covariances {
        final double[][][] matrix;
        final BitSet[] seen;
        final boolean originalStore;
        final boolean[] failedGram;
        record Excess(String study,String variant1,String variant2,double correlation) {}
        final List<Excess> excess=new ArrayList<>();
        private final Map<String,Integer> indices = new HashMap<>();
        private final Map<String,Integer> studies = new HashMap<>();
        Covariances(Gene gene,boolean originalStore) throws IOException {
            this.originalStore=originalStore;
            failedGram=new boolean[gene.cohorts.size()];
            int p = gene.shared.size();
            if ((long)p*(p-1)/2 > Integer.MAX_VALUE) throw new IOException("The gene covariance triangle exceeds Java index limits. Reduce the cis interval.");
            long bytes=(long)(8*p+32)*p*(gene.cohorts.size()+1);
            if (bytes>Runtime.getRuntime().maxMemory()/2) throw new VariantScoreAnalysis.Unavailable(
                    "Dense covariance for "+gene.name+" needs approximately "+bytes+
                    " bytes. Increase Java -Xmx or analyze a smaller prespecified cis window");
            matrix = new double[gene.cohorts.size()][p][p];seen = new BitSet[matrix.length];
            for (int j=0;j<p;j++) indices.put(gene.shared.get(j).unorientedIdentity(),j);
            for (int s=0;s<matrix.length;s++) {
                var cohort=gene.cohorts.get(s);
                studies.put(cohort.name,s);seen[s]=new BitSet();
                for (int j=0;j<p;j++) matrix[s][j][j]=cohort.variants.get(gene.shared.get(j).unorientedIdentity()).variance;
            }
        }

        static Covariances read(Gene gene,Rows cov,boolean originalStore) throws IOException {
            var result=new Covariances(gene,originalStore);
            if (cov.gene()!=null && cov.gene().compareTo(gene.name)<0)
                throw new IOException("Covariance gene has no matching score block: "+cov.gene());
            while (gene.name.equals(cov.gene())) {
                String name=cov.get("study");Integer s=result.studies.get(name);
                if (s==null) throw new IOException("Unknown covariance study "+name+" for "+gene.name);
                var a=ScoreVariantKey.parse(cov.get("variant1"));var b=ScoreVariantKey.parse(cov.get("variant2"));
                String left=a.unorientedIdentity(),right=b.unorientedIdentity();
                if (left.equals(right)) throw new IOException("Supply each off-diagonal pair only; variances belong in scores.tsv");
                var cohort=gene.cohorts.get(s);
                Variant av=cohort.variants.get(left),bv=cohort.variants.get(right);
                if (av==null || bv==null || !a.equals(av.key) || !b.equals(bv.key))
                    throw new IOException("Covariance variant keys must match the exact local score-table orientation: "+name+" "+a+" "+b);
                double x=finite(cov.get("covariance"),"covariance");
                double bound=Math.sqrt(av.variance)*Math.sqrt(bv.variance);
                if (Math.abs(x)>bound*(1+1e-10)) {
                    if (!originalStore || bound==0) throw new IOException("Covariance exceeds the genotype Cauchy bound: "+a+" "+b);
                    result.excess.add(new Excess(name,a.toString(),b.toString(),x/bound));
                }
                Integer i=result.indices.get(left),j=result.indices.get(right);
                if (i!=null && j!=null) {
                    int hi=Math.max(i,j),lo=Math.min(i,j);
                    int index=(int)((long)hi*(hi-1)/2+lo);
                    if (result.seen[s].get(index)) throw new IOException("Duplicate covariance pair: "+name+" "+a+" "+b);
                    result.seen[s].set(index);
                    x*=gene.shared.get(i).alignmentSign(a)*gene.shared.get(j).alignmentSign(b);
                    result.matrix[s][i][j]=x;result.matrix[s][j][i]=x;
                }
                cov.advance();
            }
            int p=gene.shared.size();long expected=(long)p*(p-1)/2;
            for (int s=0;s<result.seen.length;s++) if (result.seen[s].cardinality()!=expected)
                throw new IOException("Incomplete covariance for "+gene.name+"/"+gene.cohorts.get(s).name+
                        ". Include each shared off-diagonal pair once, including explicit zeros.");
            return result;
        }
    }
}
