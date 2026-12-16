/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.settest.PascalSumStatistic;

final class PascalGeneSum {
    private PascalGeneSum() {}

    private static final class Rows implements AutoCloseable {
        final BufferedReader reader;
        final Map<String,Integer> columns;
        String[] row;
        Rows(Path file, String... required) throws IOException {
            reader=FollowupSupport.textReader(file);
            try {
                columns=PascalNative.header(reader.readLine(),required);
                next();
            } catch (IOException | RuntimeException ex) {
                reader.close();
                throw ex;
            }
        }
        String get(String col) {return row[columns.get(col)];}
        boolean at(String gene) {return row!=null && get("gene_id").equals(gene);}
        void next() throws IOException {
            String s=reader.readLine();
            row=s==null?null:s.split("\\t",-1);
            if (row!=null && row.length!=columns.size()) throw new IOException("Wrong number of SNP or LD fields");
        }
        public void close() throws IOException {reader.close();}
    }

    static void run(Map<String,String> opt, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        var seen=new HashSet<String>();
        int failures=0, unavailableStable=0, historicalFallbacks=0;
        try (var snps=new Rows(PascalNative.input(opt,"variants"),"gene_id","variant_id","pvalue");
             var ld=new Rows(PascalNative.input(opt,"ld"),"gene_id","variant1","variant2","r");
             var table=VariantScoreAnalysis.output(out,"genes.tsv","gene_id","pvalue","snps","sum_chi_square","retained_eigenvalues","method","stable_upper_pvalue","stable_method")) {
            while (snps.row!=null) {
                String gene=snps.get("gene_id");
                if (gene.isBlank()||!seen.add(gene)) throw new IOException("Group variant and LD rows by unique nonblank gene ID in the same order: "+gene);
                var index=new LinkedHashMap<String,Integer>();
                var probabilities=new ArrayList<Double>();
                while (snps.at(gene)) {
                    String variant=snps.get("variant_id");
                    if (variant.isBlank() || index.putIfAbsent(variant,index.size())!=null)
                        throw new IOException("Blank or repeated variant in "+gene);
                    probabilities.add(FollowupSupport.finite(snps.get("pvalue"),"SNP pvalue"));
                    snps.next();
                }
                int n=index.size();
                // Account for input plus the dense matrices allocated by the real eigensolver.
                if (64.0*n*n>Runtime.getRuntime().maxMemory())
                    throw new IOException("Insufficient Java heap for dense LD of "+n+" variants in "+gene);
                double[][] corr=new double[n][n];
                for (int i=0;i<n;i++) {Arrays.fill(corr[i],Double.NaN);corr[i][i]=1;}
                long distinct=0;
                while (ld.at(gene)) {
                    Integer a=index.get(ld.get("variant1")),b=index.get(ld.get("variant2"));
                    if (a==null || b==null) throw new IOException("LD names an unlisted variant in "+gene);
                    double r=FollowupSupport.finite(ld.get("r"),"LD correlation");
                    if (Math.abs(r)>1) throw new IOException("LD correlation outside [-1,1] in "+gene);
                    if (Double.isNaN(corr[a][b])) distinct++;
                    else if(corr[a][b]!=r) throw new IOException("Conflicting duplicate or diagonal LD entry in "+gene);
                    corr[a][b]=corr[b][a]=r;
                    ld.next();
                }
                if (distinct!=(long)n*(n-1)/2) throw new IOException("Supply every off-diagonal LD pair for "+gene+" in variant group order");
                double[] ps=probabilities.stream().mapToDouble(Double::doubleValue).toArray();
                var score=PascalSumStatistic.score(ps,corr);
                if (!Double.isFinite(score.pvalue())) failures++;
                if (!Double.isFinite(score.stablePvalue())) unavailableStable++;
                if (score.method().equals("DAVIES_LOWPRECISION_FAREBROTHER_FAIL")) historicalFallbacks++;
                table.printRecord(gene,Double.isFinite(score.pvalue())?score.pvalue():"NA",n,score.statistic(),
                        score.retainedEigenvalues(),score.method(),
                        Double.isFinite(score.stablePvalue())?score.stablePvalue():"NA",score.stableMethod());
            }
            if (ld.row!=null) throw new IOException("Unmatched LD group or different LD group order: "+ld.get("gene_id"));
        }
        if (seen.isEmpty()) throw new IOException("No gene-specific variant groups supplied");
        if (failures>0) warnings.add(failures+" gene(s) failed the original Davies/Farebrother calculation. Their pvalue is NA. Inspect the LD matrix and rerun the original for its diagnostic.");
        if (historicalFallbacks>0) warnings.add(historicalFallbacks+" gene(s) used Pascal's numerical fallback value 1e-12 after Farebrother failed. Inspect the method and stable tail before interpretation.");
        if (unavailableStable>0) warnings.add(unavailableStable+" gene(s) lacked a converged independently evaluated tail. Their stable_upper_pvalue is NA. The Pascal score and method remain in the same row.");
        manifest.put("gene_count",seen.size());manifest.put("unavailable_gene_scores",failures);
        manifest.put("eigenvalue_residual_fraction",0.0001);
    }
}
