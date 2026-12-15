/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import org.jlinalg.enrichment.FumaGeneSetEnrichment;
import org.jlinalg.enrichment.FumaGeneSetEnrichment.Adjustment;
import org.jlinalg.cli.GeneOverlapInputs.NamedSet;

final class GeneOverlapMatrix {
    private GeneOverlapMatrix() {}

    static void run(String mode, Map<String,String> options, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        if (!options.containsKey("sets-a")) throw new VariantScoreAnalysis.Unavailable("Supply --sets-a with set and gene columns");
        List<NamedSet> a = GeneOverlapInputs.read(GgdistData.file(options,"sets-a",manifest));
        boolean self = !options.containsKey("sets-b");
        boolean pair = mode.equals("pair");
        if (pair && self) throw new IOException("Provide --sets-b for a pair comparison");
        List<NamedSet> b = self ? a : GeneOverlapInputs.read(GgdistData.file(options,"sets-b",manifest));
        if (pair && (a.size()!=1 || b.size()!=1)) throw new IOException("Pair mode requires exactly one named set on each axis");
        if (self && a.size()<2) throw new IOException("A self comparison requires at least two sets");
        var rows = self ? a.subList(0,a.size()-1) : a;
        var columns = self ? b.subList(1,b.size()) : b;
        int genome = GeneOverlapInputs.genomeSize(options,warnings);
        int cells = Math.multiplyExact(rows.size(),columns.size());
        double[] p = new double[cells], odds = new double[cells], jaccard = new double[cells];
        int[] counts = new int[cells], unions = new int[cells];
        Arrays.fill(p,1.0);
        int tested = 0;
        try (var summary = VariantScoreAnalysis.output(dir,"overlaps.tsv","set_a","set_b","size_a","size_b",
                     "intersection","union","neither","a_only","b_only","jaccard","odds_ratio","p_value");
             var members = VariantScoreAnalysis.output(dir,"intersections.tsv","set_a","set_b","gene")) {
            for (int c=0; c<columns.size(); c++) {
                var right = columns.get(c);
                int limit = self ? c+1 : rows.size();
                for (int r=0; r<limit; r++) {
                    var left = rows.get(r);
                    var result = GeneOverlapNative.test(left.genes(),right.genes(),genome);
                    summary.printRecord(left.name(),right.name(),result.sizeA(),result.sizeB(),result.both(),
                            result.union().size(),result.neither(),result.onlyA(),result.onlyB(),
                            result.jaccard(),format(result.oddsRatio()),result.pValue());
                    for (String gene : result.intersection()) members.printRecord(left.name(),right.name(),gene);
                    int index = c*rows.size()+r;
                    p[index] = result.pValue();
                    odds[index] = result.oddsRatio();
                    jaccard[index] = result.jaccard();
                    counts[index] = result.both();
                    unions[index] = result.union().size();
                    tested++;
                }
            }
        }
        manifest.put("genome_size",genome);
        manifest.put("tested_pairs",tested);
        manifest.put("comparison",self ? "self" : mode);
        if (pair) return;
        write(dir,"p-values.tsv",rows,columns,i -> format(p[i]));
        write(dir,"odds-ratios.tsv",rows,columns,i -> format(odds[i]));
        write(dir,"jaccard.tsv",rows,columns,i -> format(jaccard[i]));
        write(dir,"counts.tsv",rows,columns,i -> Integer.toString(counts[i]));
        write(dir,"union-counts.tsv",rows,columns,i -> Integer.toString(unions[i]));
        if (options.containsKey("adjust")) {
            String method = options.get("adjust");
            double[] adjusted = adjusted(p,rows.size(),columns.size(),self,tested,method);
            write(dir,"adjusted-p-values.tsv",rows,columns,i -> format(adjusted[i]));
            manifest.put("p_adjust_method",method);
        }
    }

    private static String format(double value) {
        return value==Double.POSITIVE_INFINITY ? "Inf" : Double.toString(value);
    }

    private static void write(Path dir, String name, List<NamedSet> rows, List<NamedSet> columns,
                              java.util.function.IntFunction<String> field) throws IOException {
        String[] header = new String[columns.size()+1];
        header[0] = "set_a";
        for (int c=0; c<columns.size(); c++) header[c+1] = columns.get(c).name();
        try (var table = VariantScoreAnalysis.output(dir,name,header)) {
            Object[] record = new Object[header.length];
            for (int r=0; r<rows.size(); r++) {
                record[0] = rows.get(r).name();
                for (int c=0; c<columns.size(); c++) record[c+1] = field.apply(c*rows.size()+r);
                table.printRecord(record);
            }
        }
    }

    private static double[] adjusted(double[] p, int rows, int cols, boolean self, int tested, String method) {
        if (method.equals("none")) return p;
        Adjustment correction = switch (method) {
            case "BH","fdr" -> Adjustment.BH;
            case "BY" -> Adjustment.BY;
            case "holm" -> Adjustment.HOLM;
            case "hochberg" -> Adjustment.SIMES_HOCHBERG;
            case "hommel" -> Adjustment.HOMMEL;
            case "bonferroni" -> Adjustment.BONFERRONI;
            default -> throw new IllegalArgumentException("Choose a stats::p.adjust method for --adjust");
        };
        int[] indices = new int[tested];
        double[] logP = new double[tested];
        int k = 0;
        for (int c=0; c<cols; c++) {
            for (int r=0; r<(self ? c+1 : rows); r++) {
                int index = c*rows+r;
                indices[k] = index;
                logP[k++] = Math.log(p[index]);
            }
        }
        double[] q = FumaGeneSetEnrichment.adjustLog(logP,correction,Long.MAX_VALUE);
        double[] result = p.clone();
        for (int i=0; i<q.length; i++) result[indices[i]] = Math.exp(q[i]);
        return result;
    }
}
