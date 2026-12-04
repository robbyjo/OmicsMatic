/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import jdistlib.Normal;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;

final class EasyQcDiagnostics {
    private EasyQcDiagnostics() {}
    private static final double LOG_TEN = Math.log(10);

    static double minusLog10Wald(double beta, double se) {
        double lowerLog = Normal.cumulative(-Math.abs(beta/se),0,1,true,true);
        return -(Math.log(2)+lowerLog)/LOG_TEN;
    }
    static void write(Path dir, List<String> studies) throws IOException {
        List<String> summaries = Files.readAllLines(dir.resolve("cohorts.tsv"));
        if (summaries.size() != studies.size()+1 || !summaries.get(0).equals("study\tn\tinput_rows\tretained\texcluded"))
            throw new IOException("Incomplete cohort summary");
        try (var cohort = Files.newBufferedWriter(dir.resolve("se-n.tsv"))) {
            cohort.write("study\tn\tsqrt_n\tvariants\tmedian_se\tinverse_median_se\n");
            for (int i=0;i<studies.size();i++) {
                String[] summary=summaries.get(i+1).split("\t",-1);
                Path study = dir.resolve(String.format(Locale.ROOT,"study-%03d",i+1));
                int count = Integer.parseInt(summary[3]);
                if (!summary[0].equals(studies.get(i)) || count+Long.parseLong(summary[4])!=Long.parseLong(summary[2]))
                    throw new IOException("Cohort counts or order changed");
                double[] se = new double[count];
                try (var input=Files.newBufferedReader(study.resolve("harmonized.tsv"));
                     var diagnostics=Files.newBufferedWriter(study.resolve("diagnostics.tsv"))) {
                    String expected="rowid\tid\tEA\tOA\tBETA\tSE\tP\tEAF\tRA\tRO\tRF\tSTRAND\tchr\tpos\tINFO";
                    if (!expected.equals(input.readLine())) throw new IOException("Unexpected harmonized columns");
                    diagnostics.write("rowid\tid\tz\tminus_log10_reported_p\tminus_log10_wald_p\teaf\treference_af\tabs_difference\tover_0.2\n");
                    int j=0;
                    for (String row; (row=input.readLine())!=null;) {
                        String[] v=row.split("\t",-1);
                        if (v.length!=15 || j>=count) throw new IOException("Unexpected harmonized row");
                        double beta=Double.parseDouble(v[4]), stderr=Double.parseDouble(v[5]), p=Double.parseDouble(v[6]);
                        double eaf=Double.parseDouble(v[7]), ref=Double.parseDouble(v[10]);
                        if (!(Double.isFinite(beta) && Double.isFinite(stderr) && stderr>0 && p>=0 && p<=1 &&
                              eaf>=0 && eaf<=1 && ref>=0 && ref<=1)) throw new IOException("Invalid harmonized statistic for "+v[1]);
                        se[j++]=stderr;
                        double difference=Math.abs(eaf-ref);
                        diagnostics.write(String.join("\t",v[0],v[1],Double.toString(beta/stderr),Double.toString(-Math.log10(p)),
                            Double.toString(minusLog10Wald(beta,stderr)),v[7],v[10],Double.toString(difference),
                            Boolean.toString(difference>0.2)));
                        diagnostics.newLine();
                    }
                    if (j!=count) throw new IOException("Harmonized row count differs");
                }
                Arrays.sort(se);
                double median=count==0 ? Double.NaN : se[(count-1)/2]/2 + se[count/2]/2;
                cohort.write(String.join("\t",summary[0],summary[1],Double.toString(Math.sqrt(Long.parseLong(summary[1]))),
                    summary[3],count==0?"NA":Double.toString(median),count==0?"NA":Double.toString(1/median)));
                cohort.newLine();
            }
        }
    }
}
