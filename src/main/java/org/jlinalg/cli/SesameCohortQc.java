/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.Deseq2IndependentFiltering;

/** Explicit adverse-tail interpretation of the P086 three-metric sample QC rule. */
final class SesameCohortQc {
    private record Row(String sample, double missing, double intensity, double success) {}

    static int evaluate(Path table, String measure, Path result) throws IOException {
        if (!Set.of("nonmissing","detection").contains(measure))
            throw new IOException("--qc-success must be nonmissing or detection");
        List<Row> rows = new ArrayList<>();
        Set<String> samples = new HashSet<>();
        try (var reader = Files.newBufferedReader(table)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Empty QC table");
            List<String> fields = Arrays.asList(header.split("\\t",-1));
            if (new HashSet<>(fields).size()!=fields.size()) throw new IOException("Duplicate QC column");
            String failedField = measure.equals("detection") ? "num_nondt" : "num_na";
            for (String key : List.of("sample","num_na","mean_intensity","num_probes",failedField))
                if (!fields.contains(key)) throw new IOException("Missing QC field " + key);
            String line;
            while ((line=reader.readLine())!=null) {
                String[] v = line.split("\\t",-1);
                if (v.length!=fields.size()) throw new IOException("QC row width differs from header");
                String id=v[fields.indexOf("sample")];
                if (id.isBlank() || !samples.add(id)) throw new IOException("Blank or duplicate sample: "+id);
                double total=number(v[fields.indexOf("num_probes")]);
                double missing=number(v[fields.indexOf("num_na")]);
                double failed=number(v[fields.indexOf(failedField)]);
                if (total<=0 || total!=Math.rint(total) && Double.isFinite(total) ||
                        invalidCount(missing,total) || invalidCount(failed,total)) throw new IOException("Invalid probe count for "+id);
                rows.add(new Row(id,missing,number(v[fields.indexOf("mean_intensity")]),1-failed/total));
            }
        }
        if (rows.isEmpty()) throw new IOException("QC table has no samples");
        double m=threshold(rows.stream().mapToDouble(Row::missing).toArray(),0.95);
        double i=threshold(rows.stream().mapToDouble(Row::intensity).toArray(),0.05);
        double s=threshold(rows.stream().mapToDouble(Row::success).toArray(),0.05);
        int unknown=0;
        try (var writer=Files.newBufferedWriter(result)) {
            writer.write("sample\tsuccess_measure\tsuccess_fraction\tnum_na_q95\tintensity_q05\tsuccess_q05\tdecision\n");
            for (Row r : rows) {
                String decision;
                if (!(Double.isFinite(r.missing) && Double.isFinite(r.intensity) && Double.isFinite(r.success))) {
                    decision="unassessable"; unknown++;
                } else decision=r.missing>m && r.intensity<i && r.success<s ? "exclude" : "retain";
                writer.write(String.join("\t",r.sample,measure,format(r.success),format(m),format(i),format(s),decision)+"\n");
            }
        }
        return unknown;
    }

    private static double threshold(double[] x, double p) {
        double[] finite=Arrays.stream(x).filter(Double::isFinite).toArray();
        return finite.length==0 ? Double.NaN : Deseq2IndependentFiltering.quantile7(finite,p);
    }
    private static boolean invalidCount(double n,double total) {
        return Double.isFinite(n) && (n<0 || n!=Math.rint(n) || n>total);
    }
    private static String format(double value) { return Double.isNaN(value) ? "NA" : Double.toString(value); }
    private static double number(String v) throws IOException {
        if (v.isBlank() || v.equals("NA") || v.equals("NaN")) return Double.NaN;
        double n=Double.parseDouble(v);
        if (!Double.isFinite(n)) throw new IOException("Nonfinite QC input: "+v);
        return n;
    }
}
