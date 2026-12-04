/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.textReader;

/** Intercept and one continuous predictor, matching the unweighted fixed-effect variancePartition calculation. */
final class SinglePredictorFractions {
    private SinglePredictorFractions() {}

    private static double parse(String field) throws IOException {
        if (field.isBlank() || field.equals("NA") || field.equals("NaN")) return Double.NaN;
        try {
            double v=Double.parseDouble(field);
            if (Double.isFinite(v)) return v;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a finite number or NA, found "+field);
    }

    static int write(Path matrix, Path metadata, String predictor, boolean logAge, Path out) throws IOException {
        Map<String,Double> ages=new LinkedHashMap<>();
        try (var in=textReader(metadata)) {
            List<String> columns=header(in,"sample");
            int col=columns.indexOf(predictor);
            if (col<1) throw new IOException("Unknown numeric predictor "+predictor);
            for (String line; (line=in.readLine())!=null;) {
                String[] row=line.split("\t",-1);
                if (row.length!=columns.size() || row[0].isBlank() || ages.containsKey(row[0]))
                    throw new IOException("Invalid or duplicate metadata row.");
                double v=parse(row[col]);
                if (logAge && v<=-1) throw new IOException("log2p1 requires predictor values greater than -1.");
                ages.put(row[0],logAge ? Math.log1p(v)/Math.log(2) : v);
            }
        }
        int unavailable=0;
        try (var in=textReader(matrix); var table=Files.newBufferedWriter(out)) {
            List<String> columns=header(in,"feature");
            List<String> samples=columns.subList(1,columns.size());
            if (!ages.keySet().equals(new HashSet<>(samples))) throw new IOException("Matrix and metadata sample IDs differ.");
            double[] x=samples.stream().mapToDouble(ages::get).toArray();
            double[] y=new double[x.length];
            var seen=new HashSet<String>();
            table.write("feature\tn\tpredictor_fraction\tResiduals\n");
            for (String line; (line=in.readLine())!=null;) {
                String[] row=line.split("\t",-1);
                if (row.length!=columns.size() || row[0].isBlank() || !seen.add(row[0])) throw new IOException("Invalid or duplicate matrix row.");
                int n=0; double mx=0, my=0;
                for (int i=0;i<x.length;i++) {
                    y[i]=parse(row[i+1]);
                    if (!Double.isNaN(x[i]) && !Double.isNaN(y[i])) {
                        n++; mx+=(x[i]-mx)/n; my+=(y[i]-my)/n;
                    }
                }
                double xx=0,xy=0;
                for (int i=0;i<x.length;i++) if (!Double.isNaN(x[i]) && !Double.isNaN(y[i])) {
                    xx+=(x[i]-mx)*(x[i]-mx); xy+=(x[i]-mx)*(y[i]-my);
                }
                double slope=xy/xx, modeled=xx*slope*slope, residual=0;
                for (int i=0;i<x.length;i++) if (!Double.isNaN(x[i]) && !Double.isNaN(y[i])) {
                    double e=(y[i]-my)-slope*(x[i]-mx);
                    residual+=e*e;
                }
                double total=modeled+residual;
                table.write(row[0]+"\t"+n+"\t");
                if (n<3 || !(xx>0) || !(total>0) || !Double.isFinite(total)) {
                    table.write("NA\tNA\n"); unavailable++;
                } else table.write((modeled/total)+"\t"+(residual/total)+"\n");
            }
            if (seen.isEmpty()) throw new IOException("Empty feature matrix.");
        }
        return unavailable;
    }

    private static List<String> header(BufferedReader reader,String id) throws IOException {
        String line=reader.readLine();
        if (line==null) throw new IOException("Empty "+id+" table.");
        List<String> h=Arrays.asList(line.split("\t",-1));
        if (h.size()<2 || !h.get(0).equals(id) || h.stream().anyMatch(String::isBlank) || new HashSet<>(h).size()!=h.size())
            throw new IOException("Expected unique tab-separated columns beginning with "+id);
        return h;
    }
}
