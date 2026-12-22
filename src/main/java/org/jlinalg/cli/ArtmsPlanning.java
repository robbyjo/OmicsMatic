/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Companion tables for one artMS contrast with distinct subjects and one run apiece. */
final class ArtmsPlanning {
    private static final double FDR = .05;
    private ArtmsPlanning() {}

    static void write(Path dir, List<MsstatsDdaData.Run> runs, Map<String,Object> manifest,
                      List<String> warnings) throws IOException {
        String[] groups = runs.stream().map(MsstatsDdaData.Run::group).distinct().toArray(String[]::new);
        if (groups.length != 2) throw new IOException("Both contrast groups must have usable evidence");
        String[] columns = new String[runs.size()+1];
        columns[0] = "Protein";
        for (int i=0; i<runs.size(); i++) columns[i+1] = runs.get(i).group()+"_"+runs.get(i).subject();
        if (Set.copyOf(Arrays.asList(columns)).size()!=columns.length || List.of(groups).contains("Protein"))
            throw new IOException("Ambiguous sample or group headers. Rename the affected subjects or groups");
        var variance = new ArrayList<Double>();
        try (var source = PhmTables.open(dir.resolve("protein-runs.tsv"),"Protein","LogIntensities");
             var samples = output(dir,"sample-quantification.tsv",columns);
             var estimates = output(dir,"group-quantification.tsv","Protein",groups[0],groups[1]);
             var qc = output(dir,"model-qc.tsv","RUN","Protein","ABUNDANCE","originalRUN","GROUP","SUBJECT",
                     "TotalGroupMeasurements","NumMeasuredFeature","MissingPercentage","more50missing",
                     "NumImputedFeature","residuals","fitted")) {
            // The native writer emits contiguous protein blocks. Retain one block at a time.
            var iterator = source.iterator();
            CSVRecord row = iterator.hasNext() ? iterator.next() : null;
            while (row != null) {
                String protein = row.get("Protein");
                var block = new ArrayList<CSVRecord>();
                Object[] sample = new Object[columns.length];
                Arrays.fill(sample,"NA");
                sample[0] = protein;
                var stats = new DoubleSummaryStatistics[]{new DoubleSummaryStatistics(),new DoubleSummaryStatistics()};
                double[][] values = new double[2][runs.size()];
                do {
                    double value = Double.parseDouble(row.get("LogIntensities"));
                    int group = groups[0].equals(row.get("GROUP")) ? 0 : 1;
                    sample[Integer.parseInt(row.get("RUN"))] = value;
                    values[group][(int)stats[group].getCount()] = value;
                    stats[group].accept(value);
                    block.add(row);
                    row = iterator.hasNext() ? iterator.next() : null;
                } while (row != null && protein.equals(row.get("Protein")));
                samples.printRecord(sample);
                estimates.printRecord(protein,median(values[0],stats[0]),median(values[1],stats[1]));
                boolean fitted = stats[0].getCount()>0 && stats[1].getCount()>0;
                double ss = 0;
                for (var entry : block) {
                    Object[] record = Arrays.copyOf(entry.values(),13,Object[].class);
                    double mean = stats[groups[0].equals(entry.get("GROUP")) ? 0 : 1].getAverage();
                    double residual = Double.parseDouble(entry.get("LogIntensities")) - mean;
                    record[11] = fitted ? residual : "NA";
                    record[12] = fitted ? mean : "NA";
                    qc.printRecord(record);
                    ss += residual*residual;
                }
                if (fitted && block.size()>2) variance.add(ss/(block.size()-2));
            }
        }
        double[] values = variance.stream().mapToDouble(Double::doubleValue).toArray();
        double median = values.length==0 ? Double.NaN : MsstatsPolish.median(values,values.length);
        manifest.put("design_variance_proteins",values.length);
        if (!(median>0) || !Double.isFinite(median)) {
            manifest.put("design_tables","omitted");
            warnings.add("Skipped experiment-power.tsv and sample-size.tsv. The median residual variance "
                    + "is zero or unavailable. Inspect replication and constant intensities before planning a study.");
            return;
        }
        manifest.put("design_tables","written");
        manifest.put("median_residual_variance",median);
        design(dir,median,warnings);
    }

    private static Object median(double[] values, DoubleSummaryStatistics stats) {
        return stats.getCount()==0 ? "NA" : MsstatsPolish.median(values,(int)stats.getCount());
    }

    // MSstats designSampleSize uses a 99:1 null to alternative ratio and signed log2 FC.
    private static double critical(double power) {
        double alpha = power*FDR/(1+(1-FDR)*99);
        return Normal.quantile(1-alpha/2,0,1,true,false)+Normal.quantile(power,0,1,true,false);
    }

    private static Object cv(double variance, double n, double fc) {
        return n==0 ? "Inf" : Math.rint(1000*(2*variance/n/fc))/1000;
    }

    private static void design(Path dir, double variance, List<String> warnings) throws IOException {
        double[] grid = new double[100];
        for (int j=1;j<100;j++) grid[j] = critical(j/100.0);
        String[] header = {"desiredFC","numSample","FDR","power","CV"};
        int small = 0;
        try (var power = output(dir,"experiment-power.tsv",header);
             var size = output(dir,"sample-size.tsv",header)) {
            for (int n=2;n<=5;n++) for (int i=0;i<=56;i++) {
                double fc = .58+.025*i;
                double target = Math.log(fc)/Math.log(2)/Math.sqrt(2*variance/n);
                int best = 1;
                for (int j=2;j<100;j++) {
                    if (Math.abs(grid[j]-target)<Math.abs(grid[best]-target)) best = j;
                }
                power.printRecord(fc,n,FDR,best/100.0,cv(variance,n,fc));
            }
            for (double p : new double[]{.95,.9,.8}) for (int i=0;i<=56;i++) {
                double fc = .58+.025*i;
                double ratio = Math.log(fc)/Math.log(2)/critical(p);
                double n = Math.rint(2*variance/(ratio*ratio));
                if (n<2) small++;
                size.printRecord(fc,n,FDR,p,cv(variance,n,fc));
            }
        }
        warnings.add("Reference design tables use signed log2 fold changes and a discrete power grid. "
                + "Review variance and replication assumptions before planning a study."
                + (small==0 ? "" : " Disregard "+small+" sample sizes below two and any associated infinite CVs."));
    }
}
