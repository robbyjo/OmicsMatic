/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R050 residualization on one shared complete outcome/score population. */
final class ScoreTrendData {
    private ScoreTrendData() {}

    record Data(double[] pgs, double[] pheno, int omitted, List<String> adjustment) {}

    static Data read(Path input, boolean study, List<String> covariates) throws IOException {
        var names = new ArrayList<String>();
        if (study) {
            names.addAll(List.of("age","sex"));
            for (int i=1; i<=10; i++) names.add("PC"+i);
        } else names.addAll(covariates);
        if (new HashSet<>(names).size()!=names.size() || names.stream().anyMatch(
                s -> s.isBlank() || s.equals("pheno") || s.equals("pgs")))
            throw new IOException("Use distinct numerical covariates other than pheno and pgs");
        var columns = new ArrayList<>(names);
        columns.addAll(List.of("pgs","pheno"));
        var design = new ArrayList<double[]>();
        var responses = new ArrayList<double[]>();
        int omitted = 0;
        try (var table = open(input,columns.toArray(String[]::new))) {
            for (var row : table) {
                if (!row.isConsistent()) throw new IOException("Wrong column count at row "+row.getRecordNumber());
                String x = row.get("pgs"), y = row.get("pheno");
                if (x.isBlank() || y.isBlank() || x.equals("NA") || y.equals("NA")) {
                    omitted++;
                    continue;
                }
                var predictors = new double[1+names.size()+(study ? 2 : 0)];
                predictors[0] = 1;
                for (int j=0; j<names.size(); j++)
                    predictors[j+1] = number(row.get(names.get(j)),names.get(j)+" at row "+row.getRecordNumber());
                if (study) {
                    predictors[13] = predictors[1]*predictors[1];
                    predictors[14] = predictors[1]*predictors[2];
                }
                design.add(predictors);
                responses.add(new double[]{number(x,"pgs"),number(y,"pheno")});
            }
        }
        if (study) names.addAll(List.of("age^2","age*sex"));
        int n = design.size();
        if (n <= names.size()+2) throw new IOException("Too few observations for the specified covariates");
        double[][] a = design.toArray(double[][]::new);
        double[][] b = responses.toArray(double[][]::new);
        for (int j=1; j<a[0].length; j++) standardize(a,j,names.get(j-1),false);
        standardize(b,0,"pgs",false);
        standardize(b,1,"pheno",false);
        var matrix = new Array2DRowRealMatrix(a,false);
        var solver = new QRDecomposition(matrix,1e-10*Math.sqrt(n)).getSolver();
        if (!solver.isNonSingular()) throw new IOException("Remove linearly dependent covariates");
        var observed = new Array2DRowRealMatrix(b,false);
        var residuals = observed.subtract(matrix.multiply(solver.solve(observed)));
        double[][] r = residuals.getData();
        standardize(r,0,"residual pgs",true);
        standardize(r,1,"residual pheno",true);
        var scaled = new Array2DRowRealMatrix(r,false);
        return new Data(scaled.getColumn(0),scaled.getColumn(1),omitted,List.copyOf(names));
    }

    private static void standardize(double[][] data, int column, String name, boolean residual) throws IOException {
        double center = 0, ss = 0;
        int count = 0;
        for (var row : data) {
            double delta = row[column]-center;
            center += delta/(++count);
            ss += delta*(row[column]-center);
        }
        double sd = Math.sqrt(ss/(count-1));
        if (!Double.isFinite(sd) || sd <= (residual ? 1e-12 : 0))
            throw new IOException("Check scale, constant values or exact prediction for "+name);
        for (var row : data) row[column] = (row[column]-center)/sd;
    }

    static int[][] draws(Path path) throws IOException {
        var result = new ArrayList<int[]>();
        try (var reader = FollowupSupport.textReader(path)) {
            for (String line; (line=reader.readLine())!=null;) {
                String[] entries = line.split("\t",-1);
                int[] indices = new int[entries.length];
                if (!result.isEmpty() && indices.length!=result.get(0).length)
                    throw new IOException("Use the same sample size on every row of --draws");
                for (int i=0; i<indices.length; i++) indices[i] = positive(entries[i],"one-based draw index")-1;
                result.add(indices);
            }
        }
        if (result.isEmpty()) throw new IOException("Empty resampling plan");
        return result.toArray(int[][]::new);
    }

    /** Require matching labels in both axes and exactly the order of the effects table. */
    static ScoreTrend.Result gls(Path input, Path covariance) throws IOException {
        var labels = new ArrayList<String>();
        var slopes = new ArrayList<Double>();
        try (var table = open(input,"tau","slope")) {
            for (var row : table) {
                labels.add(field(row,"tau"));
                slopes.add(number(field(row,"slope"),"slope"));
            }
        }
        int start = !labels.isEmpty() && labels.get(0).equals("OLS") ? 1 : 0;
        int n = labels.size()-start;
        if (n<3) throw new IOException("Supply three or more quantile slopes");
        double[] tau = new double[n], estimates = new double[n];
        for (int i=0; i<n; i++) {
            tau[i] = number(labels.get(i+start),"tau");
            if (i>0 && !(tau[i]>tau[i-1])) throw new IOException("Use strictly increasing quantiles");
            estimates[i] = slopes.get(i+start);
        }
        try (var table = open(covariance,"tau")) {
            var header = new ArrayList<>(labels);
            header.add(0,"tau");
            if (!header.equals(table.getHeaderNames()))
                throw new IOException("Align covariance columns to the effects, including any OLS row");
            double[][] v = new double[n][n];
            int rowIndex = 0;
            for (var row : table) {
                if (rowIndex>=labels.size() || !field(row,"tau").equals(labels.get(rowIndex)))
                    throw new IOException("Align covariance row labels to the effects table");
                for (int j=0; j<labels.size(); j++) {
                    double value = number(row.get(j+1),"covariance");
                    if (rowIndex>=start && j>=start) v[rowIndex-start][j-start] = value;
                }
                rowIndex++;
            }
            if (rowIndex!=labels.size()) throw new IOException("Incomplete covariance matrix");
            return ScoreTrend.fit(tau,estimates,v);
        }
    }
}
