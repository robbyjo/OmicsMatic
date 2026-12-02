/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;

/** Dense, cold-start soft-thresholded SVD for a single nuclear-norm penalty. */
final class SoftImputeSvd {
    private record Factors(double[][] u, double[] d, double[][] v) {
        double prediction(int row, int col) {
            double sum = 0;
            for (int k = 0; k < d.length; k++) sum += u[row][k] * d[k] * v[col][k];
            return sum;
        }
    }
    private SoftImputeSvd() {}

    private static Factors shrink(double[][] x, int rank, double lambda) {
        var decomposition = new SingularValueDecomposition(new Array2DRowRealMatrix(x, true));
        double[] d = Arrays.copyOf(decomposition.getSingularValues(), rank);
        for (int k = 0; k < rank; k++) d[k] = Math.max(d[k] - lambda, 0);
        return new Factors(decomposition.getU().getSubMatrix(0, x.length-1, 0, rank-1).getData(), d,
                decomposition.getV().getSubMatrix(0, x[0].length-1, 0, rank-1).getData());
    }

    static String run(Map<String,String> cfg, Path dir) throws IOException {
        Path input = Path.of(cfg.get("input"));
        var data = DelimitedData.read(input);
        int idCol = data.column(cfg.get("id-column"));
        var names = new ArrayList<>(data.header());
        names.remove(idCol);
        int n = data.rows().size(), p = names.size();
        if (n < 2 || p < 2) throw new IOException("Require at least two participants and two traits");
        var ids = new ArrayList<String>();
        var seen = new HashSet<String>();
        double[][] x = new double[n][p];
        int missing = 0;
        boolean[][] absent = new boolean[n][p];
        for (int i = 0; i < n; i++) {
            var row = data.rows().get(i);
            String id = row[idCol];
            if (id.isBlank() || !seen.add(id)) throw new IOException("Duplicate or empty participant ID");
            ids.add(id);
            for (int j = 0; j < p; j++) {
                String cell = row[j < idCol ? j : j+1];
                absent[i][j] = cell.isEmpty();
                if (absent[i][j]) missing++;
                else x[i][j] = FollowupSupport.finite(cell,names.get(j));
            }
        }
        double[] centers = new double[p], scales = new double[p];
        Arrays.fill(scales,1);
        boolean standard = Boolean.parseBoolean(cfg.get("standardize"));
        if (standard) for (int j = 0; j < p; j++) {
            double m = 0, ss = 0;
            int count = 0;
            for (int i = 0; i < n; i++) if (!absent[i][j]) {
                double delta = x[i][j] - m;
                m += delta / ++count;
                ss += delta * (x[i][j] - m);
            }
            double sd = Math.sqrt(ss/(count-1));
            if (count < 2 || !(sd > 0) || !Double.isFinite(sd)) throw new IOException("Cannot standardize " + names.get(j));
            centers[j] = m;
            scales[j] = sd;
            for (int i = 0; i < n; i++) if (!absent[i][j]) x[i][j] = (x[i][j] - m) / sd;
        }
        double lambda = Double.parseDouble(cfg.get("lambdas")), tolerance = Double.parseDouble(cfg.get("tolerance"));
        int requested = Integer.parseInt(cfg.get("rank")), rank = Math.min(requested, Math.min(n,p)-1);
        int limit = Integer.parseInt(cfg.get("max-iterations")), iterations = 0;
        Factors f = shrink(x,rank,lambda);
        double ratio = 1;
        while (ratio > tolerance && iterations < limit) {
            iterations++;
            var old = f;
            for (int i = 0; i < n; i++) for (int j = 0; j < p; j++)
                if (absent[i][j]) x[i][j] = old.prediction(i,j);
            f = shrink(x,rank,lambda);
            // Squared change of the two low-rank matrices divided by the old squared Frobenius norm.
            double diff = 0, norm = 0;
            for (double d : old.d) norm += d*d;
            for (int i = 0; i < n; i++) for (int j = 0; j < p; j++) {
                double delta = f.prediction(i,j) - old.prediction(i,j);
                diff += delta*delta;
            }
            ratio = diff / Math.max(norm,1e-9);
            if (!Double.isFinite(ratio)) throw new IOException("Nonfinite relative change in fitted SVD");
        }
        int positive = (int) Arrays.stream(f.d).filter(d -> d>0).count();
        int width = Math.min(positive+1,rank);
        var factors = new ArrayList<String>();
        for (int k = 0; k < width; k++) factors.add("factor_"+(k+1));
        try (var out = Files.newBufferedWriter(dir.resolve("completed.csv"))) {
            row(out,cfg.get("id-column"),names);
            for (int i=0; i<n; i++) {
                for (int j=0; j<p; j++) if (absent[i][j]) x[i][j]=f.prediction(i,j);
                numeric(out,ids.get(i),x[i],p);
            }
        }
        try (var u = Files.newBufferedWriter(dir.resolve("participants.csv"));
             var v = Files.newBufferedWriter(dir.resolve("traits.csv"));
             var d = Files.newBufferedWriter(dir.resolve("singular-values.csv"));
             var scale = Files.newBufferedWriter(dir.resolve("scale.csv"))) {
            row(u,cfg.get("id-column"),factors); row(v,"trait",factors);
            d.write("factor,singular_value\n"); scale.write("trait,center,scale\n");
            for (int i=0;i<n;i++) numeric(u,ids.get(i),f.u[i],width);
            for (int j=0;j<p;j++) {
                numeric(v,names.get(j),f.v[j],width);
                numeric(scale,names.get(j),new double[]{centers[j],scales[j]},2);
            }
            for (int k=0;k<width;k++) d.write((k+1)+","+f.d[k]+"\n");
        }
        Files.writeString(dir.resolve("fit.csv"),"lambda,positive_rank,filled,participants,traits,standardized,iterations,relative_change\n"
                +lambda+","+positive+","+missing+","+n+","+p+","+standard+","+iterations+","+ratio+"\n");
        String message = requested>rank ? "Rank was reduced to min(rows, traits) minus one, giving "+rank+".\n" : "";
        if (iterations==limit) message += "Reached the iteration limit. Inspect relative_change in fit.csv and repeat with a larger --max-iterations.\n";
        return message;
    }

    private static void row(Writer out, String first, List<String> fields) throws IOException {
        out.write(quote(first));
        for (String field : fields) out.write(","+quote(field));
        out.write('\n');
    }
    private static void numeric(Writer out,String id,double[] values,int count) throws IOException {
        out.write(quote(id));
        for (int i=0;i<count;i++) {
            if (!Double.isFinite(values[i])) throw new IOException("Nonfinite model output");
            out.write(","+values[i]);
        }
        out.write('\n');
    }
    private static String quote(String text) { return "\"" + text.replace("\"", "\"\"") + "\""; }
}
