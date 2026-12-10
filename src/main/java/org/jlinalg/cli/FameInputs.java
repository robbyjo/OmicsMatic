/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Set;
import org.jlinalg.genetics.PlinkBedDataset;

final class FameInputs {
    private FameInputs() {}

    record Annotation(int[] bins, int width) {}

    static Annotation annotation(Path path, int variants) throws IOException {
        int[] bins = new int[variants];
        int count = 0;
        int width = 0;
        try (var file = Files.newBufferedReader(path)) {
            for (String line; (line = file.readLine()) != null;) {
                if (line.isBlank() || line.startsWith("#")) continue;
                if (count == variants) throw new IOException("More annotation rows than BIM variants");
                String[] fields = line.trim().split("\\s+");
                if (count == 0) width = fields.length;
                if (fields.length != width) throw new IOException("Annotation width changes at BIM row " + (count+1));
                int assigned = -1;
                for (int j = 0; j < width; j++) {
                    if (fields[j].equals("0")) continue;
                    if (!fields[j].equals("1") || assigned >= 0)
                        throw new IOException("Assign exactly one 1 per headerless annotation row; check BIM row " + (count+1));
                    assigned = j;
                }
                if (assigned < 0) throw new IOException("No additive annotation bin at BIM row " + (count+1));
                bins[count++] = assigned;
            }
        }
        if (count != variants) throw new IOException("Supply one annotation row per BIM variant in original order");
        return new Annotation(bins, width);
    }

    static int focal(List<PlinkBedDataset.Variant> variants, String id) throws IOException {
        for (int j = 0; j < variants.size(); j++)
            if (variants.get(j).id().equals(id)) return j;
        throw new IOException("Focal variant ID absent from BIM: " + id);
    }

    static double focalMeanOverSd(Path prefix, String id) throws IOException {
        try (var bed = PlinkBedDataset.open(prefix, Set.of(id), PlinkBedDataset.Limits.defaults(),
                PlinkBedDataset.AllelePolicy.QC_ALLOW_MISSING)) {
            byte[] packed = bed.readPackedRow(bed.selectedVariants().get(0));
            int count = bed.samples().size();
            double sum = 0;
            for (int i = 0; i < count; i++) {
                int code = (packed[i >>> 2] >>> (2 * (i & 3))) & 3;
                if (code == 1) throw new IOException("Missing focal genotype; use complete genotypes or fit-original");
                sum += code == 3 ? 2 : code == 2 ? 1 : 0;
            }
            double mean = sum / count;
            return mean / Math.sqrt(mean * (1 - mean / 2));
        }
    }

    /** Source fits W without inserting an intercept, then centers nonzero residuals and scales
     * by its sample SD. Missing-phenotype placeholders also enter the source SD numerator. */
    static double[] adjust(Path file, Path phenotypes, String trait, String key,
                           SmeInputs.Panel panel, int focal, boolean fixedFocal) throws IOException {
        String header;
        try (var reader = Files.newBufferedReader(file)) { header = reader.readLine(); }
        if (header == null) throw new IOException("Empty FAME covariate file");
        String[] labels = header.trim().split("\\s+");
        if (labels.length < 3) throw new IOException("Expected FID IID and named covariate columns");
        int n = panel.y().length;
        int q = labels.length - 2;
        double[][] design = new double[q + (fixedFocal ? 1 : 0)][n];
        for (int c = 0; c < q; c++) {
            double[] all = SmeInputs.readSamples(file,panel.samples(),key,false,labels[c+2]).rows()[0];
            double mean = Arrays.stream(all).filter(Double::isFinite).average().orElse(Double.NaN);
            if (!Double.isFinite(mean)) throw new IOException("Entirely missing covariate: " + labels[c+2]);
            for (int i=0; i<n; i++) {
                double x = all[panel.included()[i]];
                design[c][i] = Double.isFinite(x) ? x : mean;
            }
        }
        if (fixedFocal) design[q] = panel.x()[focal];
        double[][] gram = new double[design.length][design.length];
        double[] xy = new double[design.length];
        double[] allY = SmeInputs.readSamples(phenotypes,panel.samples(),key,false,trait).rows()[0];
        double[] y = new double[n];
        for (int i=0; i<n; i++) y[i] = allY[panel.included()[i]];
        for (int c=0; c<design.length; c++) {
            for (int i=0; i<n; i++) xy[c] += design[c][i] * y[i];
            for (int d=0; d<=c; d++) {
                double sum = 0;
                for (int i=0; i<n; i++) sum += design[c][i] * design[d][i];
                gram[c][d] = gram[d][c] = sum;
            }
        }
        double[][] inverse = MvMapitMoments.inverseGram(gram);
        if (inverse == null) throw new IOException("Rank-deficient covariates; remove collinear columns or the redundant fixed focal effect");
        double[] beta = MvMapitMoments.multiply(inverse,xy);
        double rawScale = Arrays.stream(y).map(Math::abs).max().orElse(0);
        for (int c=0;c<design.length;c++) for (int i=0;i<n;i++) y[i] -= design[c][i] * beta[c];
        double mean = Arrays.stream(y).average().orElseThrow();
        double ss = (allY.length - n) * mean * mean;
        for (int i=0;i<n;i++) {
            double centered = y[i] - mean;
            ss += centered * centered;
            if (y[i] != 0) y[i] = centered;
        }
        double sd = Math.sqrt(ss / (n-1));
        if (!Double.isFinite(sd) || sd <= 64*Math.ulp(rawScale))
            throw new IOException("The adjusted phenotype has no estimable variation");
        for (int i=0;i<n;i++) y[i] /= sd;
        return y;
    }
}
