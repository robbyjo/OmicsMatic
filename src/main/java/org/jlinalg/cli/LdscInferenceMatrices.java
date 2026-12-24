/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.GeneticCovarianceValidation;
import static org.jlinalg.cli.LdscCalibration.*;

/** Extract unmixed genetic estimates (S) and their joint sampling uncertainty (V). */
final class LdscInferenceMatrices {
    private LdscInferenceMatrices() {}

    private static final List<String> REQUIRED = List.of("covariance","sampling","mapping");

    static boolean requested(Map<String,String> opts,String profile) throws IOException {
        if (Collections.disjoint(opts.keySet(),REQUIRED)) return false;
        if (opts.containsKey("input") || !opts.keySet().containsAll(REQUIRED)
                || !(profile.equals("p131") || profile.equals("p140-delta")))
            throw new IOException("Use --covariance, --sampling and --mapping together without --input"
                    + " for p131 or p140-delta only");
        return true;
    }

    static List<String[]> prepare(Map<String,String> opts,boolean screen,Path dir,Map<String,String> hashes,
                                  List<String> warnings) throws IOException {
        var mapping = PhmTables.input(opts,"mapping");
        var rows = readMapping(mapping.path(),screen ? "ID TRAIT TARGET" : "ID FAMILY ADJUSTED BASE");
        mapping.check();
        hashes.put(mapping.path().toString(),mapping.sha256());
        var matrix = GeneticConditionalCli.read(path(opts,"covariance"),null,hashes,30);
        var labels = matrix.labels();
        var pairs = GenomicsemData.pairs(labels);
        var s = matrix.values();
        var v = GeneticConditionalCli.read(path(opts,"sampling"),pairs,hashes).values();
        validate(s,v,warnings);
        warnings.add("Check that S and V came from the same unstandardized fit, with matching scales and trait order."
                + " Review prepared.tsv before using decisions.tsv.");
        if (screen) warnings.add("Computed heritability Z scores and two-sided covariance P values."
                + " For the published P131 screen use the reported H2_Z and COV_P with --input."
                + " Rounded matrix estimates can change the decisions.");

        var data = new ArrayList<String[]>();
        var seen = new HashSet<List<String>>();
        String header = screen ? "ID H2_Z COV_P TRAIT TARGET H2 H2_SE COV COV_SE COV_Z COV_NEG_LOG10_P"
                : "ID FAMILY ADJUSTED_H2 ADJUSTED_SE BASE_H2 BASE_SE COV ADJUSTED BASE";
        int missing = 0, underflow = 0;
        try (var out = VariantScoreAnalysis.output(dir,"prepared.tsv",header.split(" "))) {
            for (String[] row : rows) {
                String id = row[0], left = row[row.length-2], right = row[row.length-1];
                int i = labels.indexOf(left), j = labels.indexOf(right);
                if (i < 0 || j < 0 || i == j)
                    throw new IOException("Map ID " + id + " to two distinct trait labels present in S");
                if (screen && !right.equals(rows.get(0)[2]))
                    throw new IOException("Use one TARGET for the full P131 candidate set. Check ID " + id);
                if (!seen.add(List.of(screen ? "" : row[1],left,right)))
                    throw new IOException("Repeated mapping for ID " + id + " in the same test family");

                int a = pairs.indexOf(left + ":" + left);
                int b = pairs.indexOf(right + ":" + right);
                double se = Math.sqrt(v[a][a]);
                if (screen) {
                    int ab = pairs.indexOf(i < j ? left + ":" + right : right + ":" + left);
                    double covSe = Math.sqrt(v[ab][ab]);
                    Double z = statistic(s[i][i],se), covZ = statistic(s[i][j],covSe);
                    Double logP = covZ == null ? null : LdscInference.logTail(covZ,true);
                    Double p = logP == null ? null : Math.exp(logP);
                    if (z == null || covZ == null) missing++;
                    if (p != null && p == 0) underflow++;
                    data.add(new String[]{id,text(z),text(p)});
                    out.printRecord(id,cell(z),cell(p),left,right,s[i][i],se,s[i][j],covSe,cell(covZ),
                            logP == null ? "NA" : -logP/Math.log(10));
                } else {
                    double baseSe = Math.sqrt(v[b][b]);
                    if (se == 0 || baseSe == 0) missing++;
                    String sa = se == 0 ? "NA" : Double.toString(se);
                    String sb = baseSe == 0 ? "NA" : Double.toString(baseSe);
                    // Covariance between the fitted heritabilities, not the genetic covariance S[i][j].
                    data.add(new String[]{id,row[1],Double.toString(s[i][i]),sa,Double.toString(s[j][j]),sb,
                            Double.toString(v[a][b])});
                    out.printRecord(id,row[1],s[i][i],sa,s[j][j],sb,v[a][b],left,right);
                }
            }
        }
        if (screen && rows.size() < labels.size()-1)
            warnings.add("Some traits in S are absent from the mapping. Confirm every candidate is mapped"
                    + " before interpreting either Bonferroni threshold.");
        if (missing > 0) warnings.add(missing + " mappings have a zero sampling SE. Affected statistics are"
                + " unavailable. Check block estimates in V and inspect the skipped decisions.");
        if (underflow > 0) warnings.add(underflow + " covariance P values underflowed to zero."
                + " Use COV_NEG_LOG10_P in prepared.tsv to distinguish small probabilities.");
        return data;
    }

    private static List<String[]> readMapping(Path path, String header) throws IOException {
        var rows = new ArrayList<String[]>();
        Set<String> ids = new HashSet<>();
        int width = header.split(" ").length;
        try (var reader = GenomicsemData.reader(path)) {
            if (!header.replace(' ','\t').equals(GenomicsemData.line(reader,65536)))
                throw new IOException("Use these mapping columns in TSV order " + header);
            for (String line; (line = GenomicsemData.line(reader,65536)) != null;) {
                String[] fields = line.split("\t",-1);
                if (fields.length != width || !ids.add(identifier(fields[0])))
                    throw new IOException("Check mapping columns and unique ID at line " + (rows.size()+2));
                if (width == 4) identifier(fields[1]);
                rows.add(fields);
            }
        }
        if (rows.isEmpty()) throw new IOException("Map at least one trait");
        return rows;
    }

    private static Path path(Map<String,String> opts,String key) {
        return Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
    }

    private static Double statistic(double x,double se) throws IOException {
        return se == 0 ? null : checked(x/se,x == 0);
    }

    private static String text(Double x) { return x == null ? "NA" : x.toString(); }

    private static void validate(double[][] s,double[][] v,List<String> warnings) throws IOException {
        for (int i=0;i<s.length;i++) for (int j=0;j<i;j++)
            if (s[i][j] != s[j][i]) throw new IOException("S must be symmetric. Check matrix order and values");
        try {
            checkCovariance(v);
        } catch (IllegalArgumentException ex) {
            throw new IOException("Invalid sampling matrix V. " + ex.getMessage(),ex);
        }
        try {
            checkCovariance(s);
        } catch (IllegalArgumentException ex) {
            warnings.add("S is not positive semidefinite. Raw estimates are retained without smoothing."
                    + " Check heritabilities, block alignment and model stability before interpretation.");
        }
    }

    private static void checkCovariance(double[][] matrix) {
        int n = matrix.length;
        double[] flat = new double[n*n];
        for (int i=0;i<n;i++) System.arraycopy(matrix[i],0,flat,i*n,n);
        GeneticCovarianceValidation.requirePositiveSemidefinite(flat,n);
    }
}
