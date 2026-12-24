/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.GeneticConditional;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Native two-predictor models from labelled genetic covariance matrices. */
final class GeneticConditionalCli {
    private GeneticConditionalCli() {}

    static final String HELP = """
        genomicsem-tools conditional --first A --second B --out NEW
          --covariance S.tsv (--sampling V.tsv | --point-only true)
          or --panels panels.tsv [--point-only true]
        Native genetic regression and ordered decomposition. S has 2 to 24 traits.
        Use full unquoted TSV matrices with id followed by labels in row order.
        V labels are A:A A:B ... B:B ... in upper triangle row order including the diagonal.
        Panel TSV columns are panel, covariance, sampling. Relative paths use the TSV
        directory. Write NA for sampling only with explicit --point-only true.
        Each remaining trait is a separate outcome. Read estimates.tsv and WARNINGS.md.
        Missing prerequisites skip (3). Invalid inputs fail (2). Use a fresh output directory.
        See docs/literature/genetic-conditional.md for assumptions and interpretation.

        """;

    private static final String[] COLUMNS = {"statistic","trait","other","target","estimate","se","z","p","lower","upper"};

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args,new String[]{"--help"})) {
            out.print(HELP);
            return 0;
        }
        Map<String,String> options;
        try {
            options = FollowupSupport.options(args,Set.of(
                    "first","second","covariance","sampling","panels","point-only","out"));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See genomicsem-tools conditional --help.");
            return 2;
        }
        return execute("genomicsem-tools","conditional",options,out,err,(dir,manifest,warnings) -> {
            String first = FollowupSupport.required(options,"first");
            String second = FollowupSupport.required(options,"second");
            boolean point = FollowupSupport.bool(options,"point-only",false);
            boolean batch = options.containsKey("panels");
            if (batch && (options.containsKey("covariance") || options.containsKey("sampling")))
                throw new IOException("Use either --panels or individual matrix paths");
            if (!batch && point == options.containsKey("sampling"))
                throw new IOException("Provide --sampling V.tsv or explicitly request --point-only true");
            var hashes = new LinkedHashMap<String,String>();
            var panels = batch ? readPanels(input(options,"panels"),point,hashes)
                    : List.of(new Panel("",path(options,"covariance"),point ? null : path(options,"sampling")));
            var header = new ArrayList<>(List.of(COLUMNS));
            if (batch) header.add(0,"panel");
            int undefined = 0, zero = 0;
            try (var writer = output(dir,"estimates.tsv",header.toArray(String[]::new))) {
                for (Panel panel : panels) {
                    Matrix s = read(panel.s,null,hashes);
                    Matrix v = point ? null : read(panel.v,GenomicsemData.pairs(s.labels),hashes);
                    var labels = s.labels;
                    List<GeneticConditional.Estimate> estimates;
                    try {
                        estimates = GeneticConditional.fit(s.values, point ? null : v.values,
                                labels.indexOf(first),labels.indexOf(second));
                    } catch (IllegalArgumentException ex) {
                        throw new IOException(panel.s + ". " + ex.getMessage(),ex);
                    }
                    for (var e : estimates) {
                        if (Double.isNaN(e.estimate())) undefined++;
                        if (e.se() == 0) zero++;
                        var fields = new ArrayList<Object>(header.size());
                        if (batch) fields.add(panel.name);
                        Collections.addAll(fields,e.statistic(),labels.get(e.trait()),labels.get(e.other()),
                                e.target() < 0 ? "NA" : labels.get(e.target()),show(e.estimate()),show(e.se()),
                                show(e.z()),show(e.p()),show(e.lower()),show(e.upper()));
                        writer.printRecord(fields.toArray());
                    }
                }
            }
            manifest.put("matrix_inputs_sha256",hashes);
            manifest.put("panel_count",panels.size());
            manifest.put("predictors",List.of(first,second));
            manifest.put("point_only",point);
            if (point) warnings.add("Point estimates only. Supply matched sampling covariance V for uncertainty estimates.");
            else warnings.add("Wald tests are unadjusted. Select the intended family and correct for multiplicity before interpreting p values. Avoid Wald inference near parameter boundaries.");
            if (undefined > 0) warnings.add(undefined + " undefined ratios or correlations are NA. Check zero covariance or exhausted residual variance.");
            if (zero > 0) warnings.add(zero + " zero or numerically unresolved standard errors. No Wald inference for these rows. Check sampling covariance and degeneracy.");
            warnings.add("Signed covariance fractions can be outside [0,1] and unstable near zero. Inspect the component covariances. These associations do not establish causality.");
        });
    }

    private static Path path(Map<String,String> opts, String key) {
        return Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
    }

    private static Object show(double x) { return Double.isNaN(x) ? "NA" : x; }

    private static void recordInput(Pin file, Map<String,String> hashes) throws IOException {
        file.check();
        String previous = hashes.putIfAbsent(file.path().toString(),file.sha256());
        if ((previous != null && !previous.equals(file.sha256())) ||
                !file.sha256().equals(FollowupSupport.hash(file.path())))
            throw new IOException("Input changed during analysis. Restore " + file.path());
    }

    private static boolean valid(String s) {
        return !s.isBlank() && s.strip().equals(s) && !s.contains("\"") && s.chars().noneMatch(Character::isISOControl);
    }

    private record Panel(String name, Path s, Path v) {}

    private static List<Panel> readPanels(Pin file, boolean point, Map<String,String> hashes) throws IOException {
        var panels = new ArrayList<Panel>();
        Set<String> names = new HashSet<>();
        Path base = file.path().getParent();
        try (var in = GenomicsemData.reader(file.path())) {
            if (!"panel\tcovariance\tsampling".equals(GenomicsemData.line(in,65536)))
                throw new IOException("Expected panel, covariance, sampling as three TSV columns");
            for (String row; (row = GenomicsemData.line(in,65536)) != null;) {
                var f = row.split("\t",-1);
                if (f.length != 3 || !valid(f[0]) || !names.add(f[0]) || !valid(f[1]) || !valid(f[2])
                        || f[1].equals("NA") || point != f[2].equals("NA"))
                    throw new IOException("Check unique panel names and matrix paths on line " + (panels.size()+2)
                            + ". Use NA for sampling only with --point-only true");
                panels.add(new Panel(f[0],base.resolve(f[1]).normalize(),point ? null : base.resolve(f[2]).normalize()));
            }
        }
        if (panels.isEmpty()) throw new IOException("Provide at least one panel");
        recordInput(file,hashes);
        return panels;
    }

    record Matrix(List<String> labels, double[][] values) {}

    static Matrix read(Path path, List<String> expected, Map<String,String> hashes) throws IOException {
        return read(path, expected, hashes, 24);
    }

    static Matrix read(Path path, List<String> expected, Map<String,String> hashes, int maxTraits)
            throws IOException {
        Pin file = Pin.read(path);
        try (var in = GenomicsemData.reader(path)) {
            String header = GenomicsemData.line(in,1048576);
            if (header == null) throw new IOException("Missing matrix header in " + path);
            String[] h = header.split("\t",-1);
            int n = h.length - 1;
            if (!h[0].equals("id") || (expected == null ? n < 2 || n > maxTraits : n != expected.size()))
                throw new IOException("Check id header and matrix dimensions in " + path);
            List<String> labels = Arrays.asList(h).subList(1,h.length);
            if (expected != null && !expected.equals(labels))
                throw new IOException("Match V to the packed pairs of S in upper triangle row order in " + path);
            if (expected == null && (new HashSet<>(labels).size() != n
                    || labels.stream().anyMatch(x -> !valid(x) || x.contains(":") || x.equals("NA"))))
                throw new IOException("Provide unique trait names without NA, padding, colons or quotes in " + path);
            double[][] values = new double[n][n];
            for (int i = 0; i < n; i++) {
                String row = GenomicsemData.line(in,1048576);
                if (row == null) throw new IOException("Missing matrix rows in " + path);
                String[] f = row.split("\t",-1);
                if (f.length != h.length || !f[0].equals(labels.get(i)))
                    throw new IOException("Match matrix row labels to columns and check width at row " + (i+1) + " in " + path);
                for (int j = 0; j < n; j++) values[i][j] = GenomicsemData.numeric(f[j+1]);
            }
            if (GenomicsemData.line(in,1048576) != null) throw new IOException("Extra matrix rows in " + path);
            recordInput(file,hashes);
            return new Matrix(labels,values);
        }
    }
}
