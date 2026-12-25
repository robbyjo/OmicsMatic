/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R024 null calibration. The batch job and the paper use distinct estimators. */
final class PredixcanPhi {
    private PredixcanPhi() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts = options(args, Set.of("method", "chi-table", "sample-size", "h2", "grid", "grid-files", "model", "out"));
        return VariantScoreAnalysis.execute("PrediXcan", "estimate-phi", opts, out, err,
                (dir, meta, warnings) -> new PredixcanPhi().estimate(opts, dir, meta, warnings));
    }

    private record Setting(int size, double h2) {
        double x() { return size * h2; }
        static Setting parse(String n, String h) throws IOException {
            try {
                int size = Integer.parseInt(n);
                double h2 = number(h);
                if (size > 0 && h2 >= 0 && h2 <= 1) return new Setting(size, h2 == 0 ? 0 : h2);
            } catch (NumberFormatException ignored) {
                // Include both fields in the diagnostic.
            }
            throw new IOException("Require positive integer sample_size and h2 in [0,1], got " + n + ", " + h);
        }
    }

    private record Cell(Setting key, double[] mean, double[] se, long count) {}
    private record Fit(double phi, double intercept, double slope, double se) {}

    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");
    private static double number(String text) {
        if (!DECIMAL.matcher(text).matches()) throw new NumberFormatException();
        double d = Double.parseDouble(text);
        if (!Double.isFinite(d)) throw new NumberFormatException();
        return d;
    }

    private static double chi(String text, String gene, Path file, long row) throws IOException {
        try {
            double d = number(text);
            if (d >= 0) return d;
        } catch (NumberFormatException ignored) {
            // Give the user the file, row and gene.
        }
        throw new IOException("Expected finite nonnegative null Z² in " + file + " line " + row + " gene " + gene);
    }

    private static String[] fields(String line, int width, Path path, long row) throws IOException {
        String[] values = line.split("\t", -1);
        if (width > 0 && values.length != width)
            throw new IOException("Wrong number of columns in " + path + " line " + row + ", expected " + width);
        return values;
    }

    private static List<String> header(BufferedReader in, Path file, boolean grid) throws IOException {
        String line = in.readLine();
        if (line == null) throw new IOException("Missing null statistics in " + file);
        List<String> names = Arrays.asList(fields(line, 0, file, 1));
        if (grid) {
            if (names.size() < 3 || !names.subList(0, 2).equals(List.of("sample_size", "h2")))
                throw new IOException("Begin the means grid with sample_size and h2 followed by gene IDs");
            names = names.subList(2, names.size());
        }
        Set<String> seen = new HashSet<>();
        for (String name : names)
            if (name.isBlank() || !name.equals(name.strip()) || name.indexOf('"') >= 0 || name.indexOf('\ufeff') >= 0
                    || name.indexOf('\ufffd') >= 0 || name.chars().anyMatch(Character::isISOControl) || !seen.add(name))
                throw new IOException("Require unique literal gene IDs without quotes, padding or invalid characters in " + file);
        return names;
    }

    private final List<Pin> inputs = new ArrayList<>();
    private final List<Cell> cells = new ArrayList<>();
    private final Set<Setting> design = new HashSet<>();
    private List<String> genes;

    private void add(Setting setting) throws IOException {
        if (!design.add(setting)) throw new IOException("Duplicate grid setting " + setting);
    }

    private void replicates(Pin file, Setting setting) throws IOException {
        add(setting);
        inputs.add(file);
        try (var in = textReader(file.path())) {
            var names = header(in, file.path(), false);
            if (genes == null) genes = names;
            else if (!genes.equals(names)) throw new IOException("Align gene IDs and column order in " + file.path());
            double[] means = new double[genes.size()], squares = new double[genes.size()];
            long n = 0;
            for (String line; (line = in.readLine()) != null;) {
                n++;
                String[] values = fields(line, genes.size(), file.path(), n + 1);
                for (int j = 0; j < values.length; j++) {
                    double y = chi(values[j], genes.get(j), file.path(), n + 1);
                    double delta = y - means[j];
                    means[j] += delta / n;
                    squares[j] += delta * (y - means[j]);
                }
            }
            if (n < 2) throw new IOException("Supply at least two null replicates in " + file.path());
            // Match the job's sample SD / sqrt(n-1).
            for (int j = 0; j < squares.length; j++) {
                squares[j] = Math.sqrt(squares[j]) / (n - 1);
                if (!Double.isFinite(squares[j])) throw new IOException("Replicate variance overflow for " + genes.get(j));
            }
            cells.add(new Cell(setting, means, squares, n));
        }
    }

    private void grid(Pin file, boolean manifest) throws IOException {
        inputs.add(file);
        try (var in = textReader(file.path())) {
            if (manifest) {
                if (!"sample_size\th2\tpath".equals(in.readLine()))
                    throw new IOException("Expected settings header sample_size, h2, path separated by tabs");
            } else genes = header(in, file.path(), true);
            Set<Path> used = new HashSet<>();
            long row = 1;
            for (String line; (line = in.readLine()) != null;) {
                String[] values = fields(line, manifest ? 3 : 2 + genes.size(), file.path(), ++row);
                Setting setting = Setting.parse(values[0], values[1]);
                if (manifest) {
                    if (values[2].isBlank()) throw new IOException("Supply a replicate path at line " + row);
                    Path path = file.path().resolveSibling(values[2]).normalize();
                    Pin pin = Pin.read(path);
                    if (!used.add(path.toRealPath())) throw new IOException("Repeated replicate file " + path);
                    replicates(pin, setting);
                } else {
                    add(setting);
                    double[] means = new double[genes.size()];
                    for (int j = 0; j < means.length; j++)
                        means[j] = chi(values[j + 2], genes.get(j), file.path(), row);
                    cells.add(new Cell(setting, means, null, 0));
                }
            }
        }
        if (cells.size() < 3) throw new IOException("Supply at least three distinct grid settings for regression and SE");
    }

    private boolean paperGrid() {
        if (design.size() != 35) return false;
        for (int n : new int[]{2000, 6000, 10000, 14000, 16000, 18000, 20000})
            for (double h : new double[]{0, .25, .5, .75, 1})
                if (!design.contains(new Setting(n, h))) return false;
        return true;
    }

    private Fit regression(int j) throws IOException {
        double mx = 0, my = 0;
        int count = 0;
        for (Cell c : cells) {
            count++;
            mx += (c.key.x() - mx) / count;
            my += (c.mean[j] - my) / count;
        }
        double xx = 0, xy = 0;
        for (Cell c : cells) {
            double x = c.key.x() - mx;
            xx += x * x;
            xy += x * (c.mean[j] - my);
        }
        if (!(xx > 0)) throw new IOException("Require variation in sample_size times h2 to fit a slope");
        double slope = xy / xx, intercept = my - slope * mx, rss = 0;
        for (Cell c : cells) {
            double r = (c.mean[j] - my) - slope * (c.key.x() - mx);
            rss += r * r;
        }
        double se = Math.sqrt(rss / (count - 2) / xx);
        if (!Double.isFinite(intercept) || !Double.isFinite(slope) || !Double.isFinite(se))
            throw new IOException("Unstable grid fit for " + genes.get(j) + ". Check scale and design");
        return new Fit(Math.max(0, slope + se), intercept, slope, se);
    }

    private void estimate(Map<String,String> opts, Path dir, Map<String,Object> meta, List<String> warnings)
            throws Exception {
        String method = required(opts, "method");
        boolean job = method.equals("job");
        boolean files = opts.containsKey("grid-files");
        if (job) {
            if (files || opts.containsKey("grid")) throw new IOException("Use grid options only with --method grid");
            Setting key = Setting.parse(required(opts, "sample-size"), required(opts, "h2"));
            if (key.h2 == 0) throw new IOException("Use positive --h2 for the single-setting job");
            replicates(input(opts, "chi-table"), key);
            if (genes.stream().anyMatch(g -> g.contains("_")))
                warnings.add("Gene IDs containing underscores are kept literally. The original R job splits them. Verify matches in phi.tsv.");
        } else {
            if (!method.equals("grid")) throw new IOException("Choose --method job or --method grid");
            if (files == opts.containsKey("grid") || opts.containsKey("h2") || opts.containsKey("chi-table")
                    || opts.containsKey("sample-size"))
                throw new IOException("For grid supply only one of --grid-files or --grid and no job options");
            grid(input(opts, files ? "grid-files" : "grid"), files);
            meta.put("matches_paper_settings", paperGrid());
            if (!paperGrid()) warnings.add("Custom grid. Check settings.tsv against the 35 settings in R024 before comparing estimates.");
            if (!files) warnings.add("Precomputed means. Verify the underlying replicate counts and sample selection separately.");
            else if (cells.stream().anyMatch(c -> c.count != 1000))
                warnings.add("R024 used 1000 replicates at each setting. Verify counts in settings.tsv. Regression gives each setting equal weight.");
        }

        long total = cells.stream().mapToLong(Cell::count).sum();
        var estimates = new LinkedHashMap<String,Double>();
        try (var table = output(dir, "settings.tsv", "sample_size", "h2", "nh2", "replicates", "source_sha256")) {
            for (int i = 0; i < cells.size(); i++) {
                Cell c = cells.get(i);
                table.printRecord(c.key.size, c.key.h2, c.key.x(), c.count == 0 ? "NA" : c.count,
                        inputs.get(files ? i + 1 : 0).sha256());
            }
        }
        try (var table = output(dir, "phi.tsv", "gene", "phi", "intercept", "slope", "slope_se",
                "mean_chi", "chi_se", "settings", "replicates")) {
            for (int j = 0; j < genes.size(); j++) {
                String gene = genes.get(j);
                double phi;
                if (job) {
                    Cell c = cells.get(0);
                    phi = Math.max(0, (c.mean[j] - 1 + 2 * c.se[j]) / c.key.x());
                    table.printRecord(gene, phi, "NA", "NA", "NA", c.mean[j], phi == 0 ? 0 : c.se[j], 1, total);
                } else {
                    Fit fit = regression(j);
                    phi = fit.phi;
                    table.printRecord(gene, phi, fit.intercept, fit.slope, fit.se, "NA", "NA", cells.size(), files ? total : "NA");
                }
                if (!Double.isFinite(phi)) throw new IOException("Nonfinite phi for " + gene + ". Check N, h2 and Z² scale");
                estimates.put(gene, phi);
            }
        }
        meta.put("estimator", job ? "est_phi.R" : "R024-OLS-with-intercept");
        meta.put("genes", estimates.size());
        meta.put("zero_phi", estimates.values().stream().filter(x -> x == 0).count());
        if (opts.containsKey("model")) {
            Pin source = input(opts, "model");
            inputs.add(source);
            PredixcanPhiDatabase.write(source.path(), dir, estimates, meta, warnings);
        }
        var hashes = new LinkedHashMap<String,String>();
        for (Pin pin : inputs) {
            pin.check();
            hashes.put(pin.path().toString(), pin.sha256());
        }
        meta.put("input_sha256", hashes);
    }
}
