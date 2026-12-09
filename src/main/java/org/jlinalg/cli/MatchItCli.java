/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVFormat;

final class MatchItCli {
    private MatchItCli() {}
    static final String HELP = """
            matchit nearest --data FILE.tsv --id ID --treatment COLUMN --covariates GC,length --out NEW
              [--ratio 1] [--discard none|control|treated|both] [--calipers GC=0.01,length=5]
              [--std-caliper true|false] [--order largest|smallest|data]
            matchit original --help
            The input gives one unique unit per row, binary 0/1 treatment and complete numeric covariates.
            Java fits a logistic propensity score then matches controls without replacement for the ATT.
            units.tsv retains each unit and its score, subclass and weight. pairs.tsv gives matched controls by round.
            """;

    record Data(List<String> ids, int[] treatment, double[][] x) {}
    private static final Set<String> OPTIONS = Set.of("data","id","treatment","covariates","ratio","discard",
            "calipers","std-caliper","order","out");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || help(args[0])) { out.print(HELP); return 0; }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        if (args[0].equals("original")) return MatchItOriginal.run(tail, out, err);
        if (!args[0].equals("nearest")) { err.println("FAIL2. Choose matchit nearest or original."); return 2; }
        if (tail.length == 1 && help(tail[0])) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(tail, OPTIONS);
            return VariantScoreAnalysis.execute("matchit", "nearest", options, out, err,
                    (dir, manifest, warnings) -> analyse(options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) { err.println("FAIL2. " + ex.getMessage() + ". See matchit --help."); return 2; }
    }

    private static boolean help(String token) { return Set.of("-h","--help","help").contains(token); }

    private static void analyse(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path path = Path.of(FollowupSupport.required(opts, "data"));
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Missing input table. Supply --data with the original ordered units.");
        String digest = FollowupSupport.hash(path);
        String id = FollowupSupport.required(opts, "id"), treatment = FollowupSupport.required(opts, "treatment");
        List<String> covars = List.of(FollowupSupport.required(opts, "covariates").split(",", -1));
        var names = new HashSet<>(covars);
        if (names.size() != covars.size() || covars.contains("") || !names.add(id) || !names.add(treatment))
            throw new IOException("Choose distinct ID, treatment and numeric covariate columns.");
        int ratio = FollowupSupport.integer(opts, "ratio", 1, 1, Integer.MAX_VALUE);
        String order = opts.getOrDefault("order", "largest"), discard = opts.getOrDefault("discard", "none");
        if (!Set.of("largest","smallest","data").contains(order)) throw new IOException("Choose largest, smallest or data for --order.");
        if (!Set.of("none","both","treated","control").contains(discard)) throw new IOException("Unknown --discard policy.");
        var calipers = new LinkedHashMap<Integer,Double>();
        if (opts.containsKey("calipers")) {
            for (String term : opts.get("calipers").split(",", -1)) {
                String[] kv = term.split("=", -1);
                int at = covars.indexOf(kv[0]);
                if (kv.length != 2 || at < 0) throw new IOException("Specify each caliper as a fitted covariate=width.");
                double width = Double.parseDouble(kv[1]);
                if (!Double.isFinite(width) || width < 0 || calipers.put(at, width) != null)
                    throw new IOException("Specify one finite nonnegative caliper for each named covariate.");
            }
        }
        Data data = read(path, id, treatment, covars);
        if (!digest.equals(FollowupSupport.hash(path))) throw new IOException("Input data changed while reading.");
        MatchItPropensity.Fit fit = MatchItPropensity.fit(data.x(), data.treatment(), warnings);
        var match = MatchItNearest.match(data.x(), data.treatment(), fit.distance(), ratio, order, discard,
                calipers, FollowupSupport.bool(opts, "std-caliper", true));
        try (var units = VariantScoreAnalysis.output(dir,"units.tsv","id","treatment","distance","discarded","subclass","weights");
             var pairs = VariantScoreAnalysis.output(dir,"pairs.tsv","treated_id","control_id","round","subclass")) {
            for (int i = 0; i < data.ids().size(); i++) {
                int subclass = match.subclass()[i];
                units.printRecord(data.ids().get(i),data.treatment()[i],fit.distance()[i],match.discarded()[i],
                        subclass == 0 ? "NA" : Integer.toString(subclass),match.weights()[i]);
                int round = 0;
                for (int j : match.matches().get(i)) pairs.printRecord(data.ids().get(i),data.ids().get(j),++round,subclass);
            }
        }
        long focal = Arrays.stream(data.treatment()).filter(t -> t == 1).count();
        if (focal == 1 && ratio > 1) {
            warnings.add("For one treated unit, upstream MatchIt may order or select equally distant controls differently during bulk matching. Verify tied control IDs with matchit original.");
        }
        if (match.retainedTreated() < focal || match.retainedControls() < (long) ratio * focal)
            warnings.add("Some treated units received fewer controls than requested. Review unmatched units, common support, available controls and caliper widths.");
        var widths = new LinkedHashMap<String,Double>();
        match.widths().forEach((k,v) -> widths.put(covars.get(k),v));
        manifest.put("data_sha256",digest);
        manifest.put("covariates",covars);
        manifest.put("coefficients",Arrays.stream(fit.coefficients()).boxed().toList());
        manifest.put("iterations",fit.iterations());
        manifest.put("calipers_raw_units",widths);
        manifest.put("order",order);
        manifest.put("discard",discard);
        manifest.put("requested_ratio",ratio);
        manifest.put("matched_treated",match.retainedTreated());
        manifest.put("matched_controls",match.retainedControls());
    }

    private static Data read(Path path, String id, String treatment, List<String> covars) throws IOException {
        List<String> ids = new ArrayList<>();
        List<Integer> groups = new ArrayList<>();
        List<double[]> x = new ArrayList<>();
        Set<String> seen = new HashSet<>();
        int treated = 0;
        try (var in = FollowupSupport.textReader(path);
             var rows = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(in)) {
            List<String> header = rows.getHeaderNames();
            if (new HashSet<>(header).size() != header.size() || !header.containsAll(covars) || !header.contains(id) || !header.contains(treatment))
                throw new IOException("Check table headers and requested ID, treatment and covariate columns.");
            for (var row : rows) {
                if (!row.isConsistent()) throw new IOException("Unexpected field count at row " + row.getRecordNumber());
                String label = row.get(id);
                if (label.isBlank() || !seen.add(label)) throw new IOException("Supply a unique nonblank unit ID at row " + row.getRecordNumber());
                int group = switch (row.get(treatment)) {
                    case "0" -> 0;
                    case "1" -> 1;
                    default -> throw new IOException("Treatment must be 0 or 1 for unit " + label);
                };
                double[] values = new double[covars.size()];
                for (int j = 0; j < values.length; j++) {
                    try { values[j] = Double.parseDouble(row.get(covars.get(j))); }
                    catch (NumberFormatException e) { throw new IOException("Missing or invalid " + covars.get(j) + " for unit " + label); }
                    if (!Double.isFinite(values[j])) throw new IOException("Nonfinite " + covars.get(j) + " for unit " + label);
                }
                ids.add(label); groups.add(group); x.add(values); treated += group;
            }
        }
        if (treated == 0 || treated == ids.size()) throw new IOException("Supply at least one treated and one control unit.");
        return new Data(ids, groups.stream().mapToInt(Integer::intValue).toArray(), x.toArray(double[][]::new));
    }
}
