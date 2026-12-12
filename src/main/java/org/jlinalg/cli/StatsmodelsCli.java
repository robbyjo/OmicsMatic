/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.stats.StatsmodelsOls;

final class StatsmodelsCli {
    private static final String HELP = """
            statsmodels fit --method ols|binomial|logit|gee --input data.tsv[.gz] --response COL --out NEW
              [--predictors A,B,...] [--intercept true|false] [--by COL] [--python EXE]
              [--reference-version 0.13.2|0.14.1|0.14.5|0.14.6] (default 0.14.6)
              Binomial GLM accepts --freq-weights COUNT. GEE requires --group COL and accepts
              --family gaussian|binomial|poisson and --correlation independence|exchangeable.
            One numeric observation per row. --by runs separate models. Omit predictors for intercept-only fits.
            OLS uses native Java unless --python is supplied. Other methods use the selected Python interpreter.
            Outputs: coefficients.tsv, fit.tsv, manifest and warnings. Missing input or runtime exits 3.
            """;
    private static final Set<String> OPTIONS = Set.of("input", "out", "method", "response", "predictors", "intercept",
            "by", "reference-version", "python", "freq-weights", "group", "family", "correlation");
    private static final Set<String> VERSIONS = Set.of("0.13.2", "0.14.1", "0.14.5", "0.14.6");

    private StatsmodelsCli() {}
    private record Row(double response, double[] design) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            out.print(StatsmodelsSummary.HELP);
            return 0;
        }
        if (args[0].equals("summary")) return StatsmodelsSummary.run(args,out,err);
        if (!args[0].equals("fit")) {
            err.println("FAIL2. Choose statsmodels fit or summary. See statsmodels --help.");
            return 2;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            return VariantScoreAnalysis.execute("statsmodels", "fit", options, out, err,
                    (dir, manifest, warnings) -> fit(options, dir, manifest, warnings));
        } catch (RuntimeException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See statsmodels fit --help.");
            return 2;
        }
    }

    private static void fit(Map<String,String> options, Path dir, Map<String,Object> manifest,
                            List<String> warnings) throws Exception {
        String method = FollowupSupport.required(options, "method");
        String response = FollowupSupport.required(options, "response");
        Path input = Path.of(FollowupSupport.required(options, "input"));
        String version = options.getOrDefault("reference-version", "0.14.6");
        if (!VERSIONS.contains(version)) throw new IOException("Choose a supported --reference-version in statsmodels --help");
        if (!Set.of("ols","binomial","logit","gee").contains(method)) throw new IOException("Unknown regression method " + method);
        if (!method.equals("binomial") && options.containsKey("freq-weights")) throw new IOException("--freq-weights requires binomial GLM");
        if (method.equals("gee")) {
            FollowupSupport.required(options,"group");
            if (!Set.of("gaussian","binomial","poisson").contains(options.getOrDefault("family","gaussian"))
                    || !Set.of("independence","exchangeable").contains(options.getOrDefault("correlation","independence"))) {
                throw new IOException("Choose a supported GEE family and correlation in statsmodels --help");
            }
        } else if (options.containsKey("group") || options.containsKey("family") || options.containsKey("correlation")) {
            throw new IOException("--group, --family and --correlation require GEE");
        }
        boolean intercept = switch (options.getOrDefault("intercept", "true")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("--intercept must be true or false");
        };
        List<String> predictors = options.containsKey("predictors")
                ? Arrays.stream(options.get("predictors").split(",", -1)).map(String::trim).toList() : List.of();
        if (predictors.stream().anyMatch(String::isBlank) || new HashSet<>(predictors).size() != predictors.size()
                || intercept && predictors.contains("const") || !intercept && predictors.isEmpty()) {
            throw new IOException("Supply distinct predictor names and a nonempty design. Name an explicit const column only with --intercept false");
        }
        boolean original = !method.equals("ols") || options.containsKey("python");
        manifest.put("method", method);
        manifest.put("reference_statsmodels", version);
        manifest.put("engine", original ? "original-statsmodels" : "native-java");
        manifest.put("input_sha256", FollowupSupport.hash(input));
        if (original) {
            var upstreamOptions = new LinkedHashMap<>(options);
            upstreamOptions.put("predictors", String.join(",", predictors));
            StatsmodelsOriginal.run(options.getOrDefault("python", "python3"), version, input, dir, upstreamOptions, manifest, warnings);
            return;
        }

        String by = options.get("by");
        var groups = new LinkedHashMap<String,List<Row>>();
        try (var reader = FollowupSupport.textReader(input)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Missing input header");
            var names = Arrays.asList(header.split("\t", -1));
            if (names.stream().anyMatch(String::isBlank) || new HashSet<>(names).size() != names.size()) {
                throw new IOException("Input headers must be nonempty and unique");
            }
            int outcome = column(names, response);
            int group = by == null ? -1 : column(names, by);
            int[] idx = predictors.stream().mapToInt(name -> column(names, name)).toArray();
            int lineNumber = 1;
            String line;
            while ((line = reader.readLine()) != null) {
                lineNumber++;
                String[] cells = line.split("\t", -1);
                if (cells.length != names.size()) throw new IOException("Wrong field count at line " + lineNumber);
                String label = group < 0 ? "all" : cells[group];
                if (label.isBlank()) throw new IOException("Empty model label at line " + lineNumber);
                double[] design = new double[idx.length + (intercept ? 1 : 0)];
                if (intercept) design[0] = 1;
                for (int j = 0; j < idx.length; j++) {
                    design[j + (intercept ? 1 : 0)] = value(cells[idx[j]], names.get(idx[j]), lineNumber);
                }
                groups.computeIfAbsent(label, unused -> new ArrayList<>()).add(new Row(value(cells[outcome], response, lineNumber), design));
            }
        }
        if (groups.isEmpty()) throw new IOException("Supply at least one observation");
        try (var coef = VariantScoreAnalysis.output(dir, "coefficients.tsv", "model","term","estimate","std_error","statistic","pvalue","ci_low","ci_high");
             var fits = VariantScoreAnalysis.output(dir, "fit.tsv", "model","nobs","rank","df_model","df_resid","scale","ssr","r_squared","converged")) {
            for (var entry : groups.entrySet()) {
                var rows = entry.getValue();
                var design = new double[rows.size()][];
                var y = new double[rows.size()];
                for (int i = 0; i < y.length; i++) { design[i] = rows.get(i).design(); y[i] = rows.get(i).response(); }
                var fit = StatsmodelsOls.fit(design, y);
                String name = entry.getKey();
                if (fit.rank() < design[0].length) warnings.add("Rank-deficient design in model " + name
                        + ". Inspect collinear terms before interpreting the minimum-norm coefficients.");
                if (fit.solveRank() != fit.rank()) warnings.add("The pseudoinverse and residual degrees of freedom use distinct source cutoffs in model " + name + ".");
                if (fit.illConditioned()) warnings.add("Ill-conditioned design in model " + name
                        + ". Check units and collinearity. Use --python with the selected release for a historical comparison.");
                if (fit.dfResidual() == 0) warnings.add("Zero residual degrees of freedom in model " + name
                        + ". Standard errors and t inference are undefined.");
                if (!Double.isFinite(fit.rSquared())) warnings.add("R-squared is undefined in model " + name + ". Inspect response variation.");
                for (int j = 0; j < fit.coefficients().length; j++) {
                    var c = fit.coefficients()[j];
                    String term = intercept && j == 0 ? "const" : predictors.get(j - (intercept ? 1 : 0));
                    coef.printRecord(name,term,c.estimate(),c.standardError(),c.statistic(),c.pValue(),c.lower(),c.upper());
                }
                fits.printRecord(name,y.length,fit.rank(),fit.dfModel(),fit.dfResidual(),fit.scale(),
                        fit.sumSquaredResiduals(),fit.rSquared(),"");
            }
        }
        manifest.put("model_count", groups.size());
    }

    private static int column(List<String> header, String name) {
        int i = header.indexOf(name);
        if (i < 0) throw new IllegalArgumentException("Unknown input column " + name);
        return i;
    }

    private static double value(String text, String column, int line) throws IOException {
        try {
            double result = Double.parseDouble(text);
            if (Double.isFinite(result)) return result;
        } catch (NumberFormatException ignored) {
            // Report the column and source line with the same diagnostic for missing and nonnumeric fields.
        }
        throw new IOException("Expected a finite number in column " + column + " at line " + line);
    }
}
