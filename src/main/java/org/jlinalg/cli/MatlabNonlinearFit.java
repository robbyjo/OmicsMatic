/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class MatlabNonlinearFit {
    static final Set<String> OPTIONS = Set.of("input","out","x","y","model","formula","initial","alpha","max-iterations");
    static final String HELP = """
            matlab fitnlm --input TSV[.gz] --x NAME[,NAME] --y NAME --initial N[,N] --out NEW
              (--model brdu-pulse|power-sum|interaction | --formula EXPR) [--alpha 0.05 --max-iterations 1000]
              brdu-pulse fits tau,m,ti,sigma in this order. power-sum and interaction take two predictors.
              Formulas accept x1,x2,... and b1,b2,..., arithmetic and exp/log/sqrt/erf/sin/cos.
              coefficients.tsv contains individual two-sided Student-t Wald intervals on the original scale.
            """;
    private MatlabNonlinearFit() {}

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        Path path = Path.of(FollowupSupport.required(opts,"input"));
        if (!Files.exists(path)) throw new NoSuchFileException(path.toString());
        String[] x = FollowupSupport.required(opts,"x").split(",",-1);
        String y = FollowupSupport.required(opts,"y");
        double[] initial = Arrays.stream(FollowupSupport.required(opts,"initial").split(",",-1))
                .mapToDouble(Double::parseDouble).toArray();
        if (initial.length == 0 || Arrays.stream(initial).anyMatch(v -> !Double.isFinite(v)))
            throw new IOException("Supply finite starting values for all coefficients");
        var names = new ArrayList<>(Arrays.asList(x)); names.add(y);
        if (names.stream().anyMatch(String::isBlank) || new HashSet<>(names).size()!=names.size())
            throw new IOException("Select distinct nonempty predictor and response columns");
        if (opts.containsKey("model") == opts.containsKey("formula"))
            throw new IOException("Choose exactly one of --model and --formula");
        String name = opts.getOrDefault("model","formula");
        boolean pulse = name.equals("brdu-pulse");
        MatlabNonlinearFormula.Value model;
        String formula;
        if (pulse) {
            if (x.length!=1 || initial.length!=4) throw new IOException("brdu-pulse takes one time column and four initial values: tau,m,ti,sigma");
            formula = "Cerezo-Wallis et al. equation 5";
            model = (b,row) -> MatlabNonlinearPulse.value(b,row[0]);
        } else {
            formula = switch (name) {
                case "power-sum" -> "b1+b2*x1^b3+b4*x2^b5";
                case "interaction" -> "b1+b2*x1+b3*x2+b4*x1*x2";
                case "formula" -> FollowupSupport.required(opts,"formula");
                default -> throw new IOException("Unknown model " + name);
            };
            if (!name.equals("formula") && (x.length!=2 || initial.length!=(name.equals("power-sum") ? 5 : 4)))
                throw new IOException("Wrong predictor or coefficient count for " + name);
            model = MatlabNonlinearFormula.compile(formula,initial.length,x.length);
        }
        double alpha = MatlabNonlinearIntervals.alpha(opts);
        int limit = Integer.parseInt(opts.getOrDefault("max-iterations","1000"));
        if (limit < 1 || limit > Integer.MAX_VALUE/4) throw new IOException("Invalid iteration limit");
        var data = new ArrayList<MatlabNonlinearSolver.Row>();
        int missing = 0;
        try (var table = IntogenTables.open(path,names)) {
            for (var row : table) {
                if (!row.isConsistent()) throw new IOException("Inconsistent TSV width at row " + row.getRecordNumber());
                double[] predictors = new double[x.length];
                for (int k = 0; k < x.length; k++) predictors[k] = IntogenTables.numeric(row.get(x[k]));
                double obs = IntogenTables.numeric(row.get(y));
                if (Double.isInfinite(obs) || Arrays.stream(predictors).anyMatch(Double::isInfinite))
                    throw new IOException("Infinite data value at row " + row.getRecordNumber());
                if (Double.isNaN(obs) || Arrays.stream(predictors).anyMatch(Double::isNaN)) { missing++; continue; }
                if (pulse && predictors[0] < 0) throw new IOException("brdu-pulse requires nonnegative time");
                data.add(new MatlabNonlinearSolver.Row(row.getRecordNumber(),predictors,obs));
            }
        }
        if (data.size() < initial.length) throw new IOException("Fewer complete observations than fitted coefficients");
        if (missing > 0) warnings.add("Omitted " + missing + " rows with missing selected values. Check the complete observation count.");
        MatlabNonlinearSolver.Result fit;
        try {
            fit = new MatlabNonlinearSolver(data,model,pulse).fit(initial,limit);
        } catch (RuntimeException e) {
            throw new IOException("Nonlinear fit failed. Check starting values, predictor variation and formula domain: " + e.getMessage(),e);
        }
        if (fit.rank() < initial.length) warnings.add("Rank-deficient fitted Jacobian (" + fit.rank() + " of " + initial.length
                + "). The coefficient estimates are not jointly identifiable. Standard errors and intervals are unavailable.");
        else if (fit.condition() > 1e6) warnings.add("The fitted Jacobian is ill-conditioned. Examine starting-value sensitivity before interpreting coefficient intervals.");
        if (fit.physicalRank() < fit.rank()) warnings.add("Coefficient scales reduce the raw physical Jacobian numerical rank to "
                + fit.physicalRank() + ". Inspect sensitivity and uncertainty before interpreting estimates.");
        if (fit.df() == 0) warnings.add("Zero residual degrees of freedom. Standard errors and intervals are unavailable.");
        double critical = MatlabNonlinearIntervals.critical(alpha,fit.df());
        if (pulse && (fit.coefficients()[0] <= critical*fit.se()[0] || fit.coefficients()[1] <= critical*fit.se()[1]
                || fit.coefficients()[3] <= critical*fit.se()[3])) warnings.add("At least one original-scale Wald interval crosses zero for a positive pulse parameter. The interval was retained; inspect parameter uncertainty and starting-value sensitivity.");
        String[] labels = pulse ? new String[]{"tau","m","ti","sigma"} : new String[initial.length];
        var coefficients = new ArrayList<MatlabNonlinearIntervals.Coefficient>();
        for (int k = 0; k < initial.length; k++)
            coefficients.add(new MatlabNonlinearIntervals.Coefficient(pulse ? labels[k] : "b"+(k+1),fit.coefficients()[k],fit.se()[k]));
        MatlabNonlinearIntervals.write(dir,coefficients,critical);
        try (var table = VariantScoreAnalysis.output(dir,"fitted.tsv","input_row","observed","fitted","residual")) {
            for (int i = 0; i < data.size(); i++) {
                var row = data.get(i); double f = fit.predictions()[i];
                table.printRecord(row.row(),row.y(),f,row.y()-f);
            }
        }
        try (var table = VariantScoreAnalysis.output(dir,"fit.tsv","n","omitted","coefficients","rank","physical_rank","residual_df","rss",
                "rmse","scaled_jacobian_condition","alpha","iterations","evaluations")) {
            table.printRecord(data.size(),missing,initial.length,fit.rank(),fit.physicalRank(),fit.df(),fit.rss(),
                    number(Math.sqrt(fit.rss()/fit.df())),number(fit.condition()),alpha,fit.iterations(),fit.evaluations());
        }
        if (pulse) {
            double last = data.stream().mapToDouble(r -> r.x()[0]).max().orElseThrow();
            double[] times = MatlabNonlinearPulse.landmarks(fit.coefficients(),last);
            if (times == null) warnings.add("A finite pulse peak or postpeak half-height could not be resolved.");
            else {
                try (var table = VariantScoreAnalysis.output(dir,"landmarks.tsv","peak_time","peak_response",
                        "postpeak_half_height_time","elapsed_peak_to_half")) {
                    table.printRecord(times[0],times[1],times[2],times[3]);
                }
                if (times[2]>last) warnings.add("The postpeak half-height lies beyond the observed time range.");
            }
        }
        manifest.put("model",name); manifest.put("formula",formula); manifest.put("initial",initial);
        manifest.put("predictors",x); manifest.put("response",y); manifest.put("alpha",alpha);
    }

    private static Object number(double v) { return Double.isFinite(v) ? v : "NA"; }
}
