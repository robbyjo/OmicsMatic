/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Explicit P128 longitudinal study designs. */
final class StudyTrajectory {
    private StudyTrajectory() {}
    static final String HELP = """
            study-regression trajectory --input VISITS.tsv[.gz] --out NEW --profile paper|archive
              [--prepare-only true] [--rscript PATH] [--library DIR] [--timeout SECONDS]
              For ages 60-80, keep complete visits at two or more distinct ages per participant.
              Columns: id age prs score sex education apoe2dos apoe4dos pc_1 through pc_10.
              Paper requires ancestry and uses k=5. Archive omits ancestry and uses k=4.
              Both use visit-level PRS quantiles and smooths by group with random intercepts
              and age slopes. --prepare-only true writes eligibility and design without a fit.
              Otherwise supply Rscript with gamm4 0.2-6 and ggeffects 2.0.0. Missing packages
              skip with exit 3. Check WARNINGS.md and docs/literature/ordered-trajectories.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts = FollowupSupport.options(args, Set.of("input","out","profile","prepare-only",
                "rscript","library","timeout"));
        return VariantScoreAnalysis.execute("study-regression","trajectory",opts,out,err,(dir,manifest,warnings) -> {
            boolean paper = switch (FollowupSupport.required(opts,"profile")) {
                case "paper" -> true;
                case "archive" -> false;
                default -> throw new IOException("Select --profile paper or archive");
            };
            boolean prepare = switch (opts.getOrDefault("prepare-only","false")) {
                case "true" -> true;
                case "false" -> false;
                default -> throw new IOException("Use --prepare-only true or false");
            };
            if (prepare && !Collections.disjoint(opts.keySet(),List.of("rscript","library","timeout")))
                throw new IOException("Remove runtime options for --prepare-only true");
            var cohort = StudyVisits.prepare(opts,dir,manifest,warnings,paper,prepare);
            manifest.put("prepare_only",prepare);
            warnings.add("The article reports k=5 with ancestry. The archived example uses k=4 without ancestry. "
                    + "Selected "+opts.get("profile")+". Visit counts affect both age centering and PRS cutpoints.");
            if (prepare) {
                warnings.add("Preparation only. No model fitted. Omit --prepare-only to fit and predict.");
                return;
            }
            String library = opts.containsKey("library") ? Path.of(opts.get("library")).toAbsolutePath().toString() : "-";
            Path script = dir.resolve("trajectory.R"), log = dir.resolve("trajectory.log");
            try (var source = StudyTrajectory.class.getResourceAsStream("/org/jlinalg/omics/study_trajectory.R")) {
                if (source==null) throw new IOException("Missing bundled trajectory.R. Rebuild the executable JAR");
                Files.copy(source,script);
            }
            int code = process(List.of(FollowupSupport.executable(opts.getOrDefault("rscript","Rscript")),
                    "--vanilla",script.toAbsolutePath().toString(),library,opts.get("profile"),
                    Double.toString(cohort.median())),log,dir,FollowupSupport.integer(opts,"timeout",3600,1,604800));
            if (code==3) throw new VariantScoreAnalysis.Unavailable(diagnostic(log));
            if (code!=0) throw new IOException("Trajectory fit failed. "+diagnostic(log));
            verify(dir,cohort,warnings);
            Files.delete(script);
            Files.delete(dir.resolve("model-input.tsv"));
            if (Files.size(log)>0) warnings.add("Read trajectory.log before inference. "+diagnostic(log));
            warnings.add("Review settings.tsv. The plotted intervals are pointwise predictions at the package's "
                    + "reference covariates. They do not include subject-specific random effects.");
            manifest.put("model","Gaussian REML with PRS-specific age smooths and participant intercepts and slopes");
        });
    }

    private static void verify(Path dir, StudyVisits.Summary cohort, List<String> warnings) throws IOException {
        try (var t = open(dir.resolve("fit.tsv"),"visits","participants","log_likelihood","residual_sd","singular")) {
            var rows = t.getRecords();
            if (rows.size()!=1) throw new IOException("Expected one fitted model");
            var row = rows.get(0);
            number(field(row,"log_likelihood"),"log likelihood");
            if (number(field(row,"visits"),"visits")!=cohort.visits()
                    || number(field(row,"participants"),"participants")!=cohort.participants()
                    || number(field(row,"residual_sd"),"residual SD")<=0)
                throw new IOException("Inconsistent fitted participant counts or residual scale");
            if (field(row,"singular").equals("TRUE"))
                warnings.add("Singular mixed model. Inspect variance components and support for random slopes before interpreting.");
            else if (!field(row,"singular").equals("FALSE")) throw new IOException("Unknown singularity diagnostic");
        }
        try (var t = open(dir.resolve("runtime.tsv"),"gamm4","ggeffects","R","lme4","mgcv")) {
            var rows = t.getRecords();
            if (rows.size()!=1 || !field(rows.get(0),"gamm4").equals("0.2-6")
                    || !field(rows.get(0),"ggeffects").equals("2.0.0"))
                throw new IOException("Unexpected trajectory runtime versions");
        }
        var seen = new HashSet<String>();
        try (var t = open(dir.resolve("predictions.tsv"),"age","group","estimate","se","lower","upper")) {
            for (var r : t) {
                String group = field(r,"group");
                double ix = 2*(number(field(r,"age"),"age")-60);
                double y = number(field(r,"estimate"),"estimate");
                if (!group.matches("Q[1-4]") || Math.abs(ix-Math.rint(ix))>1e-7 || ix< -1e-7 || ix>40+1e-7
                        || !seen.add(group+"-"+Math.round(ix)) || number(field(r,"se"),"standard error")<=0
                        || number(field(r,"lower"),"lower")>y || number(field(r,"upper"),"upper")<y)
                    throw new IOException("Invalid trajectory grid, standard error or interval");
            }
        }
        if (seen.size()!=164) throw new IOException("Expected 41 ages in each of four PRS groups");
        try (var t = open(dir.resolve("coefficients.tsv"),"term","estimate","se")) {
            int slopes = 0;
            for (var r : t) {
                if (field(r,"term").startsWith("s(age_centered)")) slopes++;
                number(field(r,"estimate"),"coefficient");
                if (number(field(r,"se"),"standard error")<=0) throw new IOException("Unstable trajectory coefficient");
            }
            if (slopes!=4*(cohort.basis()-1)) throw new IOException("Unexpected spline coefficient count");
        }
        for (String name : List.of("settings.tsv","variance.tsv","trajectory.pdf"))
            if (Files.size(dir.resolve(name))==0) throw new IOException("Missing "+name);
    }
}
