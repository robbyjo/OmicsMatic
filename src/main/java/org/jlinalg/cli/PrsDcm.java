/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import java.util.stream.IntStream;
import jdistlib.Normal;
import static org.jlinalg.cli.PrsDcmData.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** P088. Analyze each discovery score without rescaling it in a subgroup. */
final class PrsDcm {
    private PrsDcm() {}
    static final String HELP = """
            prs-validation dcm --cohort aou|aumc --input TSV --standardize sample|population --out NEW
              P088. Raw GWAS and MTAG sums, aligned outcomes and ten ancestry PCs.
              Use columns PGS004946 and PGS004947 for aou or PGS004950 and PGS004951 for aumc.
              Alternatively supply --gwas TABLE --mtag TABLE with FID, IID and SCORE1_SUM or BETA_SUM.
              For aou optionally add --tertiles pooled|within --tertile-score gwas|mtag
              --carrier-adjustment covariates|none. Review WARNINGS.md and exclusions.tsv.
              Exit 3 means restore inputs or check eligibility. Exit 2 means correct invalid data or settings.
              See docs/literature/prs-dcm.md. Protect small cell counts.
            """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                Set.of("input","cohort","out","standardize","gwas","mtag","tertiles","tertile-score","carrier-adjustment"));
        return execute("prs-validation","dcm",opts,out,err,
                (dir,m,w) -> analyze(opts,dir,m,w,read(opts,m,w)));
    }

    static int[] members(Cohort d, String group) {
        return IntStream.range(0,d.people().length).filter(i -> {
            Person p = d.people()[i];
            if (p.outcome() < 0) return false;
            boolean eur = p.ancestry().equals("EUR");
            if (group.startsWith("EUR_") && !eur) return false;
            return switch (group) {
                case "ALL" -> true;
                case "NON_EUR" -> !eur && !p.ancestry().equals("NA");
                case "MALE", "EUR_MALE" -> p.male();
                case "FEMALE", "EUR_FEMALE" -> !p.male();
                case "POSITIVE", "EUR_POSITIVE" -> p.outcome() == 0 || p.carrier() == 1;
                case "NEGATIVE", "EUR_NEGATIVE" -> p.outcome() == 0 || p.carrier() == 0;
                default -> p.ancestry().equals(group);
            };
        }).toArray();
    }

    static int width(boolean age, boolean sex) {
        return 11 + (age ? 2 : 0) + (sex ? 1 : 0);
    }

    static void adjust(Person p, double[] x, boolean age, boolean sex) {
        x[0] = 1;
        System.arraycopy(p.pcs(), 0, x, 1, 10);
        if (age) {
            x[11] = p.age() - 50;
            x[12] = x[11] * x[11];
        }
        if (sex) x[age ? 13 : 11] = p.male() ? 1 : 0;
    }

    record Odds(double beta, double se, double p, double or, double low, double high) {
        static Odds of(PrsDcmFit.Result fit, int j) throws IOException {
            double beta = fit.beta()[j], se = fit.se()[j];
            double p = 2 * Normal.cumulative(-Math.abs(beta / se), 0, 1, true, false);
            double low = Math.exp(beta - 1.96 * se), high = Math.exp(beta + 1.96 * se);
            if (!Double.isFinite(high) || low == 0 || !Double.isFinite(p))
                throw new IOException("Unreportable odds or uncertainty. Check group size and separation");
            return new Odds(beta, se, p, Math.exp(beta), low, high);
        }
    }

    private record Association(Odds odds, PrsDcmMetrics.Result raw, PrsDcmMetrics.Result adjusted) {}

    private static Association estimate(Cohort d, int[] index, boolean sex, double[] z) throws IOException {
        int n = index.length, col = width(d.aou(), sex);
        double[][] x = new double[n][col+1];
        double[] y = new double[n], score = new double[n];
        int cases = 0;
        for (int i=0; i<n; i++) {
            Person p = d.people()[index[i]];
            y[i] = p.outcome();
            cases += p.outcome();
            adjust(p, x[i], d.aou(), sex);
            x[i][col] = score[i] = z[index[i]];
        }
        if (cases < 2 || n-cases < 2) throw new IOException("Need at least two cases and two controls");
        var fit = PrsDcmFit.fit(x, y);
        return new Association(Odds.of(fit, col), PrsDcmMetrics.compute(y,score),
                PrsDcmMetrics.compute(y,fit.fitted()));
    }

    private static void measure(TableWriter table, String id, String group, String method,
                                PrsDcmMetrics.Result m) throws IOException {
        table.printRecord(id, group, method, m.auc(), m.low(), m.high(), m.prArea(), m.averagePrecision());
    }

    static void omit(TableWriter excluded, List<String> warnings, String model, String group, int n,
                     IOException problem) throws IOException {
        excluded.printRecord(model, group, n, problem.getMessage());
        warnings.add("Skipped " + model + " / " + group + ". " + problem.getMessage()
                + ". Review selection, outcome counts, covariate rank and separation before retrying.");
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings, Cohort d) throws IOException {
        var primary = d.aou() ? Set.of("ALL","EUR","AFR","AMR")
                : Set.of("ALL","EUR","NON_EUR","MALE","FEMALE");
        var groups = d.aou() ? List.of("ALL","EUR","AFR","AMR")
                : List.of("ALL","EUR","NON_EUR","FEMALE","MALE","EUR_FEMALE","EUR_MALE",
                        "POSITIVE","EUR_POSITIVE","NEGATIVE","EUR_NEGATIVE");
        double cutoff = 0.05 / (2 * primary.size());
        warnings.add("Verify discovery exclusions and raw score provenance. P088 Table 32 labels its second"
                + " block GWAS-DCM but repeats MTAG in rows 19-28. Do not infer score identity from row order.");
        warnings.add("Protect subgroup counts. Discrimination is estimated on the fitted sample."
                + " Validate independently before generalizing. No absolute risk calibration is performed.");
        int reported = 0;
        try (var assoc = output(dir, "associations.tsv", "model","group","n","cases","controls","beta","se",
                     "p","or","low","high","cutoff","significant");
             var disc = output(dir, "discrimination.tsv", "model","group","prediction","auc","low","high",
                     "pr_trapezoid","average_precision");
             var omit = output(dir,"exclusions.tsv","model","group","n","reason")) {
            for (String g : groups) {
                int[] ids = members(d,g);
                int cases = Arrays.stream(ids).map(i -> d.people()[i].outcome()).sum();
                boolean sex = !Set.of("FEMALE","MALE","EUR_FEMALE","EUR_MALE").contains(g);
                for (int k=0; k<2; k++) {
                    String model = d.models()[k];
                    Association a;
                    try {
                        a = estimate(d,ids,sex,d.scores()[k]);
                    } catch (IOException e) {
                        omit(omit,warnings,model,g,ids.length,e);
                        continue;
                    }
                    Odds v = a.odds;
                    boolean test = primary.contains(g);
                    assoc.printRecord(model,g,ids.length,cases,ids.length-cases,v.beta,v.se,v.p,v.or,v.low,v.high,
                            test ? Double.toString(cutoff) : "NA", test ? Boolean.toString(v.p < cutoff) : "NA");
                    measure(disc,model,g,"score",a.raw);
                    measure(disc,model,g,"adjusted",a.adjusted);
                    reported++;
                }
            }
            if (reported == 0) throw new IOException("No subgroup was estimable");
            PrsDcmContrasts.run(opts,dir,d,omit,warnings);
        }
        manifest.put("association_models_reported",reported);
        manifest.put("association_models_requested",groups.size()*2);
    }
}
