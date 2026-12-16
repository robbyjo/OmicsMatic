/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.EigenDecomposition;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R042. The authors pass independent, positive-exposure instruments directly to extractForSlope. */
final class MrLocusCli {
    private MrLocusCli() {}

    static final String HELP = """
            mrlocus --input TSV --ld TSV --chr 1..22 --start BP --end BP --out NEW
              [--mode fit|prune] [--rscript FILE] [--iterations 10000] [--seed 4321] [--timeout 3600]
            R042 cis-MR. Supply a 1-based inclusive gene body, forward-strand SNPs on one build,
            exposure and outcome summary statistics, and a labelled square matrix of signed LD r.
            Select MAF > 0.01, exposure P < 5e-8, within 200 kb, pairwise r-squared < 0.01.
            prune runs in Java. fit (default) requires --rscript and mrlocus 0.0.26 with rstan.
            See docs/mrlocus.md for TSV schemas, sampling checks and interpretation.
            SKIP3. Restore missing inputs or install dependencies where permitted.
            FAIL2. Check formats, allele coding, fit and convergence. No failed estimates are kept.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input","ld","chr","start","end","mode","out",
                    "rscript","iterations","seed","timeout"));
            String mode = opts.getOrDefault("mode", "fit");
            if (!mode.equals("fit") && !mode.equals("prune"))
                throw new IllegalArgumentException("Choose --mode fit or prune");
            if (mode.equals("prune") && !Collections.disjoint(opts.keySet(), Set.of("rscript","iterations","seed","timeout")))
                throw new IllegalArgumentException("Use --mode fit with R or sampler options");
            return VariantScoreAnalysis.execute("mrlocus", mode, opts, out, err,
                    (dir, manifest, warnings) -> analyze(opts, mode, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mrlocus --help.");
            return 2;
        }
    }

    private record Site(String id, int chr, int bp, double maf, double p, String effect, String other,
                        double bx, double sx, double by, double sy, boolean swap, boolean flip) {
        String exclusion(int target, int start, int end) {
            if (chr != target || bp < start - 200_000 || bp > end + 200_000L) return "outside_cis";
            if (maf <= .01) return "maf";
            if (p >= 5e-8) return "exposure_p";
            return null;
        }
    }

    private static int chromosome(String value) throws IOException {
        int c = positive(value, "chr");
        if (c > 22) throw new IOException("Use autosomes 1 through 22");
        return c;
    }

    private static List<Site> read(Path input) throws IOException {
        var rows = new ArrayList<Site>();
        var ids = new HashSet<String>();
        var positions = new HashSet<Long>();
        try (var table = open(input, "variant","chr","bp","maf","p_exposure",
                "effect_exposure","other_exposure","beta_exposure","se_exposure",
                "effect_outcome","other_outcome","beta_outcome","se_outcome")) {
            for (var row : table) {
                String id = field(row,"variant");
                int chr = chromosome(field(row,"chr")), bp = positive(field(row,"bp"),"bp");
                if (!id.matches("[A-Za-z0-9][A-Za-z0-9_.:-]*") || !ids.add(id) || !positions.add(((long)chr << 32) | bp))
                    throw new IOException("Expected one unique SNP ID and position per row, check " + id);
                double maf = number(field(row,"maf"),"maf"), p = number(field(row,"p_exposure"),"p_exposure");
                double bx = number(field(row,"beta_exposure"),"beta_exposure");
                double by = number(field(row,"beta_outcome"),"beta_outcome");
                double sx = number(field(row,"se_exposure"),"se_exposure");
                double sy = number(field(row,"se_outcome"),"se_outcome");
                if (maf < 0 || maf > .5 || p < 0 || p > 1 || sx <= 0 || sy <= 0 || (bx == 0 && p < 5e-8))
                    throw new IOException("Check MAF, P, exposure effect and positive standard errors for " + id);
                String a = field(row,"effect_exposure"), b = field(row,"other_exposure");
                String c = field(row,"effect_outcome"), d = field(row,"other_outcome");
                boolean swap = a.equals(d) && b.equals(c);
                if (!a.matches("[ACGT]") || !b.matches("[ACGT]") || a.equals(b)
                        || !(swap || (a.equals(c) && b.equals(d))))
                    throw new IOException("Check forward-strand SNP allele pairs for " + id);
                boolean flip = bx < 0;
                rows.add(new Site(id, chr, bp, maf, p, flip ? b : a, flip ? a : b,
                        Math.abs(bx), sx, swap != flip ? -by : by, sy, swap, flip));
            }
        }
        if (rows.isEmpty()) throw new IOException("Empty summary table");
        return rows;
    }

    private record Ld(Map<String,Integer> index, double[][] r) {
        boolean linked(Site a, Site b) {
            return Math.abs(r[index.get(a.id)][index.get(b.id)]) >= 0.1;
        }
    }

    private static Ld readLd(Path file, List<Site> candidates) throws IOException {
        try (var table = open(file,"variant")) {
            List<String> names = table.getHeaderNames();
            int n = names.size() - 1;
            if (!names.get(0).equals("variant") || n != candidates.size() || n > 1000)
                throw new IOException("LD must start with variant and cover exactly the " + candidates.size()
                        + " eligible SNPs (maximum 1000). Check the cis, MAF and P filters");
            var index = new HashMap<String,Integer>();
            for (int i = 0; i < n; i++) index.put(names.get(i + 1), i);
            for (var s : candidates) if (!index.containsKey(s.id))
                throw new IOException("Missing LD column for " + s.id);
            var seen = new HashSet<String>();
            double[][] r = new double[n][n];
            for (var row : table) {
                String id = field(row,"variant");
                if (!index.containsKey(id) || !seen.add(id)) throw new IOException("Unknown or repeated LD row " + id);
                int i = index.get(id);
                for (int j = 0; j < n; j++) {
                    double x = number(field(row,names.get(j + 1)), "LD correlation");
                    if (Math.abs(x) > 1 || (i == j && x != 1))
                        throw new IOException("LD requires signed correlations in [-1,1] with unit diagonal");
                    r[i][j] = x;
                }
            }
            if (seen.size() != n) throw new IOException("Incomplete LD matrix");
            for (int i = 0; i < n; i++) for (int j = 0; j < i; j++)
                if (r[i][j] != r[j][i]) throw new IOException("LD matrix must be symmetric");
            double[] eigen = new EigenDecomposition(new Array2DRowRealMatrix(r,false)).getRealEigenvalues();
            if (Arrays.stream(eigen).anyMatch(x -> !Double.isFinite(x) || x < -1e-8))
                throw new IOException("LD is not positive semidefinite. Check reference sample and rounding");
            return new Ld(index, r);
        }
    }

    private static void analyze(Map<String,String> opts, String mode, Path dir,
                                Map<String,Object> manifest, List<String> warnings) throws Exception {
        int chr = chromosome(required(opts,"chr"));
        int start = positive(required(opts,"start"), "start"), end = positive(required(opts,"end"), "end");
        if (start > end) throw new IOException("Gene start exceeds end");
        Pin input = input(opts,"input");
        manifest.put("summary_sha256", input.sha256());
        var rows = read(input.path());
        var reason = new HashMap<String,String>();
        var eligible = new ArrayList<Site>();
        for (Site s : rows) {
            String exclusion = s.exclusion(chr,start,end);
            if (exclusion == null) eligible.add(s);
            else reason.put(s.id, exclusion);
        }
        manifest.put("eligible", eligible.size());
        if (eligible.isEmpty()) throw new IOException("No eligible cis instruments. Check the region, MAF and exposure P");
        Pin ldPin = input(opts,"ld");
        manifest.put("ld_sha256", ldPin.sha256());
        Ld ld = readLd(ldPin.path(),eligible);
        // Stable sort reproduces input-order tie breaking in the released R function.
        eligible.sort(Comparator.comparingDouble(Site::p));
        var selected = new ArrayList<Site>();
        var blockers = new HashMap<String,String>();
        for (Site s : eligible) {
            for (Site lead : selected) if (ld.linked(s,lead)) {
                blockers.put(s.id,lead.id);
                break;
            }
            if (blockers.containsKey(s.id)) reason.put(s.id,"ld");
            else selected.add(s);
        }
        manifest.put("selected",selected.size());
        try (var audit = output(dir,"selection.tsv","variant","status","blocked_by","outcome_swapped","exposure_flipped");
             var instruments = output(dir,"instruments.tsv","variant","chr","bp","effect","other",
                     "beta_exposure","se_exposure","beta_outcome","se_outcome")) {
            for (Site s : rows) audit.printRecord(s.id,reason.getOrDefault(s.id,"selected"),
                    blockers.getOrDefault(s.id,""),s.swap,s.flip);
            for (Site s : selected) instruments.printRecord(s.id,s.chr,s.bp,s.effect,s.other,s.bx,s.sx,s.by,s.sy);
        }
        if (mode.equals("fit")) {
            if (selected.size() < 2)
                throw new IOException("Fit needs at least two independent instruments. Inspect --mode prune");
            MrLocusFit.run(opts, dir, manifest, warnings, selected.size());
        }
        input.check();
        ldPin.check();
    }
}
