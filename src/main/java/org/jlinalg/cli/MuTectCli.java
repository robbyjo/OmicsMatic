/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Retrospective statistical review of supplied R006 human leukemia panel measurements. */
final class MuTectCli {
    private MuTectCli() {}

    private static final String HELP = """
            mutect panel --input evidence.tsv[.gz] --out NEW
              Audit legacy tumor log likelihood ratios from anonymous count summaries.
              Check the separate R006 panel exclusions using supplied review flags.
            mutect benchmark --input table1.tsv[.gz] --out NEW
              Compare the original method paper's Q35 sensitivity matrix with two error models.
              Supply depth, fraction and reported sensitivity as described in docs/literature/mutect.md.
            No genomic formats, raw processing, new calls or clinical interpretation.
            SKIP3 missing input. FAIL2 invalid or conflicting rows. Inspect WARNINGS.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            require(op.equals("panel") || op.equals("benchmark"),"Choose panel or benchmark");
            var opt = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), Set.of("input","out"));
            return VariantScoreAnalysis.execute("mutect",op,opt,out,err,(dir,m,warnings) -> {
                Pin file = input(opt,"input");
                m.put("input_sha256",file.sha256());
                m.put("method","Cibulskis et al. 2013, PMC3833702");
                var summary = new LinkedHashMap<String,Integer>();
                if (op.equals("panel")) {
                    m.put("study","R006");
                    m.put("reported_version","unspecified");
                    panel(file.path(),dir,summary,warnings);
                } else {
                    m.put("benchmark","MuTect Supplementary Table 1");
                    m.put("agreement_tolerance",TOLERANCE);
                    benchmark(file.path(),dir,summary,warnings);
                }
                require(summary.get("rows") > 0,"Supply at least one data row");
                try (var f = output(dir,"summary.tsv","metric","count")) {
                    for (var e : summary.entrySet()) f.printRecord(e.getKey(),e.getValue());
                }
                file.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mutect --help.");
            return 2;
        }
    }

    private static void require(boolean condition, String message) {
        if (!condition) throw new IllegalArgumentException(message);
    }

    private static void record(Map<String,Integer> s, String key, boolean yes) {
        s.merge(key,yes ? 1 : 0,Math::addExact);
    }

    // Log10 L(f)/L(0) for one supplied quality stratum. The remaining category
    // has probability error/3 under both models, so its contribution cancels.
    private static double contribution(long ref, long alt, double error, double f) {
        double correct = 1-error;
        double wrong = error/3;
        return ref * Math.log10((f*wrong+(1-f)*correct)/correct)
                + alt * Math.log10((f*correct+(1-f)*wrong)/wrong);
    }

    private static final String[] BINS = {"quality","ref_plus","ref_minus","alt_plus","alt_minus",
            "other_plus","other_minus"};
    private static final String[] FLAGS = {"nonsynonymous","in_1000g","common_dbsnp142",
            "low_quality_region","universal_with_controls","noisy_sample","gnomad_excluded","visual_excluded"};

    private static int count(String text, String key, long row) {
        require(text.matches("[0-9]{1,9}"),"Check " + key + " at row " + row);
        return Integer.parseInt(text);
    }

    private record Observations(long depth, long alt, double fraction, double lod, boolean oneDirection) {}

    private static Observations measure(CSVRecord r) throws IOException {
        int[][] values = new int[BINS.length][];
        long[] totals = new long[BINS.length];
        for (int i=0; i<BINS.length; i++) {
            String[] tokens = field(r,BINS[i]).split(",",-1);
            require(tokens.length <= 93 && (i == 0 || tokens.length == values[0].length),
                    "Check vector lengths at row " + r.getRecordNumber());
            values[i] = new int[tokens.length];
            for (int j=0; j<tokens.length; j++) {
                values[i][j] = count(tokens[j],BINS[i],r.getRecordNumber());
                totals[i] += values[i][j];
            }
        }
        long plus = totals[1]+totals[3]+totals[5];
        long minus = totals[2]+totals[4]+totals[6];
        long depth = plus+minus;
        long alt = totals[3]+totals[4];
        require(depth > 0,"No observations at row " + r.getRecordNumber());
        double fraction = (double)alt/depth;
        double lod = 0;
        boolean[] seen = new boolean[94];
        for (int j=0; j<values[0].length; j++) {
            int q = values[0][j];
            require(q >= 1 && q <= 93 && !seen[q],"Use distinct qualities from 1 to 93 at row " + r.getRecordNumber());
            seen[q] = true;
            lod += contribution(values[1][j]+values[2][j],values[3][j]+values[4][j],
                    Math.pow(10,-q/10.0),fraction);
        }
        boolean oneDirection = plus > 0 && minus > 0 && alt > 0 && (totals[3] == 0 || totals[4] == 0);
        return new Observations(depth,alt,fraction,lod,oneDirection);
    }

    private static void panel(Path source, Path dir, Map<String,Integer> summary, List<String> warnings)
            throws IOException {
        var keys = new ArrayList<>(List.of("id","amplicons","below15"));
        keys.addAll(List.of(BINS));
        keys.addAll(List.of(FLAGS));
        var ids = new HashSet<String>();
        try (var table = open(source,keys.toArray(String[]::new));
             var f = output(dir,"panel.tsv","id","depth","support","fraction","tumor_lod","review",
                     "reasons","unresolved")) {
            require(table.getHeaderNames().size() == keys.size(),"Supply only the panel columns");
            for (var row : table) {
                String id = field(row,"id");
                require(id.matches("[A-Za-z0-9_][A-Za-z0-9_.-]{0,79}") && !id.equals("NA") && ids.add(id),
                        "Use unique anonymous IDs at row " + row.getRecordNumber());
                var obs = measure(row);
                int amps = count(field(row,"amplicons"),"amplicons",row.getRecordNumber());
                int low = count(field(row,"below15"),"below15",row.getRecordNumber());
                require(amps > 0 && low <= amps,"Check amplicon totals at " + id);
                var reasons = new ArrayList<String>();
                var unknown = new ArrayList<String>();
                boolean insufficient = 100L*low >= 85L*amps;
                if (insufficient) reasons.add("coverage");
                if (obs.depth < 15) reasons.add("depth");
                if (50*obs.alt < obs.depth) reasons.add("fraction");
                if (obs.oneDirection) reasons.add("one_direction");
                for (String key : FLAGS) {
                    String state = field(row,key);
                    require(state.equals("0") || state.equals("1") || state.equals("NA"),"Check " + key + " at " + id);
                    boolean coding = key.equals("nonsynonymous");
                    if (state.equals("NA")) unknown.add(key);
                    else if (state.equals(coding ? "0" : "1")) reasons.add(coding ? "synonymous" : key);
                }
                String review = insufficient ? "gene_not_evaluable" : !reasons.isEmpty() ? "excluded"
                        : !unknown.isEmpty() ? "incomplete" : "retained_for_review";
                f.printRecord(id,obs.depth,obs.alt,obs.fraction,obs.lod,review,
                        reasons.isEmpty() ? "." : String.join(",",reasons),
                        unknown.isEmpty() ? "." : String.join(",",unknown));
                for (String s : List.of("gene_not_evaluable","excluded","incomplete","retained_for_review"))
                    record(summary,s,s.equals(review));
                record(summary,"unknown_flags",!unknown.isEmpty());
            }
        }
        summary.put("rows",ids.size());
        warnings.add("R006 did not specify a legacy release or individual likelihoods. Review tumor_lod and "
                + "the R006 exclusions separately. No individual calls have been reproduced.");
        if (summary.getOrDefault("unknown_flags",0) > 0)
            warnings.add("Check unresolved flags in panel.tsv and supply documented decisions before interpretation.");
    }

    private static final double TOLERANCE = 1e-11;
    private static final double ERROR = Math.pow(10,-3.5);
    private static final Set<Double> FRACTIONS = Set.of(.01,.02,.03,.04,.05,.10,.15,.20,.25,.30,.35,.40,.45,.50);

    private static int threshold(int n) {
        for (int i=1; i<=n; i++)
            if (contribution(n-i,i,ERROR,(double)i/n) >= 6.3) return i;
        throw new IllegalArgumentException("Cannot reproduce the benchmark threshold");
    }

    private static double tail(int k, int n, double fraction, double errorTerm) {
        double p = fraction*(1-ERROR)+(1-fraction)*errorTerm;
        double result = jdistlib.Binomial.cumulative(k-1,n,p,false,false);
        require(result >= 0 && result <= 1,"Invalid sensitivity calculation");
        return result;
    }

    private static void benchmark(Path source, Path dir, Map<String,Integer> summary, List<String> warnings)
            throws IOException {
        record Cell(int depth, double fraction) {}
        var cells = new HashSet<Cell>();
        try (var table = open(source,"depth","fraction","reported");
             var out = output(dir,"benchmark.tsv","depth","fraction","reported","uniform","worst_case",
                     "uniform_difference","worst_case_difference")) {
            require(table.getHeaderNames().size() == 3,"Supply only depth, fraction and reported");
            for (var row : table) {
                int n = count(field(row,"depth"),"depth",row.getRecordNumber());
                double f = number(field(row,"fraction"),"fraction");
                double published = number(field(row,"reported"),"reported");
                require(n >= 10 && n <= 500 && n%10 == 0 && FRACTIONS.contains(f),
                        "Use a coordinate in Supplementary Table 1 at row " + row.getRecordNumber());
                require(published >= 0 && published <= 1,"Reported sensitivity must be in [0,1]");
                require(cells.add(new Cell(n,f)),"Duplicate benchmark cell at row " + row.getRecordNumber());
                int k = threshold(n);
                double uniform = tail(k,n,f,ERROR/3);
                double worst = tail(k,n,f,ERROR);
                out.printRecord(n,f,published,uniform,worst,uniform-published,worst-published);
                record(summary,"uniform_matches",Math.abs(uniform-published) <= TOLERANCE);
                record(summary,"worst_case_matches",Math.abs(worst-published) <= TOLERANCE);
            }
        }
        summary.put("rows",cells.size());
        if (summary.getOrDefault("uniform_matches",0) < cells.size())
            warnings.add("Check rows with uniform differences above 1e-11. Confirm table identity and rounding.");
        if (summary.getOrDefault("worst_case_matches",0) < cells.size())
            warnings.add("The worst-case formula in the paper differs from supplied values. Inspect both "
                    + "differences in benchmark.tsv. Keep uniform and worst-case calculations separate.");
    }
}
