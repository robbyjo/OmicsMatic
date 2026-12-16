/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R037. Published association matching and power, followed by grouped replication metrics. */
final class PgrmCli {
    private PgrmCli() {}
    private static final String HELP = """
            pgrm evaluate --input RESULTS.tsv --ancestry EAS|ALL|EUR|AFR|SAS|AMR --build hg19|hg38
              --rscript EXE [--seed 440] [--timeout 3600] --out NEW
              Supply SNP, phecode, cases, controls, odds_ratio, P, L95 and U95.
              Use ALT-oriented odds ratios and chromosome:position:REF:ALT labels in the named build.
              Install PGRM 0.1.0 and genpwr 1.0.4 in the R library first.
            pgrm summarize --input annotated.tsv --out NEW
              Java summaries require assoc_ID, phecode, category_string, rep, powered and Power.
              Check unmatched.tsv from evaluate, missing powers and empty denominators in rates.tsv.
              SKIP3. Restore input or dependencies. FAIL2. Correct data or execution settings.
              Retry with fresh output. See docs/literature/pgrm.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            boolean fit = op.equals("evaluate");
            if (!fit && !op.equals("summarize")) throw new IllegalArgumentException("Choose evaluate or summarize");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    fit ? Set.of("input","ancestry","build","rscript","timeout","seed","out") : Set.of("input","out"));
            return VariantScoreAnalysis.execute("pgrm",op,opts,out,err,(dir,m,w) -> {
                Pin data = input(opts,"input");
                m.put("input_sha256",data.sha256());
                Path annotated = fit ? evaluate(opts,data.path(),dir,m,w) : data.path();
                summarize(annotated,dir,m,w);
                data.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See pgrm --help.");
            return 2;
        }
    }

    private static final String PROVIDER = """
            a <- commandArgs(trailingOnly=TRUE)
            requirements <- c(pgrm="0.1.0", genpwr="1.0.4")
            for (k in names(requirements)) {
              if (!requireNamespace(k,quietly=TRUE) ||
                  as.character(packageVersion(k)) != requirements[[k]]) quit(status=3)
            }
            library(data.table)
            setDTthreads(1L)
            writeLines(c(R.version.string,paste(names(requirements),requirements),
                       paste("data.table",packageVersion("data.table"))),"versions.txt")
            x <- fread("cohort.tsv", sep="\\t", colClasses=c(SNP="character",phecode="character"))
            x[, input_row := .I]
            set.seed(as.integer(a[3]))
            y <- pgrm::annotate_results(x, use_allele_dir=TRUE, ancestry=a[1], build=a[2],
                                      calculate_power=TRUE, annotate_CI_overlap=TRUE, LOUD=FALSE)
            fwrite(y, "annotated.tsv", sep="\\t", na="NA")
            fwrite(x[!input_row %in% y$input_row, .(input_row,SNP,phecode)],
                   "unmatched.tsv", sep="\\t", na="NA")
            """;

    private static Path evaluate(Map<String,String> opts, Path input, Path dir, Map<String,Object> m,
                                 List<String> warnings) throws Exception {
        String ancestry = FollowupSupport.required(opts,"ancestry").toUpperCase(Locale.ROOT);
        String build = FollowupSupport.required(opts,"build").toLowerCase(Locale.ROOT);
        if (!Set.of("EAS","ALL","EUR","AFR","SAS","AMR").contains(ancestry)
                || !Set.of("hg19","hg38").contains(build)) throw new IOException("Check --ancestry and --build");
        int seed = FollowupSupport.integer(opts,"seed",440,0,Integer.MAX_VALUE);
        m.put("seed",seed);
        int seconds = FollowupSupport.integer(opts,"timeout",3600,1,604800);
        String[] columns = {"SNP","phecode","cases","controls","odds_ratio","P","L95","U95"};
        int count = 0;
        try (var raw = open(input,columns); var cohort = output(dir,"cohort.tsv",columns)) {
            for (var row : raw) {
                count++;
                String snp = field(row,"SNP"), code = field(row,"phecode");
                if (!snp.matches("[^:\\s]+:[0-9]+:[^:\\s]+:[^:\\s]+") || !code.matches("[0-9]+(?:\\.[0-9]+)?"))
                    throw new IOException("Check SNP and V1.2 phecode at row " + count);
                int cases = positive(field(row,"cases"),"cases"), controls = positive(field(row,"controls"),"controls");
                double or = number(field(row,"odds_ratio"),"odds ratio"), p = number(field(row,"P"),"P");
                double low = number(field(row,"L95"),"L95"), high = number(field(row,"U95"),"U95");
                if (low <= 0 || or < low || high < or || p < 0 || p > 1)
                    throw new IOException("Check P, odds ratio and its positive 95% interval at row " + count);
                cohort.printRecord(snp,code,cases,controls,or,p,low,high);
            }
        }
        if (count == 0) throw new IOException("Supply nonempty summary results");
        String exe = FollowupSupport.executable(FollowupSupport.required(opts,"rscript"));
        Path script = Files.writeString(dir.resolve("annotate.R"),PROVIDER);
        Path log = dir.resolve("provider.log");
        int status = process(List.of(exe,"--vanilla",script.toString(),ancestry,build,Integer.toString(seed)),log,dir,seconds);
        if (status == 3) throw new VariantScoreAnalysis.Unavailable(
                "Install pgrm 0.1.0 and genpwr 1.0.4 with their dependencies and set R_LIBS_USER");
        if (status != 0) throw new IOException("PGRM exited " + status + ". " + diagnostic(log));
        Path annotated = dir.resolve("annotated.tsv");
        if (!Files.isRegularFile(annotated) || !Files.isRegularFile(dir.resolve("unmatched.tsv"))
                || !Files.isRegularFile(dir.resolve("versions.txt")))
            throw new IOException("R did not produce the expected PGRM outputs");
        var matched = new BitSet();
        int matches = 0, missing = 0;
        try (var rows = open(annotated,"input_row","SNP","risk_allele_dir","odds_ratio","P","rep","CI_overlap");
             var excluded = open(dir.resolve("unmatched.tsv"),"input_row","SNP","phecode")) {
            for (var row : rows) {
                int i = positive(field(row,"input_row"),"input row");
                if (i > count) throw new IOException("Unexpected input row returned by PGRM");
                matched.set(i);
                matches++;
            }
            for (var row : excluded) {
                int i = positive(field(row,"input_row"),"unmatched row");
                if (i > count || matched.get(i)) throw new IOException("Inconsistent unmatched row from PGRM");
                matched.set(i);
                missing++;
            }
        }
        if (matched.cardinality() != count) throw new IOException("PGRM did not account for all input rows");
        Files.delete(dir.resolve("cohort.tsv"));
        m.put("ancestry",ancestry);
        m.put("build",build);
        m.put("input_rows",count);
        m.put("unmatched",missing);
        m.put("runtime",Files.readAllLines(dir.resolve("versions.txt")));
        warnings.add("WARNING. Check ALT orientation, build, V1.2 phenotype codes and provider.log. " +
                missing + " unmatched input rows. Inspect unmatched.tsv before comparing cohorts.");
        if (matches > count-missing) warnings.add("WARNING. Some rows matched multiple reference associations. " +
                "Every match contributes to the rates.");
        return annotated;
    }

    private record Group(String level, String name) {}
    private static final class Metrics {
        int tested, replicated, powered, poweredReplicated, withPower, actual;
        double expected;
        void add(int rep, int enough, double power) {
            tested++;
            replicated += rep;
            powered += enough;
            poweredReplicated += enough * rep;
            if (!Double.isNaN(power)) {
                withPower++;
                actual += rep;
                expected += power;
            }
        }
    }

    private static int flag(CSVRecord r, String key) throws IOException {
        return switch (field(r,key)) {
            case "0" -> 0;
            case "1" -> 1;
            default -> throw new IOException("Expected zero or one in " + key + " at row " + r.getRecordNumber());
        };
    }

    private static void summarize(Path file, Path dir, Map<String,Object> m, List<String> warnings) throws IOException {
        var all = new Group("overall","all");
        var summaries = new LinkedHashMap<Group,Metrics>();
        int mismatches = 0;
        try (var table = open(file,"assoc_ID","phecode","category_string","rep","powered","Power")) {
            for (var row : table) {
                field(row,"assoc_ID");
                int rep = flag(row,"rep"), enough = flag(row,"powered");
                String value = row.get("Power");
                double power = value.isBlank() || value.equals("NA") || value.equals("NaN")
                        ? Double.NaN : number(value,"Power");
                if (power < 0 || power > 1) throw new IOException("Power must lie between zero and one");
                if (enough != (power >= 0.8 ? 1 : 0)) mismatches++;
                for (var group : List.of(all,new Group("category",field(row,"category_string")),
                        new Group("phecode",field(row,"phecode")))) {
                    summaries.computeIfAbsent(group,k -> new Metrics()).add(rep,enough,power);
                }
            }
        }
        if (summaries.isEmpty()) throw new IOException("No annotated associations. Check build, SNPs, ancestry and phecodes");
        int empty = 0;
        try (var rates = output(dir,"rates.tsv","level","group","tested","replicated","rr","powered",
                "powered_replicated","powered_rr","powered_rate","with_power","actual","expected","aer")) {
            for (var entry : summaries.entrySet()) {
                var key = entry.getKey();
                var v = entry.getValue();
                if (v.powered == 0 || v.expected == 0) empty++;
                rates.printRecord(key.level,key.name,v.tested,v.replicated,(double)v.replicated/v.tested,
                        v.powered,v.poweredReplicated,(double)v.poweredReplicated/v.powered,(double)v.powered/v.tested,
                        v.withPower,v.actual,v.expected,v.actual/v.expected);
            }
        }
        var total = summaries.get(all);
        m.put("associations",total.tested);
        m.put("groups",summaries.size());
        m.put("missing_power",total.tested-total.withPower);
        if (total.tested != total.withPower) warnings.add("WARNING. Excluded " + (total.tested-total.withPower)
                + " rows with missing Power from both parts of AER. They remain in the overall replication rate.");
        if (empty > 0) warnings.add("WARNING. " + empty + " groups have zero denominators. Treat NaN and Infinity as undefined.");
        if (mismatches > 0) warnings.add("WARNING. " + mismatches +
                " powered indicators differ from Power >= 0.8. Check rounding and provenance. Used the supplied flags.");
    }
}
