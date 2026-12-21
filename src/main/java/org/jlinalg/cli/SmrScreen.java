/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.SmrDecision.Row;

/** Native post-fit selection for source SMR tables and prepared paper summaries. */
public final class SmrScreen {
    private SmrScreen() {}

    private static final String HELP = """
            smr-screen --profile NAME (--input FILE | --summary FILE) --out NEW [--tests N] [--fdr bh]
            Profiles: p072 p107 p150 p169 p183-single p183-multi p189 p203 r030-methods r030-sensitivity
              --input    Original single or multi-SNP TSV, one family. Specify --tests for Bonferroni.
              --summary  TSV with exact columns, NA for missing fields, one unique ID per row
              ID FAMILY PROBE GENE P_SMR P_MULTI P_HEIDI NSNP TESTS ADJUSTED P_EMPIRICAL
              --fdr bh   Optional P072 sensitivity check. Requires all multi-SNP tests per family.
            Check eligibility.tsv, selected.tsv and WARNINGS.md. SKIP3 restore unavailable files.
            FAIL2 check headers, field values and correction families and use a new destination.
            See docs/literature/smr-screen.md for the study rules and the R030 direction discrepancy.
            """;
    private static final String COMMON = "probeID ProbeChr Gene Probe_bp topSNP topSNP_chr topSNP_bp A1 A2 "
            + "Freq b_GWAS se_GWAS p_GWAS b_eQTL se_eQTL p_eQTL b_SMR se_SMR p_SMR ";
    private static final String SINGLE = (COMMON + "p_HEIDI nsnp_HEIDI").replace(' ', '\t');
    private static final String MULTI = (COMMON + "p_SMR_multi p_HEIDI nsnp_HEIDI").replace(' ', '\t');
    private static final String SUMMARY =
            "ID FAMILY PROBE GENE P_SMR P_MULTI P_HEIDI NSNP TESTS ADJUSTED P_EMPIRICAL".replace(' ', '\t');
    private static final String[] LEDGER = ("ID FAMILY PROBE GENE SMR HEIDI COUNT Decision Reasons Method "
            + "TestedP Limit P_SMR P_MULTI P_HEIDI NSNP TESTS ADJUSTED P_EMPIRICAL").split(" ");
    private static final Set<String> ABSENT = Set.of("NA","-","nan","-nan","NaN","inf","-inf","Inf","-Inf");

    public static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            String[] argv = Arrays.stream(args).filter(v -> !v.equals("--no-config") && !v.equals("--no-log"))
                    .toArray(String[]::new);
            if (Arrays.equals(argv,new String[]{"--help"})) { out.print(HELP); return 0; }
            var opts = FollowupSupport.options(argv, Set.of("input","summary","profile","out","tests","fdr"));
            return VariantScoreAnalysis.execute("smr-screen","selection",opts,out,err,
                    (dir,manifest,warnings) -> select(opts,dir,manifest,warnings));
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See smr-screen --help.");
            return 2;
        }
    }

    private static BigDecimal probability(String text) throws IOException {
        if (ABSENT.contains(text)) return null;
        try {
            if (text.length() <= 128) {
                var p = new BigDecimal(text);
                if (p.signum() >= 0 && p.compareTo(BigDecimal.ONE) <= 0 && Math.abs((long)p.scale()) <= 100000)
                    return p;
            }
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a probability in [0,1] or NA, found " + text);
    }

    private static Integer count(String text, String label) throws IOException {
        if (text.equals("NA") || text.equals("-")) return null;
        if (!text.matches("[0-9]+")) throw new IOException("Expected a positive integer for " + label);
        return PhmTables.positive(text,label);
    }

    private static Row parse(String[] v, boolean summary, boolean multi, Integer tests) throws IOException {
        for (String s : v) if (s.isBlank() || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Blank or control field. Supply NA for missing data");
        if (ABSENT.contains(v[0]) || v[0].chars().anyMatch(Character::isWhitespace))
            throw new IOException("Supply a unique ID without whitespace");
        if (summary) {
            if (ABSENT.contains(v[1])) throw new IOException("Supply a correction FAMILY");
            return new Row(v[0],v[1],v[2],v[3],probability(v[4]),probability(v[5]),probability(v[6]),
                    count(v[7],"NSNP"),count(v[8],"TESTS"),probability(v[9]),probability(v[10]),v);
        }
        Integer nsnp = count(v[v.length-1],"nsnp_HEIDI");
        if (nsnp != null && nsnp < 2) throw new IOException("Original nsnp_HEIDI must be at least two or NA");
        return new Row(v[0],"input",v[0],v[2],probability(v[18]),multi ? probability(v[19]) : null,
                probability(v[v.length-2]),nsnp,tests,null,null,v);
    }

    private static Object value(Object v) { return v == null ? "NA" : v; }

    private static void select(Map<String,String> flags, Path dir, Map<String,Object> manifest,
                               List<String> warnings) throws IOException {
        boolean summary = flags.containsKey("summary");
        if (summary == flags.containsKey("input")) throw new IOException("Choose --input or --summary");
        var pin = PhmTables.input(flags, summary ? "summary" : "input");
        Integer tests = flags.containsKey("tests") ? PhmTables.positive(flags.get("tests"),"tests") : null;
        List<Row> rows = new ArrayList<>();
        SmrDecision rule;
        String[] header;
        boolean multi;
        try (var in = FollowupSupport.textReader(pin.path())) {
            String first = in.readLine();
            multi = MULTI.equals(first);
            if (summary ? !SUMMARY.equals(first) : !(SINGLE.equals(first) || multi))
                throw new IOException("Check the exact " + (summary ? "summary" : "SMR or multi-SNP") + " tab-separated header");
            header = first.split("\t",-1);
            rule = new SmrDecision(flags,summary,multi);
            var ids = new HashSet<String>();
            String line;
            while ((line = in.readLine()) != null) {
                String[] fields = line.split("\t",-1);
                try {
                    if (fields.length != header.length) throw new IOException("Unexpected column count");
                    Row row = parse(fields,summary,multi,tests);
                    if (!ids.add(row.id())) throw new IOException("Duplicate ID " + row.id());
                    rows.add(row);
                } catch (IOException ex) {
                    throw new IOException("Line " + (rows.size()+2) + ". " + ex.getMessage(),ex);
                }
            }
        }
        if (rule.bh && rows.isEmpty()) throw new IOException("BH requires a complete nonempty family");
        rule.prepare(rows);
        int n = 0, skipped = 0, absent = 0, missingH = 0, zeroes = 0;
        try (var ledger = VariantScoreAnalysis.output(dir,"eligibility.tsv",LEDGER);
             var selected = VariantScoreAnalysis.output(dir,"selected.tsv",header)) {
            for (Row r : rows) {
                var result = rule.evaluate(r);
                if (result.decision().equals("INCLUDE")) {
                    selected.printRecord((Object[])r.fields());
                    n++;
                } else if (result.decision().equals("SKIP")) skipped++;
                if (result.reasons().contains("MISSING_")) absent++;
                if (r.heidi() == null) missingH++;
                if ((result.tested() != null && result.tested().signum() == 0)
                        || (r.heidi() != null && r.heidi().signum() == 0)) zeroes++;
                String[] v = r.fields();
                ledger.printRecord(r.id(),r.family(),r.probe(),r.gene(),result.smr(),result.heidi(),result.count(),
                        result.decision(),result.reasons(),result.method(),value(result.tested()),result.limit(),
                        v[summary ? 4 : 18],summary ? v[5] : (multi ? v[19] : "NA"),
                        v[summary ? 6 : v.length-2],value(r.snps()),value(r.tests()),value(r.adjusted()),value(r.empirical()));
            }
        }
        pin.check();
        if (!FollowupSupport.hash(pin.path()).equals(pin.sha256())) throw new IOException("Input changed during screening");
        pin.check();
        manifest.put("input_sha256",pin.sha256());
        manifest.put("format",summary ? "summary" : (multi ? "msmr" : "smr"));
        manifest.put("profile",rule.profile);
        manifest.put("bh_by_family",rule.bh);
        manifest.put("rows",rows.size());
        manifest.put("included",n);
        manifest.put("excluded",rows.size()-n-skipped);
        manifest.put("skipped",skipped);
        manifest.put("incomplete",absent);
        manifest.put("unavailable_heidi",missingH);
        if (rows.isEmpty()) warnings.add("WARNING. Header only. No results to screen. Check upstream output and exclusions.");
        if (absent > 0) warnings.add("WARNING. Rows with incomplete evidence = " + absent + ", including " + missingH
                + " without a HEIDI P value. " + skipped + " skipped. Inspect all reasons in eligibility.tsv. "
                + "A failed criterion takes precedence. Restore missing or non-finite fields before interpretation.");
        if (zeroes > 0) warnings.add("WARNING. Review " + zeroes + " rows with printed zero P values for underflow.");
        if (n == 0) warnings.add("WARNING. No selected rows. Check inputs and thresholds before interpreting this result.");
        warnings.add(rule.caution());
        warnings.add("Selection only. Read eligibility.tsv before using selected.tsv. HEIDI cannot confirm causality.");
    }
}
