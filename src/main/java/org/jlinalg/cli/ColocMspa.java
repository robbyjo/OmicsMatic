/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.coloc.PeptideColocalization;
import org.jlinalg.coloc.PeptideColocalization.Hypothesis;
import org.jlinalg.coloc.PeptideColocalization.Totals;

import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.coloc.PeptideColocalization.Hypothesis.*;

final class ColocMspa {
    private ColocMspa() {}

    static final String HELP = """

        coloc-signals mspa --format signals|posterior|winners --summary FILE --out NEW
          (--weights PEPTIDES.tsv | --joint REPLICATION.tsv)
        coloc-signals mspa --format p097 --summary 41588_2025_2413_MOESM10_ESM.xlsx --out NEW
        signals accepts ABF signals.tsv, one regional comparison per row. Never use maxima.tsv.
        posterior has group comparison h0 h1 h2 h3 h4. winners has group comparison winner (H0..H4).
        Supply the complete roster separately. Use literal tabs, unique comparison IDs and matching groups.
          weights has group comparison detections. Count every analyzed peptide, including H0 to H2.
          joint has group comparison joint_p beta1 beta2. Check alignment before the separate P097 rule.
        p097 verifies reported results. The workbook lacks individual peptide winners.
        SKIP3 restore missing files. FAIL2 check roster, hypotheses, ties and version. Retry in a fresh directory.
        Read WARNINGS.md, analysis-status.json and docs/literature/coloc-mspa.md before interpretation.
        """;

    private static final String PAIR = "group\tcomparison";
    private static final String SIGNALS = PAIR + "\tsignal1\tsignal2\tnsnps\th0\th1\th2\th3\th4"
            + "\th4_over_h3\th4_given_h3_or_h4\tdecision";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && Set.of("--help","-h").contains(args[0])) { out.print(HELP); return 0; }
        try {
            var opts = FollowupSupport.options(args, Set.of("format","summary","weights","joint","out"));
            return VariantScoreAnalysis.execute("coloc-signals","mspa",opts,out,err,
                    (dir,m,w) -> analyze(opts,dir,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See coloc-signals mspa --help.");
            return 2;
        }
    }

    static BigDecimal number(String s) throws IOException {
        try {
            if (s.length() <= 96 && s.matches("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?")) {
                var value = new BigDecimal(s);
                if (Math.abs((long)value.scale()) <= 4096) return value;
            }
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a finite decimal with bounded scale");
    }

    private interface Row { void accept(String[] fields) throws IOException; }

    private static void rows(Path file, String header, Row reader) throws IOException {
        try (var input = FollowupSupport.textReader(file)) {
            int width = header.split("\t").length;
            if (!header.equals(input.readLine())) throw new IOException("Use literal tabs and header " + header);
            int line = 1;
            for (String s; (s = input.readLine()) != null;) {
                line++;
                try {
                    var f = s.split("\t",-1);
                    if (f.length != width || s.indexOf('\ufffd') >= 0)
                        throw new IOException("Invalid UTF-8 or column count");
                    for (String key : List.of(f[0],f[1])) {
                        if (key.isBlank() || key.equals(".") || key.equals("NA") || !key.equals(key.strip())
                                || key.length() > 1024 || key.codePoints().anyMatch(Character::isISOControl))
                            throw new IOException("Invalid group or comparison ID");
                    }
                    reader.accept(f);
                } catch (IOException | IllegalArgumentException ex) {
                    throw new IOException(file.getFileName() + " row " + line + ". " + ex.getMessage(), ex);
                }
            }
            if (line == 1) throw new IOException("No comparisons in " + file.getFileName());
        }
    }

    private record Result(String group, Hypothesis winner, String probability) {}

    private static Map<String,Result> read(Path file, String format) throws IOException {
        String header = switch (format) {
            case "signals" -> SIGNALS;
            case "posterior" -> PAIR + "\th0\th1\th2\th3\th4";
            case "winners" -> PAIR + "\twinner";
            default -> throw new IOException("Use format signals, posterior, winners or p097");
        };
        var calls = new LinkedHashMap<String,Result>();
        rows(file,header,f -> {
            Result r;
            if (format.equals("winners")) {
                if (!f[2].matches("H[0-4]")) throw new IOException("Supply a documented winner H0 through H4");
                r = new Result(f[0],Hypothesis.valueOf(f[2]),"NA");
            } else {
                boolean signals = format.equals("signals");
                if (signals && (!f[2].equals("0") || !f[3].equals("0") || Integer.parseInt(f[4]) < 2))
                    throw new IOException("Supply one ABF comparison per row. Do not select SuSiE maxima");
                int start = signals ? 5 : 2;
                var p = new BigDecimal[5];
                for (int j = 0; j < p.length; j++) p[j] = number(f[start+j]);
                var h = PeptideColocalization.winner(p);
                r = new Result(f[0],h,f[start+h.ordinal()]);
            }
            if (calls.putIfAbsent(f[1],r) != null) throw new IOException("Duplicate comparison " + f[1]);
        });
        return calls;
    }

    private static Result match(Map<String,Result> calls, String[] f) throws IOException {
        var call = calls.remove(f[1]);
        if (call == null || !call.group.equals(f[0]))
            throw new IOException("Duplicate or unmatched roster entry " + f[1] + ". Check groups and completeness");
        return call;
    }

    private static void weighted(Path dir, Path weights, Map<String,Result> calls,
                                 Map<String,Object> meta) throws IOException {
        Map<String,Totals> groups = new LinkedHashMap<>();
        try (var peptides = output(dir,"peptides.tsv","group","comparison","detections","winner","winner_pp")) {
            rows(weights,PAIR + "\tdetections",f -> {
                Result call = match(calls,f);
                if (!f[2].matches("[0-9]{1,19}")) throw new IOException("Supply positive integer detections");
                long n = Long.parseLong(f[2]);
                groups.computeIfAbsent(f[0],k -> new Totals()).add(call.winner,n);
                peptides.printRecord(f[0],f[1],n,call.winner,call.probability);
            });
        }
        try (var scores = output(dir,"scores.tsv","group","peptides","detections","h0_n","h1_n","h2_n",
                "h3_n","h4_n","h3_fraction","h4_fraction","either_fraction")) {
            for (var e : groups.entrySet()) {
                Totals t = e.getValue();
                scores.printRecord(e.getKey(),t.peptides(),t.total(),t.detections(H0),t.detections(H1),
                        t.detections(H2),t.detections(H3),t.detections(H4),t.fraction(H3),t.fraction(H4),t.either());
            }
        }
        meta.put("groups",groups.size());
        meta.put("denominator","All supplied peptide detections across H0 to H4");
    }

    static boolean concordant(String first, String second) throws IOException {
        return number(first).signum() * number(second).signum() > 0;
    }

    private static void replication(Path dir, Path joint, Map<String,Result> calls,
                                    Map<String,Object> meta, List<String> warnings) throws IOException {
        int[] counts = new int[3];
        try (var table = output(dir,"replication.tsv","group","comparison","winner","winner_pp","joint_p",
                "h4_pass","same_direction","status")) {
            rows(joint,PAIR + "\tjoint_p\tbeta1\tbeta2",f -> {
                var call = match(calls,f);
                boolean pass = PeptideColocalization.passes(call.winner,number(f[2]));
                boolean same = concordant(f[3],f[4]);
                if (pass) counts[same ? 0 : 1]++;
                if (number(f[2]).signum() == 0) counts[2]++;
                table.printRecord(f[0],f[1],call.winner,call.probability,f[2],pass,same,
                        !pass ? "NOT_REPLICATED" : same ? "REPLICATED" : "CHECK_DIRECTION");
            });
        }
        meta.put("replicated",counts[0]);
        meta.put("check_direction",counts[1]);
        meta.put("zero_joint_p",counts[2]);
        if (counts[1] > 0) warnings.add("CHECK_DIRECTION. Resolve discordant or zero aligned effects before interpretation.");
        if (counts[2] > 0) warnings.add("Reported zero joint P. Check for numerical underflow or rounding.");
        warnings.add("Verify the shared regional variants, strongest joint association and aligned alleles independently. "
                + "This applies the P097 H4 and joint P rule to supplied evidence.");
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        String format = FollowupSupport.required(opts,"format");
        boolean weights = opts.containsKey("weights"), joint = opts.containsKey("joint");
        if (format.equals("p097") ? weights || joint : weights == joint)
            throw new IOException("For p097 supply only the workbook. Otherwise choose exactly one of --weights or --joint");
        var summary = AnalysisFileSupport.input(opts,"summary");
        meta.put("summary_sha256",summary.sha256());
        meta.put("format",format);
        if (format.equals("p097")) {
            P097Coloc.audit(summary,dir,meta,warnings);
        } else {
            String kind = weights ? "weights" : "joint";
            var roster = AnalysisFileSupport.input(opts,kind);
            meta.put(kind + "_sha256",roster.sha256());
            var calls = read(summary.path(),format);
            meta.put("comparisons",calls.size());
            if (weights) weighted(dir,roster.path(),calls,meta);
            else replication(dir,roster.path(),calls,meta,warnings);
            if (!calls.isEmpty()) throw new IOException("Missing roster entry for " + calls.keySet().iterator().next());
            roster.check();
            warnings.add("Verify the complete analysis roster against the original inputs. Never use a selected "
                    + "subset or maxima.tsv. Check failed and skipped comparisons before reporting a group.");
        }
        summary.check();
    }
}
