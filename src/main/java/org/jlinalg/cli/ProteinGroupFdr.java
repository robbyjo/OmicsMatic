/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.ProteinScoreTies.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Protein-group thresholds and a separate audit of the exported running ratios. */
final class ProteinGroupFdr {
    private ProteinGroupFdr() {}

    private record Group(String id, double score, boolean reverse, boolean contaminant, boolean site,
                         BigDecimal reported) {}
    private record Block(double ratio, double q, boolean passes, Match match, BigDecimal rounded) {}

    static void run(Pin source, Path dir, Map<String,String> opts, Map<String,Object> meta,
                    List<String> warnings) throws IOException {
        boolean plus = switch (opts.getOrDefault("plus-one", "no")) {
            case "yes" -> true;
            case "no" -> false;
            default -> throw new IOException("Choose --plus-one yes or no");
        };
        var precision = new MathContext(FollowupSupport.integer(opts,"q-digits",5,1,15), RoundingMode.HALF_EVEN);
        double cutoff = number(opts.getOrDefault("fdr","0.01"),"FDR cutoff");
        if (cutoff < 0 || cutoff > 1) throw new IOException("Supply an --fdr between 0 and 1");
        var rows = new ArrayList<Group>();
        boolean signed = switch (opts.getOrDefault("signed-scores","no")) {
            case "no" -> false;
            case "yes" -> true;
            default -> throw new IOException("Choose --signed-scores yes or no");
        };
        var scores = new HumanPsmCurve(true, plus, signed);
        if (signed) {
            meta.put("signed_scores",true);
            warnings.add("Signed scores enabled. Check that larger scores rank higher, including negative values.");
        }
        Map<Double,List<Observation>> byScore = new HashMap<>();
        Set<String> ids = new HashSet<>();
        int site = 0, atypical = 0, contaminants = 0;
        String header;
        boolean reported;
        try (var reader = FollowupSupport.textReader(source.path())) {
            header = reader.readLine();
            if (header == null) throw new IOException("Empty protein-group export");
            List<String> names = Arrays.asList(header.split("\t",-1));
            var fields = List.of("id","Score","Reverse","Potential contaminant","Only identified by site");
            if (names.contains("") || !names.containsAll(fields) || new HashSet<>(names).size()!=names.size())
                throw new IOException("Supply unique tab-separated headers including " + fields);
            reported = names.contains("Q-value");
            int id = names.indexOf("id"), score = names.indexOf("Score"), reverse = names.indexOf("Reverse"),
                contaminant = names.indexOf("Potential contaminant"), only = names.indexOf("Only identified by site"),
                q = names.indexOf("Q-value");
            for (String line; (line = reader.readLine()) != null;) {
                String[] v = line.split("\t",-1);
                int n = rows.size()+2;
                if (v.length != names.size()) throw new IOException("Wrong number of fields at row " + n);
                if (v[id].isBlank() || !ids.add(v[id])) throw new IOException("Missing or duplicate id at row " + n);
                double value = number(v[score],"Score at row " + n);
                BigDecimal exported = reported ? parseQ(v[q],n) : null;
                var g = new Group(v[id],value==0 ? 0 : value,flag(v[reverse],n),flag(v[contaminant],n),
                        flag(v[only],n),exported);
                rows.add(g);
                if (g.site) {
                    site++;
                    if (value != -2 || (reported && exported.compareTo(BigDecimal.ONE)!=0)) atypical++;
                    continue;
                }
                if (value < 0 && !signed) throw new IOException("Negative Score on a scored group at row " + n);
                if (g.contaminant) contaminants++;
                scores.add(g.score,g.reverse);
                byScore.computeIfAbsent(g.score,k -> new ArrayList<>()).add(new Observation(g.reverse,g.reported));
            }
        }
        if (rows.isEmpty() || rows.size()==site) throw new IOException("No scored protein groups. Check the export");
        warnings.add("Estimates use only supplied groups and assume equally sized target and decoy searches. "
                + "A filtered export cannot establish the original search FDR. Check the search settings before using selected.tsv.");
        if (!reported) warnings.add("No Q-value column. Only computed thresholds are available.");
        if (atypical > 0) warnings.add(atypical+" site-only rows differ from the P144 score -2 or Q-value 1 pattern. "
                + "They remain excluded by their flag. Review groups.tsv.");

        var tiers = scores.finish();
        var last = tiers.lastEntry().getValue();
        if (last.cumulativeDecoys()==0 || last.cumulativeTargets()==0)
            warnings.add("Only one class is present. Supply both forward and reverse groups. "
                    + "q_value is NA and selected.tsv contains headers only.");
        Map<Double,Block> blocks = new HashMap<>();
        var matches = new EnumMap<Match,Integer>(Match.class);
        try (var curve = output(dir,"curve.tsv","score","block_targets","block_decoys","targets","decoys",
                "raw_ratio","estimated_fdr","q_value","passes","reported_match")) {
            for (var entry : tiers.entrySet()) {
                double score = entry.getKey();
                var tier = entry.getValue();
                long d = tier.cumulativeDecoys(), t = tier.cumulativeTargets();
                double raw = t==0 ? Double.NaN : d/(double)t;
                double q = Math.min(1.0,tier.q());
                Match match = check(byScore.get(score), d-tier.decoys(), t-tier.targets(), precision);
                matches.merge(match,1,Integer::sum);
                var block = new Block(raw,q,q<=cutoff,match,ratio(d,t,precision));
                blocks.put(score,block);
                curve.printRecord(score,tier.targets(),tier.decoys(),t,d,display(raw),display(tier.fdr()),
                        display(q),bit(block.passes),match);
            }
        }

        if (matches.containsKey(Match.MISMATCH))
            warnings.add(matches.get(Match.MISMATCH)+" score blocks have incompatible reported ratios. "
                    + "Check --q-digits, omitted groups and the ratio definition. Selection uses recomputed q-values.");
        if (matches.containsKey(Match.UNRESOLVED))
            warnings.add(matches.get(Match.UNRESOLVED)+" blocks have no forward groups yet or exceed the "
                    + MAX_MIXED+"-row mixed tie limit. Reported-ratio agreement is unresolved.");
        if (matches.containsKey(Match.WITHIN_TIE))
            warnings.add("Some reported ratios need an ordering inside a tie. Review WITHIN_TIE in curve.tsv. "
                    + "Selection includes whole score blocks before excluding contaminants and decoys.");

        int selected = 0;
        // Re-read for the full-width export. MaxQuant uses literal tabs and can include
        // quotes, trailing empty fields and hundreds of measurement columns.
        try (var groups = output(dir,"groups.tsv","id","score","reverse","contaminant","site_only","reported_q",
                     "block_ratio","q_value","end_match","reported_match","selected");
             var reader = FollowupSupport.textReader(source.path());
             var sink = Files.newBufferedWriter(dir.resolve("selected.tsv"))) {
            if (!header.equals(reader.readLine())) throw new IOException("Input header changed");
            sink.write(header);
            sink.write('\n');
            for (var g : rows) {
                String line = reader.readLine();
                if (line == null) throw new IOException("Truncated protein group file");
                Block b = g.site ? null : blocks.get(g.score);
                boolean keep = b!=null && b.passes && !g.reverse && !g.contaminant;
                groups.printRecord(g.id,g.score,bit(g.reverse),bit(g.contaminant),bit(g.site),
                        reported ? g.reported : "NA",b==null ? "NA" : display(b.ratio),
                        b==null ? "NA" : display(b.q),!reported || b==null || b.rounded==null ? "NA"
                                : bit(matches(g.reported,b.rounded)),b==null ? "SITE_ONLY" : b.match,bit(keep));
                if (keep) {
                    selected++;
                    sink.write(line);
                    sink.write('\n');
                }
            }
            if (reader.readLine()!=null) throw new IOException("Protein group count changed");
        }
        source.check();
        if (selected==0) warnings.add("No forward non-contaminant group passed. Inspect curve.tsv and the input flags.");
        meta.put("input_sha256",source.sha256());
        meta.put("groups",rows.size());
        meta.put("scored_targets",last.cumulativeTargets());
        meta.put("scored_decoys",last.cumulativeDecoys());
        meta.put("scored_contaminants",contaminants);
        meta.put("site_only",site);
        meta.put("selected",selected);
        meta.put("score_blocks",blocks.size());
        meta.put("fdr",cutoff);
        meta.put("plus_one",plus);
        meta.put("q_digits",precision.getPrecision());
        for (var match : Match.values())
            meta.put("blocks_"+match.name().toLowerCase(Locale.ROOT),matches.getOrDefault(match,0));
    }

    private static int bit(boolean b) { return b ? 1 : 0; }
    private static Object display(double v) { return Double.isFinite(v) ? v : "NA"; }

    private static boolean flag(String text, int row) throws IOException {
        return switch (text) {
            case "+" -> true;
            case "" -> false;
            default -> throw new IOException("Expected + or an empty group flag at row " + row);
        };
    }

    private static BigDecimal parseQ(String text, int row) throws IOException {
        try {
            BigDecimal q = new BigDecimal(text);
            if (q.signum()>=0 && q.compareTo(BigDecimal.ONE)<=0) return q;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a Q-value from 0 to 1 at row " + row);
    }
}
