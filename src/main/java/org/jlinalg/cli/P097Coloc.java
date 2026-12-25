/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.nio.file.Path;
import java.util.*;

import org.jlinalg.coloc.PeptideColocalization;
import org.jlinalg.coloc.PeptideColocalization.Hypothesis;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Separate the original ST2 replication decisions from ST8/ST10 peptide evidence. */
final class P097Coloc {
    private P097Coloc() {}
    private static final String SHA256 = "7214c9fb3b735de3962b65cafa27668ada0461ed1475c2856f3b58ab939775c8";
    private static final BigDecimal LOW = new BigDecimal("0.2"), HIGH = new BigDecimal("0.8");
    private static final BigDecimal ROUNDING = new BigDecimal("2e-15");
    private record Key(String protein, String variant) {}
    private record Source(int row, String detections, String flags, String ordinary) {}

    static void audit(AnalysisFileSupport.Pin file, Path dir, Map<String,Object> meta,
                      List<String> warnings) throws IOException {
        if (!file.sha256().equals(SHA256))
            throw new IOException("Restore the original P097 Supplementary Tables workbook without re-saving it");
        warnings.add("P097 verification only. ST2 provides the winning regional hypothesis and joint P, "
                + "without all shared-variant inputs. Reported zero joint P may reflect underflow.");
        warnings.add("Individual peptide winners are unavailable. ST10 H3 and H4 fractions are reported values. "
                + "The eligibility rule inferred from ST8 reproduces the ST10 peptide count and ordinary MSPA. "
                + "Never substitute protein calls, the coverage table or inferred peptide labels.");
        try (var workbook = new DeepRipeWorkbook(file.path())) {
            replication(workbook,dir,meta);
            published(workbook,dir,meta);
        }
        warnings.add("Unavailable results are retained. ST2 lacks a joint P on 33 rows. ST10 lacks scores "
                + "for LAMA4 and GNAS. ST8 row 1715 has a fractional count field and no usable intervals. "
                + "Recover the original evidence before scoring those rows.");
    }

    private static void require(boolean valid, String message) throws IOException {
        if (!valid) throw new IOException(message);
    }

    private static void replication(DeepRipeWorkbook book, Path dir, Map<String,Object> meta) throws IOException {
        var totals = new TreeMap<String,Integer>();
        try (var table = output(dir,"replication.tsv","st2_row","gene","lead","replication_snp",
                "winner","winner_pp","joint_p","h4_pass","same_direction","status","reported_status")) {
            book.rows("ST2",(row,v) -> {
                if (row < 4 || v.isEmpty() || v.get(0).isBlank()) return;
                String winner = v.get(47), joint = v.get(80);
                String pass = "NA", same = "NA", status = "UNAVAILABLE";
                if (!joint.equals(".")) {
                    boolean h4 = PeptideColocalization.passes(Hypothesis.valueOf(winner),ColocMspa.number(joint));
                    boolean concordant = ColocMspa.concordant(v.get(56),v.get(64));
                    require(v.get(81).equals(h4 ? "1" : "0") && v.get(82).equals(concordant ? "1" : "0"),
                            "Check replication flags at ST2 row " + row);
                    pass = Boolean.toString(h4);
                    same = Boolean.toString(concordant);
                    status = h4 && concordant ? "REPLICATED" : "NOT_REPLICATED";
                    require(v.get(8).equals(h4 && concordant ? "replicated" : "not replicated"),
                            "Check replication status at ST2 row " + row);
                } else require(v.get(8).equals("no data for replication"), "Missing joint P at ST2 row " + row);
                table.printRecord(row,v.get(13),v.get(25),v.get(48),winner,v.get(46),joint,pass,same,status,v.get(8));
                totals.merge(status,1,Integer::sum);
            });
        }
        require(totals.values().stream().mapToInt(Integer::intValue).sum() == 364, "Incomplete ST2 results");
        meta.put("replication",totals);
    }

    private static Map<Key,Source> sources(DeepRipeWorkbook book) throws IOException {
        var sources = new HashMap<Key,Source>();
        book.rows("ST8",(row,v) -> {
            if (row < 4 || v.isEmpty() || v.get(45).equals("NA")) return;
            Key key = new Key(v.get(8),v.get(1));
            var data = new Source(row,v.get(61),v.get(67),v.get(101));
            require(sources.putIfAbsent(key,data) == null, "Ambiguous ST8 row " + row);
        });
        require(sources.size() == 392,"Incomplete ST8 subset");
        return sources;
    }

    /** A rounded fraction can test the denominator but cannot identify its contributing peptides. */
    private static void compatible(BigDecimal value, long total, int row) throws IOException {
        BigDecimal amount = value.multiply(BigDecimal.valueOf(total));
        require(value.signum() >= 0 && value.compareTo(BigDecimal.ONE) <= 0
                        && amount.subtract(amount.setScale(0,RoundingMode.HALF_EVEN)).abs()
                                .compareTo(new BigDecimal("1e-6")) <= 0,
                "Inconsistent ST10 fraction at row " + row);
    }

    private static void published(DeepRipeWorkbook book, Path dir, Map<String,Object> meta) throws IOException {
        var sources = sources(book);
        var stats = new LinkedHashMap<String,Long>();
        for (String field : List.of("scored","unavailable","eligible","detections","support_detections",
                "missing_intervals","coverage_count_differs","low_mspa","low_mspa_low_either",
                "low_mspa_high_h3","low_mspa_high_h4")) stats.put(field,0L);
        try (var table = output(dir,"published.tsv","st10_row","st8_row","protein","variant","target","status",
                     "eligible","detections","support_detections","mspa","reported_mspa","reported_h3",
                     "reported_h4","reported_either");
             var weights = output(dir,"weights.tsv","group","comparison","detections");
             var audit = output(dir,"eligibility.tsv","group","comparison","st8_row","position","interval",
                     "detections","eligible")) {
            book.rows("ST10",(row,v) -> {
                if (row < 4 || v.isEmpty() || v.get(0).isBlank()) return;
                Key key = new Key(v.get(1),v.get(4));
                var s = sources.remove(key);
                require(s != null && s.flags.equals(v.get(35)) && s.ordinary.equals(v.get(38)),
                        "Check ST8 to ST10 mapping at row " + row);
                String group = "q" + row;
                String[] flags = s.flags.split(":",-1);
                if (s.ordinary.equals("NA")) {
                    require(Arrays.stream(flags).allMatch("NA"::equals)
                                    && v.subList(57,61).stream().allMatch("NA"::equals),
                            "Incomplete missing-result pattern at ST10 row " + row);
                    table.printRecord(row,s.row,key.protein,key.variant,v.get(2),"UNAVAILABLE",
                            "NA","NA","NA","NA","NA","NA","NA","NA");
                    stats.merge("unavailable",1L,Long::sum);
                    return;
                }
                String[] sizes = s.detections.split(":",-1);
                require(sizes.length == flags.length, "Inconsistent ST8 vector lengths at row " + s.row);
                int count = 0;
                long total = 0, support = 0;
                for (int i=0; i<sizes.length; i++) {
                    String id = group + "_p" + (i+1);
                    boolean included = !flags[i].equals("NA");
                    long n = Long.parseLong(sizes[i]);
                    require(n > 0 && Set.of("*","-","NA").contains(flags[i]), "Invalid ST8 token " + id);
                    audit.printRecord(group,id,s.row,i+1,flags[i],n,included);
                    if (!included) {
                        stats.merge("missing_intervals",1L,Long::sum);
                        continue;
                    }
                    weights.printRecord(group,id,n);
                    total = Math.addExact(total,n);
                    if (flags[i].equals("*")) support = Math.addExact(support,n);
                    count++;
                }
                require(total > 0 && count == Integer.parseInt(v.get(57)), "Check ST10 peptide count at row " + row);
                var ordinary = BigDecimal.valueOf(support).divide(BigDecimal.valueOf(total),MathContext.DECIMAL128);
                var reported = ColocMspa.number(s.ordinary);
                var h3 = ColocMspa.number(v.get(60));
                var h4 = ColocMspa.number(v.get(59));
                var either = ColocMspa.number(v.get(58));
                require(ordinary.subtract(reported).abs().compareTo(ROUNDING) <= 0
                                && either.subtract(h3.add(h4)).abs().compareTo(ROUNDING) <= 0,
                        "Check ST10 fractions and ST8 support at row " + row);
                for (var value : List.of(h3,h4,either)) compatible(value,total,row);
                table.printRecord(row,s.row,key.protein,key.variant,v.get(2),"OK",count,total,support,
                        ordinary,reported,h3,h4,either);
                stats.merge("scored",1L,Long::sum);
                stats.merge("eligible",(long)count,Long::sum);
                stats.merge("detections",total,Long::sum);
                stats.merge("support_detections",support,Long::sum);
                if (count != Integer.parseInt(v.get(62))) stats.merge("coverage_count_differs",1L,Long::sum);
                if (reported.compareTo(LOW) < 0) {
                    stats.merge("low_mspa",1L,Long::sum);
                    if (either.compareTo(LOW) < 0) stats.merge("low_mspa_low_either",1L,Long::sum);
                    if (h3.compareTo(HIGH) > 0) stats.merge("low_mspa_high_h3",1L,Long::sum);
                    if (h4.compareTo(HIGH) > 0) stats.merge("low_mspa_high_h4",1L,Long::sum);
                }
            });
        }
        require(sources.isEmpty(), "Unmatched ST8 results");
        try (var summary = output(dir,"counts.tsv","metric","count")) {
            for (var entry : stats.entrySet()) summary.printRecord(entry.getKey(),entry.getValue());
        }
        meta.put("published",stats);
        meta.put("peptide_winners_available",false);
    }
}
