/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.PlinkClumpTable.Marker;
import org.jlinalg.cli.PlinkClumpTable.Row;
import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.genetics.PlinkBedLdClumper;

/** PLINK 1.9 standard report. Index eligibility, LD membership and SP2 are distinct tests. */
final class PlinkClumpReport {
    private static final String[] BINS = {"NSIG", "S05", "S01", "S001", "S0001"};
    private final PlinkBedDataset bed;
    private final PlinkLdPanels panels;
    private final PlinkClumpCli.Options options;
    private final int[] founders;
    private final Map<Integer,byte[]> rows = new LinkedHashMap<>(256, 0.75f, true);
    private final int cacheSize;
    private long compared, undefined, emitted;
    private int written;

    PlinkClumpReport(PlinkBedDataset bed, int[] founders, PlinkLdPanels panels, PlinkClumpCli.Options options) {
        this.panels = panels;
        this.bed = bed;
        this.founders = founders;
        this.options = options;
        long bytes = Math.min(32L << 20, Runtime.getRuntime().maxMemory() / 16);
        cacheSize = bed == null ? 0 : (int) Math.max(1, Math.min(65536, bytes / (96 + (bed.samples().size() + 3) / 4)));
    }

    private byte[] calls(int ordinal) throws IOException {
        byte[] value = rows.get(ordinal);
        if (value == null) {
            value = bed.readPackedRow(ordinal);
            if (rows.size() == cacheSize) rows.remove(rows.keySet().iterator().next());
            rows.put(ordinal, value);
        }
        return value;
    }

    private static int bin(double p) {
        if (p < .0001) return 4;
        if (p < .001) return 3;
        if (p < .01) return 2;
        if (p < .05) return 1;
        return 0;
    }

    void write(PlinkClumpTable input, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        List<Marker> panel = input.markers;
        var order = new ArrayList<Integer>(input.eligible);
        for (int i = 0; i < panel.size(); i++) if (panel.get(i).best != null) order.add(i);
        order.sort(Comparator.<Integer>comparingDouble(i -> panel.get(i).best.p())
                .thenComparingInt(i -> panel.get(i).ordinal));
        int ties = 0;
        for (int j = 1; j < order.size(); j++)
            if (panel.get(order.get(j)).best.p() == panel.get(order.get(j - 1)).best.p()) ties++;
        manifest.put("additional_tied_index_candidates", ties);
        if (ties > 0) warnings.add("WARNING. " + ties + " additional index candidates tie on P. "
                + "Ties use BIM order. Earlier PLINK builds can choose a different lead. "
                + (panels == null ? "Use --compare-plink with the study version to check." : "Review the first panel order."));
        try (var report = VariantScoreAnalysis.output(dir, "clumped.tsv",
                     "CHR", "F", "SNP", "BP", "P", "TOTAL", "NSIG", "S05", "S01", "S001", "S0001", "SP2");
             var audit = VariantScoreAnalysis.output(dir, "members.tsv",
                     "INDEX", "SNP", "F", "BP", "P", "R2", "KB", "BIN", "SP2")) {
            for (int i : order) {
                // Even with overlap enabled a secondary variant cannot later seed a clump.
                if (!panel.get(i).assigned) clump(panel, i, report, audit);
            }
        }
        manifest.put("clumps", written);
        manifest.put("member_rows", emitted);
        manifest.put("ld_pairs_tested", compared);
        manifest.put("ld_pairs_undefined", undefined);
        if (undefined > 0) warnings.add("WARNING. Undefined LD in " + undefined
                + " pairs. No assignment for those pairs. Check variation and nonmissing founder calls.");
    }

    private void clump(List<Marker> panel, int index, VariantScoreAnalysis.TableWriter report,
                       VariantScoreAnalysis.TableWriter audit) throws IOException {
        Marker lead = panel.get(index);
        int first = index;
        while (first > 0) {
            Marker prev = panel.get(first - 1);
            if (prev.chr != lead.chr || lead.bp - prev.bp > options.radius()) break;
            first--;
        }
        var sp2 = new StringJoiner(",").setEmptyValue("NONE");
        long[] histogram = new long[BINS.length];
        byte[] leadCalls = panels == null ? calls(lead.ordinal) : null;
        long total = 0;
        for (int j = first; j < panel.size(); j++) {
            Marker other = panel.get(j);
            if (other.chr != lead.chr || other.bp - lead.bp > options.radius()) break;
            if (other.assigned && !options.overlap()) continue;
            double r2 = 1;
            if (other != lead) {
                compared++;
                r2 = panels == null
                        ? PlinkBedLdClumper.packedFounderRSquared(leadCalls, calls(other.ordinal), founders)
                        : panels.compare(lead.id,other.id,options.r2());
                if (!Double.isFinite(r2)) {
                    undefined++;
                    continue;
                }
                if (r2 <= options.r2()) continue;
            }
            other.assigned = true;
            for (Row r = other.rows; r != null; r = r.next()) {
                // Repeated rows at the lead ID contribute to the histogram like any other row.
                if (r == lead.best) continue;
                int bin = bin(r.p());
                boolean secondary = r.p() < options.p2();
                histogram[bin]++;
                total++;
                if (secondary) sp2.add(other.id + "(" + r.file() + ")");
                audit.printRecord(lead.id, other.id, r.file(), other.bp, r.p(), r2,
                        (other.bp - lead.bp) / 1000.0, BINS[bin], secondary);
            }
        }
        report.printRecord(lead.chr, lead.best.file(), lead.id, lead.bp, lead.best.p(), total,
                histogram[0], histogram[1], histogram[2], histogram[3], histogram[4], sp2.toString());
        written++;
        emitted += total;
    }
}
