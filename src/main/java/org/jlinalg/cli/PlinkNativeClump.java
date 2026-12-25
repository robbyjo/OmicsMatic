/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import static org.jlinalg.cli.PlinkLdPanel.Site;

/** One association per biallelic site. Lead ties and displayed members follow panel order. */
record PlinkNativeClump(boolean p107, BigDecimal p1, BigDecimal p2, double r2, long radius, boolean haplotype) {
    private static final double EPS = 0x1.0p-44;
    private static final BigDecimal[] BINS = {new BigDecimal(".05"), new BigDecimal(".01"),
            new BigDecimal(".001"), new BigDecimal(".0001")};

    static PlinkNativeClump settings(Map<String,String> o, boolean p107) throws IOException {
        boolean haplotype = PlinkDosageCli.ldMode(o, true).equals("haplotype");
        if (p107 && o.keySet().stream().anyMatch(k -> k.startsWith("clump-")))
            throw new IOException("Use standard profile to change clumping settings");
        BigDecimal p1 = probability(o, "clump-p1", p107 ? "2.5e-8" : ".0001");
        BigDecimal p2 = probability(o, "clump-p2", p107 ? "1" : ".01");
        double r2 = probability(o, "clump-r2", p107 ? ".01" : ".5").doubleValue();
        if (r2 >= 1) throw new IOException("Use --clump-r2 below 1");
        double kb = FollowupSupport.number(o, "clump-kb", p107 ? 500 : 250);
        if (!Double.isFinite(kb) || kb < .001 || kb > Integer.MAX_VALUE / 1000.)
            throw new IOException("Choose --clump-kb between 0.001 and 2147483.647");
        // PLINK converts kb to an integer base count, then subtracts one for the inclusive search.
        return new PlinkNativeClump(p107, p1, p2, r2, (long) (kb * 1000 * (1 + EPS)) - 1, haplotype);
    }

    private static BigDecimal probability(Map<String,String> o, String key, String fallback) throws IOException {
        try {
            var x = new BigDecimal(o.getOrDefault(key, fallback));
            if (x.signum() >= 0 && x.compareTo(BigDecimal.ONE) <= 0) return x;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Use a probability in [0,1] for --" + key);
    }

    private record Hit(Site site, BigDecimal p) {}
    private record Member(Hit hit, PlinkNativeLd.Pair pair) {}

    void run(PlinkLdPanel panel, Path association, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        manifest.put("clump_profile", p107 ? "p107" : "standard");
        manifest.put("clump_p1", p1.toString());
        manifest.put("clump_p2", p2.toString());
        manifest.put("clump_r2", r2);
        manifest.put("clump_max_distance_bp", radius);
        int submitted = PlinkDosageReports.candidates(association, dir, panel.markers, p107, manifest);
        if (submitted < (int) manifest.get("association_rows"))
            warnings.add("WARNING. Check candidate-audit.tsv for P107 significance and INFO exclusions.");
        if (submitted == 0) {
            warnings.add("WARNING. No candidates passed the P107 thresholds. Inspect candidate-audit.tsv. Clumping was skipped.");
            manifest.put("index_count", 0);
            return;
        }
        var values = new HashMap<String,BigDecimal>();
        try (var rows = Files.newBufferedReader(dir.resolve("candidates.tsv"))) {
            rows.readLine();
            for (String line; (line = rows.readLine()) != null;) {
                String[] fields = line.split("\t");
                values.put(fields[0], new BigDecimal(fields[2]));
            }
        }
        var byChr = new HashMap<Integer,List<Hit>>();
        var leads = new ArrayList<Hit>();
        for (Site site : panel.sites) {
            BigDecimal p = values.get(site.id());
            if (p == null) continue;
            var hit = new Hit(site, p);
            byChr.computeIfAbsent(site.chr(), k -> new ArrayList<>()).add(hit);
            if (p.compareTo(p1) <= 0) leads.add(hit);
        }
        leads.sort(Comparator.comparing(Hit::p));
        for (var sites : byChr.values()) sites.sort(Comparator.comparingInt(h -> h.site.bp()));
        boolean[] assigned = new boolean[panel.sites.size()];
        long undefined = 0, compared = 0;
        int members = 0;
        try (var summary = Files.newBufferedWriter(dir.resolve("result.clumps"));
             var audit = Files.newBufferedWriter(dir.resolve("clump-members.tsv"))) {
            summary.write("#CHROM\tPOS\tID\tP\tTOTAL\tNONSIG\tS0.05\tS0.01\tS0.001\tS0.0001\tSP2\n");
            audit.write("INDEX\tID\tP\tDISTANCE_BP\tN_PAIR\tR2\tIN_SP2\n");
            for (Hit lead : leads) {
                Site a = lead.site;
                if (assigned[a.index()]) continue;
                assigned[a.index()] = true;
                char[] x = panel.row(a.index());
                var group = new ArrayList<Member>();
                var sites = byChr.get(a.chr());
                for (int j = lower(sites, a.bp() - radius); j < sites.size(); j++) {
                    Hit hit = sites.get(j);
                    Site b = hit.site;
                    if (b.bp() > a.bp() + radius) break;
                    if (assigned[b.index()]) continue;
                    char[] y = panel.row(b.index());
                    var pair = haplotype ? PlinkDosagePhase.pair(x, y, false, false) : PlinkNativeLd.pair(x, y);
                    compared++;
                    if (Double.isNaN(pair.r2())) undefined++;
                    if (pair.r2() > r2 * (1 + EPS)) {
                        assigned[b.index()] = true;
                        group.add(new Member(hit, pair));
                    }
                }
                members += group.size();
                group.sort(Comparator.comparingInt(m -> m.hit.site.index()));
                var sp2 = new ArrayList<String>();
                int[] counts = new int[5];
                for (Member m : group) {
                    Hit hit = m.hit;
                    int bin = 0;
                    while (bin < BINS.length && hit.p.compareTo(BINS[bin]) < 0) bin++;
                    counts[bin]++;
                    boolean listed = hit.p.compareTo(p2) <= 0;
                    if (listed) sp2.add(hit.site.id());
                    audit.write(a.id()+"\t"+hit.site.id()+"\t"+hit.p+"\t"+Math.abs(a.bp()-hit.site.bp())
                            +"\t"+m.pair.overlap()+"\t"+m.pair.r2()+"\t"+listed+"\n");
                }
                summary.write(a.chr()+"\t"+a.bp()+"\t"+a.id()+"\t"+lead.p+"\t"+group.size());
                for (int count : counts) summary.write("\t"+count);
                summary.write("\t"+(sp2.isEmpty() ? "." : String.join(",", sp2))+"\n");
            }
        }
        manifest.put("clump_pairs_checked", compared);
        manifest.put("clump_pairs_undefined", undefined);
        manifest.put("clump_members", members);
        if (undefined > 0) warnings.add("WARNING. Skipped "+undefined+" undefined r2 comparisons. "
                + "Check for insufficient overlap and constant dosages before interpreting independent leads.");
        PlinkDosageReports.clumps(dir, panel.markers, manifest, warnings);
    }

    private static int lower(List<Hit> sites, long bp) {
        int lo = 0, hi = sites.size();
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (sites.get(mid).site.bp() < bp) lo = mid + 1;
            else hi = mid;
        }
        return lo;
    }
}
