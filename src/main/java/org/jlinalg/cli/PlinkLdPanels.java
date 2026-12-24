/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.genetics.PlinkBedLdClumper;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Independent LD calculations for each population. Never pools genotype rows. */
final class PlinkLdPanels implements AutoCloseable {
    record Locus(String id, int chr, int bp) {}
    record Site(String id, int chr, int bp, int key) {}
    record Source(String name, Path prefix, Pin bim, Pin keep, Pin pairs) {}

    private static Pin pin(Map<String,Pin> pins, String name, Path file) throws IOException {
        Pin p = Pin.read(file);
        pins.put(name, p);
        return p;
    }

    static List<Source> sources(Map<String,String> opts, Map<String,Pin> pins) throws IOException {
        if (!opts.containsKey("ld-panels")) return List.of();
        for (String key : List.of("bfile","keep","compare-plink","timeout-seconds"))
            if (opts.containsKey(key)) throw new IOException("Use --ld-panels without --" + key);
        Pin manifest = input(opts, "ld-panels");
        pins.put("ld-panels", manifest);
        Path dir = manifest.path().getParent();
        var list = new ArrayList<Source>();
        var names = new HashSet<String>();
        String[] header = {"panel","bfile","keep","pairs"};
        try (var rows = AnalysisFileSupport.open(manifest.path(), header)) {
            if (!rows.getHeaderNames().equals(List.of(header)))
                throw new IOException("Use tab-separated panel, bfile, keep and pairs columns in order");
            for (var row : rows) {
                String name = field(row,"panel");
                if (!name.matches("[A-Za-z0-9][A-Za-z0-9_.-]{0,63}") || !names.add(name))
                    throw new IOException("Use distinct simple panel labels. Check " + name);
                String key = "panel." + name + ".";
                Path prefix = dir.resolve(field(row,"bfile")).normalize();
                Pin bim = pin(pins, key+"bim", Path.of(prefix+".bim"));
                String keep = field(row,"keep"), pairs = field(row,"pairs");
                Pin sample = null, ld = null;
                if (pairs.equals("NA")) {
                    pin(pins, key+"bed", Path.of(prefix+".bed"));
                    pin(pins, key+"fam", Path.of(prefix+".fam"));
                    if (!keep.equals("NA")) sample = pin(pins, key+"keep", dir.resolve(keep).normalize());
                } else {
                    if (!keep.equals("NA")) throw new IOException("Cannot change founders for precomputed LD in " + name);
                    ld = pin(pins, key+"pairs", dir.resolve(pairs).normalize());
                }
                list.add(new Source(name, prefix, bim, sample, ld));
            }
        }
        if (list.isEmpty()) throw new IOException("No LD panels specified");
        return list;
    }

    private static final class Panel {
        final Source source;
        final int[] ordinals;
        PlinkBedDataset bed;
        int[] founders;
        PlinkHaplotypeTable pairs;
        int cached = -1;
        byte[] anchor;
        long unavailable;

        Panel(Source source, int size) {
            this.source = source;
            ordinals = new int[size];
            Arrays.fill(ordinals,-1);
        }

        int index(Map<String,Site> sites, String[] alleles) throws IOException {
            int row = 0;
            try (var in = FollowupSupport.textReader(source.bim.path())) {
                for (String line; (line = in.readLine()) != null;) {
                    if (line.isBlank()) continue;
                    var tokens = new StringTokenizer(line);
                    if (tokens.countTokens() != 6) throw new IOException("Expected six BIM fields in " + source.name);
                    String chr = tokens.nextToken();
                    Site s = sites.get(tokens.nextToken());
                    int ordinal = row++;
                    if (s == null) continue;
                    tokens.nextToken();
                    if (Integer.parseInt(chr.replaceFirst("(?i)^chr","")) != s.chr ||
                            Integer.parseInt(tokens.nextToken()) != s.bp)
                        throw new IOException("BIM coordinate mismatch for " + s.id + " in " + source.name);
                    if (ordinals[s.key] != -1) throw new IOException("Duplicate BIM ID " + s.id + " in " + source.name);
                    ordinals[s.key] = ordinal;
                    String a = tokens.nextToken(), b = tokens.nextToken();
                    if (a.equalsIgnoreCase(b) || a.equals("0") || b.equals("0") || a.equals(".") || b.equals("."))
                        throw new IOException("Require resolved biallelic markers. Check " + s.id + " in " + source.name);
                    String pair = a.compareTo(b) < 0 ? a+"\t"+b : b+"\t"+a;
                    if (alleles[s.key] == null) alleles[s.key] = pair;
                    if (!pair.equals(alleles[s.key]))
                        throw new IOException("Different allele sets at " + s.id + ". Harmonize the reference panels");
                }
            }
            for (Site s : sites.values()) if (ordinals[s.key] < 0)
                throw new IOException("Panel " + source.name + " lacks " + s.id + ". Check build and reference coverage");
            return row;
        }

        double value(Site a, Site b) throws IOException {
            if (pairs != null) return pairs.value(a,b,source.name);
            if (cached != a.key) {
                anchor = bed.readPackedRow(ordinals[a.key]);
                cached = a.key;
            }
            return PlinkBedLdClumper.packedFounderRSquared(anchor, bed.readPackedRow(ordinals[b.key]), founders);
        }
    }

    private final List<Panel> panels = new ArrayList<>();
    private final Map<String,Site> sites = new HashMap<>();
    private final List<String> warnings;
    private final TableWriter evidence;
    private final Path dir;
    private final double[] values;
    private TableWriter counts;
    private long undefined;

    private PlinkLdPanels(Path dir, int size, List<String> warnings) throws IOException {
        this.dir = dir;
        this.warnings = warnings;
        values = new double[size];
        evidence = VariantScoreAnalysis.output(dir, "ld-evidence.tsv", "r2_cutoff","index_id","other_id",
                "panel","r2","passes","maximum");
    }

    static PlinkLdPanels open(List<Source> sources, Collection<Locus> requested, int radius, Path dir,
                              Map<String,Object> manifest, List<String> warnings) throws IOException {
        if (sources.isEmpty()) return null;
        var result = new PlinkLdPanels(dir, sources.size(), warnings);
        try {
            for (Locus site : requested) {
                var sites = result.sites;
                sites.putIfAbsent(site.id, new Site(site.id, site.chr, site.bp, sites.size()));
            }
            result.initialize(sources, radius, manifest);
            return result;
        } catch (IOException | RuntimeException failure) {
            try { result.close(); } catch (IOException ex) { failure.addSuppressed(ex); }
            throw failure;
        }
    }

    private void initialize(List<Source> sources, int radius, Map<String,Object> manifest) throws IOException {
        List<Map<String,Object>> summary = new ArrayList<>();
        String[] alleles = new String[sites.size()];
        long capacity = Runtime.getRuntime().maxMemory() / 3 / 192;
        for (Source source : sources) {
            Panel panel = new Panel(source, sites.size());
            panels.add(panel);
            int n = panel.index(sites, alleles);
            if (source.pairs == null) {
                panel.bed = PlinkBedDataset.open(source.prefix, Set.of());
                if (panel.bed.variantCount() != n) throw new IOException("Inconsistent BIM count for " + source.name);
                var keep = PlinkClumpCli.selection(source.keep, true);
                panel.founders = PlinkClumpCli.founders(panel.bed, keep, warnings);
                summary.add(Map.of("panel",source.name,"source","BED","selected_founders",panel.founders.length));
            } else {
                panel.pairs = new PlinkHaplotypeTable(source.pairs.path(), sites, radius, capacity);
                capacity -= panel.pairs.size();
                summary.add(Map.of("panel",source.name,"source",panel.pairs.format(),"loaded_pairs",panel.pairs.size()));
            }
        }
        manifest.put("ld_panels", summary);
        manifest.put("ld_rule", "maximum finite haplotype r2 across panels, strict threshold");
        if (panels.stream().anyMatch(p -> p.pairs != null))
            warnings.add("Precomputed LD uses supplied precision. Verify haplotype definition, panel ancestry, build and coverage. Check rounded values near each threshold against the original genotypes.");
        warnings.add("Inspect ld-evidence.tsv. A passing value in any panel is sufficient. Verify panel labels, sample selections and the first BIM's order before interpreting ties.");
    }

    long ordinal(String id) { return panels.get(0).ordinals[sites.get(id).key]; }

    double compare(String index, String other, double cutoff) throws IOException {
        Site a = sites.get(index), b = sites.get(other);
        double maximum = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < panels.size(); i++) {
            Panel p = panels.get(i);
            double r2 = values[i] = p.value(a,b);
            if (Double.isFinite(r2)) maximum = Math.max(maximum,r2);
            else p.unavailable++;
        }
        for (int i = 0; i < panels.size(); i++) {
            double r2 = values[i];
            boolean ok = Double.isFinite(r2);
            evidence.printRecord(cutoff,index,other,panels.get(i).source.name,ok ? r2 : "NA",
                    ok && r2 > cutoff, ok && r2 == maximum);
        }
        if (Double.isFinite(maximum)) return maximum;
        undefined++;
        return Double.NaN;
    }

    void signal(String label, int locus, String id) throws IOException {
        if (counts == null) {
            counts = VariantScoreAnalysis.output(dir, "panel-counts.tsv",
                    "r2_cutoff","locus","id","panel","called","mac","status");
            warnings.add("Inspect panel-counts.tsv for tier-specific marker variation. Counts are unavailable from precomputed LD.");
        }
        for (Panel p : panels) {
            String name = p.source.name;
            if (p.bed == null) {
                counts.printRecord(label,locus,id,name,"NA","NA","PRECOMPUTED");
                continue;
            }
            byte[] row = p.bed.readPackedRow(p.ordinals[sites.get(id).key]);
            int n = 0, copies = 0;
            for (int i : p.founders) {
                int code = (row[i >>> 2] >>> (2*(i & 3))) & 3;
                if (code == 1) continue;
                n++;
                copies += code == 0 ? 2 : code == 2 ? 1 : 0;
            }
            int mac = Math.min(copies, 2*n-copies);
            counts.printRecord(label,locus,id,name,n,mac,n == 0 ? "NO_CALLS" : mac == 0 ? "FIXED" : "POLYMORPHIC");
        }
    }

    @Override public void close() throws IOException {
        IOException problem = null;
        List<AutoCloseable> owned = new ArrayList<>();
        owned.add(evidence);
        if (counts != null) owned.add(counts);
        for (var p : panels) {
            if (p.bed != null) owned.add(p.bed);
            if (p.unavailable > 0) warnings.add("Panel " + p.source.name + " had " + p.unavailable
                    + " undefined comparisons. Inspect NA rows in ld-evidence.tsv and check marker variation.");
        }
        if (undefined > 0) warnings.add(undefined + " comparisons undefined in every panel. No assignment for those pairs. Independence is unresolved.");
        for (var x : owned) try { x.close(); } catch (Exception ex) {
            if (problem == null) problem = new IOException("Cannot close LD panel files",ex);
            else problem.addSuppressed(ex);
        }
        if (problem != null) throw problem;
    }
}
