/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.RegenieInputs;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Bind previously determined allele memberships to the BED actually used in a set test. */
final class RegenieFive {
    static final Set<String> FLAGS = Set.of("five-votes", "five-masks", "five-bins", "five-vc-bin");
    private record Allele(int chr, int pos, String ref, String alt) {}
    private record Link(String id, long index) {}
    private record Selection(Allele allele, String transcript, int line, String category, long bits) {}
    private final Map<Allele,Link> requiredSites = new HashMap<>();
    private final Map<String,List<Selection>> genes = new TreeMap<>();
    private long unused;

    static void prepare(Map<String,String> o, Map<String,String> trait) throws IOException {
        if (Collections.disjoint(o.keySet(), FLAGS)) return;
        required(o, "five-votes");
        if (!Set.of("b37", "b38").contains(required(o, "genome-build")))
            throw new IOException("Supply --genome-build b37 or b38 for --five-votes");
        for (String key : List.of("annotations", "set-list", "masks", "aaf-bins", "site-maf-lt"))
            if (o.containsKey(key))
                throw new IOException("Remove --" + key + " when using fixed --five-votes memberships");
        RegenieFiveCutoff.prepare(o);
        trait.keySet().removeAll(FLAGS);
        if (!o.containsKey("model")) trait.remove("genome-build");
    }

    private static List<String> select(Map<String,String> o, String option, List<String> choices) throws IOException {
        if (!o.containsKey(option)) return choices;
        var selected = new LinkedHashSet<String>();
        for (String token : required(o, option).split(",", -1)) {
            if (!choices.contains(token) || !selected.add(token))
                throw new IOException("Provide distinct --" + option + " names from " + choices);
        }
        return List.copyOf(selected);
    }

    static RegenieMasks read(Map<String,String> o, RegenieInputs.Genotypes bed, Map<Path,String> hashes,
                             Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        String test = RegenieMasks.coding(o);
        String build = "b37".equals(o.get("genome-build")) ? "GRCh37" : "GRCh38";
        Path root = Path.of(required(o, "five-votes")).toAbsolutePath().normalize();
        var audit = new RegenieFiveAudit(root, build, hashes, manifest, warnings);
        var masks = select(o, "five-masks", RegenieFiveAudit.MASKS);
        var bins = RegenieFiveCutoff.select(o, select(o, "five-bins", audit.bins));
        var matched = new RegenieFive();
        audit.replay(masks, bins, matched::accept);
        if (matched.genes.isEmpty()) throw new IOException("No positive memberships. Review source counts.tsv and mask selection");
        matched.align(bed.files().get(1), o.get("allele-order").equals("first"));
        var groups = matched.groups(dir);
        manifest.put("five_masks", masks);
        manifest.put("five_bins", bins);
        manifest.put("five_unique_matched_alleles", matched.requiredSites.size());
        manifest.put("five_rows_outside_selection", matched.unused);
        warnings.add("ALLELE CHECK. Verify BIM reference order and genome build independently. "
                + "Review five-join.tsv. Set position is the first selected genomic position. "
                + matched.unused + " input rows belong to no requested group. "
                + (o.containsKey("five-vc-bin")
                   ? "Check membership.tsv and excluded.tsv in each analysis directory. "
                     + "Observed counts determine collapse and weights within the fixed variance bin."
                   : "Check sites.tsv and excluded.tsv for analysis-sample exclusions."));
        // Only the fixed bitset is used for membership. Preserve the existing mask iteration order.
        var definitions = new LinkedHashMap<String,Set<String>>();
        for (String mask : masks) definitions.put(mask, Set.of());
        return new RegenieMasks(o.get("mask-rule"), test,
                bins.stream().map(label -> new RegenieMasks.Bin(label, 1)).toList(), groups, definitions);
    }

    private void accept(GwasCatalogTables.Table row, String category, long bits) throws IOException {
        if (bits == 0) {
            unused++;
            return;
        }
        String chr = GwasCatalogTables.chrom(row.field("chrom"));
        if (chr == null || !Character.isDigit(chr.charAt(0)))
            throw row.invalid("Native set tests require autosomes 1-22. Prepare an autosomal vote run");
        var allele = new Allele(Integer.parseInt(chr), Integer.parseInt(row.field("pos")),
                row.field("ref"), row.field("alt"));
        requiredSites.put(allele, null);
        genes.computeIfAbsent(row.field("gene"), k -> new ArrayList<>())
                .add(new Selection(allele, row.field("transcript"), row.line, category, bits));
    }

    private void align(Path bim, boolean first) throws IOException {
        try (var in = Files.newBufferedReader(bim)) {
            long index = 0;
            for (String line; (line = in.readLine()) != null; index++) {
                String[] f = line.strip().split("\\s+");
                if (f.length != 6) throw new IOException("Malformed BIM row " + (index + 1));
                int chr = GwasCatalogTables.pos(f[0]);
                if (chr < 1 || chr > 22 || !Integer.toString(chr).equals(f[0])) continue;
                var key = new Allele(chr, GwasCatalogTables.pos(f[3]), f[first ? 4 : 5], f[first ? 5 : 4]);
                if (!requiredSites.containsKey(key)) continue;
                if (requiredSites.put(key, new Link(f[1], index)) != null)
                    throw new IOException("Duplicate BIM allele " + key + ". Keep exactly one record per allele");
            }
        }
        for (var entry : requiredSites.entrySet())
            if (entry.getValue() == null)
                throw new IOException("Missing exact BIM match for " + entry.getKey()
                        + ". Check --allele-order, assembly, split alleles and normalized positions");
    }

    private List<RegenieMasks.Gene> groups(Path dir) throws IOException {
        var result = new ArrayList<RegenieMasks.Gene>();
        try (var out = output(dir, "five-join.tsv", "source_line", "gene", "transcript", "chrom",
                "pos", "ref", "alt", "bim_line", "variant", "class", "requested_memberships")) {
            for (var item : genes.entrySet()) {
                var sites = new ArrayList<RegenieMasks.Site>();
                var records = item.getValue();
                records.sort(Comparator.comparingLong(s -> requiredSites.get(s.allele).index));
                int pos = Integer.MAX_VALUE;
                for (var s : records) {
                    var a = s.allele;
                    var id = requiredSites.get(a);
                    pos = Math.min(pos, a.pos);
                    out.printRecord(s.line, item.getKey(), s.transcript, a.chr, a.pos, a.ref, a.alt,
                            id.index + 1, id.id, s.category, Long.bitCount(s.bits));
                    sites.add(new RegenieMasks.Site(id.id, s.category, id.index, s.bits));
                }
                result.add(new RegenieMasks.Gene(item.getKey(), records.get(0).allele.chr, pos, sites));
            }
        }
        result.sort(Comparator.comparingInt(RegenieMasks.Gene::chr));
        return result;
    }
}
