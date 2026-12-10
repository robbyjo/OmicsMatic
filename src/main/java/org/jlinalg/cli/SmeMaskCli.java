/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.IntStream;

/** Writes functional and within-LD-block masks in the HDF5 layout consumed by SME. */
final class SmeMaskCli {
    private SmeMaskCli() {}

    static final String HELP = """
        sme mask --bim FILE [--include-bed BED | --include-variants IDS] [--ld-blocks BED] [--variants FOCAL_IDS] --out NEW
        Supply a functional inclusion set, nonoverlapping LD blocks, or both. ID lists have one BIM ID per line, no header.
        BED intervals are zero-based, half-open; BIM positions are one-based. Chromosome names match exactly.
        The output directory contains mask.h5 and focal-counts.tsv. Use mask.h5 with the same BIM order.
        Each focal and all markers in its LD block are excluded. Outside a block only the focal is excluded.
        Without --variants, write datasets for every BIM row. Output size grows with the number of focal/partner entries.
        """;

    record Marker(String chromosome, String id, long bedPosition) {}
    record Exclusion(int[] indices, int includedCount) {}

    static int run(String[] flags, PrintStream out, PrintStream err) {
        if (flags.length == 0 || flags.length == 1 && Set.of("help","-h","--help").contains(flags[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(flags, Set.of("bim", "include-bed", "include-variants", "ld-blocks", "variants", "out"));
            return VariantScoreAnalysis.execute("sme", "mask", options, out, err,
                    (work, manifest, warnings) -> build(options, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See sme mask --help.");
            return 2;
        }
    }

    private static void build(Map<String,String> options, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        FollowupSupport.required(options, "bim");
        if (options.containsKey("include-bed") && options.containsKey("include-variants"))
            throw new IOException("Choose one source of functional annotations, --include-bed or --include-variants");
        if (!options.containsKey("include-bed") && !options.containsKey("include-variants") && !options.containsKey("ld-blocks"))
            throw new IOException("Supply functional annotations or LD blocks; an unmasked fit can omit --mask");

        Map<String,Path> inputs = new LinkedHashMap<>();
        Map<String,String> hashes = new LinkedHashMap<>();
        for (String key : List.of("bim", "include-bed", "include-variants", "ld-blocks", "variants")) {
            if (!options.containsKey(key)) continue;
            Path file = Path.of(options.get(key));
            inputs.put(key, file);
            hashes.put(key, FollowupSupport.hash(file));
        }
        List<Marker> markers = readBim(inputs.get("bim"));
        Map<String,Integer> index = new HashMap<>();
        for (int i = 0; i < markers.size(); i++) index.put(markers.get(i).id(), i);
        boolean[] selected = ids(inputs.get("variants"), index);
        boolean[] included = ids(inputs.get("include-variants"), index);
        if (inputs.containsKey("include-bed")) {
            SmeMaskRegions annotation = SmeMaskRegions.read(inputs.get("include-bed"), true);
            for (int i = 0; i < markers.size(); i++) {
                Marker m = markers.get(i);
                included[i] = annotation.at(m.chromosome(), m.bedPosition()) != null;
            }
        }
        int[] partners = IntStream.range(0, included.length).filter(i -> included[i]).toArray();
        if (partners.length == 0)
            throw new IOException("No eligible BIM markers; check annotation coordinates, assembly and chromosome labels");
        boolean functional = inputs.containsKey("include-bed") || inputs.containsKey("include-variants");
        SmeMaskRegions blocks = inputs.containsKey("ld-blocks") ? SmeMaskRegions.read(inputs.get("ld-blocks"), false) : null;
        Map<SmeMaskRegions.Region,List<Integer>> members = new HashMap<>();
        var membership = new SmeMaskRegions.Region[markers.size()];
        if (blocks != null) {
            for (int i = 0; i < markers.size(); i++) {
                Marker m = markers.get(i);
                var region = blocks.at(m.chromosome(), m.bedPosition());
                membership[i] = region;
                if (region != null) members.computeIfAbsent(region, unused -> new ArrayList<>()).add(i);
            }
        }
        Map<SmeMaskRegions.Region,Exclusion> exclusion = new HashMap<>();
        for (var entry : members.entrySet()) {
            int[] group = entry.getValue().stream().mapToInt(Integer::intValue).toArray();
            exclusion.put(entry.getKey(), new Exclusion(group, (int)Arrays.stream(group).filter(i -> included[i]).count()));
        }
        int focalCount = 0, outside = 0;
        try (var hdf = HdfFile.write(work.resolve("mask.h5"));
             var counts = VariantScoreAnalysis.output(work, "focal-counts.tsv", "variant", "bim_index_0", "included_before_ld",
                     "ld_excluded_markers", "included_and_excluded", "effective_partners")) {
            var gxg = functional ? hdf.putGroup("gxg") : null;
            var ld = hdf.putGroup("ld");
            for (int i = 0; i < markers.size(); i++) {
                if (!selected[i]) continue;
                focalCount++;
                Exclusion drop = exclusion.get(membership[i]);
                if (drop == null) {
                    outside++;
                    drop = new Exclusion(new int[]{i}, included[i] ? 1 : 0);
                }
                int retained = partners.length - drop.includedCount();
                if (retained == 0)
                    throw new IOException("No interaction partners remain for " + markers.get(i).id() + "; review focal IDs, annotations and LD blocks");
                String name = Integer.toString(i);
                if (gxg != null) gxg.putDataset(name, partners);
                ld.putDataset(name, drop.indices());
                counts.printRecord(markers.get(i).id(), i, partners.length, drop.indices().length, drop.includedCount(), retained);
            }
        }
        if (blocks != null && outside > 0)
            warnings.add(outside + " focal marker(s) fall outside all LD blocks. Only the focal marker itself was excluded for these rows. Check chromosome labels and block coverage.");
        for (var input : inputs.entrySet()) {
            if (!hashes.get(input.getKey()).equals(FollowupSupport.hash(input.getValue())))
                throw new IOException("Input changed while compiling the mask: " + input.getValue());
        }
        manifest.put("input_sha256", hashes);
        manifest.put("bim_markers", markers.size());
        manifest.put("focal_markers", focalCount);
        manifest.put("functional_partner_count", partners.length);
        manifest.put("focal_markers_outside_supplied_ld_blocks", blocks == null ? 0 : outside);
        manifest.put("mask_sha256", FollowupSupport.hash(work.resolve("mask.h5")));
    }

    private static List<Marker> readBim(Path file) throws IOException {
        var markers = new ArrayList<Marker>();
        var ids = new HashSet<String>();
        try (var in = FollowupSupport.textReader(file)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] fields = line.strip().split("\\s+");
                if (fields.length != 6) throw new IOException("Expected six BIM columns at data row " + (markers.size() + 1));
                if (!ids.add(fields[1])) throw new IOException("Duplicate marker ID in BIM: " + fields[1]);
                long position;
                try {
                    position = Long.parseLong(fields[3]);
                } catch (NumberFormatException ex) {
                    throw new IOException("Invalid BIM base position for " + fields[1], ex);
                }
                if (position < 1) throw new IOException("BIM base positions must be positive for genomic masks: " + fields[1]);
                markers.add(new Marker(fields[0], fields[1], position - 1));
            }
        }
        if (markers.size() < 2) throw new IOException("Supply at least two BIM markers for an interaction mask");
        return markers;
    }

    private static boolean[] ids(Path file, Map<String,Integer> index) throws IOException {
        boolean[] result = new boolean[index.size()];
        if (file == null) {
            Arrays.fill(result, true);
            return result;
        }
        int n = 0;
        try (var in = FollowupSupport.textReader(file)) {
            String line;
            while ((line = in.readLine()) != null) {
                String id = line.strip();
                if (id.isEmpty()) continue;
                Integer i = index.get(id);
                if (i == null) throw new IOException("Unknown BIM marker '" + id + "' in " + file + "; supply one exact ID per line");
                if (result[i]) throw new IOException("Duplicate marker '" + id + "' in " + file);
                result[i] = true;
                n++;
            }
        }
        if (n == 0) throw new IOException("Empty variant ID list: " + file);
        return result;
    }
}
