/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.RegenieInputs.Genotypes;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import org.yaml.snakeyaml.LoaderOptions;
import org.yaml.snakeyaml.Yaml;
import org.yaml.snakeyaml.constructor.SafeConstructor;
import static org.jlinalg.cli.FollowupSupport.*;

/** Apply a completed imputed-panel QC selection to one of its original BGEN shards. */
final class RegenieImputation {
    private static final String HEADER = "chrom\tvariants\tbgen_sha256\tmfi_sha256\tprofile\tid_field\tmaf_source"
            + "\tsample_sha256\tsamples_sha256\tvariants_sha256\tkeep_sha256\textract_sha256";
    private static final String VARIANTS = "chrom\tsnpid\trsid\tposition\tallele1\tallele2\tinfo\tpanel_maf"
            + "\tdosage_maf\tobserved\thom1\thet\thom2\thard_missing\thwe\tdecision";
    private final Path variants;
    private final long start;
    private final int chrom;
    private final boolean[] retained;
    private final boolean snpid;
    private long excluded;

    private RegenieImputation(Path variants, long start, int chrom, boolean[] retained, boolean snpid) {
        this.variants = variants;
        this.start = start;
        this.chrom = chrom;
        this.retained = retained;
        this.snpid = snpid;
    }

    boolean keeps(int index) { return retained[index]; }
    boolean bySnpId() { return snpid; }

    private static void check(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message + ". Regenerate imputed-panel qc with the original BGEN and sample files");
    }

    private static String digest(Path file, Map<Path,String> hashes) throws IOException {
        if (!Files.isRegularFile(file))
            throw new VariantScoreAnalysis.Unavailable("Missing " + file + ". Restore the complete imputed-panel qc directory");
        String digest = hash(file);
        hashes.put(file, digest);
        return digest;
    }

    static RegenieImputation read(Map<String,String> options, Genotypes bed, Map<Path,String> hashes,
            Map<String,Object> manifest, List<String> warnings) throws IOException {
        if (!options.containsKey("panel-qc")) return null;
        check("bgen".equals(bed.format()), "--panel-qc requires --format bgen");
        Path dir = Path.of(required(options, "panel-qc")).toAbsolutePath().normalize();
        Path yaml = dir.resolve("manifest.yaml");
        digest(yaml, hashes);
        var limits = new LoaderOptions();
        limits.setAllowDuplicateKeys(false);
        Map<?,?> source;
        try (var input = Files.newBufferedReader(yaml)) {
            Object parsed = new Yaml(new SafeConstructor(limits)).load(input);
            if (!(parsed instanceof Map<?,?> values)) throw new IOException("Invalid panel manifest");
            source = values;
        }
        check("imputed-panel qc".equals(source.get("operation")) && Set.of("completed", "completed-with-warnings")
                .contains(String.valueOf(source.get("analysis_status"))),
                "Require a successful imputed-panel qc run");
        if (!(source.get("output_sha256") instanceof Map<?,?> sealed) || !sealed.containsKey("panel-bridge.tsv"))
            throw new IOException("Missing panel-bridge.tsv checksum. Rerun imputed-panel qc with this version");
        for (String file : List.of("analysis-status.json", "panel-bridge.tsv", "samples.tsv", "variants.tsv",
                "keep.tsv", "extract.txt"))
            check(digest(dir.resolve(file), hashes).equals(sealed.get(file)), "Changed panel product " + file);

        String bgen = hashes.get(bed.input());
        String sample = bed.sample() == null ? "NA" : hashes.get(bed.sample());
        long markers = 0, first = -1;
        int shard = 0, match = 0, chromosome = 0;
        try (var in = Files.newBufferedReader(dir.resolve("panel-bridge.tsv"))) {
            check(HEADER.equals(in.readLine()), "Unexpected panel index header");
            String text;
            while ((text = in.readLine()) != null) {
                String[] row = text.split("\t", -1);
                shard++;
                check(row.length == 12 && row[2].equals(source.get("bgen_" + shard + "_sha256"))
                        && row[3].equals(source.get("mfi_" + shard + "_sha256"))
                        && row[4].equals(source.get("profile")) && row[5].equals(source.get("id_field"))
                        && row[6].equals(source.get("maf_source")), "Inconsistent panel metadata for shard " + shard);
                check(row[7].equals(sample) && ("NA".equals(sample) ? !source.containsKey("sample_sha256")
                        : row[7].equals(source.get("sample_sha256"))), "Use the same --sample file as panel QC");
                check(row[8].equals(sealed.get("samples.tsv")) && row[9].equals(sealed.get("variants.tsv"))
                        && row[10].equals(sealed.get("keep.tsv")) && row[11].equals(sealed.get("extract.txt")),
                        "Panel products do not match the index");
                long n = Long.parseLong(row[1]);
                check(n > 0, "Invalid shard size");
                if (row[2].equals(bgen)) {
                    check(first < 0 && n == bed.variants(), "Ambiguous BGEN shard or inconsistent marker count");
                    chromosome = Integer.parseInt(row[0]);
                    first = markers;
                    match = shard;
                }
                markers = Math.addExact(markers, n);
            }
        }
        check(first >= 0 && Long.toString(markers).equals(String.valueOf(source.get("variants_evaluated"))),
                "BGEN is absent from this panel or marker count differs");
        boolean[] mask = roster(dir, bed, markers);
        int count = 0;
        for (boolean keep : mask) if (keep) count++;
        check(Integer.toString(count).equals(String.valueOf(source.get("samples_kept")))
                && Integer.toString(mask.length).equals(String.valueOf(source.get("samples_total"))),
                "Panel sample counts disagree");
        manifest.put("panel_profile", source.get("profile"));
        manifest.put("panel_id_field", source.get("id_field"));
        manifest.put("panel_maf_source", source.get("maf_source"));
        manifest.put("panel_shard", match);
        manifest.put("panel_samples_kept", count);
        warnings.add("PANEL QC. " + source.get("profile") + " kept " + count + " of " + mask.length
                + " participants before trait selection. Check sample order, assembly and prediction cohort. "
                + "IDs use " + source.get("id_field") + ". Compare external INFO in panel-selection.tsv with "
                + "trait-specific INFO in dosages.tsv. Additional --min-info or --info-gt filters use the latter.");
        if ("p250-ukb".equals(source.get("profile")))
            warnings.add("P250. Verify binary additive testing, --min-mac 400 and approximate Firth with a justified "
                    + "trigger. The external INFO screen alone does not enforce the association settings.");
        return new RegenieImputation(dir.resolve("variants.tsv"), first, chromosome, mask, "snpid".equals(source.get("id_field")));
    }

    private static boolean[] roster(Path dir, Genotypes bed, long markers) throws IOException {
        var people = RegenieBgen.samples(bed);
        boolean[] retained = new boolean[people.size()];
        try (var samples = Files.newBufferedReader(dir.resolve("samples.tsv"));
             var keep = Files.newBufferedReader(dir.resolve("keep.tsv"))) {
            check("fid\tiid\thard_missing\tmarkers\tdecision".equals(samples.readLine()), "Invalid sample table");
            for (int i = 0; i < retained.length; i++) {
                String text = samples.readLine();
                check(text != null, "Short sample table");
                String[] row = text.split("\t", -1);
                var person = people.get(i).id();
                // With embedded IDs alone imputed-panel repeats the raw ID in both columns.
                String fid = bed.sample() == null ? bed.sampleKeys().get(i) : person.fid();
                String iid = bed.sample() == null ? bed.sampleKeys().get(i) : person.iid();
                check(row.length == 5 && row[0].equals(fid) && row[1].equals(iid)
                        && Long.parseLong(row[3]) == markers, "Sample mismatch at row " + (i + 2));
                check(Set.of("keep", "omitted", "missing_ge_0.05").contains(row[4]), "Invalid sample decision");
                retained[i] = row[4].equals("keep");
                if (retained[i]) check((fid + "\t" + iid).equals(keep.readLine()), "Unexpected keep.tsv order");
            }
            check(samples.readLine() == null && keep.readLine() == null, "Extra sample entries");
        }
        return retained;
    }

    BufferedReader open() throws IOException {
        BufferedReader input = Files.newBufferedReader(variants);
        try {
            check(VARIANTS.equals(input.readLine()), "Unexpected variant table header");
            for (long i = 0; i < start; i++) check(input.readLine() != null, "Truncated panel table");
            return input;
        } catch (IOException | RuntimeException problem) {
            input.close();
            throw problem;
        }
    }

    TableWriter audit(Path dest) throws IOException {
        return VariantScoreAnalysis.output(dest, "panel-selection.tsv", "CHROM", "GENPOS", "ID", "SNPID",
                "RSID", "PANEL_INFO", "PANEL_MAF", "QC_DOSAGE_MAF", "PANEL_DECISION", "TRAIT_N", "TRAIT_MAC", "TRAIT_INFO");
    }

    // Roster and marker order come from the same complete output. Stream this shard in file order.
    boolean accept(BufferedReader input, TableWriter output, RegenieBgen.Marker marker, String key,
                   int observed, double mac, double info) throws IOException {
        String line = input.readLine();
        check(line != null, "Truncated panel table");
        String[] row = line.split("\t", -1);
        check(row.length == 16 && Integer.parseInt(row[0]) == chrom && RegenieDosage.chromosome(marker.chrom()) == chrom
                && key.equals(row[snpid ? 1 : 2]) && Integer.parseInt(row[3]) == marker.position()
                && row[4].equals(marker.first()) && row[5].equals(marker.second()), "Panel variant mismatch at " + key);
        output.printRecord(chrom, marker.position(), key, marker.id(), marker.rsid(), row[6], row[7],
                row[8], row[15], observed, mac, RegenieDosage.field(info));
        if (row[15].equals("keep")) return true;
        excluded++;
        return false;
    }

    void finish(Map<String,Object> manifest, List<String> warnings) {
        manifest.put("excluded_panel_qc", excluded);
        if (excluded > 0) warnings.add("PANEL QC excluded " + excluded
                + " variants in this shard. Review panel-selection.tsv for the original reasons.");
    }
}
