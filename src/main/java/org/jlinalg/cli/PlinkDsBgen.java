/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;
import org.jlinalg.cli.PlinkGlmInputs.Id;
import org.jlinalg.genetics.RegenieInputs;
import org.jlinalg.pipeline.BgenVariantSource;

/** Stream layout-2 diploid BGEN as PLINK 2 rsIDs and quantized ALT dosages. */
final class PlinkDsBgen {
    private PlinkDsBgen() {}

    private static final int SCALE = 16384;
    private static final Pattern AUTOSOME = Pattern.compile("(?:chr)?0?([1-9]|1[0-9]|2[0-2])");
    private static final Pattern ALLELE = Pattern.compile("[ACGTN]+");
    private record Panel(BgenVariantSource source, List<Id> ids) {}

    static List<Id> samples(Path bgen, Path sample, String refMode) throws IOException {
        return panel(bgen, sample, refMode).ids();
    }

    private static boolean valid(String id) {
        return !id.isEmpty() && !id.equals(".") && !id.startsWith("#") && id.indexOf('\ufffd') < 0
                && id.codePoints().noneMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)
                        || Character.isSpaceChar(c));
    }

    private static Panel panel(Path bgen, Path sample, String refMode) throws IOException {
        if (!"ref-first".equals(refMode) && !"ref-last".equals(refMode))
            throw new IOException("Declare --ref-mode ref-first or ref-last for BGEN");
        // Validate layout, header bounds, counts and unique identities before decoding.
        var checked = RegenieInputs.inspect("bgen", bgen, sample);
        var keys = checked.sampleKeys();
        if (keys.size() < 2) throw new IOException("Expected at least two BGEN samples");
        var ids = new ArrayList<Id>(keys.size());
        if (sample == null) {
            // Embedded samples are whole IIDs, including underscores.
            for (String iid : keys) ids.add(new Id("0", iid));
        } else {
            // Preserve the two Oxford columns directly. Splitting the joined keys loses underscores.
            try (var in = Files.newBufferedReader(sample)) {
                String header = in.readLine(), types = in.readLine();
                if (header == null || types == null || !header.strip().matches("ID_1\\s+ID_2(?:\\s+.*)?")
                        || !types.strip().matches("0\\s+0(?:\\s+.*)?"))
                    throw new IOException("Start Oxford sample header and types with ID_1 ID_2 and 0 0");
                int width = header.strip().split("\\s+").length;
                for (String line; (line = in.readLine()) != null;) {
                    String[] row = line.strip().split("\\s+");
                    if (row.length != width || ids.size() >= keys.size()
                            || !keys.get(ids.size()).equals(row[0] + "_" + row[1]))
                        throw new IOException("Oxford sample rows changed during BGEN import");
                    ids.add(new Id(row[0], row[1]));
                }
                if (ids.size() != keys.size()) throw new IOException("Oxford sample count changed during BGEN import");
            }
        }
        for (Id id : ids) {
            if (!valid(id.fid()) || !valid(id.iid()) || id.iid().equals("0"))
                throw new IOException("Invalid BGEN sample ID. Check FID and nonzero IID values");
        }
        BgenVariantSource source;
        try {
            source = BgenVariantSource.byRsid(bgen, sample == null ? null : keys);
        } catch (IllegalArgumentException ex) {
            throw new IOException("Check BGEN sample IDs for blank or duplicate values", ex);
        }
        var axis = source.metadata().sampleIds();
        if (!axis.equals(keys) && (sample == null || !axis.equals(ids.stream().map(Id::iid).toList())))
            throw new IOException("Embedded BGEN identifiers disagree with sample order. Check IID or FID_IID values");
        if (source.metadata().variantCount() != checked.variants())
            throw new IOException("BGEN variant count changed during import");
        return new Panel(source, List.copyOf(ids));
    }

    static void scan(Path bgen, Path sample, String refMode, List<Id> ids, PlinkDsVcf.Sink sink,
                     Map<String,Object> manifest, List<String> warnings) throws IOException {
        scan(bgen, sample, refMode, ids, sink, manifest, warnings, false);
    }

    static void scan(Path bgen, Path sample, String refMode, List<Id> ids, PlinkDsVcf.Sink sink,
                     Map<String,Object> manifest, List<String> warnings, boolean requireUnphased) throws IOException {
        Panel panel = panel(bgen, sample, refMode);
        if (!panel.ids().equals(ids)) throw new IOException("BGEN sample IDs or order changed since reading the header");
        boolean first = refMode.equals("ref-first");
        var seen = new HashSet<String>();
        long present = 0, missing = 0, skipped = 0;
        try (var reader = requireUnphased ? panel.source().openUnphased() : panel.source().open()) {
            for (var block = reader.read(1); block != null; block = reader.read(1)) {
                var v = block.variants().get(0);
                if (!valid(v.chromosome())) throw new IOException("Missing BGEN chromosome at " + v.id());
                var chr = AUTOSOME.matcher(v.chromosome());
                if (!chr.matches()) {
                    skipped++;
                    continue;
                }
                String id = v.id();
                if (!valid(id) || id.contains(";") || id.contains(",") || !seen.add(id))
                    throw new IOException("Require a unique nonmissing BGEN rsID at variant " + (block.firstSourceIndex() + 1));
                if (v.position() < 1 || v.position() > Integer.MAX_VALUE)
                    throw new IOException("Expected positive 32-bit BGEN position at " + id);
                String a = v.referenceAllele(), b = v.alternateAllele();
                if (!ALLELE.matcher(a).matches() || !ALLELE.matcher(b).matches() || a.equals(b))
                    throw new IOException("Expected distinct biallelic BGEN sequences (ACGTN) at " + id);
                byte[] ploidy = v.genotypeMetadata().observedPloidies();
                double[] d = v.dosages();
                for (int i = 0; i < d.length; i++) {
                    if (ploidy[i] != 2) throw new IOException("Require diploid BGEN samples at " + id);
                    if (Double.isNaN(d[i])) {
                        missing++;
                        continue;
                    }
                    if (!Double.isFinite(d[i]) || d[i] < 0 || d[i] > 2)
                        throw new IOException("Invalid diploid BGEN dosage at " + id);
                    // BgenVariantSource counts copies of allele two. PLINK quantizes the ALT dosage.
                    double alt = first ? d[i] : 2 - d[i];
                    d[i] = Math.floor(alt * SCALE + 0.5) / SCALE;
                    present++;
                }
                sink.variant(chr.group(1), Long.toString(v.position()), id, first ? a : b, first ? b : a, ".", d);
            }
        } catch (BgenVariantSource.PhasedRecordException e) {
            throw new IOException(e.getMessage() + ". Use --engine plink2 for phased BGEN.", e);
        }
        if (present == 0) throw new IOException("No observed autosomal BGEN dosages. Check the panel and chromosome names");
        manifest.put("bgen_ref_mode", refMode);
        manifest.put("bgen_sample_source", sample == null ? "embedded" : "oxford");
        manifest.put("bgen_dosage_scale", SCALE);
        manifest.put("bgen_dosage_present", present);
        manifest.put("bgen_dosage_missing", missing);
        manifest.put("bgen_non_autosomal_skipped", skipped);
        if (missing > 0)
            warnings.add("WARNING. " + missing + " missing BGEN dosages. Check genotype coverage before interpreting results.");
        if (skipped > 0)
            warnings.add("WARNING. Skipped " + skipped + " BGEN records outside chromosomes 1-22. Check chromosome labels.");
    }
}
