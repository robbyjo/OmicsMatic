/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.settest.ScoreVariantKey;

import static org.jlinalg.cli.AnalysisFileSupport.field;

/** Append METAL Allele1 frequencies in the ALT orientation of an APEX result. */
final class ApexFrequency {
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();
    private ApexFrequency() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var options = FollowupSupport.options(args, Set.of("results","metal","build","scope","out"));
            return VariantScoreAnalysis.execute("apex-qtl", "frequencies", options, out, err,
                    (dir, manifest, warnings) -> annotate(options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See apex-qtl --help.");
            return 2;
        }
    }

    private record Key(String gene, String site) {
        static Key of(String gene, ScoreVariantKey key) {
            return new Key(gene, key.unorientedIdentity());
        }
    }

    private static final class Frequency {
        final String marker;
        final ScoreVariantKey oriented;
        final BigDecimal frequency;
        boolean used;

        Frequency(CSVRecord row, String marker, ScoreVariantKey key) throws IOException {
            this.marker = marker;
            String first = field(row,"Allele1").toUpperCase(Locale.ROOT);
            String second = field(row,"Allele2").toUpperCase(Locale.ROOT);
            oriented = new ScoreVariantKey(key.chromosome(), key.position(), second, first);
            key.alignmentSign(oriented);
            String value = field(row,"Freq1");
            MetalNative.decimal(value, "Freq1 for " + marker);
            frequency = new BigDecimal(value).stripTrailingZeros();
            if (frequency.signum() < 0 || frequency.compareTo(BigDecimal.ONE) > 0)
                throw new IOException("Freq1 outside [0,1] for " + marker);
        }
    }

    private static String gene(String value) throws IOException {
        if (value.isBlank() || value.contains("|") || value.codePoints().anyMatch(Character::isWhitespace))
            throw new IOException("Supply a nonempty gene ID without whitespace or |");
        return value;
    }

    private static void checkBuild(CSVRecord row, String build) throws IOException {
        if (!field(row,"build").equals(build))
            throw new IOException("Expected build " + build + " at row " + row.getRecordNumber()
                    + ". Harmonize both tables to one assembly first");
    }

    private static Map<Key,Frequency> load(Path path, String build, boolean byGene) throws IOException {
        var index = new LinkedHashMap<Key,Frequency>();
        try (var table = AnalysisFileSupport.open(path,TSV,"MarkerName","Allele1","Allele2","Freq1")) {
            boolean tagged = table.getHeaderNames().contains("build");
            for (CSVRecord row : table) {
                if (tagged) checkBuild(row, build);
                String marker = field(row,"MarkerName");
                int bar = marker.indexOf('|');
                if (byGene != (bar >= 0))
                    throw new IOException("Check --scope. Supply gene|CHROM:POS:REF:ALT for gene scope"
                            + " or CHROM:POS:REF:ALT for variant scope. Found " + marker);
                String gene = byGene ? gene(marker.substring(0,bar)) : "";
                var variant = ScoreVariantKey.parse(marker.substring(bar+1));
                var frequency = new Frequency(row, marker, variant);
                if (index.putIfAbsent(Key.of(gene,variant),frequency) != null)
                    throw new IOException("Duplicate METAL marker including allele swaps: " + marker);
            }
        }
        return index;
    }

    private static void annotate(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                 List<String> warnings) throws IOException {
        String build = FollowupSupport.required(opts,"build");
        if (!build.matches("[A-Za-z0-9_.-]+")) throw new IOException("Supply one assembly identifier for --build");
        boolean byGene = switch (FollowupSupport.required(opts,"scope")) {
            case "gene" -> true;
            case "variant" -> false;
            default -> throw new IOException("Use --scope gene or --scope variant");
        };
        var results = AnalysisFileSupport.input(opts,"results");
        var metal = AnalysisFileSupport.input(opts,"metal");
        manifest.put("results_sha256",results.sha256());
        manifest.put("metal_sha256",metal.sha256());
        manifest.put("frequency_orientation","ALT of the results variant, forward strand");
        var index = load(metal.path(), build, byGene);
        var seen = new HashSet<Key>();
        long direct = 0, swapped = 0, missing = 0;
        try (var table = AnalysisFileSupport.open(results.path(),TSV,"gene","build","variant")) {
            var header = new ArrayList<>(table.getHeaderNames());
            if (!Collections.disjoint(header,List.of("metal_eaf","metal_alignment")))
                throw new IOException("Input already contains metal_eaf or metal_alignment. Use unannotated results");
            header.add("metal_eaf");
            header.add("metal_alignment");
            try (var output = VariantScoreAnalysis.output(dir,"annotated.tsv",header.toArray(String[]::new))) {
                for (CSVRecord row : table) {
                    checkBuild(row,build);
                    String gene = gene(field(row,"gene"));
                    var variant = ScoreVariantKey.parse(field(row,"variant"));
                    if (!seen.add(Key.of(gene,variant)))
                        throw new IOException("Duplicate result including allele swaps for " + gene + " " + variant);
                    Frequency f = index.get(Key.of(byGene ? gene : "", variant));
                    var fields = new ArrayList<>(row.toList());
                    if (f == null) {
                        fields.add("NA");
                        fields.add("MISSING");
                        missing++;
                    } else {
                        f.used = true;
                        boolean reverse = variant.alignmentSign(f.oriented) < 0;
                        // Subtract decimal frequencies before rounding. Retain small tails near one.
                        BigDecimal eaf = reverse ? BigDecimal.ONE.subtract(f.frequency) : f.frequency;
                        fields.add(eaf.stripTrailingZeros().toString());
                        fields.add(reverse ? "SWAPPED" : "DIRECT");
                        if (reverse) swapped++;
                        else direct++;
                    }
                    output.printRecord(fields.toArray());
                }
            }
        }
        results.check();
        metal.check();
        manifest.put("result_rows",seen.size());
        manifest.put("metal_rows",index.size());
        manifest.put("direct",direct);
        manifest.put("swapped",swapped);
        manifest.put("missing",missing);
        if (direct + swapped == 0)
            throw new VariantScoreAnalysis.Unavailable("No matching frequencies. Check build, gene IDs, marker scope,"
                    + " chromosome names and forward alleles");
        long unused = 0;
        try (var extra = VariantScoreAnalysis.output(dir,"unused.tsv","MarkerName","Allele1","Allele2","Freq1")) {
            for (Frequency f : index.values()) {
                if (f.used) continue;
                unused++;
                extra.printRecord(f.marker,f.oriented.alternate(),f.oriented.reference(),f.frequency);
            }
        }
        manifest.put("unused_metal_rows",unused);
        if (missing > 0) warnings.add("WARNING. " + missing + " result rows lack a matching frequency."
                + " Review MISSING in annotated.tsv and check the marker keys before filtering.");
        if (unused > 0) warnings.add("WARNING. " + unused + " unused METAL rows."
                + " Check unused.tsv for non-leads or mismatched identifiers.");
    }
}
