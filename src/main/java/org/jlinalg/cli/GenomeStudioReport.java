/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.sql.Connection;
import java.sql.DriverManager;
import java.sql.SQLException;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

import org.jlinalg.cli.GenomeStudioInputs.Marker;

final class GenomeStudioReport {
    private static final class Locus {
        final int index;
        final Marker marker;
        int alleleMask;

        Locus(int index, Marker marker) {
            this.index = index;
            this.marker = marker;
        }

        void addAlleles(String first, String second) {
            if (!first.equals("-")) {
                alleleMask |= (1 << ALLELES.indexOf(first)) | (1 << ALLELES.indexOf(second));
            }
        }

        String observedAlleles() {
            var bases = new StringBuilder();
            for (int i = 0; i < ALLELES.length(); i++) {
                if ((alleleMask & (1 << i)) != 0) bases.append(ALLELES.charAt(i));
            }
            return bases.toString();
        }
    }
    private static final String ALLELES = "ACGTID";
    private record Person(int index, String pedigree) {}

    private final Map<String, Locus> markers = new LinkedHashMap<>();
    private final Map<String, Person> samples = new LinkedHashMap<>();
    private final Set<String> outsideFamilyFile = new HashSet<>();
    private final Set<String> excludedSeen = new HashSet<>();
    private long selected;
    private long missing;

    private GenomeStudioReport() {}

    static void export(Map<String, String> options, Path dir, Map<String, Object> manifest,
                       List<String> warnings) throws Exception {
        new GenomeStudioReport().convert(options, dir, manifest, warnings);
    }

    private void convert(Map<String, String> options, Path dir, Map<String, Object> manifest,
                         List<String> warnings) throws Exception {
        List<Path> reports = GenomeStudioInputs.reports(options);
        String strand = options.getOrDefault("strand", "top").toLowerCase(Locale.ROOT);
        String label = switch (strand) {
            case "top" -> "Top";
            case "forward" -> "Forward";
            default -> throw new IOException("Choose --strand top or forward");
        };
        Map<String, Marker> map = options.containsKey("map")
                ? GenomeStudioInputs.coordinates(Path.of(options.get("map"))) : null;
        Map<String, String> fam = options.containsKey("fam")
                ? GenomeStudioInputs.families(Path.of(options.get("fam"))) : null;
        Set<String> excluded = options.containsKey("exclude-markers")
                ? GenomeStudioInputs.excluded(Path.of(options.get("exclude-markers"))) : Set.of();
        try {
            Class.forName("org.sqlite.JDBC");
        } catch (ClassNotFoundException unavailable) {
            throw new VariantScoreAnalysis.Unavailable("Install the full OmicsMatic CLI package with sqlite-jdbc");
        }
        Path spool = dir.resolve("genotypes.sqlite");
        try (var db = DriverManager.getConnection("jdbc:sqlite:" + spool.toAbsolutePath())) {
            db.setAutoCommit(false);
            try (var ddl = db.createStatement()) {
                ddl.execute("CREATE TABLE calls (sample INTEGER, marker INTEGER, alleles TEXT NOT NULL, "
                        + "PRIMARY KEY(sample,marker)) WITHOUT ROWID");
            }
            try (var insert = db.prepareStatement("INSERT INTO calls VALUES(?,?,?)")) {
                for (Path report : reports) {
                    readReport(report, options, label, map, fam, excluded, insert);
                }
                insert.executeBatch();
                db.commit();
            } catch (SQLException ex) {
                if (ex.getErrorCode() == 19) throw new IOException("Duplicate sample and SNP combination in the Final Report", ex);
                throw ex;
            }
            long expected = (long) samples.size() * markers.size();
            if (expected == 0) throw new IOException("No samples and markers remained after selection");
            if (selected != expected) throw new IOException("Incomplete report with " + selected + " selected rows for "
                    + expected + " sample-marker pairs. Include explicit no-call rows or export a complete selection");
            writeProducts(db, dir);
            warnAboutMultiallelicSites(dir, warnings);
        } finally {
            Files.deleteIfExists(spool);
        }
        if (fam == null) warnings.add("No --fam supplied. Each sample heads its own family with unknown parents, sex and phenotype. Supply six PLINK fields per sample to retain study pedigree metadata.");
        if (!outsideFamilyFile.isEmpty()) warnings.add(outsideFamilyFile.size() + " report samples were outside the supplied FAM and were omitted.");
        if (map == null) warnings.add("Genetic distances were set to 0. Supply --map to retain genetic distances.");
        manifest.put("strand", strand);
        manifest.put("samples", samples.size());
        manifest.put("markers", markers.size());
        manifest.put("selected_calls", selected);
        manifest.put("no_calls", missing);
        manifest.put("excluded_report_markers", excludedSeen.size());
        manifest.put("input_reports", reports.stream().map(p -> p.toAbsolutePath().toString()).toList());
    }

    private void readReport(Path report, Map<String, String> options, String label, Map<String, Marker> map,
                            Map<String, String> fam, Set<String> excluded, java.sql.PreparedStatement insert) throws Exception {
        try (var reader = GwasE2gTsv.open(report)) {
            var schema = GenomeStudioInputs.header(reader, report);
            Map<String, Integer> header = schema.names();
            int sampleCol = GenomeStudioInputs.require(header, options.getOrDefault("sample-column", "Sample ID"));
            int snpCol = GenomeStudioInputs.require(header, "SNP Name");
            int a1 = GenomeStudioInputs.require(header, "Allele1 - " + label);
            int a2 = GenomeStudioInputs.require(header, "Allele2 - " + label);
            Integer chr = header.get("Chr");
            Integer pos = header.get("Position");
            if (map == null && (chr == null || pos == null)) {
                throw new IOException("Export Chr and Position or supply --map on the assay genome build");
            }
            try (var parser = schema.format().parse(reader)) {
                for (var record : parser) {
                    long dataRow = record.getRecordNumber();
                    String[] fields = record.values();
                    if (fields.length != header.size()) throw new IOException("Unexpected field count on data row " + dataRow);
                    String sample = GenomeStudioInputs.id(fields[sampleCol], "sample ID");
                    String snp = GenomeStudioInputs.id(fields[snpCol], "SNP name");
                    if (fam != null && !fam.containsKey(sample)) { outsideFamilyFile.add(sample); continue; }
                    if (excluded.contains(snp)) { excludedSeen.add(snp); continue; }
                    if (sample.equals("0")) throw new IOException("PLINK individual ID 0 is reserved");
                    var individual = samples.computeIfAbsent(sample, key -> new Person(samples.size(),
                            fam == null ? key + "\t" + key + "\t0\t0\t0\t-9" : fam.get(key)));
                    var locus = resolveMarker(snp, fields, chr, pos, map);
                    String alleles = genotype(fields[a1], fields[a2], sample, snp);
                    locus.addAlleles(fields[a1], fields[a2]);
                    insert.setInt(1, individual.index());
                    insert.setInt(2, locus.index);
                    insert.setString(3, alleles);
                    insert.addBatch();
                    if (++selected % 8192 == 0) insert.executeBatch();
                }
            }
        }
    }

    private Locus resolveMarker(String id, String[] row, Integer chr, Integer pos,
                                Map<String, Marker> map) throws IOException {
        Locus found = markers.get(id);
        if (found == null) {
            Marker marker;
            if (map == null) {
                marker = new Marker(GenomeStudioInputs.id(row[chr], "chromosome"), id, "0",
                        GenomeStudioInputs.position(row[pos], id));
            } else {
                marker = map.get(id);
                if (marker == null) throw new IOException("No MAP coordinates for " + id);
            }
            found = new Locus(markers.size(), marker);
            markers.put(id, found);
        }
        Marker marker = found.marker;
        if ((chr != null && !row[chr].equals(marker.chromosome()))
                || (pos != null && GenomeStudioInputs.position(row[pos], id) != marker.position())) {
            throw new IOException("Conflicting chromosome or position for " + id + ". Check the genome build");
        }
        return found;
    }

    private String genotype(String first, String second, String sample, String marker) throws IOException {
        if (first.equals("-") && second.equals("-")) {
            missing++;
            return "0 0";
        }
        if (allele(first) && allele(second)) return first + " " + second;
        throw new IOException("Unsupported or partial genotype for " + sample + " " + marker
                + ". Supply paired nucleotide or I/D columns with -/- for a no-call");
    }

    private static boolean allele(String value) {
        return value.length() == 1 && ALLELES.indexOf(value.charAt(0)) >= 0;
    }

    private void warnAboutMultiallelicSites(Path dir, List<String> warnings) throws IOException {
        var flagged = markers.values().stream().filter(m -> Integer.bitCount(m.alleleMask) > 2).iterator();
        if (!flagged.hasNext()) return;
        int count = 0;
        String first = null;
        try (var file = VariantScoreAnalysis.output(dir, "multiallelic-markers.tsv", "marker", "observed_alleles")) {
            while (flagged.hasNext()) {
                Locus locus = flagged.next();
                if (count++ == 0) first = locus.marker.id();
                file.printRecord(locus.marker.id(), locus.observedAlleles());
            }
        }
        warnings.add(count + " marker(s), including " + first + ", have more than two observed alleles. "
                + "The PED retains every call. PLINK 1 BED can represent only two alleles per marker. "
                + "Check strand and assay consistency for every ID in multiallelic-markers.tsv before BED import.");
    }

    private void writeProducts(Connection db, Path dir) throws Exception {
        try (var map = Files.newBufferedWriter(dir.resolve("genotypes.map"))) {
            for (var locus : markers.values()) {
                map.write(locus.marker.mapLine());
                map.newLine();
            }
        }
        try (var ped = Files.newBufferedWriter(dir.resolve("genotypes.ped"));
             var sorted = db.createStatement();
             var calls = sorted.executeQuery("SELECT sample, marker, alleles FROM calls ORDER BY sample, marker")) {
            for (var person : samples.values()) {
                ped.write(person.pedigree());
                for (int marker = 0; marker < markers.size(); marker++) {
                    if (!calls.next() || calls.getInt(1) != person.index() || calls.getInt(2) != marker) {
                        throw new IOException("Missing genotype while writing ordered PLINK sample");
                    }
                    ped.write('\t');
                    ped.write(calls.getString(3));
                }
                ped.newLine();
            }
        }
    }
}
