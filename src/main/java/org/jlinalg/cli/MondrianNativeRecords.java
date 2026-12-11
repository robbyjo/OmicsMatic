/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;

/** Record fields emitted by Mondrian's DestructCsvToVcf WDL task before its sort and compression. */
final class MondrianNativeRecords {
    private MondrianNativeRecords() {}
    private record End(String chromosome, long position, String strand) {}
    private record Call(String id, String type, String rearrangement, String support) {}

    static void write(Path path, Map<String,String> options, Path work, Map<String,Object> manifest,
                      List<String> warnings) throws IOException {
        String delimiter = options.getOrDefault("delimiter", "tsv");
        if (!Set.of("tsv", "csv").contains(delimiter)) throw new IOException("Use tsv or csv for --delimiter");
        String sample = options.getOrDefault("sample-id", "SAMPLE");
        if (sample.isBlank() || sample.chars().anyMatch(Character::isWhitespace)) throw new IOException("Use a single VCF sample label");
        boolean allowAbsent = FollowupSupport.bool(options, "missing-rearrangement", false);
        var format = CSVFormat.DEFAULT.builder().setDelimiter(delimiter.equals("tsv") ? '\t' : ',')
                .setHeader().setSkipHeaderRecord(true).setIgnoreEmptyLines(true).get();
        var types = new TreeMap<String,Long>();
        long calls = 0, records = 0, absentValues = 0, bnds = 0;
        try (var reader = FollowupSupport.textReader(path); var parser = format.parse(reader);
             var writer = VariantScoreAnalysis.output(work, "records.tsv", "#CHROM", "POS", "ID", "REF", "ALT",
                     "QUAL", "FILTER", "INFO", "FORMAT", sample)) {
            for (var key : List.of("prediction_id","type","num_reads","chromosome_1","position_1","strand_1",
                    "chromosome_2","position_2","strand_2")) {
                if (!parser.getHeaderMap().containsKey(key)) throw new IOException("Missing required breakpoint column " + key);
            }
            boolean hasType = parser.getHeaderMap().containsKey("rearrangement_type");
            if (!hasType && !allowAbsent) throw new IOException("Missing rearrangement_type. Supply the original table "
                    + "or explicitly select --missing-rearrangement true to record this unavailable annotation as a dot");
            for (CSVRecord row : parser) {
                String rearrangement = hasType ? row.get("rearrangement_type") : ".";
                if (!hasType) absentValues++;
                var call = new Call(row.get("prediction_id"), row.get("type"), rearrangement, row.get("num_reads"));
                var a = end(row, "1");
                var b = end(row, "2");
                calls++;
                types.merge(call.type, 1L, Long::sum);
                switch (call.type) {
                    case "deletion", "duplication" -> {
                        if (!a.chromosome.equals(b.chromosome)) throw new IOException("Prediction " + call.id + " has "
                                + call.type + " on different chromosomes. Check the original breakpoint classification");
                        boolean deletion = call.type.equals("deletion");
                        String svtype = deletion ? "DEL" : "DUP";
                        End first = a.position <= b.position ? a : b;
                        End second = a.position <= b.position ? b : a;
                        long len = Math.subtractExact(second.position, first.position);
                        writer.printRecord(first.chromosome, first.position, call.id, "N", "<" + svtype + ">",
                                "60", "PASS", info(call, first, second, svtype) + ";SVLEN=" + (deletion ? -len : len),
                                "GT:DV", "./.:2");
                        records++;
                    }
                    case "translocation", "foldback", "inversion" -> {
                        String left = call.id + "_A", right = call.id + "_B";
                        writer.printRecord(a.chromosome, a.position, left, "N", alt(a,b), "60", "PASS",
                                info(call, a, b, "BND") + ";CHR2=" + b.chromosome + ";MATEID=" + left, "GT:DV", "./.:2");
                        writer.printRecord(b.chromosome, b.position, right, "N", alt(b,a), "60", "PASS",
                                info(call, b, a, "BND") + ";CHR2=" + a.chromosome + ";MATEID=" + right, "GT:DV", "./.:2");
                        records += 2;
                        bnds += 2;
                    }
                    default -> throw new IOException("Unexpected breakpoint type " + call.type + " in prediction " + call.id
                            + ". Supply the supported original calls");
                }
            }
        }
        manifest.put("prediction_rows", calls);
        manifest.put("record_rows", records);
        manifest.put("breakend_records", bnds);
        manifest.put("original_prediction_types", types);
        manifest.put("missing_rearrangement_column_rows", absentValues);
        manifest.put("reference", "mondrianutils 0.1.6 destruct_csv_to_vcf record body before bcftools");
        if (absentValues > 0) warnings.add("The source table omits rearrangement_type for " + absentValues
                + " predictions. A dot marks the unavailable annotation in each emitted record.");
        if (bnds > 0) warnings.add("The original converter uses the current record's own ID for MATEID in " + bnds
                + " breakend records. For paired breakends, use the shared DESTRUCT_ID and the _A/_B record labels.");
        if (records > 0) warnings.add("The source assigns ./.:2 to GT:DV for every record. Use INFO/SUPPORT for "
                + "the input read count. The record table precedes reference headers, sorting, compression and indexing.");
    }

    private static End end(CSVRecord row, String side) throws IOException {
        String strand = row.get("strand_" + side);
        if (!strand.equals("+") && !strand.equals("-")) throw new IOException("Invalid breakend strand in record " + row.getRecordNumber());
        try { return new End(row.get("chromosome_" + side), Long.parseLong(row.get("position_" + side)), strand); }
        catch (NumberFormatException e) { throw new IOException("Invalid breakend position in record " + row.getRecordNumber(), e); }
    }

    private static String info(Call call, End first, End second, String sv) {
        return "IMPRECISE;SVTYPE=" + sv + ";CIPOS=-100,100;CIEND=-100,100;END=" + second.position
                + ";SUPPORT=" + call.support + ";BREAKPOINT_TYPE=" + call.type + ";rearrangement_TYPE=" + call.rearrangement
                + ";DESTRUCT_ID=" + call.id + ";STRAND=" + first.strand + second.strand;
    }

    private static String alt(End a, End b) {
        String mate = b.chromosome + ":" + b.position;
        return switch (a.strand + b.strand) {
            case "+-" -> "N[" + mate + "[";
            case "-+" -> "]" + mate + "]N";
            case "++" -> "N]" + mate + "]";
            default -> "[" + mate + "[N";
        };
    }
}
