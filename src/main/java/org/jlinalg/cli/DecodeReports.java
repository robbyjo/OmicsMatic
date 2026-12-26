/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Strict readers for already computed R047 report fields. All paths are manifest-relative. */
final class DecodeReports {
    static final String HEADER = "sample\tauto_wgs\tgenome_wgs\tstats\tselfsm\tnx\tread_haps"
            + "\tconcordance\ttruth_sample\tvariant_type";
    private static final String[] ROLES = HEADER.split("\t");
    private static final List<String> WGS = List.of("MEAN_COVERAGE", "PCT_EXC_DUPE",
            "PCT_EXC_OVERLAP", "PCT_EXC_ADAPTER", "PCT_EXC_TOTAL");

    private DecodeReports() {}

    static String value(Map<String,String> fields, String name) throws IOException {
        String text = fields.get(name);
        if (text == null || text.isBlank()) throw new IOException("Supply the missing " + name + " field");
        return text;
    }

    private static Map<String,String> stats(BufferedReader reader) throws IOException {
        var counts = new HashMap<String,String>();
        String text;
        while ((text = reader.readLine()) != null) {
            if (!text.startsWith("SN\t")) continue;
            var row = text.split("\t", -1);
            if (row[1].equals("reads mapped:") || row[1].equals("reads properly paired:")) {
                if (row.length < 3 || counts.put(row[1], row[2].strip()) != null)
                    throw new IOException("Supply one samtools stats report with unique SN counts");
            }
        }
        return counts;
    }

    static Map<String,String> table(BufferedReader reader, String role, String[] manifest) throws IOException {
        boolean multiple = role.equals("concordance");
        String[] header = null;
        Map<String,String> selected = null;
        var types = new HashSet<String>();
        String text;
        boolean histogram = false;
        while ((text = reader.readLine()) != null) {
            if (text.isBlank()) continue;
            if (text.startsWith("## METRICS CLASS") && header != null)
                throw new IOException("Supply one metrics table per file");
            if (text.startsWith("## HISTOGRAM")) histogram = true;
            if (histogram || text.startsWith("#") && !text.startsWith("#SEQ_ID\t")) continue;
            var fields = role.equals("read_haps") ? text.strip().split("\\s+") : text.split("\t", -1);
            if (header == null) {
                header = fields;
                var keys = new HashSet<>(Arrays.asList(fields));
                if (keys.size() != fields.length || keys.contains("")) throw new IOException("Require unique named columns");
                continue;
            }
            if (fields.length != header.length) throw new IOException("Check report width against the header");
            var row = new HashMap<String,String>();
            for (int i = 0; i < fields.length; i++) row.put(header[i], fields[i]);
            if (multiple) {
                String type = value(row, "VARIANT_TYPE");
                if (!manifest[0].equals(value(row, "CALL_SAMPLE")) || !manifest[8].equals(value(row, "TRUTH_SAMPLE")))
                    throw new IOException("Check CALL_SAMPLE and TRUTH_SAMPLE against the manifest");
                if (!Set.of("SNP", "INDEL").contains(type) || !types.add(type))
                    throw new IOException("Require one row per SNP or INDEL type");
                if (!type.equals(manifest[9])) continue;
            }
            if (selected != null) throw new IOException("Supply one matching report row");
            selected = row;
        }
        if (selected == null) throw new IOException("Missing requested report row");
        return selected;
    }

    private static Map<String,String> load(Path parent, int line, String[] row, int index,
                                          VariantScoreAnalysis.TableWriter sources) throws IOException {
        String role = ROLES[index];
        if (row[index].isBlank() || row[index].equals("-")) throw new IOException("Supply a path for " + role);
        Path p;
        try {
            p = parent.resolve(row[index]).normalize();
        } catch (InvalidPathException e) {
            throw new IOException("Invalid path for " + role);
        }
        Map<String,String> data;
        AnalysisFileSupport.Pin pin;
        try {
            pin = AnalysisFileSupport.Pin.read(p);
            try (var reader = Files.newBufferedReader(p)) {
                data = index == 3 ? stats(reader) : table(reader, role, row);
            }
            pin.check();
            if (!pin.sha256().equals(FollowupSupport.hash(p))) throw new IOException("Report changed during analysis");
        } catch (VariantScoreAnalysis.Unavailable | NoSuchFileException | AccessDeniedException e) {
            throw new VariantScoreAnalysis.Unavailable("Restore a readable " + role + " report");
        } catch (IOException e) {
            throw new IOException("Check " + role + ". " + (e instanceof FileSystemException || String.valueOf(e.getMessage()).contains(p.toString())
                    ? "Supply a stable nonempty file" : e.getMessage()));
        }
        sources.printRecord(line, role, pin.sha256());
        return data;
    }

    static String[] read(Path parent, int line, String[] row, VariantScoreAnalysis.TableWriter sources,
                         List<String> warnings) throws IOException {
        var auto = load(parent, line, row, 1, sources);
        var genome = load(parent, line, row, 2, sources);
        if (Files.isSameFile(parent.resolve(row[1]), parent.resolve(row[2])))
            throw new IOException("Supply separate autosomal and whole-genome metrics");
        var counts = load(parent, line, row, 3, sources);
        var mix = load(parent, line, row, 4, sources);
        if (!"ALL".equals(value(mix, "RG")) || !row[0].equals(value(mix, "#SEQ_ID")))
            throw new IOException("Require selfSM RG ALL and #SEQ_ID matching sample");
        if (row[0].equals("UNKNOWN_SM"))
            warnings.add("UNBOUND SAMPLE. VerifyBamID reports UNKNOWN_SM. Verify the mapping before using the result.");

        String haps = "-";
        if (!row[6].equals("-")) {
            var report = load(parent, line, row, 6, sources);
            String n = value(report, "SNP_PAIRS");
            if (!n.matches("[0-9]{1,128}")) throw new IOException("Check SNP_PAIRS in read_haps");
            String flag = value(report, "PASS_FAIL");
            if (!Set.of("PASS", "FAIL").contains(flag)) throw new IOException("Check PASS_FAIL in read_haps");
            if (!n.matches("0+")) {
                haps = value(report, "DOUBLE_ERROR_FRACTION");
                SevenBridgesQc.fraction(haps, "DOUBLE_ERROR_FRACTION");
            }
            if (flag.equals("FAIL") || haps.equals("-"))
                warnings.add("Line " + line + ". Check read_haps flags and pair counts. Figure S14 omits this gate.");
        }
        String concordance = "-";
        if (!row[7].equals("-")) {
            if (row[8].isBlank() || row[8].equals("-") || !Set.of("SNP", "INDEL").contains(row[9]))
                throw new IOException("Specify truth_sample and SNP or INDEL for concordance");
            concordance = value(load(parent, line, row, 7, sources), "NON_REF_GENOTYPE_CONCORDANCE");
            SevenBridgesQc.fraction(concordance, "NON_REF_GENOTYPE_CONCORDANCE");
        } else if (!row[8].equals("-") || !row[9].equals("-")) {
            throw new IOException("Use three dashes together when chip genotypes are absent");
        }
        var fields = new ArrayList<String>();
        fields.add(row[0]);
        for (String field : WGS) fields.add(value(auto, field));
        fields.add(value(auto, "PCT_15X"));
        for (String field : WGS) fields.add(value(genome, field));
        Collections.addAll(fields, value(genome, "GENOME_TERRITORY"), row[5], haps, value(mix, "FREEMIX"),
                value(counts, "reads properly paired:"), value(counts, "reads mapped:"), concordance);
        return fields.toArray(String[]::new);
    }
}
