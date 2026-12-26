/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.*;

/** Input conventions of clusterProfiler 4.10.1 and P032's Statistical_analyses script 10. */
final class ClusterProfiler410Input {
    private ClusterProfiler410Input() {}

    record Gene(String id, double statistic) {}
    record Input(Map<String,List<Gene>> rankings, Map<String,List<String>> sets) {}

    private static final List<String> CONDITIONS = List.of("Resting", "Stimulated");
    private static final Pattern NUMBER = Pattern.compile(
            "[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final String HUMAN_HEADER = "gs_cat\tgs_subcat\tgs_name\tgene_symbol\tentrez_gene\tensembl_gene"
            + "\thuman_gene_symbol\thuman_entrez_gene\thuman_ensembl_gene\tgs_id\tgs_pmid\tgs_geoid"
            + "\tgs_exact_source\tgs_url\tgs_description";

    static Input prepare(Map<String,String> opts, Path dir, List<String> warnings) throws IOException {
        boolean study = opts.containsKey("p032");
        if (study == opts.containsKey("ranking"))
            throw new IOException("Supply exactly one of --ranking or --p032");
        Path file = input(opts, study ? "p032" : "ranking");
        Path memberships = input(opts, "memberships");
        var audit = new StringBuilder("dataset\trows_written\tdistinct_ids\trepeated_ids\tmissing_statistics\ttied_rows\n");
        try {
            var rankings = rankings(file, study, dir, warnings, audit);
            var sets = memberships(memberships, dir, warnings, audit);
            Files.writeString(dir.resolve("inputs.tsv"), audit, StandardOpenOption.CREATE_NEW);
            return new Input(Collections.unmodifiableMap(rankings), Collections.unmodifiableMap(sets));
        } catch (UncheckedIOException e) {
            throw e.getCause(); // Commons CSV iterator errors.
        }
    }

    private static Path input(Map<String,String> opts, String key) throws IOException {
        String value = opts.get(key);
        if (value == null || value.isBlank()) throw new IOException("Supply --" + key + " with an input file");
        return Path.of(value);
    }

    private static Map<String,List<Gene>> rankings(Path file, boolean study, Path dir,
                                                  List<String> warnings, StringBuilder audit) throws IOException {
        var lists = new LinkedHashMap<String,List<Gene>>();
        for (String label : study ? CONDITIONS : List.of("ranked")) lists.put(label, new ArrayList<>());
        var omitted = new HashMap<String,Integer>();
        try (var reader = reader(file); var rows = table(reader, study, false)) {
            var columns = rows.getHeaderNames();
            if (study) {
                if (!columns.containsAll(List.of("KO", "cell_type", "stimulation", "gene_name", "log2FoldChange")))
                    throw new IOException("--p032 requires KO, cell_type, stimulation, gene_name and log2FoldChange");
            } else if (!columns.equals(List.of("gene", "statistic"))) {
                throw new IOException("--ranking requires the TSV header gene followed by statistic");
            }
            for (CSVRecord row : rows) {
                width(row);
                String label = "ranked";
                if (study) {
                    if (!row.get("KO").equals("MED12") || !row.get("cell_type").equals("Teff")) continue;
                    label = row.get("stimulation");
                    if (!lists.containsKey(label)) continue;
                }
                String raw = row.get(study ? "log2FoldChange" : "statistic");
                if (study && (raw.isEmpty() || raw.equals("NA") || raw.equals("NaN"))) {
                    omitted.merge(label, 1, Integer::sum);
                    continue;
                }
                String gene = identifier(row.get(study ? "gene_name" : "gene"), true, row);
                if (!NUMBER.matcher(raw).matches())
                    throw invalid(row, "Expected a finite decimal ranking statistic");
                double statistic = Double.parseDouble(raw);
                if (!Double.isFinite(statistic)) throw invalid(row, "Nonfinite ranking statistic");
                List<Gene> list = lists.get(label);
                if (!study && !list.isEmpty() && statistic > list.get(list.size() - 1).statistic())
                    throw invalid(row, "--ranking must be sorted in descending order");
                list.add(new Gene(gene, statistic));
            }
        }
        for (var entry : lists.entrySet()) {
            String label = entry.getKey();
            List<Gene> genes = entry.getValue();
            if (genes.isEmpty()) throw new IOException("No usable ranking rows for " + label
                    + (study ? ". Supply unfiltered MED12 Teff results for both stimulation conditions" : ""));
            // List.sort is stable, including equal signed zeros under this comparator.
            if (study) genes.sort((a,b) -> a.statistic() == b.statistic() ? 0 : Double.compare(b.statistic(), a.statistic()));
            var ids = new HashSet<String>();
            int tied = 0;
            try (var out = Files.newBufferedWriter(dir.resolve(label + ".tsv"), StandardOpenOption.CREATE_NEW)) {
                out.write("gene\tstatistic\n");
                for (int i = 0; i < genes.size(); i++) {
                    Gene g = genes.get(i);
                    ids.add(g.id());
                    if ((i > 0 && g.statistic() == genes.get(i-1).statistic())
                            || (i+1 < genes.size() && g.statistic() == genes.get(i+1).statistic())) tied++;
                    out.write(g.id());
                    out.write('\t');
                    out.write(Double.toString(g.statistic()));
                    out.write('\n');
                }
            }
            int repeated = genes.size() - ids.size(), missing = omitted.getOrDefault(label, 0);
            if (missing > 0) warnings.add(label + " omitted " + missing + " missing log2FoldChange values per script 10.");
            if (repeated > 0) warnings.add(label + " retained " + repeated
                    + " duplicate ranked gene IDs. Check symbol mapping before interpreting enrichment or leading edges.");
            if (tied > 0) warnings.add(label + " retained " + tied
                    + " rows with tied statistics in input order. Review ties when comparing leading edges.");
            audit.append(label).append('\t').append(genes.size()).append('\t').append(ids.size()).append('\t')
                    .append(repeated).append('\t').append(missing).append('\t').append(tied).append('\n');
            entry.setValue(List.copyOf(genes));
        }
        return lists;
    }

    private static Map<String,List<String>> memberships(Path file, Path dir, List<String> warnings,
                                                        StringBuilder audit) throws IOException {
        var sets = new LinkedHashMap<String,List<String>>();
        var symbols = new HashMap<String,String>();
        long written = 0;
        try (var reader = reader(file)) {
            // Native msigdbr output uses escaped TSV. Quotes in unused descriptions are literal.
            reader.mark(HUMAN_HEADER.length() + 1);
            boolean escaped = true;
            for (int i = 0; i < HUMAN_HEADER.length(); i++) {
                if (reader.read() != HUMAN_HEADER.charAt(i)) { escaped = false; break; }
            }
            reader.reset();
            try (var rows = table(reader, false, escaped);
                 var out = Files.newBufferedWriter(dir.resolve("memberships.tsv"), StandardOpenOption.CREATE_NEW)) {
                var columns = rows.getHeaderNames();
                boolean plain = columns.containsAll(List.of("term", "gene"));
                boolean msig = columns.containsAll(List.of("gs_name", "gene_symbol"));
                if (plain == msig)
                    throw new IOException("--memberships requires one column pair, term/gene or gs_name/gene_symbol");
                int t = columns.indexOf(plain ? "term" : "gs_name");
                int g = columns.indexOf(plain ? "gene" : "gene_symbol");
                out.write("term\tgene\n");
                for (CSVRecord row : rows) {
                    width(row);
                    String term = identifier(row.get(t), false, row);
                    String gene = identifier(row.get(g), true, row);
                    if (escaped) {
                        term = unescape(term, row);
                        gene = unescape(gene, row);
                    }
                    out.write(term);
                    out.write('\t');
                    out.write(gene);
                    out.write('\n');
                    written++;
                    var members = sets.computeIfAbsent(term, k -> new ArrayList<>());
                    String id = symbols.computeIfAbsent(gene, k -> k);
                    if (members.isEmpty() || members.get(members.size() - 1) != id) members.add(id);
                }
            }
        }
        if (sets.isEmpty()) throw new IOException("Supply at least one term and gene in --memberships");
        // Deduplicate nonadjacent repeats one term at a time. Only symbol references, not
        // full CSV records or composite term/gene strings, are retained across all sets.
        long distinct = 0;
        for (var entry : sets.entrySet()) {
            var unique = new LinkedHashSet<>(entry.getValue());
            distinct += unique.size();
            entry.setValue(List.copyOf(unique));
        }
        if (distinct < written) warnings.add("Preserved " + (written - distinct)
                + " repeated term/gene pairs in memberships.tsv. The Java audit counts each pair once.");
        audit.append("memberships\t").append(written).append('\t').append(distinct).append('\t')
                .append(written - distinct).append("\tNA\tNA\n");
        return sets;
    }

    private static BufferedReader reader(Path file) throws IOException {
        var in = new BufferedInputStream(Files.newInputStream(file));
        try {
            in.mark(2);
            boolean gzip = in.read() == 0x1f && in.read() == 0x8b;
            in.reset();
            var reader = new BufferedReader(new InputStreamReader(gzip ? new GZIPInputStream(in) : in,
                    StandardCharsets.UTF_8.newDecoder()), 65536);
            reader.mark(1);
            if (reader.read() != '\ufeff') reader.reset();
            return reader;
        } catch (IOException e) {
            in.close();
            throw e;
        }
    }

    private static CSVParser table(Reader reader, boolean study, boolean escaped) throws IOException {
        var format = CSVFormat.DEFAULT.builder().setDelimiter(study ? ',' : '\t')
                .setHeader().setSkipHeaderRecord(true).setAllowMissingColumnNames(study)
                .setDuplicateHeaderMode(DuplicateHeaderMode.DISALLOW);
        if (escaped) format.setQuote(null);
        try {
            var rows = format.get().parse(reader);
            var names = rows.getHeaderNames();
            for (int i = 0; i < names.size(); i++) {
                String name = names.get(i);
                if (study && i == 0 && name.isEmpty()) continue; // CSV row numbers from R.
                if (name.isBlank() || !name.equals(name.strip()) || name.chars().anyMatch(Character::isISOControl))
                    throw new IOException("Invalid column name at position " + (i+1));
            }
            return rows;
        } catch (IllegalArgumentException e) {
            throw new IOException("Invalid or duplicate input header. " + e.getMessage(), e);
        }
    }

    private static void width(CSVRecord row) throws IOException {
        if (!row.isConsistent()) throw invalid(row, "Field count differs from header");
    }

    private static String identifier(String value, boolean gene, CSVRecord row) throws IOException {
        if (value.isBlank() || !value.equals(value.strip()) || value.equals("NA")
                || value.equals("NaN") || value.equals("\\N"))
            throw invalid(row, "Supply nonmissing " + (gene ? "gene" : "term") + " IDs without edge whitespace");
        for (int i = 0; i < value.length(); i++) {
            char ch = value.charAt(i);
            if (Character.isISOControl(ch)) throw invalid(row, "Control character in identifier");
            if (gene && ch == '/') throw invalid(row, "Slash in gene ID is ambiguous in core_enrichment");
        }
        return value;
    }

    private static String unescape(String value, CSVRecord row) throws IOException {
        if (value.indexOf('\\') < 0) return value;
        String decoded = value.replace("\\\\", "\\");
        if (!value.equals(decoded.replace("\\", "\\\\")))
            throw invalid(row, "Control or invalid escape in msigdbr identifier");
        return decoded;
    }

    private static IOException invalid(CSVRecord row, String message) {
        return new IOException(message + " at data row " + row.getRecordNumber());
    }
}
