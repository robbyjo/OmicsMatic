/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.SortingCollection;
import java.io.*;
import java.math.BigInteger;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.*;

final class UkbnmrExtract {
    private UkbnmrExtract() {}
    static final Set<String> OPTIONS = Set.of("input", "out");
    static final String HELP = """
            ukbnmr prepare-rap --input TABLE.tsv[.gz] --out NEW
              Apply the R010 Table Exporter header rewrite before original correction.
            ukbnmr extract-biomarkers --input TABLE.tsv[.gz] --out NEW
              Extract sample/visit concentrations from raw, ukbtools or ukbconv R fields.
              Processed biomarker tables pass through. Outputs biomarkers.tsv.
            """;
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();
    private static final Pattern RAP = Pattern.compile("p([0-9]+)_i([0-9]+)");
    private static final Pattern FIELD = Pattern.compile("([0-9]+)_([0-9]+)_([0-9]+)");
    private static final Map<String,String> FIELDS;
    private static final Set<String> NAMES;
    static {
        Map<String,String> fields = new HashMap<>();
        Set<String> names = new HashSet<>();
        try (var stream = UkbnmrExtract.class.getResourceAsStream("ukbnmr-2.2-fields.tsv")) {
            if (stream == null) throw new IOException("Missing ukbnmr 2.2 field dictionary");
            var reader = new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8));
            if (!"Biomarker\tUKB.Field.ID".equals(reader.readLine())) throw new IOException("Invalid ukbnmr dictionary header");
            for (String line; (line = reader.readLine()) != null;) {
                String[] pair = line.split("\t", -1);
                if (pair.length != 2 || pair[0].isEmpty() || !names.add(pair[0])) throw new IOException("Invalid or duplicate biomarker");
                if (!pair[1].isEmpty() && fields.put(pair[1], pair[0]) != null) throw new IOException("Duplicate field ID");
            }
            if (fields.size() != 251 || names.size() != 327) throw new IOException("Incomplete ukbnmr 2.2 dictionary");
        } catch (IOException e) { throw new ExceptionInInitializerError(e); }
        FIELDS = Map.copyOf(fields);
        NAMES = Set.copyOf(names);
    }
    static Set<String> names() { return NAMES; }
    private static List<String> header(Iterator<CSVRecord> rows) throws IOException {
        if (!rows.hasNext()) throw new IOException("Empty input");
        var h = rows.next().toList();
        if (h.contains("") || new HashSet<>(h).size() != h.size()) throw new IOException("Expected unique nonempty TSV headers");
        return h;
    }
    private static void width(CSVRecord row, int required) throws IOException {
        if (row.size() != required) throw new IOException("Wrong field count at record " + row.getRecordNumber());
    }
    private static boolean missing(String value) {
        return value.isEmpty() || value.equals("NA") || value.equals("NaN");
    }
    private static void copy(Iterator<CSVRecord> rows, List<String> header, Path dest, Map<String,Object> manifest) throws IOException {
        long count = 0;
        try (var writer = Files.newBufferedWriter(dest); var printer = new CSVPrinter(writer, TSV)) {
            printer.printRecord(header);
            while (rows.hasNext()) {
                var row = rows.next();
                width(row, header.size());
                printer.printRecord(row);
                count++;
            }
        }
        manifest.put("output_rows", count);
    }
    static void run(String operation, Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path input = Path.of(FollowupSupport.required(opts, "input"));
        String before = FollowupSupport.hash(input);
        try (var reader = FollowupSupport.textReader(input); var parser = TSV.parse(reader)) {
            var rows = parser.iterator();
            List<String> h = header(rows);
            if (operation.equals("prepare-rap")) {
                if (!h.contains("eid")) throw new IOException("Expected the RAP eid column");
                var replaced = h.stream().map(s -> RAP.matcher(s).replaceAll("f.$1.$2.0")).toList();
                if (new HashSet<>(replaced).size() != h.size()) throw new IOException("R010 rewrite produces duplicate column names");
                int changed = 0, suffixes = 0;
                for (int i = 0; i < h.size(); i++) if (!h.get(i).equals(replaced.get(i))) {
                    changed++;
                    if (!replaced.get(i).matches("f\\.[0-9]+\\.[0-9]+\\.0")) suffixes++;
                }
                if (changed == 0) throw new IOException("No p<field>_i<visit> names to convert. Supply a RAP export");
                if (suffixes > 0) warnings.add("The published R010 substitution leaves additional text on " + suffixes + " header(s). Inspect raw.tsv against the field schema before original correction.");
                copy(rows, replaced, out.resolve("raw.tsv"), manifest);
                manifest.put("renamed_fields", changed);
                manifest.put("author_code_commit", "9f1f1fb7c73433dfce264715d7bd7ff1657ddea6");
            } else if (h.stream().anyMatch(NAMES::contains)) {
                copy(rows, h, out.resolve("biomarkers.tsv"), manifest);
                manifest.put("format", "processed");
            } else {
                extract(input, rows, h, out, manifest, warnings);
            }
        }
        if (!before.equals(FollowupSupport.hash(input))) throw new IOException("Input changed while processing");
        manifest.put("input_sha256", before);
    }

    private enum Layout {
        RAW, UKBTOOLS, UKBCONV_R;
        String normalize(String s) {
            return switch (this) {
                case RAW -> s.replace('-', '_').replace('.', '_');
                case UKBTOOLS -> s.substring(s.lastIndexOf("_f") < 0 ? 0 : s.lastIndexOf("_f") + 2);
                case UKBCONV_R -> s.replace("f.", "").replace('.', '_');
            };
        }
        static Layout detect(List<String> headers) throws IOException {
            for (var mode : values()) for (String s : headers) {
                if (mode == RAW && !s.matches("[0-9]+-[01]\\.0")) continue;
                if (mode == UKBCONV_R && !s.matches("f\\.[0-9]+\\.[01]\\.0")) continue;
                var m = FIELD.matcher(mode.normalize(s));
                if (m.matches() && m.group(2).matches("[01]") && m.group(3).equals("0") && FIELDS.containsKey(m.group(1))) return mode;
            }
            throw new IOException("No ukbnmr 2.2 biomarker fields found. For RAP headers use prepare-rap first");
        }
    }

    private record Visit(int visit, int repeat) {}
    private record Group(int visit, int encounter, int[] indexes) {}
    private record Projection(List<String> columns, List<Group> groups, int id) {}
    private static Projection projection(Layout mode, List<String> header) throws IOException {
        List<String> normalized = header.stream().map(mode::normalize).toList();
        int id = normalized.indexOf("eid");
        if (id < 0 || id != normalized.lastIndexOf("eid")) throw new IOException("Expected one eid column");
        var fieldOrder = new LinkedHashSet<String>();
        var visits = new LinkedHashMap<Visit,Map<String,Integer>>();
        for (int i=0; i<normalized.size(); i++) {
            var m = FIELD.matcher(normalized.get(i));
            if (!m.matches()) continue;
            var key = new Visit(Integer.parseInt(m.group(2)), Integer.parseInt(m.group(3)));
            var columns = visits.computeIfAbsent(key, k -> new LinkedHashMap<>());
            String name = FIELDS.get(m.group(1));
            if (name != null) {
                fieldOrder.add(name);
                if (columns.put(name, i) != null) throw new IOException("Overlapping columns for " + name + " " + key);
            }
        }
        var first = visits.values().stream().filter(v -> !v.isEmpty()).findFirst().orElseThrow(() -> new IOException("No mapped fields"));
        var ordered = new LinkedHashSet<>(first.keySet());
        ordered.addAll(fieldOrder);
        var groups = new ArrayList<Group>();
        for (var item : visits.entrySet()) if (!item.getValue().isEmpty()) {
            int[] indexes = ordered.stream().mapToInt(k -> item.getValue().getOrDefault(k,-1)).toArray();
            groups.add(new Group(item.getKey().visit, groups.size(), indexes));
        }
        return new Projection(List.copyOf(ordered), groups, id);
    }
    private static final Pattern INTEGER = Pattern.compile("[+-]?[0-9]+");
    private record OutputRow(String id, int visit, int group, long sourceOrder, String line) {}
    private static final class RowCodec implements SortingCollection.Codec<OutputRow> {
        DataInputStream in;
        DataOutputStream out;
        public void setInputStream(InputStream stream) { in = new DataInputStream(stream); }
        public void setOutputStream(OutputStream stream) { out = new DataOutputStream(stream); }
        public RowCodec clone() { return new RowCodec(); }
        private void writeText(String value) throws IOException {
            byte[] bytes = value.getBytes(StandardCharsets.UTF_8);
            out.writeInt(bytes.length); out.write(bytes);
        }
        private String readText() throws IOException {
            byte[] bytes = new byte[in.readInt()];
            in.readFully(bytes);
            return new String(bytes, StandardCharsets.UTF_8);
        }
        public void encode(OutputRow r) {
            try {
                out.writeByte(1); writeText(r.id); out.writeInt(r.visit); out.writeInt(r.group);
                out.writeLong(r.sourceOrder); writeText(r.line);
            } catch (IOException e) { throw new UncheckedIOException(e); }
        }
        public OutputRow decode() {
            try {
                if (in.read() < 0) return null;
                return new OutputRow(readText(), in.readInt(), in.readInt(), in.readLong(), readText());
            } catch (IOException e) { throw new UncheckedIOException(e); }
        }
    }
    private static void extract(Path input, Iterator<CSVRecord> firstPass, List<String> h, Path out,
                                Map<String,Object> manifest, List<String> warnings) throws IOException {
        Layout mode = Layout.detect(h);
        Projection map = projection(mode, h);
        boolean numeric = true, secondNumeric = true, firstMissing = true;
        while (firstPass.hasNext()) {
            var r = firstPass.next();
            width(r,h.size());
            firstMissing &= missing(r.get(0));
            String id = r.get(map.id);
            if (!missing(id) && !INTEGER.matcher(id).matches()) numeric = false;
            if (h.size() > 1 && !missing(r.get(1)) && !INTEGER.matcher(r.get(1)).matches()) secondNumeric = false;
        }
        if (firstMissing && h.get(0).equals("eid")) {
            var shifted = new ArrayList<String>();
            shifted.add("V1");
            shifted.addAll(h.subList(0,h.size()-1));
            map = projection(mode, shifted);
            numeric = secondNumeric;
            warnings.add("Applied ukbnmr's header shift for a ukbconv export whose first eid column is entirely missing.");
        }
        Comparator<String> keys = numeric ? Comparator.comparing(BigInteger::new) : Comparator.naturalOrder();
        Comparator<String> ids = (a,b) -> {
            if (a.isEmpty() || b.isEmpty()) return Boolean.compare(!a.isEmpty(),!b.isEmpty());
            return keys.compare(a,b);
        };
        var order = Comparator.comparing(OutputRow::id,ids).thenComparingInt(OutputRow::visit)
                .thenComparingInt(OutputRow::group).thenComparingLong(OutputRow::sourceOrder);
        var sorted = SortingCollection.newInstance(OutputRow.class, new RowCodec(), order, 4096, out);
        var names = new ArrayList<>(List.of("eid","visit_index"));
        names.addAll(map.columns);
        long count=0, excluded=0;
        try (var reader = FollowupSupport.textReader(input); var parser = TSV.parse(reader);
             var writer = Files.newBufferedWriter(out.resolve("biomarkers.tsv"))) {
            var rows = parser.iterator();
            if (!h.equals(header(rows))) throw new IOException("Input header changed between reads");
            writer.write(TSV.format(names.toArray())); writer.newLine();
            while (rows.hasNext()) {
                var r = rows.next();
                width(r,h.size());
                String id = r.get(map.id);
                for (Group group : map.groups) {
                    var values = new String[names.size()];
                    values[0] = missing(id) ? "NA" : id;
                    values[1] = Integer.toString(group.visit);
                    int present = missing(id) ? 0 : 1;
                    for (int j=0; j<group.indexes.length; j++) {
                        int col = group.indexes[j];
                        String value = col < 0 ? "" : r.get(col);
                        values[j+2] = value.isEmpty() ? "NA" : value;
                        if (!missing(value)) present++;
                    }
                    // process_data retains rows with more than three nonmissing entries
                    // counting eid, visit_index and repeat_index.
                    if (present <= 1) { excluded++; continue; }
                    sorted.add(new OutputRow(missing(id) ? "" : id,group.visit,group.encounter,
                            r.getRecordNumber(),TSV.format((Object[])values)));
                    count++;
                }
            }
            sorted.doneAdding();
            try (var it=sorted.iterator()) {
                while (it.hasNext()) { writer.write(it.next().line); writer.newLine(); }
            }
        } finally { sorted.cleanup(); }
        manifest.put("format", mode.name().toLowerCase(Locale.ROOT));
        manifest.put("output_rows", count);
        manifest.put("excluded_empty_rows", excluded);
        manifest.put("biomarkers", map.columns.size());
        if (count == 0) warnings.add("No visit rows met the upstream nonmissing-data rule.");
    }
}
