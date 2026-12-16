/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.*;
import java.nio.file.Files;
import java.util.zip.GZIPInputStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.*;

/** UK Biobank data-coding dictionary annotation used by PEACOK 1.0.7. */
final class PeacokCodes {
    private PeacokCodes() {}

    static final Set<String> OPTIONS = Set.of("input", "encoding", "out");
    static final String HELP = """
            peacok annotate-codes --input UKB_DATA_CODING.tsv[.gz] --out NEW
              Read coding and meaning, plus node_id and parent_id for hierarchical dictionaries.
              Write codes.tsv in input row order with all original fields. For trees add level,
              root_node_id and root. Input defaults to strict UTF-8; --encoding can select ISO-8859-1.
              Zero denotes the parent of a root; multiple roots are supported.
            """;

    private record Node(long id, long parent, String meaning, List<String> fields) {}
    private record Position(int level, long rootId, String rootMeaning) {}

    private static long id(CSVRecord row, String field) throws IOException {
        String text = row.get(field);
        try {
            long n = Long.parseLong(text.trim());
            if (n != 0 || field.equals("parent_id")) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Invalid " + field + " on dictionary row " + row.getRecordNumber() + ": " + text);
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        var input = PhmTables.input(options, "input");
        Charset charset = Charset.forName(options.getOrDefault("encoding", "UTF-8"));
        try (InputStream raw = Files.newInputStream(input.path());
             InputStream bytes = input.path().toString().endsWith(".gz") ? new GZIPInputStream(raw) : raw;
             var reader = new InputStreamReader(bytes, charset.newDecoder());
             var table = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
                     .setIgnoreSurroundingSpaces(false).get().parse(reader)) {
            List<String> header = new ArrayList<>(table.getHeaderNames());
            if (header.contains("") || new HashSet<>(header).size() != header.size()
                    || !header.containsAll(List.of("coding", "meaning"))) {
                throw new IOException("Supply a dictionary with unique column names including coding and meaning");
            }
            boolean tree = header.contains("parent_id");
            if (tree && !header.contains("node_id")) throw new IOException("Supply node_id for this tree");
            if (tree && !Collections.disjoint(header, List.of("level", "root_node_id", "root"))) {
                throw new IOException("The dictionary already contains tree annotations. Supply the original dictionary");
            }
            List<String> outputHeader = new ArrayList<>(header);
            if (tree) outputHeader.addAll(List.of("level", "root_node_id", "root"));
            var nodes = new LinkedHashMap<Long,Node>();
            var children = new HashMap<Long,List<Node>>();
            var pending = new ArrayDeque<Node>();
            long rows = 0;
            try (var writer = VariantScoreAnalysis.output(dir, "codes.tsv", outputHeader.toArray(String[]::new))) {
                for (CSVRecord row : table) {
                    if (!row.isConsistent()) throw new IOException("Wrong number of fields at row " + row.getRecordNumber());
                    rows++;
                    var fields = new ArrayList<>(row.toList());
                    if (!tree) {
                        writer.printRecord(fields.toArray());
                        continue;
                    }
                    long nodeId = id(row, "node_id");
                    long parent = id(row, "parent_id");
                    String meaning = row.get("meaning").replace(',', '|');
                    fields.set(header.indexOf("meaning"), meaning);
                    Node node = new Node(nodeId, parent, meaning, fields);
                    if (nodes.putIfAbsent(nodeId, node) != null) throw new IOException("Duplicate node_id " + nodeId);
                    if (parent == 0) pending.add(node);
                    else children.computeIfAbsent(parent, unused -> new ArrayList<>()).add(node);
                }
                if (rows == 0) throw new IOException("The data coding dictionary has no rows");
                if (tree) {
                    var positions = new HashMap<Long,Position>();
                    int roots = pending.size();
                    int maxLevel = 0;
                    while (!pending.isEmpty()) {
                        Node node = pending.removeFirst();
                        Position p = positions.get(node.parent());
                        Position value = p == null ? new Position(0, node.id(), node.meaning())
                                : new Position(p.level() + 1, p.rootId(), p.rootMeaning());
                        positions.put(node.id(), value);
                        maxLevel = Math.max(maxLevel, value.level());
                        pending.addAll(children.getOrDefault(node.id(), List.of()));
                    }
                    for (Node node : nodes.values()) {
                        Position value = positions.get(node.id());
                        if (value == null) {
                            throw new IOException("Unreachable node_id " + node.id() + " with parent " + node.parent()
                                    + ". Check the dictionary for missing parents or cycles");
                        }
                        var fields = new ArrayList<Object>(node.fields());
                        fields.add(value.level());
                        fields.add(value.rootId());
                        fields.add(value.rootMeaning());
                        writer.printRecord(fields.toArray());
                    }
                    manifest.put("roots", roots);
                    manifest.put("maximum_level", maxLevel);
                }
            }
            manifest.put("rows", rows);
            manifest.put("dictionary_structure", tree ? "tree" : "flat");
            manifest.put("input_sha256", input.sha256());
            manifest.put("encoding", charset.name());
            input.check();
        } catch (UncheckedIOException ex) {
            if (ex.getCause() instanceof CharacterCodingException) throw encodingError(charset, ex);
            throw ex.getCause();
        } catch (CharacterCodingException ex) {
            throw encodingError(charset, ex);
        }
    }
    private static IOException encodingError(Charset charset, Exception cause) {
        return new IOException("Dictionary contains invalid " + charset.name()
                + " text. Check the source encoding and supply --encoding with the verified character set", cause);
    }
}
