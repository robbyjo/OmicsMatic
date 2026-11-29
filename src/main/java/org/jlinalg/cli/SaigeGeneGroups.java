/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/**
 * Complete original group-file grammar; no identifier, annotation or weight repair.
 * Source: SAIGE 1.5.2, commit 365deeff9149fc2b5a66da8fa3799637bcb30af3,
 * R/SAIGE_SPATest_Region_Func.R, checkGroupFile. Numeric weight validity and
 * statistical eligibility are separate from this original format inspection.
 */
final class SaigeGeneGroups {
    private SaigeGeneGroups() { }

    record Limits(long fileBytes, long decodedBytes, int lineBytes, int groups,
                  long variantOccurrences) {
        Limits {
            if (fileBytes < 1 || decodedBytes < 1 || lineBytes < 1
                    || groups < 1 || variantOccurrences < 1)
                throw new IllegalArgumentException("Positive whole group-file capacities required");
        }
    }

    record Group(int ordinal, String name, List<String> variants,
                 List<String> annotations, List<String> weightTokens) {
        Group {
            variants = List.copyOf(variants);
            annotations = List.copyOf(annotations);
            weightTokens = weightTokens == null ? null : List.copyOf(weightTokens);
        }
    }

    record Parsed(boolean weighted, List<Group> groups, long variantOccurrences) {
        Parsed { groups = List.copyOf(groups); }

        Map<String,Object> report() {
            var rows = new ArrayList<Map<String,Object>>();
            for (Group group : groups) {
                var row = new LinkedHashMap<String,Object>();
                row.put("ordinal", group.ordinal());
                row.put("name", group.name());
                row.put("variants", group.variants());
                row.put("annotations", group.annotations());
                row.put("original_weight_tokens", group.weightTokens());
                rows.add(row);
            }
            var result = new LinkedHashMap<String,Object>();
            result.put("source_format_regions", groups.size());
            result.put("source_format_weights_included", weighted);
            result.put("original_variant_occurrences", variantOccurrences);
            result.put("groups", rows);
            result.put("duplicate_names_or_variants_deduplicated", false);
            result.put("numeric_weight_validity_or_statistical_eligibility_proved", false);
            return Collections.unmodifiableMap(result);
        }
    }

    static Parsed read(Path file, Limits limits, Runnable cancellation) throws IOException {
        var result = new ArrayList<Group>();
        long occurrences = 0;
        try (var lines = new BwaMem2Io.Lines(file, limits.fileBytes(), limits.decodedBytes(),
                limits.lineBytes(), true, cancellation)) {
            var pending = new ArrayDeque<byte[]>();
            for (int i = 0; i < 3; i++) {
                byte[] line = lines.next();
                if (line == null) break;
                pending.addLast(line);
            }
            // The original reader selects two/three lines for the ENTIRE file
            // from the second token of the third physical line.
            boolean weighted = pending.size() == 3 && tokens(pending.peekLast())[1].equals("weight");
            for (;;) {
                cancellation.run();
                byte[] raw = next(pending, lines);
                if (raw == null) break;
                if (result.size() >= limits.groups())
                    throw new IOException("Entire original gene-set population exceeds capacity; no prefix admitted");
                String[] variants = tokens(raw);
                if (!variants[1].equals("var"))
                    throw new IOException("Original gene-set block must start with literal var");
                String name = variants[0];
                String[] annotations = required(next(pending, lines), name, "anno", variants.length);
                String[] weights = weighted
                        ? required(next(pending, lines), name, "weight", variants.length) : null;
                long count = variants.length - 2L;
                if (count > limits.variantOccurrences() - occurrences)
                    throw new IOException("All original gene/variant occurrences exceed capacity; no occurrence discarded");
                occurrences += count;
                result.add(new Group(result.size() + 1, name, tail(variants), tail(annotations),
                        weights == null ? null : tail(weights)));
            }
            return new Parsed(weighted, result, occurrences);
        }
    }

    private static byte[] next(ArrayDeque<byte[]> pending, BwaMem2Io.Lines lines) throws IOException {
        return pending.isEmpty() ? lines.next() : pending.removeFirst();
    }

    private static List<String> tail(String[] tokens) {
        return Arrays.asList(Arrays.copyOfRange(tokens, 2, tokens.length));
    }

    private static String[] required(byte[] raw, String name, String kind, int count) throws IOException {
        if (raw == null) throw new IOException("Original gene-set block is incomplete for " + name);
        String[] fields = tokens(raw);
        if (!fields[0].equals(name) || !fields[1].equals(kind) || fields.length != count)
            throw new IOException("Original " + kind + " name/type/member count differs for " + name
                    + "; no identifiers, annotations or weights repaired");
        return fields;
    }

    private static String[] tokens(byte[] raw) throws IOException {
        String text = NextflowFiles.utf8(raw);
        for (int i = 0; i < text.length(); i++) {
            char c = text.charAt(i);
            if (Character.isISOControl(c) && c != '\t')
                throw new IOException("Original gene-set field contains an unsupported control character; no literal value repaired");
        }
        // R strsplit('[ \\t]+') retains a leading empty field and removes
        // trailing empty fields. In particular, do not trim leading whitespace.
        String[] fields = text.split("[ \\t]+");
        if (fields.length < 3 || fields[0].isEmpty())
            throw new IOException("Original gene-set line requires an unmodified name, type and members");
        return fields;
    }
}
