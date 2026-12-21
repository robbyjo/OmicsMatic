/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

/** HGNChelper 0.8.9 checkGeneSymbols with the human defaults and no chromosome. */
final class BurdenSymbols {
    record Result(boolean approved, String suggested) {}

    private static final Pattern ORF = Pattern.compile("^(.*C[0-9XY]+)ORF(.+)");
    private final Set<String> approved = new HashSet<>();
    private final Map<String, List<String>> aliases = new HashMap<>();

    private BurdenSymbols() {}

    static BurdenSymbols read(Path map) throws IOException {
        var symbols = new BurdenSymbols();
        try (var reader = Files.newBufferedReader(map)) {
            if (!"Symbol\tApproved.Symbol".equals(reader.readLine())) {
                throw new IOException("Expected exactly Symbol and Approved.Symbol as tab-separated headers in " + map);
            }
            int row = 1;
            for (String line; (line = reader.readLine()) != null; ) {
                row++;
                String[] fields = line.split("\t", -1);
                if (fields.length != 2 || invalid(fields[0]) || invalid(fields[1])) {
                    throw new IOException("Expected two nonblank, unquoted symbols in " + map + " at line " + row);
                }
                symbols.approved.add(fields[1]);
                symbols.aliases.computeIfAbsent(fields[0], key -> new ArrayList<>()).add(fields[1]);
            }
            if (symbols.approved.isEmpty()) throw new IOException("No symbol mappings in " + map);
        }
        return symbols;
    }

    private static boolean invalid(String field) {
        return field.isBlank() || !field.equals(field.strip()) || field.indexOf('"') >= 0
                || field.codePoints().anyMatch(Character::isISOControl);
    }

    Result check(String gene) {
        if (gene == null) return new Result(false, null);
        if (approved.contains(gene)) return new Result(true, gene);

        String corrected = ORF.matcher(gene.toUpperCase(Locale.ROOT)).replaceFirst("$1orf$2");
        // An alias takes precedence over case-only approval. Keep every matching row in order.
        List<String> targets = aliases.get(corrected);
        if (targets != null) return new Result(false, String.join(" /// ", targets));
        return new Result(false, approved.contains(corrected) ? corrected : null);
    }
}
