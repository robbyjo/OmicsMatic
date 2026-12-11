/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Reads explicitly declared OBO class identifiers, aliases, names and definitions. */
final class MendelVarOntology {
    record Term(String id, String name, String definition, boolean obsolete) {}
    private final String prefix;
    private final Map<String,Term> primary = new HashMap<>();
    private final Map<String,Term> alternate = new HashMap<>();
    private final Set<String> ambiguousAliases = new java.util.HashSet<>();
    private String release;

    private MendelVarOntology(String prefix) { this.prefix = prefix; }
    String release() { return release; }

    static MendelVarOntology read(Path file, String prefix) throws IOException {
        MendelVarOntology ontology = new MendelVarOntology(prefix);
        boolean header = true;
        Entry entry = null;
        try (var reader = FollowupSupport.textReader(file)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.startsWith("[")) {
                    ontology.add(entry);
                    header = false;
                    entry = line.strip().equals("[Term]") ? new Entry() : null;
                    continue;
                }
                int separator = line.indexOf(':');
                if (separator < 1 || line.startsWith("!")) continue;
                String tag = line.substring(0, separator);
                String value = line.substring(separator + 1).strip();
                if (header && tag.equals("data-version")) {
                    if (value.isBlank() || ontology.release != null)
                        throw new IOException("Missing or duplicate OBO data-version in " + file);
                    ontology.release = value;
                }
                if (entry != null) entry.read(tag, value);
            }
        }
        ontology.add(entry);
        if (ontology.release == null) throw new IOException("Use a versioned OBO with an explicit data-version header: " + file);
        if (ontology.primary.isEmpty()) throw new IOException("No " + prefix + " classes found in " + file);
        return ontology;
    }

    private static final class Entry {
        String id;
        String name = "";
        String definition = "";
        boolean obsolete;
        final List<String> alt = new ArrayList<>();

        void read(String tag, String text) throws IOException {
            switch (tag) {
                case "id" -> id = identifier(text);
                case "alt_id" -> alt.add(identifier(text));
                case "name" -> name = unescapeName(text);
                case "def" -> definition = definitionText(text);
                case "is_obsolete" -> obsolete = identifier(text).equals("true");
                default -> { }
            }
        }

        private static String identifier(String text) {
            int end = 0;
            while (end < text.length() && !Character.isWhitespace(text.charAt(end))) end++;
            return text.substring(0, end);
        }
    }

    private static char unescape(char c) {
        return switch (c) { case 'n' -> '\n'; case 't' -> '\t'; case 'W' -> ' '; default -> c; };
    }

    private static String definitionText(String text) throws IOException {
        if (!text.startsWith("\"")) throw new IOException("Expected a quoted OBO definition");
        StringBuilder result = new StringBuilder();
        for (int i = 1; i < text.length(); i++) {
            char c = text.charAt(i);
            if (c == '"') return result.toString();
            if (c == '\\' && i + 1 < text.length()) c = unescape(text.charAt(++i));
            result.append(c);
        }
        throw new IOException("Unterminated OBO definition");
    }

    private static String unescapeName(String text) {
        StringBuilder result = new StringBuilder();
        for (int i = 0; i < text.length(); i++) {
            char c = text.charAt(i);
            if (c == '!') break;
            if (c == '\\' && i + 1 < text.length()) c = unescape(text.charAt(++i));
            result.append(c);
        }
        return result.toString().stripTrailing();
    }

    private void add(Entry entry) throws IOException {
        if (entry == null || entry.id == null || !entry.id.startsWith(prefix + ":")) return;
        if (entry.name.isEmpty()) throw new IOException("Missing OBO name for " + entry.id);
        Term term = new Term(entry.id, entry.name, entry.definition, entry.obsolete);
        Term existing = primary.putIfAbsent(entry.id, term);
        if (existing != null && !existing.equals(term)) throw new IOException("Conflicting primary OBO identifier " + entry.id);
        for (String id : entry.alt) if (id.startsWith(prefix + ":")) {
            Term prior = alternate.putIfAbsent(id, term);
            if (prior != null && !prior.id().equals(term.id())) ambiguousAliases.add(id);
        }
    }

    String qualified(String token) { return token.indexOf(':') >= 0 ? token : prefix + ":" + token; }
    Term lookup(String token) {
        String key = qualified(token);
        Term exact = primary.get(key);
        if (exact != null) return exact;
        return ambiguousAliases.contains(key) ? null : alternate.get(key);
    }

    String unresolvedReason(String token) {
        String key = qualified(token);
        if (!key.startsWith(prefix + ":")) return "wrong_namespace";
        return ambiguousAliases.contains(key) ? "ambiguous_alternate" : "absent_from_release";
    }

    static Set<String> tokens(String value) {
        var ids = new LinkedHashSet<String>();
        for (String raw : value.split("[;,|]", -1)) {
            String token = raw.strip();
            if (!token.isEmpty() && !token.equals("NA") && !token.equals(".")) ids.add(token);
        }
        return ids;
    }
}
