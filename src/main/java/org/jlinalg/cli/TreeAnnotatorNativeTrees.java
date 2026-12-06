/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** Streams semicolon-terminated Newick or NEXUS records, without splitting quoted labels or metadata. */
final class TreeAnnotatorNativeTrees {
    private TreeAnnotatorNativeTrees() { }

    interface Visitor {
        void accept(int ordinal, String name, String newick, Map<String,String> translation) throws IOException;
    }

    private static final String TOKEN = "(?:'(?:[^']|'')*'|\"(?:[^\"]|\"\")*\"|[^\\s,=]+)";
    private static final Pattern TREE = Pattern.compile("(?is)^tree\\s+(?:\\*\\s*)?(" + TOKEN + ")\\s*=\\s*(.+)$");
    private static final Pattern PAIR = Pattern.compile("(?is)\\s*(" + TOKEN + ")\\s+(" + TOKEN + ")\\s*(,|$)");

    static int visit(Path path, Visitor visitor) throws IOException {
        try (BufferedInputStream raw = new BufferedInputStream(Files.newInputStream(path))) {
            raw.mark(2);
            boolean gzip = raw.read() == 31 && raw.read() == 139;
            raw.reset();
            InputStream stream = gzip ? new GZIPInputStream(raw) : raw;
            try (BufferedReader reader = new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8))) {
                Map<String,String> translation = Map.of();
                boolean nexus = false;
                boolean trees = false;
                int ordinal = 0;
                String item;
                while ((item = statement(reader)) != null) {
                    String command = leadingComments(item.strip()).strip();
                    if (command.startsWith("\uFEFF")) command = command.substring(1).stripLeading();
                    if (command.regionMatches(true, 0, "#NEXUS", 0, 6)) {
                        nexus = true;
                        command = leadingComments(command.substring(6).stripLeading()).strip();
                    }
                    if (command.isEmpty()) continue;
                    if (!nexus) {
                        checkRooted(item);
                        visitor.accept(++ordinal, "tree_" + ordinal, item + ";", Map.of());
                    } else if (command.matches("(?is)begin\\s+trees")) {
                        trees = true;
                        translation = Map.of();
                    } else if (command.equalsIgnoreCase("end") || command.equalsIgnoreCase("endblock")) {
                        trees = false;
                    } else if (trees && command.matches("(?is)translate\\s+.*")) {
                        translation = translate(command.substring(9));
                    } else if (trees && command.matches("(?is)u?tree\\s+.*")) {
                        Matcher m = TREE.matcher(command);
                        if (!m.matches()) throw new IOException("Expected a rooted NEXUS TREE name = (subtree) record");
                        checkRooted(m.group(2));
                        visitor.accept(++ordinal, unquote(m.group(1)), m.group(2) + ";", translation);
                    }
                }
                return ordinal;
            }
        }
    }

    private static void checkRooted(String text) throws IOException {
        String s = text.stripLeading();
        while (s.startsWith("[")) {
            int end = commentEnd(s);
            if (s.substring(1, end - 1).strip().equalsIgnoreCase("&U"))
                throw new IOException("Clade support requires rooted posterior trees; found an unrooted tree");
            s = s.substring(end).stripLeading();
        }
    }

    private static Map<String,String> translate(String text) throws IOException {
        Map<String,String> entries = new LinkedHashMap<>();
        HashSet<String> labels = new HashSet<>();
        Matcher m = PAIR.matcher(text.stripTrailing());
        int consumed = 0;
        while (m.find()) {
            if (m.start() != consumed) throw new IOException("Malformed NEXUS TRANSLATE entry");
            String key = unquote(m.group(1));
            String label = unquote(m.group(2));
            if (entries.putIfAbsent(key, label) != null || !labels.add(label))
                throw new IOException("Duplicate key or taxon in NEXUS TRANSLATE");
            consumed = m.end();
        }
        if (consumed != text.stripTrailing().length() || entries.isEmpty())
            throw new IOException("Incomplete NEXUS TRANSLATE table");
        return Map.copyOf(entries);
    }

    private static String unquote(String text) {
        char c = text.charAt(0);
        return c == '\'' || c == '"' ? text.substring(1, text.length()-1).replace("" + c + c, "" + c) : text;
    }

    private static String leadingComments(String text) throws IOException {
        while (text.startsWith("[")) text = text.substring(commentEnd(text)).stripLeading();
        return text;
    }

    private static int commentEnd(String text) throws IOException {
        int depth = 0;
        for (int i = 0; i < text.length(); i++) {
            char c = text.charAt(i);
            if (c == '[') depth++;
            if (c == ']' && --depth == 0) return i + 1;
        }
        throw new IOException("Unterminated NEXUS comment");
    }

    private static String statement(BufferedReader reader) throws IOException {
        StringBuilder record = new StringBuilder();
        int depth = 0;
        int quote = 0;
        int c;
        while ((c = reader.read()) != -1) {
            if (depth > 0) {
                if (c == '[') depth++;
                if (c == ']') depth--;
            } else if (quote != 0) {
                if (c == quote) {
                    reader.mark(1);
                    if (reader.read() == quote) record.append((char)c);
                    else { reader.reset(); quote = 0; }
                }
            } else if (c == '[') depth = 1;
            else if (c == '\'' || c == '"') quote = c;
            else if (c == ';') return record.toString();
            record.append((char)c);
        }
        if (!leadingComments(record.toString().strip()).isEmpty())
            throw new IOException("Posterior tree or NEXUS statement missing its closing semicolon");
        return null;
    }
}
