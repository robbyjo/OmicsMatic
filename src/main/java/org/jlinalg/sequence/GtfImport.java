/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.io.BufferedReader;
import java.io.IOException;
import java.util.ArrayList;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.regex.Pattern;

/** Streaming GTF reader for one-based, inclusive annotation records. */
public final class GtfImport {
    private GtfImport() {}

    private static final int MAX_LINE = 2_000_000;
    private static final Pattern DECIMAL =
            Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");

    /** The line is the physical line number, starting at one. A missing score or phase is null. */
    public record Feature(long line, String seqname, String source, String type, int start, int end,
                          Double score, String strand, Integer phase, Map<String,List<String>> attributes) {}

    @FunctionalInterface
    public interface Sink {
        void accept(Feature feature) throws IOException;
    }

    /**
     * Emit every feature in input order and return the feature count. The caller owns the reader.
     * Dot strand becomes "*". A dot attribute field gives an empty map. Keys and their repeated
     * values retain encounter order. Numeric and other simple unquoted tokens stay strings.
     * In quoted values only escaped quotes and escaped backslashes are decoded.
     */
    public static long read(BufferedReader reader, Sink sink) throws IOException {
        Objects.requireNonNull(reader, "reader");
        Objects.requireNonNull(sink, "sink");
        long count = 0, number = 0;
        int[] tabs = new int[8];
        for (String text; (text = reader.readLine()) != null; ) {
            number++;
            if (text.length() > MAX_LINE) throw error(number, "Record exceeds two million characters");
            if (text.isBlank()) continue;
            String header = text.stripLeading();
            if (header.startsWith("#")) {
                if (header.startsWith("##gff-version") && header.substring("##gff-version".length()).stripLeading().startsWith("3"))
                    throw error(number, "Supply GTF instead of GFF3");
                continue;
            }
            if ((header.startsWith("track ") || header.startsWith("browser ")) && text.indexOf('\t') < 0)
                continue;

            if (text.indexOf('\0') >= 0 || text.indexOf('\uFFFD') >= 0)
                throw error(number, "Check encoding and remove invalid characters");
            int offset = 0;
            for (int i = 0; i < tabs.length; i++) {
                int tab = text.indexOf('\t',offset);
                if (tab <= offset) throw error(number, "Require nine nonempty tab-separated GTF fields");
                tabs[i] = tab;
                offset = tab+1;
            }
            if (offset == text.length() || text.indexOf('\t',offset) >= 0)
                throw error(number, "Require nine nonempty tab-separated GTF fields");
            String seqname = text.substring(0,tabs[0]);
            String source = text.substring(tabs[0]+1,tabs[1]);
            String type = text.substring(tabs[1]+1,tabs[2]);
            int space = text.indexOf(' ');
            if (seqname.equals(".") || type.equals(".") || (space >= 0 && space < tabs[2]))
                throw error(number, "Check sequence name, source and feature type");
            int start = coordinate(text,tabs[2]+1,tabs[3],number);
            int end = coordinate(text,tabs[3]+1,tabs[4],number);
            if (start > end) throw error(number, "End precedes start");
            String raw = text.substring(tabs[4]+1,tabs[5]);
            Double score = null;
            if (!raw.equals(".")) {
                if (!DECIMAL.matcher(raw).matches() || !Double.isFinite(score = Double.parseDouble(raw)))
                    throw error(number, "Use a finite decimal score or a dot");
            }
            String strand = switch (text.substring(tabs[5]+1,tabs[6])) {
                case "+" -> "+";
                case "-" -> "-";
                case "." -> "*";
                default -> throw error(number, "Use strand +, - or .");
            };
            Integer phase = switch (text.substring(tabs[6]+1,tabs[7])) {
                case "0" -> 0;
                case "1" -> 1;
                case "2" -> 2;
                case "." -> null;
                default -> throw error(number, "Use phase 0, 1, 2 or .");
            };
            sink.accept(new Feature(number,seqname,source,type,start,end,score,strand,phase,
                    attributes(text,offset,number)));
            count++;
        }
        return count;
    }

    private static int coordinate(String text, int from, int to, long line) throws IOException {
        int value = 0;
        for (int i = from; i < to; i++) {
            int digit = text.charAt(i)-'0';
            if (digit < 0 || digit > 9 || value > (Integer.MAX_VALUE-digit)/10)
                throw error(line, "Use a positive 32-bit integer coordinate");
            value = value*10 + digit;
        }
        if (value == 0) throw error(line, "Coordinates are one-based");
        return value;
    }

    private static Map<String,List<String>> attributes(String text, int pos, long line) throws IOException {
        int n = text.length();
        while (pos < n && text.charAt(pos) == ' ') pos++;
        if (pos == n) throw error(line, "Use attributes or a dot in column nine");
        if (text.charAt(pos) == '.' && text.substring(pos).stripTrailing().equals(".")) return Map.of();
        var values = new LinkedHashMap<String,List<String>>();
        boolean repeated = false;
        while (pos < n) {
            int first = pos;
            while (pos < n && text.charAt(pos) != ' ') {
                char c = text.charAt(pos);
                if (!(c >= 'a' && c <= 'z' || c >= 'A' && c <= 'Z' || c == '_'
                        || pos > first && (c >= '0' && c <= '9' || c == '.' || c == '-' || c == ':')))
                    throw error(line, "Invalid GTF attribute key. Use key and value separated by a space");
                pos++;
            }
            String key = text.substring(first,pos);
            while (pos < n && text.charAt(pos) == ' ') pos++;
            if (pos == n || text.charAt(pos) == ';') throw error(line, "Missing value for " + key);
            String value;
            if (text.charAt(pos) == '"') {
                first = ++pos;
                StringBuilder decoded = null;
                while (pos < n && text.charAt(pos) != '"') {
                    char c = text.charAt(pos++);
                    if (c == '\\' && pos < n && (text.charAt(pos) == '"' || text.charAt(pos) == '\\')) {
                        if (decoded == null) decoded = new StringBuilder();
                        decoded.append(text,first,pos-1).append(text.charAt(pos++));
                        first = pos;
                    }
                }
                if (pos == n) throw error(line, "Unterminated quoted value for " + key);
                value = decoded == null ? text.substring(first,pos) : decoded.append(text,first,pos).toString();
                pos++;
            } else {
                first = pos;
                while (pos < n && text.charAt(pos) != ';' && text.charAt(pos) != ' ') {
                    char c = text.charAt(pos++);
                    if (c == '=' || c == '"') throw error(line, "Invalid unquoted value for " + key);
                }
                value = text.substring(first,pos);
            }
            while (pos < n && text.charAt(pos) == ' ') pos++;
            if (pos < n && text.charAt(pos++) != ';') throw error(line, "Expected semicolon after " + key);
            while (pos < n && text.charAt(pos) == ' ') pos++;

            List<String> prior = values.putIfAbsent(key,List.of(value));
            if (prior != null) {
                if (prior.size() == 1) {
                    prior = new ArrayList<>(prior);
                    values.put(key,prior);
                }
                prior.add(value);
                repeated = true;
            }
        }
        if (repeated) values.replaceAll((key,list) -> List.copyOf(list));
        return Collections.unmodifiableMap(values);
    }

    private static IOException error(long line, String message) {
        return new IOException("GTF line " + line + ". " + message);
    }
}
