/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import java.util.function.Function;
import org.apache.commons.csv.CSVFormat;

/** First-match stringr extraction for fixed strings and runs in one Unicode character class. */
final class StringExtractCli {
    private StringExtractCli() {}

    static final String HELP = """
        enrichment-tools str-extract --input FILE.tsv --column NAME --out NEW
          (--pattern '[^-]+' | --fixed LITERAL) [--na-value TOKEN]
          Extract the first match from each value in a quoted UTF-8 TSV. Preserve spaces and order.
          Use a nonempty literal or one character class with +, such as [A-Za-z0-9_]+.
          A leading ^ negates the class. Put literal - first or last. Supported escapes inside
          the class are \\\\, \\-, \\[, \\], \\^, \\&, \\t, \\r and \\n. Matching is case sensitive.
          The P032 pattern [^-]+ skips leading hyphens. Missing values require an explicit token.
          In labels.tsv, matched is true, false for no match or NA for missing input.
          For SKIP3 restore the input. For FAIL2 check the header, pattern and record widths.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        String[] local = Arrays.stream(args).filter(x -> !x.equals("--no-log") && !x.equals("--no-config"))
                .toArray(String[]::new);
        var opts = FollowupSupport.options(local, Set.of("input", "column", "fixed", "pattern", "na-value", "out"));
        return VariantScoreAnalysis.execute("enrichment-tools", "str-extract", opts, out, err,
                (dir, meta, warnings) -> extract(opts, dir, meta, warnings));
    }

    private static void extract(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        String column = FollowupSupport.required(opts, "column");
        String missing = opts.get("na-value");
        var match = matcher(opts);
        var file = AnalysisFileSupport.input(opts, "input");
        meta.put("input_sha256", file.sha256());
        meta.put("profile", "stringr str_extract");
        meta.put("mode", opts.containsKey("fixed") ? "fixed" : "class_run");
        var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
        long count = 0, found = 0, absent = 0;
        try (var table = AnalysisFileSupport.open(file.path(), format, column);
             var labels = VariantScoreAnalysis.output(dir, "labels.tsv", "row", "value", "match", "matched")) {
            for (var row : table) {
                count++;
                if (!row.isConsistent()) throw new IOException("Inconsistent field count at data row " + count);
                String value = row.get(column);
                if (value.equals(missing)) {
                    absent++;
                    labels.printRecord(count, value, "", "NA");
                } else {
                    String hit = match.apply(value);
                    if (hit != null) found++;
                    labels.printRecord(count, value, hit == null ? "" : hit, hit != null);
                }
            }
        }
        file.check();
        long unmatched = count - found - absent;
        meta.put("input_rows", count);
        meta.put("matched_rows", found);
        meta.put("unmatched_rows", unmatched);
        meta.put("missing_rows", absent);
        if (count == 0) warnings.add("No data rows. Check the input table and header.");
        if (absent > 0) warnings.add(absent + " missing values. Check --na-value before using labels.");
        if (unmatched > 0) warnings.add(unmatched + " values had no match. Review rows marked false in labels.tsv.");
    }

    private static Function<String,String> matcher(Map<String,String> opts) throws IOException {
        if (opts.containsKey("fixed") == opts.containsKey("pattern"))
            throw new IOException("Supply exactly one of --pattern or --fixed");
        if (opts.containsKey("fixed")) {
            String literal = opts.get("fixed");
            if (literal.isEmpty()) throw new IOException("Use a nonempty --fixed literal");
            return value -> value.contains(literal) ? literal : null;
        }
        String pattern = opts.get("pattern");
        if (!pattern.startsWith("[") || !pattern.endsWith("]+"))
            throw new IOException("Use one character class followed by +, such as [^-]+");
        boolean negate = pattern.startsWith("[^");
        BitSet members = characterClass(pattern, negate ? 2 : 1);
        return value -> {
            int start = -1;
            for (int i = 0; i < value.length();) {
                int c = value.codePointAt(i);
                if (members.get(c) != negate) {
                    if (start < 0) start = i;
                } else if (start >= 0) {
                    return value.substring(start, i);
                }
                i += Character.charCount(c);
            }
            return start < 0 ? null : value.substring(start);
        };
    }

    // Parse the bounded class grammar directly. Escaped hyphens always denote a literal.
    private static BitSet characterClass(String pattern, int offset) throws IOException {
        int end = pattern.length() - 2;
        var items = new ArrayList<Integer>();
        final int dash = -1;
        while (offset < end) {
            int c = pattern.codePointAt(offset);
            offset += Character.charCount(c);
            if (c == '\\') {
                if (offset >= end) throw new IOException("Incomplete escape inside character class");
                char escape = pattern.charAt(offset++);
                c = switch (escape) {
                    case '\\', '-', '[', ']', '^', '&' -> escape;
                    case 't' -> '\t';
                    case 'r' -> '\r';
                    case 'n' -> '\n';
                    default -> throw new IOException("Unsupported class escape. See str-extract --help");
                };
            } else if (c == '[' || c == ']' || c == '&' || c == '^') {
                throw new IOException("Escape literal brackets, ampersands and carets inside the class");
            } else if (c == '-') {
                c = dash;
            }
            items.add(c);
        }
        if (items.isEmpty()) throw new IOException("Use a nonempty character class");
        BitSet members = new BitSet();
        for (int i = 0; i < items.size(); i++) {
            int first = items.get(i);
            if (first == dash) {
                if (i != 0 && i != items.size() - 1)
                    throw new IOException("Place a literal hyphen first or last, or escape it");
                members.set('-');
            } else if (i + 2 < items.size() && items.get(i + 1) == dash) {
                int last = items.get(i + 2);
                if (last < first) throw new IOException("Supply an ascending character range");
                members.set(first, last + 1);
                i += 2;
            } else {
                members.set(first);
            }
        }
        return members;
    }
}
