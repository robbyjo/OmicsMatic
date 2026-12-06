/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;
import java.util.zip.GZIPInputStream;

/** Variant sections of an original LOVD3 download. Numeric links retain display padding. */
final class LovdVariantsExport {
    static final String GENOME = "Variants_On_Genome";
    static final String ON_TRANSCRIPT = "Variants_On_Transcripts";
    static final String TRANSCRIPTS = "Transcripts";
    static final Set<String> USED = Set.of(GENOME, ON_TRANSCRIPT, TRANSCRIPTS);
    private static final Pattern SECTION = Pattern.compile("## ([A-Za-z0-9_]+) ## Do not remove or alter this header ##");
    private static final Pattern VERSION = Pattern.compile("### LOVD-version ([^ ]+) ### (.+) ### To import, do not remove or alter this header ###");
    private static final Pattern COUNT = Pattern.compile("## Count = ([0-9]+)");

    record Row(int line, Map<String,String> fields) {
        String get(String name) { return fields.getOrDefault(name, ""); }
    }

    final Map<String,List<Row>> sections = new LinkedHashMap<>();
    final Map<String,List<String>> columns = new HashMap<>();
    String version = "";
    String download = "";
    String filter = "";

    static BufferedReader reader(Path file) throws IOException {
        var input = new BufferedInputStream(Files.newInputStream(file));
        try {
            input.mark(2);
            boolean compressed = input.read() == 31 && input.read() == 139;
            input.reset();
            return new BufferedReader(new InputStreamReader(compressed ? new GZIPInputStream(input) : input,
                    StandardCharsets.UTF_8.newDecoder()));
        } catch (IOException e) {
            input.close();
            throw e;
        }
    }

    static LovdVariantsExport read(Path file) throws IOException {
        var data = new LovdVariantsExport();
        String section = "";
        Map<String,Long> counts = new HashMap<>();
        int number = 0;
        try (var input = reader(file)) {
            String line;
            while ((line = input.readLine()) != null) {
                number++;
                if (number == 1 && line.startsWith("\uFEFF")) line = line.substring(1);
                if (line.isBlank()) continue;
                var start = SECTION.matcher(line);
                if (start.matches()) {
                    section = start.group(1);
                    if (USED.contains(section) && data.sections.putIfAbsent(section, new ArrayList<>()) != null)
                        throw invalid(number, "duplicate section " + section);
                } else if (line.startsWith("### LOVD-version")) {
                    var v = VERSION.matcher(line);
                    if (!v.matches() || !data.version.isEmpty()) throw invalid(number, "invalid or repeated LOVD version header");
                    data.version = v.group(1);
                    data.download = v.group(2);
                } else if (line.startsWith("# charset = ")) {
                    if (!line.substring(12).strip().equalsIgnoreCase("UTF-8")) throw invalid(number, "expected a UTF-8 LOVD export");
                } else if (line.startsWith("## Filter:")) {
                    data.filter = line.substring(10).strip();
                } else if (USED.contains(section)) {
                    var count = COUNT.matcher(line);
                    if (count.matches()) {
                        counts.put(section, Long.parseLong(count.group(1)));
                    } else if (!line.startsWith("#")) {
                        if (!data.columns.containsKey(section)) data.headers(section,line,number);
                        else data.append(section,line,number);
                    }
                }
            }
        }
        if (!data.sections.containsKey(GENOME)) throw new IOException("Missing LOVD3 " + GENOME + " section in " + file);
        for (var c : counts.entrySet())
            if (data.sections.get(c.getKey()).size() != c.getValue()) throw new IOException("Row count differs in " + c.getKey());
        return data;
    }

    private void headers(String section, String line, int number) throws IOException {
        List<String> names = new ArrayList<>();
        for (String token : line.split("\t",-1)) {
            String h = unquote(token);
            if (!h.startsWith("{{") || !h.endsWith("}}") || h.length() < 5)
                throw invalid(number,"expected {{field}} column names in " + section);
            names.add(h.substring(2,h.length()-2));
        }
        if (!names.contains("id") || new HashSet<>(names).size()!=names.size())
            throw invalid(number,"missing id or repeated column in " + section);
        if (section.equals(ON_TRANSCRIPT) && !names.contains("transcriptid"))
            throw invalid(number,"missing transcriptid in " + section);
        columns.put(section,List.copyOf(names));
    }

    private void append(String section, String line, int number) throws IOException {
        var names = columns.get(section);
        String[] parts = line.split("\t",-1);
        if (parts.length > names.size()) throw invalid(number,"too many fields in " + section);
        Map<String,String> fields = new HashMap<>();
        for (int i=0;i<names.size();i++)
            fields.put(names.get(i), i<parts.length ? decode(unquote(parts[i])) : "");
        sections.get(section).add(new Row(number,fields));
    }

    private static String unquote(String token) {
        return token.length()>=2 && token.charAt(0)=='"' && token.charAt(token.length()-1)=='"'
                ? token.substring(1,token.length()-1) : token;
    }

    // The download writer calls PHP addslashes before escaping line breaks and tabs.
    private static String decode(String value) {
        var s = new StringBuilder(value.length());
        for (int i=0;i<value.length();i++) {
            char c=value.charAt(i);
            if (c=='\\' && i+1<value.length()) {
                char next=value.charAt(++i);
                c=switch(next) {case 't'->'\t';case 'n'->'\n';case 'r'->'\r';case '0'->'\0';default->next;};
            }
            s.append(c);
        }
        return s.toString();
    }

    static String numericId(String id, int line) throws IOException {
        if (id.isEmpty() || !id.chars().allMatch(c -> c>='0' && c<='9')) throw invalid(line,"expected numeric LOVD ID, found " + id);
        int p=0;
        while (p+1<id.length() && id.charAt(p)=='0') p++;
        return id.substring(p);
    }

    static IOException invalid(int line,String reason) {
        return new IOException("LOVD line "+line+": "+reason);
    }
}
