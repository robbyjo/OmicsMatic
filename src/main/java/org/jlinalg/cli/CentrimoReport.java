/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.stream.JsonReader;
import java.io.IOException;
import java.io.Reader;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Checks the three datasets emitted by the original 5.5.9 process, including empty reports. */
final class CentrimoReport {
    private CentrimoReport() { }

    static void check(Path dir, boolean control, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Set<String> table = table(dir.resolve("centrimo.tsv"),control);
        Set<String> counts = counts(dir.resolve("site_counts.txt"),control);
        Path report = dir.resolve("centrimo.html");
        if (!Files.isRegularFile(report) || !endsHtml(report)) throw new IOException("Incomplete centrimo.html. Verify the original report templates and inspect upstream.log");
        String version = "", program = "";
        int tested = -1, length = -1;
        int[] positive = null, negative = null;
        Set<String> reported = new HashSet<>();
        boolean found = false;
        try (var source = Files.newBufferedReader(report)) {
            positionAtJson(source);
            try (var reader = new JsonReader(source)) {
                reader.beginObject();
                while (reader.hasNext()) {
                    switch (reader.nextName()) {
                        case "version" -> version = reader.nextString();
                        case "program" -> program = reader.nextString();
                        case "tested" -> tested = reader.nextInt();
                        case "seqlen" -> length = reader.nextInt();
                        case "sequence_db" -> positive = sequences(reader);
                        case "negative_sequence_db" -> negative = sequences(reader);
                        case "motifs" -> {
                            found = true;
                            reader.beginArray();
                            while (reader.hasNext()) {
                                reader.beginObject();
                                String id = null;
                                while (reader.hasNext()) {
                                    if (reader.nextName().equals("id")) id = reader.nextString();
                                    else reader.skipValue();
                                }
                                reader.endObject();
                                if (id == null || !reported.add(id)) throw new IOException("Missing or repeated CentriMo report ID");
                            }
                            reader.endArray();
                        }
                        default -> reader.skipValue();
                    }
                }
                reader.endObject();
            }
        }
        if (!CentrimoCli.VERSION.equals(version) || !program.equals("CentriMo") || !found || tested < reported.size() || length <= 0)
            throw new IOException("CentriMo HTML lacks the expected release, motif list or test metadata");
        if (!table.equals(reported) || !counts.equals(reported))
            throw new IOException("The original TSV, position-count blocks and HTML disagree about the reported motifs");
        logSequences("primary",positive,manifest,warnings);
        if (control) logSequences("control",negative,manifest,warnings);
        manifest.put("sequence_length",length);
        manifest.put("tested_motifs",tested);
        manifest.put("reported_motifs",reported.size());
        if (reported.isEmpty()) warnings.add("No motif met the reporting threshold. Check the supplied motifs, retained sequences, score threshold and E-value setting.");
    }

    private static int[] sequences(JsonReader reader) throws IOException {
        int[] n = {-1,-1};
        reader.beginObject();
        while (reader.hasNext()) {
            switch (reader.nextName()) {
                case "count" -> n[0] = reader.nextInt();
                case "skipped" -> n[1] = reader.nextInt();
                default -> reader.skipValue();
            }
        }
        reader.endObject();
        return n;
    }

    private static void logSequences(String group, int[] n, Map<String,Object> m, List<String> warnings) throws IOException {
        if (n == null || n[0] <= 0 || n[1] < 0) throw new IOException("The original report has no usable "+group+" sequences. Check FASTA lengths");
        m.put(group+"_sequences_retained",n[0]);
        m.put(group+"_sequences_skipped",n[1]);
        if (n[1] > 0) warnings.add("CentriMo skipped "+n[1]+" "+group+" sequences. Inspect sequence lengths and upstream.log.");
    }

    private static boolean endsHtml(Path html) throws IOException {
        try (var f = Files.newByteChannel(html)) {
            f.position(Math.max(0,f.size()-256));
            ByteBuffer tail = ByteBuffer.allocate(256);
            while (tail.hasRemaining() && f.read(tail) >= 0) { /* Read the complete tail. */ }
            return new String(tail.array(),0,tail.position(),StandardCharsets.UTF_8).stripTrailing().endsWith("</html>");
        }
    }

    private static void positionAtJson(Reader reader) throws IOException {
        String token = "var data =";
        int matched = 0;
        for (int i=0; i<65536; i++) {
            int ch = reader.read();
            if (ch < 0) break;
            if (ch == token.charAt(matched)) {
                if (++matched == token.length()) return;
            } else matched = ch == token.charAt(0) ? 1 : 0;
        }
        throw new IOException("CentriMo HTML lacks the original embedded data. Verify its installed report templates");
    }

    private static Set<String> table(Path p, boolean control) throws IOException {
        if (!Files.isRegularFile(p)) throw new IOException("Original CentriMo did not emit centrimo.tsv");
        Set<String> ids = new HashSet<>();
        try (var reader = Files.newBufferedReader(p)) {
            String first = reader.readLine();
            if (first == null) throw new IOException("Empty CentriMo TSV");
            List<String> header = Arrays.asList(first.split("\t",-1));
            if (!header.containsAll(List.of("db_index","motif_id","E-value","adj_p-value","bin_width","total_sites","mult_tests"))
                    || control != header.contains("fisher_adj_pvalue")) throw new IOException("Unexpected CentriMo TSV schema or control columns");
            int at = header.indexOf("motif_id");
            for (String row; (row=reader.readLine()) != null;) {
                if (row.isBlank() || row.startsWith("#")) continue;
                String[] x = row.split("\t",-1);
                if (x.length < header.size() || x[at].isBlank() || !ids.add(x[at].strip())) throw new IOException("Incomplete or duplicated CentriMo TSV result");
            }
        }
        return ids;
    }

    private static Set<String> counts(Path path, boolean control) throws IOException {
        if (!Files.isRegularFile(path)) throw new IOException("Missing original site_counts.txt");
        var ids = new HashSet<String>();
        boolean block = false;
        int n = 0;
        try (var reader = Files.newBufferedReader(path)) {
            for (String row; (row=reader.readLine()) != null;) {
                if (row.isBlank()) continue;
                String[] x = row.split("\t");
                if (row.startsWith("DB ")) {
                    if ((block && n == 0) || x.length < 2 || !ids.add(x[1].strip())) throw new IOException("Malformed original site-count block");
                    block = true;
                    n = 0;
                } else {
                    if (!block || x.length != (control ? 3 : 2)) throw new IOException("Incomplete CentriMo positional counts");
                    for (String value : x) if (!Double.isFinite(Double.parseDouble(value))) throw new IOException("Non-finite original positional count");
                    n++;
                }
            }
        }
        if (block && n == 0) throw new IOException("Empty original position-count block");
        return ids;
    }
}
